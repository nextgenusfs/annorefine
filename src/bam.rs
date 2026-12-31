//! BAM file reading and RNA-seq alignment processing

use crate::types::{
    AnnoRefineError, GenomicInterval, LibraryType, Result, RnaSeqAlignment, SpliceJunction, Strand,
    StrandBias,
};
use log::debug;
use rust_htslib::{bam, bam::Read};
use std::collections::HashMap;
use std::path::Path;

/// Return true if a BAM record is a valid primary alignment for downstream analysis.
#[inline]
pub fn is_valid_primary_record(record: &bam::Record) -> bool {
    !record.is_unmapped()
        && !record.is_secondary()
        && !record.is_supplementary()
        && !record.is_duplicate()
        && !record.is_quality_check_failed()
}

/// Infer the biological transcript strand for an alignment under the given library protocol.
#[inline]
pub fn inferred_transcript_strand(
    read_strand: Strand,
    is_paired: bool,
    is_first_in_pair: bool,
    library_type: LibraryType,
) -> Strand {
    match library_type {
        LibraryType::Auto | LibraryType::SingleUnstranded | LibraryType::PairedUnstranded => {
            Strand::Unknown
        }
        LibraryType::SingleForward => read_strand,
        LibraryType::SingleReverse => read_strand.flip(),
        LibraryType::PairedFR => {
            if is_paired && !is_first_in_pair {
                read_strand.flip()
            } else {
                read_strand
            }
        }
        LibraryType::PairedRF => {
            if is_paired && !is_first_in_pair {
                read_strand
            } else {
                read_strand.flip()
            }
        }
    }
}

/// Map a detected `StrandBias` to the corresponding paired-end `LibraryType`.
#[inline]
pub fn library_type_from_strand_bias(strand_bias: StrandBias) -> LibraryType {
    match strand_bias {
        StrandBias::ForwardStranded => LibraryType::PairedFR,
        StrandBias::ReverseStranded => LibraryType::PairedRF,
        StrandBias::Unstranded => LibraryType::PairedUnstranded,
    }
}

/// Map a `LibraryType` to its corresponding `StrandBias`.
#[inline]
pub fn strand_bias_from_library_type(library_type: LibraryType) -> StrandBias {
    match library_type {
        LibraryType::SingleForward | LibraryType::PairedFR => StrandBias::ForwardStranded,
        LibraryType::SingleReverse | LibraryType::PairedRF => StrandBias::ReverseStranded,
        LibraryType::Auto | LibraryType::SingleUnstranded | LibraryType::PairedUnstranded => {
            StrandBias::Unstranded
        }
    }
}

/// Extract the `NH` auxiliary tag (number of reported hits) if present.
#[inline]
pub fn extract_num_hits(record: &bam::Record) -> Option<u32> {
    record.aux(b"NH").ok().and_then(|aux| match aux {
        rust_htslib::bam::record::Aux::U8(v) => Some(v as u32),
        rust_htslib::bam::record::Aux::U16(v) => Some(v as u32),
        rust_htslib::bam::record::Aux::U32(v) => Some(v),
        rust_htslib::bam::record::Aux::I8(v) if v >= 0 => Some(v as u32),
        rust_htslib::bam::record::Aux::I16(v) if v >= 0 => Some(v as u32),
        rust_htslib::bam::record::Aux::I32(v) if v >= 0 => Some(v as u32),
        _ => None,
    })
}

/// Extract genomic transcript strand from BAM auxiliary tags (`XS` or minimap2 `ts`).
///
/// `XS:A:+/-` is already relative to the genomic forward strand.
/// `ts:A:+/-` (emitted by `minimap2 -ax splice`) is relative to the alignment strand, so it
/// is flipped when `record.is_reverse()` is true.
#[inline]
pub fn extract_tag_transcript_strand(record: &bam::Record) -> Strand {
    if let Ok(aux) = record.aux(b"XS") {
        let xs = match aux {
            rust_htslib::bam::record::Aux::Char(b'+')
            | rust_htslib::bam::record::Aux::String("+") => Some(Strand::Forward),
            rust_htslib::bam::record::Aux::Char(b'-')
            | rust_htslib::bam::record::Aux::String("-") => Some(Strand::Reverse),
            _ => None,
        };
        if let Some(strand) = xs {
            return strand;
        }
    }

    if let Ok(aux) = record.aux(b"ts") {
        let rel = match aux {
            rust_htslib::bam::record::Aux::Char(b'+')
            | rust_htslib::bam::record::Aux::String("+") => Some(Strand::Forward),
            rust_htslib::bam::record::Aux::Char(b'-')
            | rust_htslib::bam::record::Aux::String("-") => Some(Strand::Reverse),
            _ => None,
        };
        if let Some(strand) = rel {
            return if record.is_reverse() {
                strand.flip()
            } else {
                strand
            };
        }
    }

    Strand::Unknown
}

/// BAM reader for processing RNA-seq alignments
pub struct BamReader {
    reader: bam::IndexedReader,
    header: bam::HeaderView,
}

impl BamReader {
    /// Open a BAM file for reading
    pub fn new<P: AsRef<Path>>(bam_path: P) -> Result<Self> {
        let bam_path = bam_path.as_ref();
        debug!("Opening BAM file: {}", bam_path.display());

        let reader = bam::IndexedReader::from_path(bam_path).map_err(|e| {
            AnnoRefineError::BamParse(format!(
                "Failed to open BAM file {}: {}",
                bam_path.display(),
                e
            ))
        })?;

        let header = reader.header().clone();

        debug!(
            "Successfully opened BAM file with {} reference sequences",
            header.target_count()
        );

        Ok(BamReader { reader, header })
    }

    /// Get alignments in a genomic region
    pub fn get_alignments_in_region(
        &mut self,
        region: &GenomicInterval,
    ) -> Result<Vec<RnaSeqAlignment>> {
        self.get_alignments_in_region_with_library_type(region, LibraryType::Auto)
    }

    /// Get alignments in a genomic region with library type filtering
    pub fn get_alignments_in_region_with_library_type(
        &mut self,
        region: &GenomicInterval,
        library_type: LibraryType,
    ) -> Result<Vec<RnaSeqAlignment>> {
        let tid = self.get_target_id(&region.chromosome)?;

        // Convert to 0-based coordinates for BAM
        let start = region.start.saturating_sub(1);
        let end = region.end;

        self.reader.fetch((tid, start, end)).map_err(|e| {
            AnnoRefineError::BamParse(format!(
                "Failed to fetch region {}:{}-{}: {}",
                region.chromosome, region.start, region.end, e
            ))
        })?;

        let mut alignments = Vec::new();

        for result in self.reader.records() {
            let record = result.map_err(|e| {
                AnnoRefineError::BamParse(format!("Failed to read BAM record: {}", e))
            })?;

            if !is_valid_primary_record(&record) {
                continue;
            }

            let alignment = parse_bam_record(&record, &self.header)?;
            alignments.push(alignment);
        }

        debug!(
            "Found {} alignments in region {}:{}-{}",
            alignments.len(),
            region.chromosome,
            region.start,
            region.end
        );

        // Apply library type filtering based on gene strand
        let filtered_alignments =
            filter_alignments_by_library_type(alignments, region.strand, library_type);

        debug!(
            "After library type filtering: {} alignments (library type: {})",
            filtered_alignments.len(),
            library_type
        );

        Ok(filtered_alignments)
    }

    /// Fetch both unique splice junctions and exonic coverage (excluding `N`/`D` gaps) in one BAM pass.
    pub fn get_evidence_in_region_with_library_type(
        &mut self,
        region: &GenomicInterval,
        library_type: LibraryType,
    ) -> Result<(Vec<SpliceJunction>, Vec<u32>)> {
        if region.start == 0 || region.start > region.end {
            return Ok((Vec::new(), Vec::new()));
        }

        let tid = self.get_target_id(&region.chromosome)?;
        let fetch_start = region.start.saturating_sub(1);
        let fetch_end = region.end;

        self.reader
            .fetch((tid, fetch_start, fetch_end))
            .map_err(|e| {
                AnnoRefineError::BamParse(format!(
                    "Failed to fetch region {}:{}-{}: {}",
                    region.chromosome, region.start, region.end, e
                ))
            })?;

        let region_length = (region.end - region.start + 1) as usize;
        let mut coverage = vec![0u32; region_length];
        let mut junction_counts: HashMap<(u64, u64, Strand), u32> = HashMap::new();

        let mut record = bam::Record::new();
        while let Some(result) = self.reader.read(&mut record) {
            result.map_err(|e| {
                AnnoRefineError::BamParse(format!("Failed to read BAM record: {}", e))
            })?;

            if !is_valid_primary_record(&record) {
                continue;
            }

            let read_strand = if record.is_reverse() {
                Strand::Reverse
            } else {
                Strand::Forward
            };
            let is_paired = record.is_paired();
            let is_first_in_pair = record.is_first_in_template();
            let tx_strand =
                inferred_transcript_strand(read_strand, is_paired, is_first_in_pair, library_type);

            if !strand_matches_gene(tx_strand, region.strand, library_type) {
                continue;
            }

            let start = record.pos() as u64 + 1; // 1-based
            accumulate_evidence_from_raw_cigar(
                record.raw_cigar(),
                start,
                region.start,
                region.end,
                tx_strand,
                &mut coverage,
                &mut junction_counts,
            );
        }

        let mut junctions: Vec<SpliceJunction> = junction_counts
            .into_iter()
            .map(
                |((donor_pos, acceptor_pos, strand), count)| SpliceJunction {
                    chromosome: region.chromosome.clone(),
                    donor_pos,
                    acceptor_pos,
                    strand,
                    support_count: count,
                },
            )
            .collect();
        junctions.sort_by_key(|j| (j.donor_pos, j.acceptor_pos, j.strand));

        debug!(
            "Found {} unique splice junctions in region {}:{}-{}",
            junctions.len(),
            region.chromosome,
            region.start,
            region.end
        );

        Ok((junctions, coverage))
    }

    /// Get splice junctions from alignments in a region
    pub fn get_splice_junctions_in_region(
        &mut self,
        region: &GenomicInterval,
    ) -> Result<Vec<SpliceJunction>> {
        self.get_splice_junctions_in_region_with_library_type(region, LibraryType::Auto)
    }

    /// Return true if `chromosome` exists in the BAM header.
    pub fn has_chromosome(&self, chromosome: &str) -> bool {
        self.header.tid(chromosome.as_bytes()).is_some()
    }

    /// Stream all valid primary alignments on `chromosome`, invoking `visitor(start_1based, tx_strand, record)`.
    /// Returns `Ok(false)` if `chromosome` is not present in the BAM header.
    pub fn visit_chromosome_records<F>(
        &mut self,
        chromosome: &str,
        library_type: LibraryType,
        mut visitor: F,
    ) -> Result<bool>
    where
        F: FnMut(u64, Strand, &bam::Record),
    {
        let Some(tid) = self.header.tid(chromosome.as_bytes()) else {
            return Ok(false);
        };

        self.reader.fetch(tid).map_err(|e| {
            AnnoRefineError::BamParse(format!(
                "Failed to fetch chromosome '{}': {}",
                chromosome, e
            ))
        })?;

        let mut record = bam::Record::new();
        while let Some(result) = self.reader.read(&mut record) {
            result.map_err(|e| {
                AnnoRefineError::BamParse(format!("Failed to read BAM record: {}", e))
            })?;

            if !is_valid_primary_record(&record) || record.pos() < 0 {
                continue;
            }

            let read_strand = if record.is_reverse() {
                Strand::Reverse
            } else {
                Strand::Forward
            };
            let tx_strand = inferred_transcript_strand(
                read_strand,
                record.is_paired(),
                record.is_first_in_template(),
                library_type,
            );
            let start = record.pos() as u64 + 1; // 1-based
            visitor(start, tx_strand, &record);
        }

        Ok(true)
    }

    /// Get splice junctions from alignments in a region with library type filtering
    /// without allocating a per-base coverage buffer.
    pub fn get_splice_junctions_in_region_with_library_type(
        &mut self,
        region: &GenomicInterval,
        library_type: LibraryType,
    ) -> Result<Vec<SpliceJunction>> {
        if region.start == 0 || region.start > region.end {
            return Ok(Vec::new());
        }

        let tid = self.get_target_id(&region.chromosome)?;
        let fetch_start = region.start.saturating_sub(1);
        let fetch_end = region.end;

        self.reader
            .fetch((tid, fetch_start, fetch_end))
            .map_err(|e| {
                AnnoRefineError::BamParse(format!(
                    "Failed to fetch region {}:{}-{}: {}",
                    region.chromosome, region.start, region.end, e
                ))
            })?;

        let mut junction_counts: HashMap<(u64, u64, Strand), u32> = HashMap::new();

        let mut record = bam::Record::new();
        while let Some(result) = self.reader.read(&mut record) {
            result.map_err(|e| {
                AnnoRefineError::BamParse(format!("Failed to read BAM record: {}", e))
            })?;

            if !is_valid_primary_record(&record) || record.pos() < 0 {
                continue;
            }

            let read_strand = if record.is_reverse() {
                Strand::Reverse
            } else {
                Strand::Forward
            };
            let tx_strand = inferred_transcript_strand(
                read_strand,
                record.is_paired(),
                record.is_first_in_template(),
                library_type,
            );

            if !strand_matches_gene(tx_strand, region.strand, library_type) {
                continue;
            }

            let start = record.pos() as u64 + 1; // 1-based
            accumulate_junctions_from_raw_cigar(
                record.raw_cigar(),
                start,
                tx_strand,
                &mut junction_counts,
            );
        }

        let mut junctions: Vec<SpliceJunction> = junction_counts
            .into_iter()
            .map(
                |((donor_pos, acceptor_pos, strand), count)| SpliceJunction {
                    chromosome: region.chromosome.clone(),
                    donor_pos,
                    acceptor_pos,
                    strand,
                    support_count: count,
                },
            )
            .collect();
        junctions.sort_by_key(|j| (j.donor_pos, j.acceptor_pos, j.strand));

        debug!(
            "Found {} unique splice junctions in region {}:{}-{}",
            junctions.len(),
            region.chromosome,
            region.start,
            region.end
        );

        Ok(junctions)
    }

    /// Get coverage depth at each position in a region
    pub fn get_coverage_in_region(&mut self, region: &GenomicInterval) -> Result<Vec<u32>> {
        self.get_coverage_in_region_with_library_type(region, LibraryType::Auto)
    }

    /// Get exonic coverage array for a genomic region with library type filtering (excludes `N`/`D` gaps)
    pub fn get_coverage_in_region_with_library_type(
        &mut self,
        region: &GenomicInterval,
        library_type: LibraryType,
    ) -> Result<Vec<u32>> {
        let (_, coverage) = self.get_evidence_in_region_with_library_type(region, library_type)?;
        Ok(coverage)
    }

    /// Get the BAM header
    pub fn get_header(&self) -> &bam::HeaderView {
        &self.header
    }

    /// Get chromosome length from BAM header
    pub fn get_chromosome_length(&self, chromosome: &str) -> Result<u64> {
        let tid = self.get_target_id(chromosome)?;
        Ok(self.header.target_len(tid).unwrap_or(0))
    }

    fn get_target_id(&self, chromosome: &str) -> Result<u32> {
        self.header.tid(chromosome.as_bytes()).ok_or_else(|| {
            AnnoRefineError::BamParse(format!(
                "Chromosome '{}' not found in BAM header",
                chromosome
            ))
        })
    }
}

/// Compute the 1-based inclusive reference end position from packed BAM CIGAR words.
#[inline]
pub(crate) fn raw_cigar_end_1based(raw_cigar: &[u32], alignment_start: u64) -> u64 {
    let mut ref_len = 0u64;
    for &c in raw_cigar {
        if matches!(c & 0b1111, 0 | 2 | 3 | 7 | 8) {
            ref_len += (c >> 4) as u64;
        }
    }
    if ref_len == 0 {
        alignment_start
    } else {
        alignment_start.saturating_add(ref_len - 1)
    }
}

fn accumulate_junctions_from_raw_cigar(
    raw_cigar: &[u32],
    alignment_start: u64,
    tx_strand: Strand,
    junction_counts: &mut HashMap<(u64, u64, Strand), u32>,
) {
    let mut current_pos = alignment_start;

    for &c in raw_cigar {
        let len = (c >> 4) as u64;
        match c & 0b1111 {
            0 | 2 | 7 | 8 => {
                // M, D, =, X
                current_pos += len;
            }
            3 => {
                // N (RefSkip)
                if len > 0 && current_pos > 1 {
                    let donor_pos = current_pos - 1;
                    let acceptor_pos = current_pos + len;
                    *junction_counts
                        .entry((donor_pos, acceptor_pos, tx_strand))
                        .or_insert(0) += 1;
                }
                current_pos += len;
            }
            _ => {}
        }
    }
}

#[inline]
pub(crate) fn strand_matches_gene(
    tx_strand: Strand,
    gene_strand: Strand,
    library_type: LibraryType,
) -> bool {
    if library_type == LibraryType::Auto
        || gene_strand == Strand::Unknown
        || tx_strand == Strand::Unknown
    {
        true
    } else {
        tx_strand == gene_strand
    }
}

pub(crate) fn accumulate_evidence_from_raw_cigar(
    raw_cigar: &[u32],
    alignment_start: u64,
    region_start: u64,
    region_end: u64,
    tx_strand: Strand,
    coverage: &mut [u32],
    junction_counts: &mut HashMap<(u64, u64, Strand), u32>,
) {
    let mut current_pos = alignment_start;

    for &c in raw_cigar {
        let len = (c >> 4) as u64;
        match c & 0b1111 {
            0 | 7 | 8 => {
                // M, =, X
                if len > 0 {
                    let block_start = current_pos;
                    let block_end = current_pos + len - 1;
                    let cov_start = block_start.max(region_start);
                    let cov_end = block_end.min(region_end);
                    if cov_start <= cov_end {
                        let start_idx = (cov_start - region_start) as usize;
                        let end_idx = (cov_end - region_start) as usize;
                        let end_bound = (end_idx + 1).min(coverage.len());
                        for depth in &mut coverage[start_idx..end_bound] {
                            *depth = depth.saturating_add(1);
                        }
                    }
                    current_pos += len;
                }
            }
            3 => {
                // N (RefSkip)
                if len > 0 && current_pos > 1 {
                    let donor_pos = current_pos - 1;
                    let acceptor_pos = current_pos + len;
                    *junction_counts
                        .entry((donor_pos, acceptor_pos, tx_strand))
                        .or_insert(0) += 1;
                }
                current_pos += len;
            }
            2 => {
                // D (Del)
                current_pos += len;
            }
            _ => {}
        }
    }
}

/// Extract splice junctions from a CIGAR iterator.
fn extract_splice_junctions_from_cigar<'a>(
    ops: impl Iterator<Item = &'a bam::record::Cigar>,
    alignment_start: u64,
    chromosome: &str,
    strand: Strand,
) -> Vec<SpliceJunction> {
    let mut junctions = Vec::new();
    let mut current_pos = alignment_start;

    for operation in ops {
        match operation {
            bam::record::Cigar::Match(len)
            | bam::record::Cigar::Equal(len)
            | bam::record::Cigar::Diff(len) => {
                current_pos += *len as u64;
            }
            bam::record::Cigar::RefSkip(len) => {
                let len = *len as u64;
                if len > 0 {
                    let donor_pos = current_pos.saturating_sub(1);
                    current_pos += len;
                    let acceptor_pos = current_pos;

                    junctions.push(SpliceJunction {
                        chromosome: chromosome.to_string(),
                        donor_pos,
                        acceptor_pos,
                        strand,
                        support_count: 1,
                    });
                }
            }
            bam::record::Cigar::Del(len) => {
                current_pos += *len as u64;
            }
            bam::record::Cigar::Ins(_)
            | bam::record::Cigar::SoftClip(_)
            | bam::record::Cigar::HardClip(_)
            | bam::record::Cigar::Pad(_) => {}
        }
    }

    junctions
}

/// Parse a BAM record into an RnaSeqAlignment
pub fn parse_bam_record(record: &bam::Record, header: &bam::HeaderView) -> Result<RnaSeqAlignment> {
    let read_name = String::from_utf8_lossy(record.qname()).to_string();

    let tid = record.tid();
    let chromosome = if tid >= 0 {
        String::from_utf8_lossy(header.tid2name(tid as u32)).to_string()
    } else {
        return Err(AnnoRefineError::BamParse("Invalid target ID".to_string()));
    };

    let start = record.pos() as u64 + 1; // Convert to 1-based
    let strand = if record.is_reverse() {
        Strand::Reverse
    } else {
        Strand::Forward
    };

    let (end, cigar_string, splice_junctions) = if let Some(cigar_view) = record.cigar_cached() {
        let end = cigar_view.end_pos() as u64;
        let cigar_string = format!("{}", cigar_view);
        let splice_junctions =
            extract_splice_junctions_from_cigar(cigar_view.iter(), start, &chromosome, strand);
        (end, cigar_string, splice_junctions)
    } else {
        let cigar_owned = record.cigar();
        let end = cigar_owned.end_pos() as u64;
        let cigar_string = format!("{}", cigar_owned);
        let splice_junctions =
            extract_splice_junctions_from_cigar(cigar_owned.iter(), start, &chromosome, strand);
        (end, cigar_string, splice_junctions)
    };

    let mapping_quality = record.mapq();
    let num_hits = extract_num_hits(record);
    let is_paired = record.is_paired();
    let is_first_in_pair = record.is_first_in_template();

    Ok(RnaSeqAlignment {
        read_name,
        chromosome,
        start,
        end,
        strand,
        cigar: cigar_string,
        mapping_quality,
        num_hits,
        splice_junctions,
        is_paired,
        is_first_in_pair,
    })
}

/// Calculate alignment statistics for a BAM file with strand detection
pub fn get_alignment_stats<P: AsRef<Path>>(bam_path: P) -> Result<AlignmentStats> {
    get_alignment_stats_with_config(bam_path, 0.65, 10000)
}

/// Get basic alignment statistics without strand detection
pub fn get_basic_alignment_stats<P: AsRef<Path>>(bam_path: P) -> Result<AlignmentStats> {
    let mut reader = bam::Reader::from_path(bam_path.as_ref()).map_err(|e| {
        AnnoRefineError::BamParse(format!(
            "Failed to open BAM file {}: {}",
            bam_path.as_ref().display(),
            e
        ))
    })?;
    let header = reader.header().clone();
    let mut total_reads = 0;
    let mut mapped_reads = 0;
    let mut spliced_reads = 0;
    let mut total_splice_junctions = 0;
    let mut forward_reads = 0;
    let mut reverse_reads = 0;

    const MAX_SAMPLE_READS: u32 = 10000;
    let mut sampled = 0;

    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        if sampled >= MAX_SAMPLE_READS {
            break;
        }

        result.map_err(|e| AnnoRefineError::BamParse(e.to_string()))?;

        if !is_valid_primary_record(&record) {
            continue;
        }

        total_reads += 1;
        mapped_reads += 1;
        sampled += 1;

        match parse_bam_record(&record, &header) {
            Ok(alignment) => {
                match alignment.strand {
                    Strand::Forward => forward_reads += 1,
                    Strand::Reverse => reverse_reads += 1,
                    Strand::Unknown => continue,
                }

                if !alignment.splice_junctions.is_empty() {
                    spliced_reads += 1;
                    total_splice_junctions += alignment.splice_junctions.len() as u64;
                }
            }
            Err(_) => continue,
        }
    }

    Ok(AlignmentStats {
        total_reads,
        mapped_reads,
        spliced_reads,
        total_splice_junctions,
        forward_reads,
        reverse_reads,
        strand_bias: StrandBias::Unstranded,
        strand_bias_ratio: 0.5,
    })
}

/// Calculate alignment statistics for a BAM file with gene-model-based strand detection
pub fn get_alignment_stats_with_gene_models<P: AsRef<Path>>(
    bam_path: P,
    gene_models: &[crate::types::GeneModel],
    strand_bias_threshold: f64,
    max_reads_for_strand_detection: u32,
) -> Result<AlignmentStats> {
    get_alignment_stats_with_gene_models_mapped(
        bam_path,
        gene_models,
        strand_bias_threshold,
        max_reads_for_strand_detection,
        None,
    )
}

/// Calculate alignment statistics using gene models on both strands with optional contig mapping.
pub fn get_alignment_stats_with_gene_models_mapped<P: AsRef<Path>>(
    bam_path: P,
    gene_models: &[crate::types::GeneModel],
    strand_bias_threshold: f64,
    max_reads_for_strand_detection: u32,
    contig_map: Option<&HashMap<String, String>>,
) -> Result<AlignmentStats> {
    detect_strand_bias_with_gene_models(
        bam_path.as_ref(),
        gene_models,
        max_reads_for_strand_detection,
        strand_bias_threshold,
        contig_map,
    )
}

/// Legacy function for backward compatibility
pub fn get_alignment_stats_with_config<P: AsRef<Path>>(
    bam_path: P,
    strand_bias_threshold: f64,
    max_reads_for_strand_detection: u32,
) -> Result<AlignmentStats> {
    detect_strand_bias_sequential(
        bam_path,
        max_reads_for_strand_detection,
        strand_bias_threshold,
    )
}

/// Gene-model-based strand detection that samples from known gene regions on both strands
fn detect_strand_bias_with_gene_models<P: AsRef<Path>>(
    bam_path: P,
    gene_models: &[crate::types::GeneModel],
    max_reads_for_strand_detection: u32,
    strand_bias_threshold: f64,
    contig_map: Option<&HashMap<String, String>>,
) -> Result<AlignmentStats> {
    let bam_path = bam_path.as_ref();

    if gene_models.is_empty() {
        return Err(AnnoRefineError::BamParse(
            "No gene models provided for strand detection".to_string(),
        ));
    }

    debug!(
        "Using gene-model-based strand detection with {} gene models",
        gene_models.len()
    );

    let sampled_alignments = sample_alignments_from_gene_models(
        bam_path,
        gene_models,
        max_reads_for_strand_detection,
        contig_map,
    )?;

    calculate_stats_from_alignments(sampled_alignments, strand_bias_threshold)
}

/// Sequential strand detection (fallback for backward compatibility)
fn detect_strand_bias_sequential<P: AsRef<Path>>(
    bam_path: P,
    max_reads_for_strand_detection: u32,
    strand_bias_threshold: f64,
) -> Result<AlignmentStats> {
    let bam_path = bam_path.as_ref();
    let mut reader = bam::Reader::from_path(bam_path).map_err(|e| {
        AnnoRefineError::BamParse(format!(
            "Failed to open BAM file {}: {}",
            bam_path.display(),
            e
        ))
    })?;

    let mut total_reads = 0;
    let mut mapped_reads = 0;
    let mut spliced_reads = 0;
    let mut total_splice_junctions = 0;
    let mut forward_reads = 0;
    let mut reverse_reads = 0;

    for result in reader.records() {
        let record = result
            .map_err(|e| AnnoRefineError::BamParse(format!("Failed to read BAM record: {}", e)))?;

        total_reads += 1;

        if is_valid_primary_record(&record) {
            mapped_reads += 1;

            if record.is_reverse() {
                reverse_reads += 1;
            } else {
                forward_reads += 1;
            }

            let count_ref_skips = |ops: &mut dyn Iterator<Item = &bam::record::Cigar>| -> u64 {
                ops.filter(|op| matches!(op, bam::record::Cigar::RefSkip(_)))
                    .count() as u64
            };
            let n_junctions = if let Some(cigar) = record.cigar_cached() {
                count_ref_skips(&mut cigar.iter())
            } else {
                let cigar = record.cigar();
                count_ref_skips(&mut cigar.iter())
            };
            if n_junctions > 0 {
                spliced_reads += 1;
                total_splice_junctions += n_junctions;
            }

            if mapped_reads >= max_reads_for_strand_detection as u64 {
                debug!(
                    "Sampled {} mapped reads for strand detection, stopping early",
                    mapped_reads
                );
                break;
            }
        }
    }

    let (strand_bias, strand_bias_ratio) =
        detect_strand_bias(forward_reads, reverse_reads, strand_bias_threshold);

    Ok(AlignmentStats {
        total_reads,
        mapped_reads,
        spliced_reads,
        total_splice_junctions,
        forward_reads,
        reverse_reads,
        strand_bias,
        strand_bias_ratio,
    })
}

/// Sample first-in-pair / single-end alignments from stranded gene models (both `+` and `-`).
fn sample_alignments_from_gene_models<P: AsRef<Path>>(
    bam_path: P,
    gene_models: &[crate::types::GeneModel],
    max_reads: u32,
    contig_map: Option<&HashMap<String, String>>,
) -> Result<Vec<(RnaSeqAlignment, Strand)>> {
    let mut bam_reader = BamReader::new(bam_path)?;
    let mut sampled_alignments = Vec::new();

    let mut stranded_genes: Vec<&crate::types::GeneModel> = gene_models
        .iter()
        .filter(|gene| matches!(gene.strand, Strand::Forward | Strand::Reverse))
        .collect();

    use rand::seq::SliceRandom;
    use rand::thread_rng;
    let mut rng = thread_rng();
    stranded_genes.shuffle(&mut rng);

    let target_genes = 50;
    let sample_size = target_genes.min(stranded_genes.len());

    debug!(
        "Sampling from {} stranded genes for strand detection",
        sample_size
    );

    if sample_size == 0 {
        return Err(AnnoRefineError::BamParse(
            "No stranded gene models found for strand detection".to_string(),
        ));
    }

    let reads_per_gene = (max_reads as usize / sample_size).max(10);

    for gene in stranded_genes.iter().take(sample_size) {
        if sampled_alignments.len() >= max_reads as usize {
            break;
        }

        let bam_chrom = contig_map
            .and_then(|m| m.get(&gene.chromosome))
            .map(String::as_str)
            .unwrap_or(&gene.chromosome);

        let gene_region = GenomicInterval {
            chromosome: bam_chrom.to_string(),
            start: gene.start,
            end: gene.end,
            strand: gene.strand,
        };

        match bam_reader.get_alignments_in_region(&gene_region) {
            Ok(alignments) => {
                let first_in_pair_alignments: Vec<_> = alignments
                    .into_iter()
                    .filter(|alignment| !alignment.is_paired || alignment.is_first_in_pair)
                    .take(reads_per_gene)
                    .collect();

                let count = first_in_pair_alignments.len();

                for alignment in first_in_pair_alignments {
                    sampled_alignments.push((alignment, gene.strand));
                }

                debug!(
                    "Sampled {} alignments from gene {} ({}:{}-{}, {})",
                    count, gene.id, bam_chrom, gene.start, gene.end, gene.strand
                );
            }
            Err(e) => {
                debug!("Failed to get alignments from gene {}: {}", gene.id, e);
            }
        }
    }

    debug!(
        "Total sampled alignments for strand detection: {} from {} stranded genes (first-in-pair/SE)",
        sampled_alignments.len(),
        sample_size
    );

    Ok(sampled_alignments)
}

/// Calculate alignment statistics relative to gene strand for RF/FR/unstranded detection
fn calculate_stats_from_alignments(
    alignments_with_gene_strand: Vec<(RnaSeqAlignment, Strand)>,
    strand_bias_threshold: f64,
) -> Result<AlignmentStats> {
    let total_reads = alignments_with_gene_strand.len() as u64;
    let mapped_reads = alignments_with_gene_strand.len() as u64;
    let mut spliced_reads = 0;
    let mut total_splice_junctions = 0;

    let mut same_strand_reads = 0u64;
    let mut opposite_strand_reads = 0u64;

    for (alignment, gene_strand) in alignments_with_gene_strand {
        if alignment.strand == Strand::Unknown || gene_strand == Strand::Unknown {
            continue;
        }
        if alignment.strand == gene_strand {
            same_strand_reads += 1;
        } else {
            opposite_strand_reads += 1;
        }

        if !alignment.splice_junctions.is_empty() {
            spliced_reads += 1;
            total_splice_junctions += alignment.splice_junctions.len() as u64;
        }
    }

    let total_informative = same_strand_reads + opposite_strand_reads;
    let same_ratio = if total_informative > 0 {
        same_strand_reads as f64 / total_informative as f64
    } else {
        0.5
    };

    let strand_bias = if same_ratio >= strand_bias_threshold {
        StrandBias::ForwardStranded
    } else if same_ratio <= (1.0 - strand_bias_threshold) {
        StrandBias::ReverseStranded
    } else {
        StrandBias::Unstranded
    };

    let strand_bias_ratio = same_ratio.max(1.0 - same_ratio);

    debug!(
        "Strand detection (first-in-pair/SE): same-strand={}, opposite-strand={}, same_ratio={:.3}, detected={}",
        same_strand_reads, opposite_strand_reads, same_ratio, strand_bias
    );

    Ok(AlignmentStats {
        total_reads,
        mapped_reads,
        spliced_reads,
        total_splice_junctions,
        forward_reads: same_strand_reads,
        reverse_reads: opposite_strand_reads,
        strand_bias,
        strand_bias_ratio,
    })
}

/// Detect strand bias from forward and reverse read counts
fn detect_strand_bias(forward_reads: u64, reverse_reads: u64, threshold: f64) -> (StrandBias, f64) {
    let total_mapped = forward_reads + reverse_reads;

    if total_mapped == 0 {
        return (StrandBias::Unstranded, 0.5);
    }

    let forward_ratio = forward_reads as f64 / total_mapped as f64;
    let reverse_ratio = reverse_reads as f64 / total_mapped as f64;

    let bias_ratio = forward_ratio.max(reverse_ratio);

    if bias_ratio >= threshold {
        if forward_ratio > reverse_ratio {
            (StrandBias::ForwardStranded, forward_ratio)
        } else {
            (StrandBias::ReverseStranded, reverse_ratio)
        }
    } else {
        (StrandBias::Unstranded, bias_ratio)
    }
}

/// Statistics about BAM alignments
#[derive(Debug)]
pub struct AlignmentStats {
    pub total_reads: u64,
    pub mapped_reads: u64,
    pub spliced_reads: u64,
    pub total_splice_junctions: u64,
    pub forward_reads: u64,
    pub reverse_reads: u64,
    pub strand_bias: StrandBias,
    pub strand_bias_ratio: f64,
}

impl std::fmt::Display for AlignmentStats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mapping_rate = if self.total_reads > 0 {
            (self.mapped_reads as f64 / self.total_reads as f64) * 100.0
        } else {
            0.0
        };

        let splice_rate = if self.mapped_reads > 0 {
            (self.spliced_reads as f64 / self.mapped_reads as f64) * 100.0
        } else {
            0.0
        };

        write!(
            f,
            "Total reads: {}, Mapped: {} ({:.2}%), Spliced: {} ({:.2}%), Splice junctions: {}, Forward: {}, Reverse: {}, Strand bias: {} ({:.2}%)",
            self.total_reads,
            self.mapped_reads,
            mapping_rate,
            self.spliced_reads,
            splice_rate,
            self.total_splice_junctions,
            self.forward_reads,
            self.reverse_reads,
            self.strand_bias,
            self.strand_bias_ratio * 100.0
        )
    }
}

/// Filter alignments based on library type and gene orientation
/// This ensures we only use the appropriate reads for refinement
pub fn filter_alignments_by_library_type(
    alignments: Vec<RnaSeqAlignment>,
    gene_strand: Strand,
    library_type: LibraryType,
) -> Vec<RnaSeqAlignment> {
    alignments
        .into_iter()
        .filter(|alignment| should_use_alignment_for_gene(alignment, gene_strand, library_type))
        .collect()
}

/// Determine if an alignment should be used for a gene based on library type and gene orientation
fn should_use_alignment_for_gene(
    alignment: &RnaSeqAlignment,
    gene_strand: Strand,
    library_type: LibraryType,
) -> bool {
    let tx_strand = inferred_transcript_strand(
        alignment.strand,
        alignment.is_paired,
        alignment.is_first_in_pair,
        library_type,
    );
    strand_matches_gene(tx_strand, gene_strand, library_type)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::{Aux, Cigar, CigarString};

    fn make_record(flag: u16, tags: Vec<(&[u8], Aux<'_>)>) -> bam::Record {
        let mut rec = bam::Record::new();
        rec.set(
            b"read1",
            Some(&CigarString(vec![Cigar::Match(100)])),
            &[b'A'; 100],
            &[30u8; 100],
        );
        rec.set_tid(0);
        rec.set_pos(0);
        rec.set_flags(flag);
        for (key, val) in tags {
            rec.push_aux(key, val).unwrap();
        }
        rec
    }

    #[test]
    fn test_extract_tag_transcript_strand() {
        // XS is genomic strand regardless of alignment orientation
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0, vec![(b"XS", Aux::Char(b'+'))])),
            Strand::Forward
        );
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0x10, vec![(b"XS", Aux::Char(b'+'))])),
            Strand::Forward
        );
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0, vec![(b"XS", Aux::Char(b'-'))])),
            Strand::Reverse
        );
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0x10, vec![(b"XS", Aux::Char(b'-'))])),
            Strand::Reverse
        );

        // minimap2 ts is relative to alignment strand: flip on reverse (0x10)
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0, vec![(b"ts", Aux::Char(b'+'))])),
            Strand::Forward
        );
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0, vec![(b"ts", Aux::Char(b'-'))])),
            Strand::Reverse
        );
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0x10, vec![(b"ts", Aux::Char(b'+'))])),
            Strand::Reverse
        );
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0x10, vec![(b"ts", Aux::Char(b'-'))])),
            Strand::Forward
        );

        // XS takes precedence over ts; string aux tags also handled
        assert_eq!(
            extract_tag_transcript_strand(&make_record(
                0x10,
                vec![(b"XS", Aux::String("+")), (b"ts", Aux::Char(b'+'))]
            )),
            Strand::Forward
        );

        // Missing tags return Unknown
        assert_eq!(
            extract_tag_transcript_strand(&make_record(0, vec![])),
            Strand::Unknown
        );
    }
}

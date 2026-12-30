//! BAM to hints conversion functionality for Augustus gene prediction
//!
//! This module implements the core algorithms to convert BAM alignments into
//! hints for Augustus gene prediction, similar to the original bam2hints tool.

use crate::bam::{extract_num_hits, is_valid_primary_record};
use crate::types::{
    AlignmentBlock, AnnoRefineError, AugustusHint, Bam2HintsConfig, FilteredBlock, HintType,
    Result, RnaSeqAlignment, Strand,
};
use log::{debug, warn};
use rust_htslib::bam;
use std::collections::{HashMap, HashSet};

/// Convert BAM alignments to Augustus hints
pub struct Bam2HintsConverter {
    config: Bam2HintsConfig,
    hint_lists: HintLists,
}

/// Container for different types of hints
#[derive(Debug, Default)]
struct HintLists {
    intron_hints: Vec<AugustusHint>,
    exon_hints: Vec<AugustusHint>,
    exonpart_hints: Vec<AugustusHint>,
    dss_hints: Vec<AugustusHint>,
    ass_hints: Vec<AugustusHint>,
}

impl Bam2HintsConverter {
    /// Create a new converter with the given configuration
    pub fn new(config: Bam2HintsConfig) -> Self {
        Self {
            config,
            hint_lists: HintLists::default(),
        }
    }

    /// Process a raw `rust_htslib` BAM record directly without allocating CIGAR strings or read names.
    /// Returns `Ok(true)` if at least one hint was generated for this record.
    pub fn process_bam_record(
        &mut self,
        record: &bam::Record,
        header: &bam::HeaderView,
        chromosome_override: Option<&str>,
    ) -> Result<bool> {
        if !is_valid_primary_record(record) {
            return Ok(false);
        }

        if record.mapq() < self.config.min_mapping_quality {
            return Ok(false);
        }

        if self.config.filter_multimappers {
            if let Some(num_hits) = extract_num_hits(record) {
                if num_hits > 1 {
                    return Ok(false);
                }
            }
        }

        let tid = record.tid();
        if tid < 0 {
            return Err(AnnoRefineError::BamParse("Invalid target ID".to_string()));
        }

        let start = record.pos() as u64 + 1;
        let blocks = if let Some(cigar_view) = record.cigar_cached() {
            extract_blocks_from_cigar(cigar_view.iter(), start)
        } else {
            let cigar_owned = record.cigar();
            extract_blocks_from_cigar(cigar_owned.iter(), start)
        };

        if blocks.is_empty() {
            return Ok(false);
        }

        let strand = if record.is_reverse() {
            Strand::Reverse
        } else {
            Strand::Forward
        };
        let is_paired = record.is_paired();
        let is_first_in_pair = record.is_first_in_template();
        let hint_strand = self.determine_hint_strand_parts(strand, is_paired, is_first_in_pair);

        if let Some(chr) = chromosome_override {
            self.process_blocks(&blocks, chr, hint_strand)
        } else {
            let chr = String::from_utf8_lossy(header.tid2name(tid as u32));
            self.process_blocks(&blocks, chr.as_ref(), hint_strand)
        }
    }

    /// Process a single RNA-seq alignment and generate hints.
    /// Returns `Ok(true)` if at least one hint was generated for this alignment.
    pub fn process_alignment(&mut self, alignment: &RnaSeqAlignment) -> Result<bool> {
        // Filter by mapping quality
        if alignment.mapping_quality < self.config.min_mapping_quality {
            debug!(
                "Dropping alignment {} - mapping quality {} below threshold {}",
                alignment.read_name, alignment.mapping_quality, self.config.min_mapping_quality
            );
            return Ok(false);
        }

        // Filter multi-mapping reads if enabled
        if self.config.filter_multimappers {
            if let Some(num_hits) = alignment.num_hits {
                if num_hits > 1 {
                    debug!(
                        "Dropping alignment {} - multi-mapper with {} hits",
                        alignment.read_name, num_hits
                    );
                    return Ok(false);
                }
            }
        }

        // Parse CIGAR to extract alignment blocks (similar to PSL format)
        let blocks = self.parse_cigar_to_blocks(alignment)?;
        if blocks.is_empty() {
            return Ok(false);
        }

        let hint_strand = self.determine_hint_strand(alignment);
        self.process_blocks(&blocks, &alignment.chromosome, hint_strand)
    }

    fn process_blocks(
        &mut self,
        blocks: &[AlignmentBlock],
        chromosome: &str,
        hint_strand: Strand,
    ) -> Result<bool> {
        let first = blocks.first().unwrap();
        let last = blocks.last().unwrap();
        let alignment_span =
            (last.target_start + last.length as u64).saturating_sub(first.target_start);

        if alignment_span > self.config.max_gene_len as u64 {
            return Ok(false);
        }

        let filtered_blocks = self.filter_blocks(blocks)?;
        if filtered_blocks.is_empty() {
            return Ok(false);
        }

        self.generate_hints_from_blocks(&filtered_blocks, chromosome, hint_strand)
    }

    /// Determine the correct strand for hints based on library protocol and alignment strand
    fn determine_hint_strand(&self, alignment: &RnaSeqAlignment) -> Strand {
        let hint_strand = self.determine_hint_strand_parts(
            alignment.strand,
            alignment.is_paired,
            alignment.is_first_in_pair,
        );
        debug!(
            "Strand determination: read={}, alignment={:?}, is_paired={}, is_first_in_pair={}, library={:?}, hint={:?}",
            alignment.read_name,
            alignment.strand,
            alignment.is_paired,
            alignment.is_first_in_pair,
            self.config.strand_bias,
            hint_strand
        );
        hint_strand
    }

    #[inline]
    fn determine_hint_strand_parts(
        &self,
        read_strand: Strand,
        is_paired: bool,
        is_first_in_pair: bool,
    ) -> Strand {
        use crate::types::StrandBias;

        match self.config.strand_bias {
            StrandBias::Unstranded => Strand::Unknown,
            StrandBias::ForwardStranded => {
                // FR (fr-secondstrand): R1/SE is sense, R2 is antisense
                if is_paired && !is_first_in_pair {
                    read_strand.flip()
                } else {
                    read_strand
                }
            }
            StrandBias::ReverseStranded => {
                // RF (fr-firststrand): R1/SE is antisense, R2 is sense
                if is_paired && !is_first_in_pair {
                    read_strand
                } else {
                    read_strand.flip()
                }
            }
        }
    }

    /// Parse CIGAR string to extract alignment blocks
    fn parse_cigar_to_blocks(&self, alignment: &RnaSeqAlignment) -> Result<Vec<AlignmentBlock>> {
        let mut blocks: Vec<AlignmentBlock> = Vec::new();
        let mut query_offset = 1u64; // 1-based position in query
        let mut target_offset = alignment.start; // 1-based position in target

        let cigar_ops = self.parse_cigar_string(&alignment.cigar)?;

        for (op_type, length) in cigar_ops {
            if length == 0 {
                continue;
            }
            match op_type {
                'M' | 'X' | '=' => {
                    push_or_extend_block(&mut blocks, length, query_offset, target_offset);
                    query_offset += length as u64;
                    target_offset += length as u64;
                }
                'D' | 'N' => {
                    target_offset += length as u64;
                }
                'I' => {
                    query_offset += length as u64;
                }
                'H' | 'S' | 'P' => {}
                _ => {
                    warn!("Unknown CIGAR operation: {}", op_type);
                }
            }
        }

        Ok(blocks)
    }

    /// Parse CIGAR string into operations without per-operation String allocations
    fn parse_cigar_string(&self, cigar: &str) -> Result<Vec<(char, u32)>> {
        let mut operations = Vec::new();
        let mut current_number: u32 = 0;
        let mut has_digits = false;

        for ch in cigar.chars() {
            if let Some(digit) = ch.to_digit(10) {
                current_number = current_number
                    .checked_mul(10)
                    .and_then(|n| n.checked_add(digit))
                    .ok_or_else(|| {
                        AnnoRefineError::BamParse(format!("CIGAR length overflow in '{}'", cigar))
                    })?;
                has_digits = true;
            } else if has_digits {
                operations.push((ch, current_number));
                current_number = 0;
                has_digits = false;
            }
        }

        Ok(operations)
    }

    /// Filter alignment blocks based on gap lengths and quality criteria
    fn filter_blocks(&self, blocks: &[AlignmentBlock]) -> Result<Vec<FilteredBlock>> {
        let mut filtered: Vec<FilteredBlock> = Vec::new();
        let min_intron_len = self.config.min_intron_len as u64;
        let max_intron_len = self.config.max_intron_len as u64;
        let max_gap_len = self.config.max_gap_len as u64;
        let max_query_gap_len = self.config.max_query_gap_len as u64;

        for (i, block) in blocks.iter().enumerate() {
            if block.length == 0 {
                continue;
            }

            let gap_len = if filtered.is_empty() {
                min_intron_len
            } else {
                let prev_end = filtered.last().unwrap().end;
                if block.target_start <= prev_end {
                    return Ok(Vec::new());
                }
                block.target_start - prev_end - 1
            };

            let block_start = block.target_start;
            let block_end = block.target_start + block.length as u64 - 1;

            let next_query_gap_ok = if i + 1 < blocks.len() {
                let next_block = &blocks[i + 1];
                let query_gap = next_block
                    .query_start
                    .saturating_sub(block.query_start + block.length as u64);
                query_gap <= max_query_gap_len
            } else {
                false
            };

            if gap_len >= min_intron_len && gap_len <= max_intron_len {
                filtered.push(FilteredBlock {
                    start: block_start,
                    end: block_end,
                    following_intron_ok: next_query_gap_ok,
                });
            } else if gap_len <= max_gap_len && !filtered.is_empty() {
                if let Some(last_block) = filtered.last_mut() {
                    last_block.end = block_end;
                    last_block.following_intron_ok = next_query_gap_ok;
                }
            } else {
                // Gap is either ambiguous (max_gap_len < gap_len < min_intron_len) or > max_intron_len
                return Ok(Vec::new());
            }
        }

        Ok(filtered)
    }

    #[inline]
    fn intron_transition_ok(&self, blocks: &[FilteredBlock], i: usize) -> bool {
        let block = &blocks[i];
        if !block.following_intron_ok || i + 1 >= blocks.len() {
            return false;
        }
        let next = &blocks[i + 1];
        if next.start == 0 || next.start <= block.end + 1 || next.end < next.start {
            return false;
        }
        let is_interior_pair = blocks.len() > 2 && i < blocks.len() - 2;
        is_interior_pair || (next.end - next.start + 1 >= self.config.min_end_block_len as u64)
    }

    /// Generate hints from filtered blocks.
    /// Returns `Ok(true)` if at least one hint was generated.
    fn generate_hints_from_blocks(
        &mut self,
        blocks: &[FilteredBlock],
        chromosome: &str,
        strand: Strand,
    ) -> Result<bool> {
        let mut generated = false;
        let cutoff = self.config.exonpart_cutoff as u64;
        let min_end = self.config.min_end_block_len as u64;

        for (i, block) in blocks.iter().enumerate() {
            let block_len = block.end.saturating_sub(block.start) + 1;

            if i == 0 {
                if blocks.len() == 1 {
                    if !self.config.introns_only && block_len > 2 * cutoff {
                        let hint_start = block.start + cutoff;
                        let hint_end = block.end - cutoff;
                        if hint_start <= hint_end {
                            let hint = AugustusHint::new(
                                chromosome.to_string(),
                                hint_start,
                                hint_end,
                                HintType::Exonpart,
                                strand,
                                self.config.source.clone(),
                                self.config.priority,
                            )
                            .with_score(self.config.score);
                            self.hint_lists.exonpart_hints.push(hint);
                            generated = true;
                        }
                    }
                } else if block_len >= min_end {
                    if !self.config.introns_only && block_len > 2 * cutoff {
                        let hint_start = block.start + cutoff;
                        if hint_start <= block.end {
                            let hint = AugustusHint::new(
                                chromosome.to_string(),
                                hint_start,
                                block.end,
                                HintType::Exonpart,
                                strand,
                                self.config.source.clone(),
                                self.config.priority,
                            )
                            .with_score(self.config.score);
                            self.hint_lists.exonpart_hints.push(hint);
                            generated = true;
                        }
                    }

                    if self.intron_transition_ok(blocks, i) {
                        let hint = AugustusHint::new(
                            chromosome.to_string(),
                            block.end + 1,
                            blocks[i + 1].start - 1,
                            HintType::Intron,
                            strand,
                            self.config.source.clone(),
                            self.config.priority,
                        )
                        .with_score(self.config.score);
                        self.hint_lists.intron_hints.push(hint);
                        generated = true;

                        if self.config.splice_sites_on && !self.config.introns_only {
                            self.add_splice_site_hints(
                                chromosome,
                                block.end,
                                blocks[i + 1].start,
                                strand,
                            );
                        }
                    }
                }
            } else if i == blocks.len() - 1 {
                if !self.config.introns_only && block_len >= min_end && block_len > 2 * cutoff {
                    let hint_end = block.end - cutoff;
                    if hint_end >= block.start {
                        let hint = AugustusHint::new(
                            chromosome.to_string(),
                            block.start,
                            hint_end,
                            HintType::Exonpart,
                            strand,
                            self.config.source.clone(),
                            self.config.priority,
                        )
                        .with_score(self.config.score);
                        self.hint_lists.exonpart_hints.push(hint);
                        generated = true;
                    }
                }
            } else {
                if !self.config.introns_only {
                    let hint = AugustusHint::new(
                        chromosome.to_string(),
                        block.start,
                        block.end,
                        HintType::Exon,
                        strand,
                        self.config.source.clone(),
                        self.config.priority,
                    )
                    .with_score(self.config.score);
                    self.hint_lists.exon_hints.push(hint);
                    generated = true;
                }

                if self.intron_transition_ok(blocks, i) {
                    let hint = AugustusHint::new(
                        chromosome.to_string(),
                        block.end + 1,
                        blocks[i + 1].start - 1,
                        HintType::Intron,
                        strand,
                        self.config.source.clone(),
                        self.config.priority,
                    )
                    .with_score(self.config.score);
                    self.hint_lists.intron_hints.push(hint);
                    generated = true;

                    if self.config.splice_sites_on && !self.config.introns_only {
                        self.add_splice_site_hints(
                            chromosome,
                            block.end,
                            blocks[i + 1].start,
                            strand,
                        );
                    }
                }
            }
        }

        Ok(generated)
    }

    /// Add splice site hints for donor and acceptor sites (accounting for strand orientation).
    fn add_splice_site_hints(
        &mut self,
        chromosome: &str,
        left_exon_end: u64,
        right_exon_start: u64,
        strand: Strand,
    ) {
        let intron_start = left_exon_end + 1;
        let intron_end = right_exon_start - 1;
        let (dss_pos, ass_pos) = if strand == Strand::Reverse {
            // Reverse strand: transcription runs right-to-left
            (intron_end, intron_start)
        } else {
            (intron_start, intron_end)
        };

        let dss_hint = AugustusHint::new(
            chromosome.to_string(),
            dss_pos,
            dss_pos,
            HintType::DSS,
            strand,
            self.config.source.clone(),
            self.config.priority,
        )
        .with_score(self.config.score);
        self.hint_lists.dss_hints.push(dss_hint);

        let ass_hint = AugustusHint::new(
            chromosome.to_string(),
            ass_pos,
            ass_pos,
            HintType::ASS,
            strand,
            self.config.source.clone(),
            self.config.priority,
        )
        .with_score(self.config.score);
        self.hint_lists.ass_hints.push(ass_hint);
    }

    /// Get all generated hints, applying multiplicity compression for all hint types
    pub fn get_hints(&mut self) -> Vec<AugustusHint> {
        let mut all_hints = Vec::new();

        let intron_hints = if !self.config.no_multiplicity {
            self.compress_intron_hints()
        } else {
            std::mem::take(&mut self.hint_lists.intron_hints)
        };

        let mut other_hints = if !self.config.no_multiplicity {
            self.compress_other_hints()
        } else {
            let mut hints = Vec::new();
            hints.append(&mut self.hint_lists.exonpart_hints);
            hints.append(&mut self.hint_lists.exon_hints);
            hints.append(&mut self.hint_lists.dss_hints);
            hints.append(&mut self.hint_lists.ass_hints);
            hints
        };

        self.reclassify_internal_exons(&mut other_hints, &intron_hints);

        all_hints.extend(intron_hints);
        all_hints.extend(other_hints);

        all_hints
    }

    /// Reclassify exonpart hints that are flanked by introns as exon hints in O(E + I).
    fn reclassify_internal_exons(
        &self,
        other_hints: &mut [AugustusHint],
        intron_hints: &[AugustusHint],
    ) {
        let mut intron_bounds: HashMap<(String, Strand), (HashSet<u64>, HashSet<u64>)> =
            HashMap::new();

        for intron in intron_hints {
            let entry = intron_bounds
                .entry((intron.chromosome.clone(), intron.strand))
                .or_default();
            entry.0.insert(intron.end);
            entry.1.insert(intron.start);
        }

        for hint in other_hints.iter_mut() {
            if hint.hint_type == HintType::Exonpart && hint.start > 0 {
                let key = (hint.chromosome.clone(), hint.strand);
                if let Some((intron_ends, intron_starts)) = intron_bounds.get(&key) {
                    if intron_ends.contains(&(hint.start - 1))
                        && intron_starts.contains(&(hint.end + 1))
                    {
                        hint.hint_type = HintType::Exon;
                    }
                }
            }
        }
    }

    /// Compress identical intron hints by counting multiplicity
    /// For unstranded libraries, merge introns with same coordinates but different strands
    fn compress_intron_hints(&mut self) -> Vec<AugustusHint> {
        use crate::types::StrandBias;

        match self.config.strand_bias {
            StrandBias::Unstranded => self.compress_intron_hints_strand_neutral(),
            StrandBias::ForwardStranded | StrandBias::ReverseStranded => {
                self.compress_intron_hints_strand_specific()
            }
        }
    }

    /// Compress intron hints keeping strand information
    fn compress_intron_hints_strand_specific(&mut self) -> Vec<AugustusHint> {
        let mut intron_counts: HashMap<(String, u64, u64, Strand), u32> = HashMap::new();

        for hint in self.hint_lists.intron_hints.drain(..) {
            let key = (hint.chromosome, hint.start, hint.end, hint.strand);
            *intron_counts.entry(key).or_insert(0) += 1;
        }

        let mut sorted_entries: Vec<_> = intron_counts.into_iter().collect();
        sorted_entries.sort_by(|(a, _), (b, _)| {
            a.0.cmp(&b.0)
                .then(a.1.cmp(&b.1))
                .then(a.2.cmp(&b.2))
                .then(a.3.cmp(&b.3))
        });

        sorted_entries
            .into_iter()
            .map(|((chr, start, end, strand), count)| {
                AugustusHint::intron_hint(
                    chr,
                    start,
                    end,
                    strand,
                    self.config.source.clone(),
                    self.config.priority,
                    count,
                )
                .with_score(self.config.score)
            })
            .collect()
    }

    /// Compress other hint types (exonpart, exon, dss, ass) with multiplicity counting
    fn compress_other_hints(&mut self) -> Vec<AugustusHint> {
        let mut all_other_hints = Vec::new();

        all_other_hints.extend(self.consolidate_exonpart_hints_with_multiplicity());
        all_other_hints.extend(self.compress_exon_hints_with_multiplicity());
        all_other_hints.extend(Self::compress_splice_site_hints_static(
            &mut self.hint_lists.dss_hints,
            &self.config,
        ));
        all_other_hints.extend(Self::compress_splice_site_hints_static(
            &mut self.hint_lists.ass_hints,
            &self.config,
        ));

        all_other_hints.sort_by(|a, b| {
            a.chromosome
                .cmp(&b.chromosome)
                .then(a.start.cmp(&b.start))
                .then(a.end.cmp(&b.end))
                .then(a.hint_type.as_str().cmp(b.hint_type.as_str()))
                .then(a.strand.cmp(&b.strand))
        });

        all_other_hints
    }

    /// Compress exon hints with multiplicity counting
    fn compress_exon_hints_with_multiplicity(&mut self) -> Vec<AugustusHint> {
        let mut exon_counts: HashMap<(String, u64, u64, Strand), u32> = HashMap::new();

        for hint in self.hint_lists.exon_hints.drain(..) {
            let key = (hint.chromosome, hint.start, hint.end, hint.strand);
            *exon_counts.entry(key).or_insert(0) += 1;
        }

        exon_counts
            .into_iter()
            .map(|((chromosome, start, end, strand), count)| {
                let mut hint = AugustusHint::new(
                    chromosome,
                    start,
                    end,
                    HintType::Exon,
                    strand,
                    self.config.source.clone(),
                    self.config.priority,
                )
                .with_score(self.config.score);
                hint.multiplicity = count;
                hint
            })
            .collect()
    }

    /// Compress splice site hints with multiplicity counting
    fn compress_splice_site_hints_static(
        hints: &mut Vec<AugustusHint>,
        config: &Bam2HintsConfig,
    ) -> Vec<AugustusHint> {
        let mut site_counts: HashMap<(String, u64, u64, HintType, Strand), u32> = HashMap::new();

        for hint in hints.drain(..) {
            let key = (
                hint.chromosome,
                hint.start,
                hint.end,
                hint.hint_type,
                hint.strand,
            );
            *site_counts.entry(key).or_insert(0) += 1;
        }

        site_counts
            .into_iter()
            .map(|((chromosome, start, end, hint_type, strand), count)| {
                let mut hint = AugustusHint::new(
                    chromosome,
                    start,
                    end,
                    hint_type,
                    strand,
                    config.source.clone(),
                    config.priority,
                )
                .with_score(config.score);
                hint.multiplicity = count;
                hint
            })
            .collect()
    }

    /// Consolidate exonpart hints with multiplicity - merge overlapping intervals and count support
    fn consolidate_exonpart_hints_with_multiplicity(&mut self) -> Vec<AugustusHint> {
        let exonpart_hints = std::mem::take(&mut self.hint_lists.exonpart_hints);

        if exonpart_hints.is_empty() {
            return Vec::new();
        }

        let mut groups: HashMap<(String, Strand), Vec<AugustusHint>> = HashMap::new();

        for hint in exonpart_hints {
            let key = (hint.chromosome.clone(), hint.strand);
            groups.entry(key).or_default().push(hint);
        }

        let mut consolidated = Vec::new();

        for ((_chromosome, _strand), mut hints) in groups {
            hints.sort_by_key(|h| h.start);

            let mut merged: Vec<AugustusHint> = Vec::new();

            for hint in hints {
                if let Some(last) = merged.last_mut() {
                    if hint.start <= last.end + 1 {
                        last.end = last.end.max(hint.end);
                        last.multiplicity = last.multiplicity.saturating_add(hint.multiplicity);
                        continue;
                    }
                }
                merged.push(hint);
            }

            consolidated.extend(merged);
        }

        consolidated
    }

    /// Compress intron hints merging strand-specific introns (for unstranded libraries)
    fn compress_intron_hints_strand_neutral(&mut self) -> Vec<AugustusHint> {
        let mut intron_counts: HashMap<(String, u64, u64), u32> = HashMap::new();

        for hint in self.hint_lists.intron_hints.drain(..) {
            let key = (hint.chromosome, hint.start, hint.end);
            *intron_counts.entry(key).or_insert(0) += 1;
        }

        let mut sorted_entries: Vec<_> = intron_counts.into_iter().collect();
        sorted_entries
            .sort_by(|(a, _), (b, _)| a.0.cmp(&b.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));

        sorted_entries
            .into_iter()
            .map(|((chr, start, end), count)| {
                AugustusHint::intron_hint(
                    chr,
                    start,
                    end,
                    Strand::Unknown,
                    self.config.source.clone(),
                    self.config.priority,
                    count,
                )
                .with_score(self.config.score)
            })
            .collect()
    }

    /// Clear all hint lists
    pub fn clear(&mut self) {
        self.hint_lists = HintLists::default();
    }
}

#[inline]
fn push_or_extend_block(
    blocks: &mut Vec<AlignmentBlock>,
    length: u32,
    query_offset: u64,
    target_offset: u64,
) {
    if let Some(last_block) = blocks.last_mut() {
        if last_block.target_start + last_block.length as u64 == target_offset
            && last_block.query_start + last_block.length as u64 == query_offset
        {
            last_block.length += length;
            return;
        }
    }
    blocks.push(AlignmentBlock {
        length,
        query_start: query_offset,
        target_start: target_offset,
    });
}

fn extract_blocks_from_cigar<'a>(
    cigar_iter: impl Iterator<Item = &'a bam::record::Cigar>,
    alignment_start: u64,
) -> Vec<AlignmentBlock> {
    let mut blocks: Vec<AlignmentBlock> = Vec::new();
    let mut query_offset = 1u64;
    let mut target_offset = alignment_start;

    for op in cigar_iter {
        match *op {
            bam::record::Cigar::Match(len)
            | bam::record::Cigar::Equal(len)
            | bam::record::Cigar::Diff(len)
                if len > 0 =>
            {
                push_or_extend_block(&mut blocks, len, query_offset, target_offset);
                query_offset += len as u64;
                target_offset += len as u64;
            }
            bam::record::Cigar::Del(len) | bam::record::Cigar::RefSkip(len) => {
                target_offset += len as u64;
            }
            bam::record::Cigar::Ins(len) => {
                query_offset += len as u64;
            }
            _ => {}
        }
    }

    blocks
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{RnaSeqAlignment, SpliceJunction, Strand};

    fn create_test_alignment() -> RnaSeqAlignment {
        RnaSeqAlignment {
            read_name: "test_read".to_string(),
            chromosome: "chr1".to_string(),
            start: 1000,
            end: 2000,
            strand: Strand::Forward,
            cigar: "100M900N100M".to_string(), // 100bp match, 900bp intron, 100bp match
            mapping_quality: 60,
            splice_junctions: vec![SpliceJunction {
                chromosome: "chr1".to_string(),
                donor_pos: 1099,
                acceptor_pos: 2000,
                strand: Strand::Forward,
                support_count: 1,
            }],
            is_paired: false,
            is_first_in_pair: false,
            num_hits: Some(1),
        }
    }

    #[test]
    fn test_cigar_parsing() {
        let config = Bam2HintsConfig::default();
        let converter = Bam2HintsConverter::new(config);

        let cigar = "100M900N100M";
        let ops = converter.parse_cigar_string(cigar).unwrap();

        assert_eq!(ops.len(), 3);
        assert_eq!(ops[0], ('M', 100));
        assert_eq!(ops[1], ('N', 900));
        assert_eq!(ops[2], ('M', 100));
    }

    #[test]
    fn test_alignment_to_blocks() {
        let config = Bam2HintsConfig::default();
        let converter = Bam2HintsConverter::new(config);
        let alignment = create_test_alignment();

        let blocks = converter.parse_cigar_to_blocks(&alignment).unwrap();

        assert_eq!(blocks.len(), 2);
        assert_eq!(blocks[0].target_start, 1000);
        assert_eq!(blocks[0].length, 100);
        assert_eq!(blocks[1].target_start, 2000);
        assert_eq!(blocks[1].length, 100);
    }

    #[test]
    fn test_block_filtering() {
        let config = Bam2HintsConfig::default();
        let converter = Bam2HintsConverter::new(config);

        let blocks = vec![
            AlignmentBlock {
                length: 100,
                query_start: 1,
                target_start: 1000,
            },
            AlignmentBlock {
                length: 100,
                query_start: 101,
                target_start: 2000,
            },
        ];

        let filtered = converter.filter_blocks(&blocks).unwrap();

        assert_eq!(filtered.len(), 2);
        assert_eq!(filtered[0].start, 1000);
        assert_eq!(filtered[0].end, 1099);
        assert_eq!(filtered[1].start, 2000);
        assert_eq!(filtered[1].end, 2099);
    }

    #[test]
    fn test_hint_generation() {
        let config = Bam2HintsConfig::default();
        let mut converter = Bam2HintsConverter::new(config);
        let alignment = create_test_alignment();

        converter.process_alignment(&alignment).unwrap();
        let hints = converter.get_hints();

        // Should generate at least one intron hint
        assert!(!hints.is_empty());
        let intron_hints: Vec<_> = hints
            .iter()
            .filter(|h| h.hint_type == HintType::Intron)
            .collect();
        assert!(!intron_hints.is_empty());
    }

    #[test]
    fn test_multiplicity_compression() {
        let config = Bam2HintsConfig::default();
        let mut converter = Bam2HintsConverter::new(config);
        let alignment = create_test_alignment();

        // Process the same alignment multiple times
        for _ in 0..3 {
            converter.process_alignment(&alignment).unwrap();
        }

        let hints = converter.get_hints();
        let intron_hints: Vec<_> = hints
            .iter()
            .filter(|h| h.hint_type == HintType::Intron)
            .collect();

        // Should have compressed identical intron hints
        assert_eq!(intron_hints.len(), 1);
        assert_eq!(intron_hints[0].multiplicity, 3);
    }

    #[test]
    fn test_augustus_hint_gff_format() {
        let hint = AugustusHint::intron_hint(
            "chr1".to_string(),
            1000,
            2000,
            Strand::Forward,
            "E".to_string(),
            4,
            5,
        );

        let gff_line = hint.to_gff3_line();
        assert_eq!(
            gff_line,
            "chr1\tb2h\tintron\t1000\t2000\t0\t+\t.\tmult=5;pri=4;src=E"
        );
    }

    #[test]
    fn test_config_defaults() {
        let config = Bam2HintsConfig::default();

        assert_eq!(config.priority, 4);
        assert_eq!(config.max_gap_len, 14);
        assert_eq!(config.min_intron_len, 32);
        assert_eq!(config.max_intron_len, 350000);
        assert_eq!(config.source, "E");
        assert!(config.introns_only); // Default is true for Rust (CLI default)
        assert!(!config.no_multiplicity);
    }
}

//! Gene model refinement using RNA-seq evidence

use crate::bam::{library_type_from_strand_bias, BamReader};
use crate::logging::{log_gene_model_changes, log_splice_junction_refinement, log_utr_extension};
use crate::translation::{validate_cds, GeneticCode};
use crate::types::{
    reverse_complement_str, AlignmentCluster, AnnoRefineError, CdsRegion, Exon, GeneModel, Genome,
    GenomicInterval, LibraryType, RefinementConfig, Result, SpliceJunction, Strand, StrandBias,
    Transcript,
};

use log::{debug, info, warn};
use rayon::prelude::*;
use std::collections::HashMap;

const MIN_CHANGE_LENGTH: u64 = 5;
const MAX_LOW_COVERAGE_GAP: usize = 2;

/// Main refinement engine
pub struct RefinementEngine {
    config: RefinementConfig,
    /// Optional mapping from GFF3/FASTA contig names to BAM contig names.
    contig_map: HashMap<String, String>,
}

impl RefinementEngine {
    pub fn new(config: RefinementConfig) -> Self {
        Self {
            config,
            contig_map: HashMap::new(),
        }
    }

    /// Create a refinement engine with a GFF3/FASTA -> BAM contig name mapping.
    pub fn with_contig_map(config: RefinementConfig, contig_map: HashMap<String, String>) -> Self {
        Self { config, contig_map }
    }

    #[inline]
    fn bam_contig<'a>(&'a self, gff_contig: &'a str) -> &'a str {
        self.contig_map
            .get(gff_contig)
            .map(String::as_str)
            .unwrap_or(gff_contig)
    }

    #[inline]
    fn effective_library_type(&self, strand_bias: StrandBias) -> LibraryType {
        if self.config.library_type != LibraryType::Auto {
            self.config.library_type
        } else {
            library_type_from_strand_bias(strand_bias)
        }
    }

    /// Refine a collection of gene models using RNA-seq evidence
    pub fn refine_gene_models(
        &self,
        gene_models: &mut Vec<GeneModel>,
        bam_file_path: &std::path::Path,
        genome: &Genome,
    ) -> Result<RefinementSummary> {
        self.refine_gene_models_with_strand_bias(
            gene_models,
            bam_file_path,
            genome,
            StrandBias::Unstranded,
        )
    }

    /// Refine a collection of gene models using RNA-seq evidence with strand bias information
    pub fn refine_gene_models_with_strand_bias(
        &self,
        gene_models: &mut Vec<GeneModel>,
        bam_file_path: &std::path::Path,
        genome: &Genome,
        strand_bias: StrandBias,
    ) -> Result<RefinementSummary> {
        info!(
            "Starting gene model refinement for {} genes",
            gene_models.len()
        );

        let effective_lib = self.effective_library_type(strand_bias);

        // Group genes by chromosome for parallel processing
        let mut genes_by_chromosome: HashMap<String, Vec<usize>> = HashMap::new();
        for (index, gene_model) in gene_models.iter().enumerate() {
            genes_by_chromosome
                .entry(gene_model.chromosome.clone())
                .or_default()
                .push(index);
        }

        info!(
            "Processing {} chromosomes in parallel (library type: {})",
            genes_by_chromosome.len(),
            effective_lib
        );

        let chromosome_results: Result<Vec<_>> = genes_by_chromosome
            .par_iter()
            .map(|(chromosome, gene_indices)| {
                self.refine_genes_on_chromosome_with_strand_bias(
                    gene_models,
                    gene_indices,
                    chromosome,
                    bam_file_path,
                    genome,
                    effective_lib,
                )
            })
            .collect();

        let chromosome_results = chromosome_results?;
        let mut final_summary = RefinementSummary::new();

        for (refined_genes, chrom_summary) in chromosome_results {
            for (original_index, refined_gene) in refined_genes {
                gene_models[original_index] = refined_gene;
            }
            final_summary.merge(chrom_summary);
        }

        if self.config.enable_novel_gene_detection {
            info!("Detecting novel genes from RNA-seq evidence");
            let novel_genes =
                self.detect_novel_genes(gene_models, bam_file_path, genome, effective_lib)?;

            if !novel_genes.is_empty() {
                info!("Detected {} novel gene candidates", novel_genes.len());
                for novel_gene in novel_genes {
                    gene_models.push(novel_gene);
                    final_summary.novel_genes_detected += 1;
                }
            } else {
                info!("No novel genes detected");
            }
        }

        info!(
            "Refinement complete: {} genes processed, {} failed, {} novel genes detected",
            final_summary.genes_processed,
            final_summary.genes_failed,
            final_summary.novel_genes_detected
        );

        Ok(final_summary)
    }

    /// Refine genes on a single chromosome using the resolved library type
    fn refine_genes_on_chromosome_with_strand_bias(
        &self,
        gene_models: &[GeneModel],
        gene_indices: &[usize],
        chromosome: &str,
        bam_file_path: &std::path::Path,
        genome: &Genome,
        effective_library_type: LibraryType,
    ) -> Result<(Vec<(usize, GeneModel)>, RefinementSummary)> {
        debug!(
            "Processing chromosome {} with {} genes (library: {})",
            chromosome,
            gene_indices.len(),
            effective_library_type
        );

        let mut bam_reader = BamReader::new(bam_file_path)?;
        let mut summary = RefinementSummary::new();
        let mut refined_genes = Vec::with_capacity(gene_indices.len());

        for &gene_index in gene_indices {
            let mut gene_model = gene_models[gene_index].clone();

            match self.refine_single_gene(
                &mut gene_model,
                &mut bam_reader,
                genome,
                effective_library_type,
            ) {
                Ok(gene_summary) => {
                    summary.merge(gene_summary);
                    summary.genes_processed += 1;
                    refined_genes.push((gene_index, gene_model));
                }
                Err(e) => {
                    warn!(
                        "Failed to refine gene {} on chromosome {}: {}",
                        gene_model.id, chromosome, e
                    );
                    summary.genes_failed += 1;
                    refined_genes.push((gene_index, gene_models[gene_index].clone()));
                }
            }
        }

        debug!("Completed chromosome {} processing", chromosome);
        Ok((refined_genes, summary))
    }

    /// Refine a single gene model using a single-pass BAM evidence query
    fn refine_single_gene(
        &self,
        gene_model: &mut GeneModel,
        bam_reader: &mut BamReader,
        genome: &Genome,
        effective_library_type: LibraryType,
    ) -> Result<RefinementSummary> {
        debug!(
            "Refining gene: {} (library: {})",
            gene_model.id, effective_library_type
        );

        let mut summary = RefinementSummary::new();
        let bam_chrom = self.bam_contig(&gene_model.chromosome);

        let chrom_len = genome
            .get_sequence(&gene_model.chromosome)
            .map(|s| s.sequence.len() as u64)
            .or_else(|| bam_reader.get_chromosome_length(bam_chrom).ok())
            .unwrap_or(u64::MAX);

        let gene_interval = gene_model.interval();
        let extended_interval = self.extend_interval_for_analysis(&gene_interval, chrom_len);

        // Fetch splice junctions and exonic coverage in ONE BAM pass using the mapped BAM contig.
        let bam_interval = GenomicInterval {
            chromosome: bam_chrom.to_string(),
            start: extended_interval.start,
            end: extended_interval.end,
            strand: extended_interval.strand,
        };
        let (splice_junctions, coverage) = bam_reader
            .get_evidence_in_region_with_library_type(&bam_interval, effective_library_type)?;

        let mut gene_has_structural_changes = false;

        for transcript in &mut gene_model.transcripts {
            let transcript_summary = self.refine_transcript(
                transcript,
                &splice_junctions,
                &coverage,
                &extended_interval,
                genome,
                &gene_model.chromosome,
                gene_model.strand,
                &gene_model.id,
            )?;

            if transcript_summary.transcripts_with_structure_changes > 0 {
                gene_has_structural_changes = true;
            }

            summary.merge(transcript_summary);
        }

        if gene_has_structural_changes {
            gene_model.has_structural_changes = true;
            debug!("Gene {} marked as having structural changes", gene_model.id);
        }

        gene_model.update_boundaries();

        Ok(summary)
    }

    /// Refine a single transcript (splice junctions, UTR trimming/extension, and CDS safety check)
    #[allow(clippy::too_many_arguments)]
    fn refine_transcript(
        &self,
        transcript: &mut Transcript,
        splice_junctions: &[SpliceJunction],
        coverage: &[u32],
        region: &GenomicInterval,
        genome: &Genome,
        chromosome: &str,
        strand: Strand,
        gene_id: &str,
    ) -> Result<RefinementSummary> {
        let mut summary = RefinementSummary::new();
        let original_transcript = transcript.clone();
        let genetic_code = GeneticCode::standard();
        let original_cds_valid = !original_transcript.cds_regions.is_empty()
            && cds_regions_within_exons(
                &original_transcript.cds_regions,
                &original_transcript.exons,
            )
            && validate_cds(
                &original_transcript,
                genome,
                chromosome,
                strand,
                &genetic_code,
            )
            .map(|r| r.is_valid)
            .unwrap_or(false);

        // 1. Refine internal exon/intron boundaries using the best validated splice junction
        let mut structure_changed = self.refine_exon_structure(
            transcript,
            splice_junctions,
            gene_id,
            chromosome,
            strand,
            genome,
        )?;

        // 2. Refine UTRs (safe trimming outside CDS + simple coverage extension + junction extension)
        let utr_result = self.refine_utrs_with_splice_junctions(
            transcript,
            splice_junctions,
            coverage,
            region,
            gene_id,
            chromosome,
            strand,
            genome,
        )?;

        let mut five_prime_extended = utr_result.five_prime_extended;
        let mut three_prime_extended = utr_result.three_prime_extended;
        let mut five_prime_trimmed = utr_result.five_prime_trimmed;
        let mut three_prime_trimmed = utr_result.three_prime_trimmed;

        // 3. Conservatively preserve valid CDS during pure UTR refinement; re-predict only when
        //    structure changed or the original CDS was missing/invalid.
        let mut cds_changed = false;
        let needs_cds_check = structure_changed
            || (!original_cds_valid
                && !original_transcript.cds_regions.is_empty()
                && (five_prime_extended || three_prime_extended));

        if needs_cds_check {
            if structure_changed && original_cds_valid {
                // Keep original CDS if still intact and valid after the splice shift
                let still_valid =
                    cds_regions_within_exons(&transcript.cds_regions, &transcript.exons)
                        && validate_cds(transcript, genome, chromosome, strand, &genetic_code)
                            .map(|r| r.is_valid)
                            .unwrap_or(false);
                if !still_valid {
                    let repredicted =
                        self.re_predict_cds(transcript, genome, chromosome, strand, gene_id)?;
                    if repredicted {
                        cds_changed = true;
                    } else {
                        // Do not break a previously valid coding model: revert transcript
                        warn!(
                            "Reverting splice junction update for transcript {} (gene {}) because no valid complete CDS remained",
                            transcript.id, gene_id
                        );
                        *transcript = original_transcript;
                        structure_changed = false;
                        five_prime_extended = false;
                        three_prime_extended = false;
                        five_prime_trimmed = false;
                        three_prime_trimmed = false;
                    }
                }
            } else {
                cds_changed =
                    self.re_predict_cds(transcript, genome, chromosome, strand, gene_id)?;
            }
        }

        if structure_changed || cds_changed {
            summary.transcripts_with_structure_changes += 1;
        }
        if five_prime_extended {
            summary.transcripts_with_5utr_extension += 1;
        }
        if three_prime_extended {
            summary.transcripts_with_3utr_extension += 1;
        }
        if five_prime_trimmed {
            summary.transcripts_with_5utr_trimming += 1;
        }
        if three_prime_trimmed {
            summary.transcripts_with_3utr_trimming += 1;
        }
        if cds_changed {
            debug!("CDS re-predicted for transcript {}", transcript.id);
        }

        transcript.update_boundaries();

        Ok(summary)
    }

    /// Refine exon structure based on splice junction evidence (picking highest-support validated junction)
    fn refine_exon_structure(
        &self,
        transcript: &mut Transcript,
        splice_junctions: &[SpliceJunction],
        gene_id: &str,
        chromosome: &str,
        gene_strand: Strand,
        genome: &Genome,
    ) -> Result<bool> {
        if transcript.exons.len() < 2 {
            return Ok(false);
        }

        let mut structure_changed = false;
        let current_junctions = transcript.get_splice_junctions(gene_strand);

        for (i, current_junction) in current_junctions.iter().enumerate() {
            let current_support = splice_junctions
                .iter()
                .filter(|j| {
                    j.donor_pos == current_junction.donor_pos
                        && j.acceptor_pos == current_junction.acceptor_pos
                })
                .map(|j| j.support_count)
                .sum::<u32>();

            let mut best_candidate: Option<(&SpliceJunction, i64)> = None;

            for candidate in splice_junctions {
                if candidate.support_count < self.config.min_splice_support {
                    continue;
                }
                if !self.junctions_are_compatible(current_junction, candidate) {
                    continue;
                }
                if candidate.donor_pos == current_junction.donor_pos
                    && candidate.acceptor_pos == current_junction.acceptor_pos
                {
                    continue;
                }
                if candidate.support_count <= current_support {
                    continue;
                }
                if self.config.validate_splice_sites
                    && !validate_splice_sites(
                        candidate.donor_pos,
                        candidate.acceptor_pos,
                        gene_strand,
                        chromosome,
                        genome,
                    )
                {
                    debug!(
                        "Skipping junction update for transcript {} - invalid splice sites",
                        transcript.id
                    );
                    continue;
                }

                let shift = (candidate.donor_pos as i64 - current_junction.donor_pos as i64).abs()
                    + (candidate.acceptor_pos as i64 - current_junction.acceptor_pos as i64).abs();

                let replace = match best_candidate {
                    None => true,
                    Some((prev, prev_shift)) => {
                        candidate.support_count > prev.support_count
                            || (candidate.support_count == prev.support_count && shift < prev_shift)
                    }
                };
                if replace {
                    best_candidate = Some((candidate, shift));
                }
            }

            if let Some((best, _)) = best_candidate {
                if self.update_exon_boundaries(transcript, i, best, gene_id)? {
                    structure_changed = true;
                }
            }
        }

        Ok(structure_changed)
    }

    /// Check if two splice junctions are compatible (close enough to be the same)
    fn junctions_are_compatible(&self, j1: &SpliceJunction, j2: &SpliceJunction) -> bool {
        let max_distance = 10;

        (j1.donor_pos as i64 - j2.donor_pos as i64).abs() <= max_distance
            && (j1.acceptor_pos as i64 - j2.acceptor_pos as i64).abs() <= max_distance
    }

    /// Update exon boundaries based on a new splice junction; returns `true` only if modified.
    fn update_exon_boundaries(
        &self,
        transcript: &mut Transcript,
        junction_index: usize,
        new_junction: &SpliceJunction,
        gene_id: &str,
    ) -> Result<bool> {
        if junction_index + 1 >= transcript.exons.len() {
            return Err(AnnoRefineError::Refinement(
                "Junction index out of bounds".to_string(),
            ));
        }

        if new_junction.donor_pos + 1 >= new_junction.acceptor_pos {
            return Ok(false);
        }

        let upstream_exon = &transcript.exons[junction_index];
        let downstream_exon = &transcript.exons[junction_index + 1];

        if upstream_exon.start > new_junction.donor_pos
            || new_junction.acceptor_pos > downstream_exon.end
        {
            debug!(
                "Skipping junction update for {}: would create invalid exon coordinates",
                transcript.id
            );
            return Ok(false);
        }

        let original_donor = transcript.exons[junction_index].end;
        let original_acceptor = transcript.exons[junction_index + 1].start;

        transcript.exons[junction_index].end = new_junction.donor_pos;
        transcript.exons[junction_index + 1].start = new_junction.acceptor_pos;

        log_splice_junction_refinement(
            gene_id,
            &transcript.id,
            junction_index,
            original_donor,
            original_acceptor,
            new_junction.donor_pos,
            new_junction.acceptor_pos,
            new_junction.support_count,
        );

        Ok(true)
    }

    /// Calculate dynamic coverage threshold based on existing exon coverage (using `u64` sums).
    /// Returns `(threshold, has_exon_coverage)`.
    fn calculate_dynamic_coverage_threshold(
        &self,
        transcript: &Transcript,
        coverage: &[u32],
        region: &GenomicInterval,
    ) -> Result<(u32, bool)> {
        if transcript.exons.is_empty() || coverage.is_empty() {
            return Ok((self.config.min_coverage, false));
        }

        let mut exon_averages: Vec<u64> = Vec::new();

        for exon in &transcript.exons {
            if exon.end < region.start || exon.start > region.end {
                continue;
            }

            let exon_start_offset = exon.start.saturating_sub(region.start) as usize;
            let exon_end_offset = ((exon.end.saturating_sub(region.start)) as usize)
                .min(coverage.len().saturating_sub(1));

            if exon_start_offset <= exon_end_offset && exon_end_offset < coverage.len() {
                let slice = &coverage[exon_start_offset..=exon_end_offset];
                let sum: u64 = slice.iter().map(|&c| c as u64).sum();
                let avg = sum / slice.len() as u64;
                if avg > 0 {
                    exon_averages.push(avg);
                }
            }
        }

        if exon_averages.is_empty() {
            debug!(
                "No exon coverage data available for transcript {}, using default threshold",
                transcript.id
            );
            return Ok((self.config.min_coverage, false));
        }

        let avg_exon_coverage: u64 = exon_averages.iter().sum::<u64>() / exon_averages.len() as u64;
        let dynamic_threshold =
            ((avg_exon_coverage as f64 * 0.9) as u64).max(self.config.min_coverage as u64);
        let threshold = dynamic_threshold.min(u32::MAX as u64) as u32;

        debug!(
            "Transcript {}: average exon coverage = {}, dynamic threshold = {}",
            transcript.id, avg_exon_coverage, threshold
        );

        Ok((threshold, true))
    }

    /// Extend and trim UTRs based on coverage evidence (strictly protecting CDS during trimming)
    fn refine_utrs(
        &self,
        transcript: &mut Transcript,
        coverage: &[u32],
        region: &GenomicInterval,
        strand: Strand,
        gene_id: &str,
    ) -> Result<(UtrRefinementResult, u32)> {
        let mut result = UtrRefinementResult::default();

        if transcript.exons.is_empty() {
            return Ok((result, self.config.min_coverage));
        }

        let (dynamic_threshold, has_exon_coverage) =
            self.calculate_dynamic_coverage_threshold(transcript, coverage, region)?;

        let is_forward = strand == Strand::Forward;

        // 5' end
        let five_prime_trim = if has_exon_coverage {
            self.find_utr_trim_needed(
                transcript,
                coverage,
                region,
                dynamic_threshold,
                is_forward,
                true,
            )?
        } else {
            0
        };

        if five_prime_trim >= MIN_CHANGE_LENGTH {
            self.apply_five_prime_trim(transcript, five_prime_trim, is_forward, gene_id)?;
            result.five_prime_trimmed = true;
        } else {
            let ext = if is_forward {
                self.find_upstream_extension(transcript, coverage, region, dynamic_threshold)?
            } else {
                self.find_downstream_extension(transcript, coverage, region, dynamic_threshold)?
            };
            if ext >= MIN_CHANGE_LENGTH {
                self.apply_five_prime_extension(transcript, ext, is_forward, region.end, gene_id)?;
                result.five_prime_extended = true;
            }
        }

        // 3' end
        let three_prime_trim = if has_exon_coverage {
            self.find_utr_trim_needed(
                transcript,
                coverage,
                region,
                dynamic_threshold,
                is_forward,
                false,
            )?
        } else {
            0
        };

        if three_prime_trim >= MIN_CHANGE_LENGTH {
            self.apply_three_prime_trim(transcript, three_prime_trim, is_forward, gene_id)?;
            result.three_prime_trimmed = true;
        } else {
            let ext = if is_forward {
                self.find_downstream_extension(transcript, coverage, region, dynamic_threshold)?
            } else {
                self.find_upstream_extension(transcript, coverage, region, dynamic_threshold)?
            };
            if ext >= MIN_CHANGE_LENGTH {
                self.apply_three_prime_extension(transcript, ext, is_forward, region.end, gene_id)?;
                result.three_prime_extended = true;
            }
        }

        transcript.update_boundaries();

        Ok((result, dynamic_threshold))
    }

    /// Find continuous upstream coverage extension including small internal low-coverage dips.
    fn find_upstream_extension(
        &self,
        transcript: &Transcript,
        coverage: &[u32],
        region: &GenomicInterval,
        coverage_threshold: u32,
    ) -> Result<u64> {
        let transcript_start = transcript.start;
        if transcript_start <= region.start {
            return Ok(0);
        }

        let start_offset = (transcript_start - region.start) as usize;
        if start_offset > coverage.len() {
            return Ok(0);
        }

        let mut steps = 0usize;
        let mut last_good_extension = 0usize;
        let mut consecutive_low = 0usize;

        for &depth in coverage[..start_offset].iter().rev() {
            steps += 1;
            if depth >= coverage_threshold {
                last_good_extension = steps;
                consecutive_low = 0;
                if last_good_extension >= self.config.max_utr_extension as usize {
                    last_good_extension = self.config.max_utr_extension as usize;
                    break;
                }
            } else {
                consecutive_low += 1;
                if consecutive_low > MAX_LOW_COVERAGE_GAP {
                    break;
                }
            }
            if steps >= self.config.max_utr_extension as usize {
                break;
            }
        }

        Ok(last_good_extension as u64)
    }

    /// Find continuous downstream coverage extension including small internal low-coverage dips.
    fn find_downstream_extension(
        &self,
        transcript: &Transcript,
        coverage: &[u32],
        region: &GenomicInterval,
        coverage_threshold: u32,
    ) -> Result<u64> {
        let transcript_end = transcript.end;
        if transcript_end < region.start {
            return Ok(0);
        }

        let end_offset = (transcript_end - region.start) as usize;
        if end_offset + 1 >= coverage.len() {
            return Ok(0);
        }

        let mut steps = 0usize;
        let mut last_good_extension = 0usize;
        let mut consecutive_low = 0usize;

        for &depth in &coverage[end_offset + 1..] {
            steps += 1;
            if depth >= coverage_threshold {
                last_good_extension = steps;
                consecutive_low = 0;
                if last_good_extension >= self.config.max_utr_extension as usize {
                    last_good_extension = self.config.max_utr_extension as usize;
                    break;
                }
            } else {
                consecutive_low += 1;
                if consecutive_low > MAX_LOW_COVERAGE_GAP {
                    break;
                }
            }
            if steps >= self.config.max_utr_extension as usize {
                break;
            }
        }

        Ok(last_good_extension as u64)
    }

    /// Apply 5' UTR extension (clamped to `1..=max_coord`)
    fn apply_five_prime_extension(
        &self,
        transcript: &mut Transcript,
        extension: u64,
        is_forward: bool,
        max_coord: u64,
        gene_id: &str,
    ) -> Result<()> {
        if transcript.exons.is_empty() || extension == 0 {
            return Ok(());
        }

        if is_forward {
            let original_start = transcript.exons[0].start;
            transcript.exons[0].start = transcript.exons[0].start.saturating_sub(extension).max(1);
            let actual_extension = original_start - transcript.exons[0].start;

            if actual_extension > 0 {
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "5PRIME",
                    original_start,
                    transcript.exons[0].start,
                    actual_extension,
                );
            }
        } else {
            let last_idx = transcript.exons.len() - 1;
            let original_end = transcript.exons[last_idx].end;
            transcript.exons[last_idx].end = transcript.exons[last_idx]
                .end
                .saturating_add(extension)
                .min(max_coord);
            let actual_extension = transcript.exons[last_idx].end - original_end;

            if actual_extension > 0 {
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "5PRIME",
                    original_end,
                    transcript.exons[last_idx].end,
                    actual_extension,
                );
            }
        }

        Ok(())
    }

    /// Apply 3' UTR extension (clamped to `1..=max_coord`)
    fn apply_three_prime_extension(
        &self,
        transcript: &mut Transcript,
        extension: u64,
        is_forward: bool,
        max_coord: u64,
        gene_id: &str,
    ) -> Result<()> {
        if transcript.exons.is_empty() || extension == 0 {
            return Ok(());
        }

        if is_forward {
            let last_idx = transcript.exons.len() - 1;
            let original_end = transcript.exons[last_idx].end;
            transcript.exons[last_idx].end = transcript.exons[last_idx]
                .end
                .saturating_add(extension)
                .min(max_coord);
            let actual_extension = transcript.exons[last_idx].end - original_end;

            if actual_extension > 0 {
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "3PRIME",
                    original_end,
                    transcript.exons[last_idx].end,
                    actual_extension,
                );
            }
        } else {
            let original_start = transcript.exons[0].start;
            transcript.exons[0].start = transcript.exons[0].start.saturating_sub(extension).max(1);
            let actual_extension = original_start - transcript.exons[0].start;

            if actual_extension > 0 {
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "3PRIME",
                    original_start,
                    transcript.exons[0].start,
                    actual_extension,
                );
            }
        }

        Ok(())
    }

    /// Find how much existing annotated UTR (strictly outside CDS) should be trimmed.
    /// Only trims when coverage recovers at or before the CDS/exon boundary.
    fn find_utr_trim_needed(
        &self,
        transcript: &Transcript,
        coverage: &[u32],
        region: &GenomicInterval,
        coverage_threshold: u32,
        is_forward: bool,
        is_five_prime: bool,
    ) -> Result<u64> {
        if transcript.exons.is_empty() {
            return Ok(0);
        }

        let is_left_end = if is_five_prime {
            is_forward
        } else {
            !is_forward
        };
        let cds_bounds = if transcript.cds_regions.is_empty() {
            None
        } else {
            let cds_min = transcript
                .cds_regions
                .iter()
                .map(|c| c.start)
                .min()
                .unwrap();
            let cds_max = transcript.cds_regions.iter().map(|c| c.end).max().unwrap();
            Some((cds_min, cds_max))
        };

        let (utr_start, utr_end, support_probe_pos) = if is_left_end {
            let first = &transcript.exons[0];
            let utr_end = match cds_bounds {
                Some((cds_min, _)) => {
                    if cds_min <= first.start {
                        return Ok(0);
                    }
                    first.end.min(cds_min - 1)
                }
                None => first.end.saturating_sub(1),
            };
            if first.start > utr_end {
                return Ok(0);
            }
            let probe = if utr_end < first.end {
                Some(utr_end + 1)
            } else {
                None
            };
            (first.start, utr_end, probe)
        } else {
            let last = transcript.exons.last().unwrap();
            let utr_start = match cds_bounds {
                Some((_, cds_max)) => {
                    if cds_max >= last.end {
                        return Ok(0);
                    }
                    last.start.max(cds_max + 1)
                }
                None => last.start.saturating_add(1),
            };
            if utr_start > last.end {
                return Ok(0);
            }
            let probe = if utr_start > last.start {
                Some(utr_start - 1)
            } else {
                None
            };
            (utr_start, last.end, probe)
        };

        if utr_start < region.start || utr_end < region.start {
            return Ok(0);
        }

        let start_offset = (utr_start - region.start) as usize;
        let end_offset = (utr_end - region.start) as usize;
        if end_offset >= coverage.len() || start_offset > end_offset {
            return Ok(0);
        }

        let mut trim_needed = 0u64;
        let mut found_support = false;

        if is_left_end {
            for &depth in &coverage[start_offset..=end_offset] {
                if depth < coverage_threshold {
                    trim_needed += 1;
                } else {
                    found_support = true;
                    break;
                }
            }
        } else {
            for &depth in coverage[start_offset..=end_offset].iter().rev() {
                if depth < coverage_threshold {
                    trim_needed += 1;
                } else {
                    found_support = true;
                    break;
                }
            }
        }

        if !found_support {
            if let Some(probe_pos) = support_probe_pos {
                if probe_pos >= region.start {
                    let probe_idx = (probe_pos - region.start) as usize;
                    if probe_idx < coverage.len() && coverage[probe_idx] >= coverage_threshold {
                        found_support = true;
                    }
                }
            }
        }

        if found_support {
            Ok(trim_needed)
        } else {
            Ok(0)
        }
    }

    /// Apply 5' UTR trimming (clamped strictly outside CDS)
    fn apply_five_prime_trim(
        &self,
        transcript: &mut Transcript,
        trim_length: u64,
        is_forward: bool,
        gene_id: &str,
    ) -> Result<()> {
        if transcript.exons.is_empty() || trim_length == 0 {
            return Ok(());
        }

        if is_forward {
            let max_start = transcript
                .cds_regions
                .iter()
                .map(|c| c.start)
                .min()
                .unwrap_or(transcript.exons[0].end)
                .min(transcript.exons[0].end);
            let original_start = transcript.exons[0].start;
            transcript.exons[0].start = transcript.exons[0]
                .start
                .saturating_add(trim_length)
                .min(max_start);
            let actual_trim = transcript.exons[0].start.saturating_sub(original_start);
            if actual_trim > 0 {
                debug!(
                    "Trimmed 5' UTR for transcript {} (gene {}) by {} bp: {} -> {}",
                    transcript.id, gene_id, actual_trim, original_start, transcript.exons[0].start
                );
            }
        } else {
            let last_idx = transcript.exons.len() - 1;
            let min_end = transcript
                .cds_regions
                .iter()
                .map(|c| c.end)
                .max()
                .unwrap_or(transcript.exons[last_idx].start)
                .max(transcript.exons[last_idx].start);
            let original_end = transcript.exons[last_idx].end;
            transcript.exons[last_idx].end = transcript.exons[last_idx]
                .end
                .saturating_sub(trim_length)
                .max(min_end);
            let actual_trim = original_end.saturating_sub(transcript.exons[last_idx].end);
            if actual_trim > 0 {
                debug!(
                    "Trimmed 5' UTR for transcript {} (gene {}) by {} bp: {} -> {}",
                    transcript.id,
                    gene_id,
                    actual_trim,
                    original_end,
                    transcript.exons[last_idx].end
                );
            }
        }

        Ok(())
    }

    /// Apply 3' UTR trimming (clamped strictly outside CDS)
    fn apply_three_prime_trim(
        &self,
        transcript: &mut Transcript,
        trim_length: u64,
        is_forward: bool,
        gene_id: &str,
    ) -> Result<()> {
        if transcript.exons.is_empty() || trim_length == 0 {
            return Ok(());
        }

        if is_forward {
            let last_idx = transcript.exons.len() - 1;
            let min_end = transcript
                .cds_regions
                .iter()
                .map(|c| c.end)
                .max()
                .unwrap_or(transcript.exons[last_idx].start)
                .max(transcript.exons[last_idx].start);
            let original_end = transcript.exons[last_idx].end;
            transcript.exons[last_idx].end = transcript.exons[last_idx]
                .end
                .saturating_sub(trim_length)
                .max(min_end);
            let actual_trim = original_end.saturating_sub(transcript.exons[last_idx].end);
            if actual_trim > 0 {
                debug!(
                    "Trimmed 3' UTR for transcript {} (gene {}) by {} bp: {} -> {}",
                    transcript.id,
                    gene_id,
                    actual_trim,
                    original_end,
                    transcript.exons[last_idx].end
                );
            }
        } else {
            let max_start = transcript
                .cds_regions
                .iter()
                .map(|c| c.start)
                .min()
                .unwrap_or(transcript.exons[0].end)
                .min(transcript.exons[0].end);
            let original_start = transcript.exons[0].start;
            transcript.exons[0].start = transcript.exons[0]
                .start
                .saturating_add(trim_length)
                .min(max_start);
            let actual_trim = transcript.exons[0].start.saturating_sub(original_start);
            if actual_trim > 0 {
                debug!(
                    "Trimmed 3' UTR for transcript {} (gene {}) by {} bp: {} -> {}",
                    transcript.id, gene_id, actual_trim, original_start, transcript.exons[0].start
                );
            }
        }

        Ok(())
    }

    /// Refine UTRs with independent 5' and 3' splice-junction awareness
    #[allow(clippy::too_many_arguments)]
    fn refine_utrs_with_splice_junctions(
        &self,
        transcript: &mut Transcript,
        splice_junctions: &[SpliceJunction],
        coverage: &[u32],
        region: &GenomicInterval,
        gene_id: &str,
        chromosome: &str,
        strand: Strand,
        genome: &Genome,
    ) -> Result<UtrRefinementResult> {
        let (mut result, dynamic_threshold) =
            self.refine_utrs(transcript, coverage, region, strand, gene_id)?;

        if transcript.exons.is_empty() {
            return Ok(result);
        }

        let is_forward = strand == Strand::Forward;

        // Evaluate 5' and 3' junction extensions independently if not already trimmed/extended
        if !result.five_prime_extended
            && !result.five_prime_trimmed
            && self.extend_five_prime_utr_with_junctions(
                transcript,
                splice_junctions,
                coverage,
                region,
                dynamic_threshold,
                is_forward,
                gene_id,
                chromosome,
                strand,
                genome,
            )?
        {
            result.five_prime_extended = true;
        }

        if !result.three_prime_extended
            && !result.three_prime_trimmed
            && self.extend_three_prime_utr_with_junctions(
                transcript,
                splice_junctions,
                coverage,
                region,
                dynamic_threshold,
                is_forward,
                gene_id,
                chromosome,
                strand,
                genome,
            )?
        {
            result.three_prime_extended = true;
        }

        Ok(result)
    }

    /// Extend 5' UTR using the single highest-support validated splice junction
    #[allow(clippy::too_many_arguments)]
    fn extend_five_prime_utr_with_junctions(
        &self,
        transcript: &mut Transcript,
        splice_junctions: &[SpliceJunction],
        coverage: &[u32],
        region: &GenomicInterval,
        coverage_threshold: u32,
        is_forward: bool,
        gene_id: &str,
        chromosome: &str,
        strand: Strand,
        genome: &Genome,
    ) -> Result<bool> {
        let current_boundary = if is_forward {
            transcript.exons[0].start
        } else {
            transcript.exons.last().unwrap().end
        };

        let (extension_start, extension_end) = if is_forward {
            (region.start, current_boundary.saturating_sub(1))
        } else {
            (
                current_boundary.saturating_add(1),
                region
                    .end
                    .min(current_boundary.saturating_add(self.config.max_utr_extension as u64)),
            )
        };

        if extension_start >= extension_end {
            return Ok(false);
        }

        let Some(best_junction) = self.find_best_junction_in_extension_region(
            splice_junctions,
            extension_start,
            extension_end,
            current_boundary,
            is_forward,
            true,
            chromosome,
            strand,
            genome,
        ) else {
            return Ok(false);
        };

        let new_exon = if is_forward {
            let potential_end = best_junction.donor_pos;
            let actual_start = self.find_coverage_start(
                coverage,
                region,
                region.start,
                potential_end,
                coverage_threshold,
            );
            if actual_start + MIN_CHANGE_LENGTH - 1 <= potential_end
                && potential_end < transcript.exons[0].start
            {
                Some(Exon {
                    id: None,
                    start: actual_start,
                    end: potential_end,
                })
            } else {
                None
            }
        } else {
            let potential_start = best_junction.acceptor_pos;
            let actual_end = self.find_coverage_end(
                coverage,
                region,
                potential_start,
                region.end,
                coverage_threshold,
            );
            let last_end = transcript.exons.last().unwrap().end;
            if potential_start + MIN_CHANGE_LENGTH - 1 <= actual_end && potential_start > last_end {
                Some(Exon {
                    id: None,
                    start: potential_start,
                    end: actual_end,
                })
            } else {
                None
            }
        };

        if let Some(exon) = new_exon {
            let exon_start = exon.start;
            let exon_end = exon.end;
            if is_forward {
                let prev = transcript.exons[0].start;
                transcript.exons.insert(0, exon);
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "5PRIME_JUNCTION",
                    prev,
                    exon_start,
                    prev - exon_start,
                );
            } else {
                let prev = transcript.exons.last().unwrap().end;
                transcript.exons.push(exon);
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "5PRIME_JUNCTION",
                    prev,
                    exon_end,
                    exon_end - prev,
                );
            }
            transcript.update_boundaries();
            return Ok(true);
        }

        Ok(false)
    }

    /// Extend 3' UTR using the single highest-support validated splice junction
    #[allow(clippy::too_many_arguments)]
    fn extend_three_prime_utr_with_junctions(
        &self,
        transcript: &mut Transcript,
        splice_junctions: &[SpliceJunction],
        coverage: &[u32],
        region: &GenomicInterval,
        coverage_threshold: u32,
        is_forward: bool,
        gene_id: &str,
        chromosome: &str,
        strand: Strand,
        genome: &Genome,
    ) -> Result<bool> {
        let current_boundary = if is_forward {
            transcript.exons.last().unwrap().end
        } else {
            transcript.exons[0].start
        };

        let (extension_start, extension_end) = if is_forward {
            (
                current_boundary.saturating_add(1),
                region
                    .end
                    .min(current_boundary.saturating_add(self.config.max_utr_extension as u64)),
            )
        } else {
            (region.start, current_boundary.saturating_sub(1))
        };

        if extension_start >= extension_end {
            return Ok(false);
        }

        let Some(best_junction) = self.find_best_junction_in_extension_region(
            splice_junctions,
            extension_start,
            extension_end,
            current_boundary,
            is_forward,
            false,
            chromosome,
            strand,
            genome,
        ) else {
            return Ok(false);
        };

        let new_exon = if is_forward {
            let potential_start = best_junction.acceptor_pos;
            let actual_end = self.find_coverage_end(
                coverage,
                region,
                potential_start,
                region.end,
                coverage_threshold,
            );
            let last_end = transcript.exons.last().unwrap().end;
            if potential_start + MIN_CHANGE_LENGTH - 1 <= actual_end && potential_start > last_end {
                Some(Exon {
                    id: None,
                    start: potential_start,
                    end: actual_end,
                })
            } else {
                None
            }
        } else {
            let potential_end = best_junction.donor_pos;
            let actual_start = self.find_coverage_start(
                coverage,
                region,
                region.start,
                potential_end,
                coverage_threshold,
            );
            if actual_start + MIN_CHANGE_LENGTH - 1 <= potential_end
                && potential_end < transcript.exons[0].start
            {
                Some(Exon {
                    id: None,
                    start: actual_start,
                    end: potential_end,
                })
            } else {
                None
            }
        };

        if let Some(exon) = new_exon {
            let exon_start = exon.start;
            let exon_end = exon.end;
            if is_forward {
                let prev = transcript.exons.last().unwrap().end;
                transcript.exons.push(exon);
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "3PRIME_JUNCTION",
                    prev,
                    exon_end,
                    exon_end - prev,
                );
            } else {
                let prev = transcript.exons[0].start;
                transcript.exons.insert(0, exon);
                log_utr_extension(
                    gene_id,
                    &transcript.id,
                    "3PRIME_JUNCTION",
                    prev,
                    exon_start,
                    prev - exon_start,
                );
            }
            transcript.update_boundaries();
            return Ok(true);
        }

        Ok(false)
    }

    /// Select the single highest-support validated splice junction extending a UTR boundary.
    #[allow(clippy::too_many_arguments)]
    fn find_best_junction_in_extension_region<'a>(
        &self,
        splice_junctions: &'a [SpliceJunction],
        extension_start: u64,
        extension_end: u64,
        current_boundary: u64,
        is_forward: bool,
        is_five_prime: bool,
        chromosome: &str,
        strand: Strand,
        genome: &Genome,
    ) -> Option<&'a SpliceJunction> {
        let mut best: Option<&SpliceJunction> = None;

        for junction in splice_junctions {
            if junction.support_count < self.config.min_splice_support {
                continue;
            }

            let connects = match (is_five_prime, is_forward) {
                (true, true) | (false, false) => {
                    junction.acceptor_pos == current_boundary
                        && junction.donor_pos >= extension_start
                        && junction.donor_pos < extension_end
                }
                (true, false) | (false, true) => {
                    junction.donor_pos == current_boundary
                        && junction.acceptor_pos >= extension_start
                        && junction.acceptor_pos < extension_end
                }
            };

            if !connects {
                continue;
            }

            if self.config.validate_splice_sites
                && !validate_splice_sites(
                    junction.donor_pos,
                    junction.acceptor_pos,
                    strand,
                    chromosome,
                    genome,
                )
            {
                continue;
            }

            let replace = match best {
                None => true,
                Some(prev) => {
                    let cur_len = junction.acceptor_pos.saturating_sub(junction.donor_pos);
                    let prev_len = prev.acceptor_pos.saturating_sub(prev.donor_pos);
                    junction.support_count > prev.support_count
                        || (junction.support_count == prev.support_count && cur_len < prev_len)
                }
            };
            if replace {
                best = Some(junction);
            }
        }

        best
    }

    /// Extend the analysis interval clamped to `[1, chrom_len]`.
    fn extend_interval_for_analysis(
        &self,
        interval: &GenomicInterval,
        chrom_len: u64,
    ) -> GenomicInterval {
        GenomicInterval {
            chromosome: interval.chromosome.clone(),
            start: interval
                .start
                .saturating_sub(self.config.max_utr_extension as u64)
                .max(1),
            end: interval
                .end
                .saturating_add(self.config.max_utr_extension as u64)
                .min(chrom_len),
            strand: interval.strand,
        }
    }

    /// Walk continuously leftward from `anchor_end` (inclusive) to find a 1-based inclusive exon start.
    fn find_coverage_start(
        &self,
        coverage: &[u32],
        region: &GenomicInterval,
        min_start: u64,
        anchor_end: u64,
        threshold: u32,
    ) -> u64 {
        if anchor_end < region.start || anchor_end < min_start || coverage.is_empty() {
            return anchor_end.saturating_add(1);
        }

        let start_bound = min_start.max(region.start);
        let start_offset = (start_bound - region.start) as usize;
        let end_offset =
            ((anchor_end - region.start) as usize).min(coverage.len().saturating_sub(1));
        if start_offset > end_offset {
            return anchor_end.saturating_add(1);
        }

        let mut last_good: Option<u64> = None;
        let mut consecutive_low = 0usize;
        let mut steps = 0usize;

        for i in (start_offset..=end_offset).rev() {
            steps += 1;
            if coverage[i] >= threshold {
                last_good = Some(region.start + i as u64);
                consecutive_low = 0;
            } else {
                consecutive_low += 1;
                if consecutive_low > MAX_LOW_COVERAGE_GAP {
                    break;
                }
            }
            if steps >= self.config.max_utr_extension as usize {
                break;
            }
        }

        last_good.unwrap_or(anchor_end.saturating_add(1))
    }

    /// Walk continuously rightward from `anchor_start` (inclusive) to find a 1-based inclusive exon end.
    fn find_coverage_end(
        &self,
        coverage: &[u32],
        region: &GenomicInterval,
        anchor_start: u64,
        max_end: u64,
        threshold: u32,
    ) -> u64 {
        if anchor_start < region.start || anchor_start > max_end || coverage.is_empty() {
            return anchor_start.saturating_sub(1);
        }

        let end_bound = max_end.min(region.end);
        let start_offset = (anchor_start - region.start) as usize;
        let end_offset =
            ((end_bound - region.start) as usize).min(coverage.len().saturating_sub(1));
        if start_offset > end_offset {
            return anchor_start.saturating_sub(1);
        }

        let mut last_good: Option<u64> = None;
        let mut consecutive_low = 0usize;
        let mut steps = 0usize;

        for (i, &depth) in coverage
            .iter()
            .enumerate()
            .take(end_offset + 1)
            .skip(start_offset)
        {
            steps += 1;
            if depth >= threshold {
                last_good = Some(region.start + i as u64);
                consecutive_low = 0;
            } else {
                consecutive_low += 1;
                if consecutive_low > MAX_LOW_COVERAGE_GAP {
                    break;
                }
            }
            if steps >= self.config.max_utr_extension as usize {
                break;
            }
        }

        last_good.unwrap_or(anchor_start.saturating_sub(1))
    }

    /// Detect novel genes from RNA-seq evidence in regions without existing annotations
    fn detect_novel_genes(
        &self,
        existing_genes: &[GeneModel],
        bam_file_path: &std::path::Path,
        genome: &Genome,
        effective_library_type: LibraryType,
    ) -> Result<Vec<GeneModel>> {
        info!("Scanning for novel gene candidates...");

        let mut bam_reader = BamReader::new(bam_file_path)?;
        let mut novel_genes = Vec::new();

        for chromosome in &genome.sequence_order {
            let Some(sequence) = genome.sequences.get(chromosome) else {
                continue;
            };
            debug!("Scanning chromosome {} for novel genes", chromosome);

            let existing_intervals = self.get_existing_gene_intervals(existing_genes, chromosome);

            let alignment_clusters = self.find_alignment_clusters(
                &mut bam_reader,
                chromosome,
                sequence.sequence.len() as u64,
                &existing_intervals,
                genome,
                effective_library_type,
            )?;

            for cluster in alignment_clusters {
                if let Some(gene_candidate) = self.cluster_to_gene_candidate(cluster, genome)? {
                    novel_genes.push(gene_candidate);
                }
            }
        }

        info!(
            "Novel gene detection complete: {} candidates found",
            novel_genes.len()
        );
        Ok(novel_genes)
    }

    /// Get intervals covered by existing genes on a chromosome
    fn get_existing_gene_intervals(
        &self,
        genes: &[GeneModel],
        chromosome: &str,
    ) -> Vec<GenomicInterval> {
        genes
            .iter()
            .filter(|gene| gene.chromosome == chromosome)
            .map(|gene| gene.interval())
            .collect()
    }

    /// Find clusters of supported novel splice junctions across both strands
    fn find_alignment_clusters(
        &self,
        bam_reader: &mut BamReader,
        chromosome: &str,
        chromosome_length: u64,
        existing_intervals: &[GenomicInterval],
        genome: &Genome,
        effective_library_type: LibraryType,
    ) -> Result<Vec<AlignmentCluster>> {
        if chromosome_length == 0 {
            return Ok(Vec::new());
        }

        let bam_chrom = self.bam_contig(chromosome);
        let region = GenomicInterval {
            chromosome: bam_chrom.to_string(),
            start: 1,
            end: chromosome_length,
            strand: Strand::Unknown,
        };
        let splice_junctions = bam_reader
            .get_splice_junctions_in_region_with_library_type(&region, effective_library_type)?;

        let mut novel_junctions = Vec::new();
        for mut junction in splice_junctions {
            if junction.support_count < self.config.min_splice_support {
                continue;
            }
            if self.junction_overlaps_existing_genes(&junction, existing_intervals) {
                continue;
            }

            if self.config.validate_splice_sites {
                if junction.strand == Strand::Unknown {
                    let fwd = validate_splice_sites(
                        junction.donor_pos,
                        junction.acceptor_pos,
                        Strand::Forward,
                        chromosome,
                        genome,
                    );
                    let rev = validate_splice_sites(
                        junction.donor_pos,
                        junction.acceptor_pos,
                        Strand::Reverse,
                        chromosome,
                        genome,
                    );
                    match (fwd, rev) {
                        (true, false) => junction.strand = Strand::Forward,
                        (false, true) => junction.strand = Strand::Reverse,
                        _ => continue,
                    }
                } else if !validate_splice_sites(
                    junction.donor_pos,
                    junction.acceptor_pos,
                    junction.strand,
                    chromosome,
                    genome,
                ) {
                    continue;
                }
            }

            junction.chromosome = chromosome.to_string();
            novel_junctions.push(junction);
        }

        let mut clusters: Vec<AlignmentCluster> = novel_junctions
            .into_iter()
            .map(|junction| AlignmentCluster {
                chromosome: chromosome.to_string(),
                start: junction.donor_pos.min(junction.acceptor_pos),
                end: junction.donor_pos.max(junction.acceptor_pos),
                strand: junction.strand,
                alignment_count: junction.support_count,
                splice_junctions: vec![junction],
                coverage_profile: Vec::new(),
            })
            .collect();

        clusters.sort_by_key(|c| (c.start, c.end, std::cmp::Reverse(c.alignment_count)));
        let mut filtered_clusters = Vec::new();
        let mut i = 0;

        while i < clusters.len() {
            let current = &clusters[i];
            let mut best_cluster = current.clone();
            let mut j = i + 1;

            while j < clusters.len()
                && clusters[j].start == current.start
                && clusters[j].end == current.end
            {
                if clusters[j].alignment_count > best_cluster.alignment_count {
                    best_cluster = clusters[j].clone();
                }
                j += 1;
            }

            filtered_clusters.push(best_cluster);
            i = j;
        }

        Ok(filtered_clusters)
    }

    /// Check if a splice junction overlaps with existing gene intervals
    fn junction_overlaps_existing_genes(
        &self,
        junction: &SpliceJunction,
        existing_intervals: &[GenomicInterval],
    ) -> bool {
        let junction_start = junction.donor_pos.min(junction.acceptor_pos);
        let junction_end = junction.donor_pos.max(junction.acceptor_pos);

        existing_intervals
            .iter()
            .any(|interval| junction_start <= interval.end && junction_end >= interval.start)
    }

    /// Convert an alignment cluster to a gene candidate
    fn cluster_to_gene_candidate(
        &self,
        cluster: AlignmentCluster,
        genome: &Genome,
    ) -> Result<Option<GeneModel>> {
        if cluster.end.saturating_sub(cluster.start) + 1 < self.config.min_novel_gene_length {
            return Ok(None);
        }

        let gene_id = format!(
            "novel_{}_{}_{}_{}",
            cluster.chromosome,
            cluster.start,
            cluster.end,
            match cluster.strand {
                Strand::Forward => "plus",
                Strand::Reverse => "minus",
                Strand::Unknown => "unknown",
            }
        );

        let exon = Exon {
            start: cluster.start,
            end: cluster.end,
            id: Some(format!("{}-T1.exon1", gene_id)),
        };

        let cds_regions = self.predict_cds_for_novel_gene(
            &gene_id,
            &cluster.chromosome,
            std::slice::from_ref(&exon),
            cluster.strand,
            genome,
        )?;

        if cds_regions.is_empty() {
            debug!("No valid CDS found for novel gene candidate {}", gene_id);
            return Ok(None);
        }

        let transcript = Transcript {
            id: format!("{}-T1", gene_id),
            name: Some("Novel transcript".to_string()),
            start: cluster.start,
            end: cluster.end,
            exons: vec![exon],
            cds_regions,
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        };

        let mut original_cds_lengths = HashMap::new();
        original_cds_lengths.insert(transcript.id.clone(), 0);

        let gene_model = GeneModel {
            id: gene_id,
            name: Some("Novel gene".to_string()),
            chromosome: cluster.chromosome,
            start: cluster.start,
            end: cluster.end,
            strand: cluster.strand,
            transcripts: vec![transcript],
            original_attributes: HashMap::new(),
            has_structural_changes: false,
            original_cds_lengths,
        };

        Ok(Some(gene_model))
    }

    /// Predict CDS regions for a novel gene by finding the longest complete stopped ORF
    fn predict_cds_for_novel_gene(
        &self,
        gene_id: &str,
        chromosome: &str,
        exons: &[Exon],
        strand: Strand,
        genome: &Genome,
    ) -> Result<Vec<CdsRegion>> {
        if exons.is_empty() {
            return Ok(Vec::new());
        }

        let Some(genome_seq) = genome.sequences.get(chromosome) else {
            debug!("Could not find chromosome sequence for {}", chromosome);
            return Ok(Vec::new());
        };

        let mut transcript_seq = String::new();
        for exon in exons {
            if exon.start == 0 || exon.start > exon.end {
                continue;
            }
            let start_idx = (exon.start - 1) as usize;
            let end_idx = exon.end as usize;
            if end_idx <= genome_seq.sequence.len() && start_idx < end_idx {
                for &b in &genome_seq.sequence[start_idx..end_idx] {
                    transcript_seq.push(b.to_ascii_uppercase() as char);
                }
            }
        }

        if transcript_seq.is_empty() {
            return Ok(Vec::new());
        }

        if strand == Strand::Reverse {
            transcript_seq = reverse_complement_str(&transcript_seq);
        }

        if let Some((orf_start, orf_end)) = find_longest_orf(&transcript_seq) {
            let orf_length = orf_end - orf_start;
            if orf_length < 150 {
                debug!(
                    "ORF too short for novel gene {}: {} bp",
                    gene_id, orf_length
                );
                return Ok(Vec::new());
            }

            let cds_regions =
                self.transcript_to_genomic_coords(orf_start, orf_end, exons, strand)?;

            info!(
                "Predicted CDS for novel gene {}: {} bp ORF",
                gene_id, orf_length
            );
            Ok(cds_regions)
        } else {
            debug!("No valid ORF found for novel gene {}", gene_id);
            Ok(Vec::new())
        }
    }

    /// Convert 0-based half-open transcript ORF coordinates `[transcript_start, transcript_end)`
    /// into 1-based inclusive genomic `CdsRegion`s with exact GFF3 phase values.
    pub(crate) fn transcript_to_genomic_coords(
        &self,
        transcript_start: usize,
        transcript_end: usize,
        exons: &[Exon],
        strand: Strand,
    ) -> Result<Vec<CdsRegion>> {
        let mut sorted_exons: Vec<&Exon> = exons.iter().collect();
        sorted_exons.sort_by_key(|e| e.start);

        let iter: Vec<&Exon> = if strand == Strand::Reverse {
            sorted_exons.into_iter().rev().collect()
        } else {
            sorted_exons
        };

        let mut cds_regions = Vec::new();
        let mut transcript_pos = 0usize;
        let mut cum_cds_len = 0usize;

        for exon in iter {
            let exon_length = (exon.end - exon.start + 1) as usize;
            let exon_end_pos = transcript_pos + exon_length;

            if transcript_pos < transcript_end && exon_end_pos > transcript_start {
                let cds_start_in_exon = transcript_start.saturating_sub(transcript_pos);
                let cds_end_in_exon = if exon_end_pos > transcript_end {
                    transcript_end - transcript_pos
                } else {
                    exon_length
                };

                if cds_start_in_exon < cds_end_in_exon {
                    let (genomic_start, genomic_end) = if strand == Strand::Reverse {
                        let g_end = exon.end - cds_start_in_exon as u64;
                        let g_start = exon.end - (cds_end_in_exon - 1) as u64;
                        (g_start, g_end)
                    } else {
                        let g_start = exon.start + cds_start_in_exon as u64;
                        let g_end = exon.start + (cds_end_in_exon - 1) as u64;
                        (g_start, g_end)
                    };

                    let phase = ((3 - (cum_cds_len % 3)) % 3) as u8;
                    cds_regions.push(CdsRegion {
                        start: genomic_start,
                        end: genomic_end,
                        phase: Some(phase),
                        id: None,
                    });

                    cum_cds_len += cds_end_in_exon - cds_start_in_exon;
                }
            }

            transcript_pos = exon_end_pos;
        }

        if strand == Strand::Reverse {
            cds_regions.reverse();
        }

        Ok(cds_regions)
    }

    /// Re-predict CDS in a transcript model, requiring a valid complete ORF.
    fn re_predict_cds(
        &self,
        transcript: &mut Transcript,
        genome: &Genome,
        chromosome: &str,
        strand: Strand,
        gene_id: &str,
    ) -> Result<bool> {
        let original_cds = transcript.cds_regions.clone();
        let transcript_sequence =
            self.extract_transcript_sequence(transcript, genome, chromosome, strand)?;

        if transcript_sequence.is_empty() {
            debug!(
                "Could not extract transcript sequence for {}",
                transcript.id
            );
            return Ok(false);
        }

        if let Some((orf_start, orf_end)) = find_longest_orf(&transcript_sequence) {
            let orf_length = orf_end - orf_start;
            if orf_length < 150 {
                debug!(
                    "ORF too short for transcript {}: {} bp",
                    transcript.id, orf_length
                );
                return Ok(false);
            }

            let new_cds_regions =
                self.transcript_to_genomic_coords(orf_start, orf_end, &transcript.exons, strand)?;

            let mut candidate = transcript.clone();
            candidate.cds_regions = new_cds_regions.clone();
            let genetic_code = GeneticCode::standard();
            let is_valid = validate_cds(&candidate, genome, chromosome, strand, &genetic_code)
                .map(|r| r.is_valid)
                .unwrap_or(false);
            if !is_valid {
                debug!(
                    "Candidate CDS failed validation for transcript {}, keeping original",
                    transcript.id
                );
                return Ok(false);
            }

            let cds_changed = !cds_regions_equal(&original_cds, &new_cds_regions);

            if cds_changed {
                let original_length: u64 =
                    original_cds.iter().map(|cds| cds.end - cds.start + 1).sum();
                let new_length: u64 = new_cds_regions
                    .iter()
                    .map(|cds| cds.end - cds.start + 1)
                    .sum();
                let length_diff = (new_length as i64 - original_length as i64).unsigned_abs();
                let percent_change = (length_diff * 100)
                    .checked_div(original_length)
                    .unwrap_or(100);

                if length_diff >= 10 || percent_change >= 5 {
                    log_gene_model_changes(
                        gene_id,
                        &transcript.id,
                        "CDS_REPREDICTION",
                        &format!(
                            "Original: {} bp, New: {} bp, Diff: {}bp ({}%)",
                            original_length, new_length, length_diff, percent_change
                        ),
                    );
                }

                transcript.cds_regions = new_cds_regions;
            }

            Ok(cds_changed)
        } else {
            debug!(
                "No valid complete ORF found in extended transcript {}",
                transcript.id
            );
            Ok(false)
        }
    }

    /// Extract uppercase transcript sequence from exons in 5' -> 3' transcription order.
    fn extract_transcript_sequence(
        &self,
        transcript: &Transcript,
        genome: &Genome,
        chromosome: &str,
        strand: Strand,
    ) -> Result<String> {
        let Some(genome_seq) = genome.sequences.get(chromosome) else {
            debug!("Could not find chromosome sequence for {}", chromosome);
            return Ok(String::new());
        };

        let mut sorted_exons: Vec<&Exon> = transcript.exons.iter().collect();
        sorted_exons.sort_by_key(|e| e.start);

        let mut transcript_seq = String::new();
        for exon in sorted_exons {
            if exon.start == 0 || exon.start > exon.end {
                continue;
            }
            let start_idx = (exon.start - 1) as usize;
            let end_idx = exon.end as usize;

            if end_idx <= genome_seq.sequence.len() && start_idx < end_idx {
                for &b in &genome_seq.sequence[start_idx..end_idx] {
                    transcript_seq.push(b.to_ascii_uppercase() as char);
                }
            }
        }

        if strand == Strand::Reverse {
            transcript_seq = reverse_complement_str(&transcript_seq);
        }

        Ok(transcript_seq)
    }
}

/// Check that every CDS region lies completely inside at least one exon.
fn cds_regions_within_exons(cds_regions: &[CdsRegion], exons: &[Exon]) -> bool {
    cds_regions.iter().all(|cds| {
        exons
            .iter()
            .any(|exon| cds.start >= exon.start && cds.end <= exon.end)
    })
}

/// Result of comprehensive UTR refinement analysis (extension + trimming)
#[derive(Debug, Default)]
struct UtrRefinementResult {
    five_prime_extended: bool,
    three_prime_extended: bool,
    five_prime_trimmed: bool,
    three_prime_trimmed: bool,
}

/// Summary of refinement results
#[derive(Debug, Default)]
pub struct RefinementSummary {
    pub genes_processed: u32,
    pub genes_failed: u32,
    pub transcripts_with_structure_changes: u32,
    pub transcripts_with_5utr_extension: u32,
    pub transcripts_with_3utr_extension: u32,
    pub transcripts_with_5utr_trimming: u32,
    pub transcripts_with_3utr_trimming: u32,
    pub novel_genes_detected: u32,
}

impl RefinementSummary {
    fn new() -> Self {
        Self::default()
    }

    fn merge(&mut self, other: RefinementSummary) {
        self.genes_processed += other.genes_processed;
        self.genes_failed += other.genes_failed;
        self.transcripts_with_structure_changes += other.transcripts_with_structure_changes;
        self.transcripts_with_5utr_extension += other.transcripts_with_5utr_extension;
        self.transcripts_with_3utr_extension += other.transcripts_with_3utr_extension;
        self.transcripts_with_5utr_trimming += other.transcripts_with_5utr_trimming;
        self.transcripts_with_3utr_trimming += other.transcripts_with_3utr_trimming;
        self.novel_genes_detected += other.novel_genes_detected;
    }
}

impl std::fmt::Display for RefinementSummary {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Genes processed: {}, Failed: {}, Structure changes: {}, 5'UTR extensions: {}, 3'UTR extensions: {}, 5'UTR trims: {}, 3'UTR trims: {}",
            self.genes_processed,
            self.genes_failed,
            self.transcripts_with_structure_changes,
            self.transcripts_with_5utr_extension,
            self.transcripts_with_3utr_extension,
            self.transcripts_with_5utr_trimming,
            self.transcripts_with_3utr_trimming
        )
    }
}

/// Find the longest complete stopped ORF (`ATG` ... `TAA`/`TAG`/`TGA`, case-insensitive).
/// Returns 0-based half-open coordinates `[start, end)` including the stop codon.
pub(crate) fn find_longest_orf(sequence: &str) -> Option<(usize, usize)> {
    let seq_bytes = sequence.as_bytes();
    let mut longest_orf = None;
    let mut max_length = 0;

    for frame in 0..3 {
        let mut start_pos: Option<usize> = None;

        let mut i = frame;
        while i + 3 <= seq_bytes.len() {
            let codon = [
                seq_bytes[i].to_ascii_uppercase(),
                seq_bytes[i + 1].to_ascii_uppercase(),
                seq_bytes[i + 2].to_ascii_uppercase(),
            ];

            if start_pos.is_none() && &codon == b"ATG" {
                start_pos = Some(i);
            } else if let Some(start) = start_pos {
                if matches!(&codon, b"TAA" | b"TAG" | b"TGA") {
                    let length = (i + 3) - start;
                    if length > max_length {
                        max_length = length;
                        longest_orf = Some((start, i + 3));
                    }
                    start_pos = None;
                }
            }

            i += 3;
        }
    }

    longest_orf
}

/// Compare two sets of CDS regions for equality
fn cds_regions_equal(cds1: &[CdsRegion], cds2: &[CdsRegion]) -> bool {
    if cds1.len() != cds2.len() {
        return false;
    }

    let mut sorted_cds1 = cds1.to_vec();
    let mut sorted_cds2 = cds2.to_vec();
    sorted_cds1.sort_by_key(|cds| cds.start);
    sorted_cds2.sort_by_key(|cds| cds.start);

    sorted_cds1
        .iter()
        .zip(sorted_cds2.iter())
        .all(|(c1, c2)| c1.start == c2.start && c1.end == c2.end)
}

/// Validate canonical paired intron splice-site dinucleotides (`GT-AG`, `GC-AG`, `AT-AC`).
/// `donor_pos` is the 1-based last base of the left exon; `acceptor_pos` is the 1-based first base of the right exon.
pub(crate) fn validate_splice_sites(
    donor_pos: u64,
    acceptor_pos: u64,
    strand: Strand,
    chromosome: &str,
    genome: &Genome,
) -> bool {
    let Some(seq) = genome.sequences.get(chromosome) else {
        return false;
    };
    let genome_seq = &seq.sequence;

    // Require at least a 4-bp intron so donor and acceptor dinucleotides do not overlap.
    if donor_pos == 0 || acceptor_pos < donor_pos.saturating_add(5) {
        return false;
    }

    let left_start = donor_pos as usize; // 0-based index of (donor_pos + 1) = first base of intron
    let right_start = (acceptor_pos - 3) as usize; // 0-based index of (acceptor_pos - 2)

    if left_start + 2 > genome_seq.len() || right_start + 2 > genome_seq.len() {
        return false;
    }

    let left = [
        genome_seq[left_start].to_ascii_uppercase(),
        genome_seq[left_start + 1].to_ascii_uppercase(),
    ];
    let right = [
        genome_seq[right_start].to_ascii_uppercase(),
        genome_seq[right_start + 1].to_ascii_uppercase(),
    ];

    match strand {
        Strand::Forward => matches!(
            (left, right),
            ([b'G', b'T'], [b'A', b'G'])
                | ([b'G', b'C'], [b'A', b'G'])
                | ([b'A', b'T'], [b'A', b'C'])
        ),
        Strand::Reverse => matches!(
            (left, right),
            ([b'C', b'T'], [b'A', b'C'])
                | ([b'C', b'T'], [b'G', b'C'])
                | ([b'G', b'T'], [b'A', b'T'])
        ),
        Strand::Unknown => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::GenomeSequence;

    #[test]
    fn test_transcript_to_genomic_coords_forward_and_reverse_phases() {
        let engine = RefinementEngine::new(RefinementConfig::default());
        // Exons: 10..=14 (5 bp), 25..=33 (9 bp) => total transcript len 14 bp
        let exons = vec![
            Exon {
                id: None,
                start: 10,
                end: 14,
            },
            Exon {
                id: None,
                start: 25,
                end: 33,
            },
        ];

        // Forward ORF [1, 13) => 12 bp: exon1 11..=14 (4 bp, phase 0), exon2 25..=32 (8 bp, phase 2)
        let fwd = engine
            .transcript_to_genomic_coords(1, 13, &exons, Strand::Forward)
            .unwrap();
        assert_eq!(fwd.len(), 2);
        assert_eq!((fwd[0].start, fwd[0].end, fwd[0].phase), (11, 14, Some(0)));
        assert_eq!((fwd[1].start, fwd[1].end, fwd[1].phase), (25, 32, Some(2)));

        // Reverse ORF [2, 14) => 12 bp in reverse transcript order:
        // exon2 (25..=33, len 9) -> positions 0..9 -> ORF takes 2..9 => genomic 25..=31 (7 bp, phase 0)
        // exon1 (10..=14, len 5) -> positions 9..14 -> ORF takes 9..14 => genomic 10..=14 (5 bp, phase 2)
        // Returned in ascending genomic order: [exon1, exon2]
        let rev = engine
            .transcript_to_genomic_coords(2, 14, &exons, Strand::Reverse)
            .unwrap();
        assert_eq!(rev.len(), 2);
        assert_eq!((rev[0].start, rev[0].end, rev[0].phase), (10, 14, Some(2)));
        assert_eq!((rev[1].start, rev[1].end, rev[1].phase), (25, 31, Some(0)));
    }

    #[test]
    fn test_find_longest_orf_case_insensitive_and_requires_stop() {
        // Lowercase complete stopped ORF (9 bp) vs longer unstopped trailing ATG (15 bp)
        let seq = "ccatgggttaacccatggaaacccggg";
        assert_eq!(find_longest_orf(seq), Some((2, 11)));
        // Unstopped sequence returns None
        assert_eq!(find_longest_orf("atggcagaaggg"), None);
    }

    #[test]
    fn test_validate_splice_sites_canonical_pairs_both_strands() {
        let mut seq = vec![b'a'; 50];
        // Intron 11..=20 (donor_pos = 10, acceptor_pos = 21)
        seq[10..12].copy_from_slice(b"gt");
        seq[18..20].copy_from_slice(b"ag");
        let mut genome = Genome::new();
        genome.add_sequence(GenomeSequence {
            id: "chr1".to_string(),
            description: None,
            sequence: seq.clone(),
        });
        assert!(validate_splice_sites(
            10,
            21,
            Strand::Forward,
            "chr1",
            &genome
        ));
        assert!(!validate_splice_sites(
            10,
            21,
            Strand::Reverse,
            "chr1",
            &genome
        ));

        // Invalid mixed pair GT-AC must be rejected
        seq[18..20].copy_from_slice(b"ac");
        genome.sequences.get_mut("chr1").unwrap().sequence = seq.clone();
        assert!(!validate_splice_sites(
            10,
            21,
            Strand::Forward,
            "chr1",
            &genome
        ));

        // Reverse canonical CT-AC (RC of GT-AG)
        seq[10..12].copy_from_slice(b"ct");
        seq[18..20].copy_from_slice(b"ac");
        genome.sequences.get_mut("chr1").unwrap().sequence = seq;
        assert!(validate_splice_sites(
            10,
            21,
            Strand::Reverse,
            "chr1",
            &genome
        ));
        assert!(!validate_splice_sites(
            10,
            21,
            Strand::Forward,
            "chr1",
            &genome
        ));
    }
}

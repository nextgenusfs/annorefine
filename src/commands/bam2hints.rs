//! Command-line interface for bam2hints functionality

use annorefine::bam::is_valid_primary_record;
use annorefine::bam2hints::Bam2HintsConverter;
use annorefine::hints_output::{utils::remove_redundant_hints, HintsWriter};
use annorefine::logging::init_logger;
use annorefine::types::{Bam2HintsConfig, LibraryType, StrandBias};
use anyhow::Context;
use clap::Parser;
use log::{debug, info, warn};
use rayon::prelude::*;
use rust_htslib::bam::Read;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;

/// Convert BAM alignments to Augustus hints
#[derive(Parser, Debug)]
#[command(name = "bam2hints")]
#[command(about = "Convert mRNA-to-genome alignments in BAM format into hints file in GFF format")]
pub struct Bam2HintsCommand {
    /// Input BAM file (must be sorted by target sequence names and coordinates)
    #[arg(short = 'i', long = "bam", value_name = "FILE", required = true)]
    pub input: PathBuf,

    /// Output GFF hints file
    #[arg(short = 'o', long = "output", value_name = "FILE", required = true)]
    pub output: PathBuf,

    /// Priority of hint group
    #[arg(short = 'p', long = "priority", default_value = "4")]
    pub priority: u32,

    /// Gaps at most this length are simply closed
    #[arg(short = 'g', long = "maxgaplen", default_value = "14")]
    pub max_gap_len: u32,

    /// Alignments with gaps shorter than this and longer than maxgaplen are discarded
    #[arg(short = 'm', long = "minintronlen", default_value = "32")]
    pub min_intron_len: u32,

    /// Alignments with longer gaps are discarded
    #[arg(short = 'M', long = "maxintronlen", default_value = "350000")]
    pub max_intron_len: u32,

    /// Minimum length of a 'dangling' exon
    #[arg(short = 'b', long = "MinEndBlockLen", default_value = "8")]
    pub min_end_block_len: u32,

    /// Maximum length of gap in query (cDNA) sequence
    #[arg(short = 'q', long = "maxQgaplen", default_value = "5")]
    pub max_query_gap_len: u32,

    /// Compute exonpart, exon and splice site hints in addition to intron hints
    #[arg(short = 'x', long = "exonhints")]
    pub exon_hints: bool,

    /// This many bp are cut off of each exonpart hint at end of alignment
    #[arg(short = 'e', long = "ep_cutoff", default_value = "10")]
    pub exonpart_cutoff: u32,

    /// Source identifier
    #[arg(short = 's', long = "source", default_value = "E")]
    pub source: String,

    /// Only retrieve intron hints
    #[arg(short = 'I', long = "intronsonly")]
    pub introns_only: bool,

    /// Do not summarize multiple identical intron hints to a single one
    #[arg(short = 'n', long = "nomult")]
    pub no_multiplicity: bool,

    /// Only keep the strongest hint for a region
    #[arg(short = 'r', long = "remove_redundant")]
    pub remove_redundant: bool,

    /// Maximal number of hints at a given position (0: filtering deactivated)
    #[arg(short = 'C', long = "maxcoverage", default_value = "0")]
    pub max_coverage: u32,

    /// Force splice site (dss, ass) hints even when introns-only (default: auto-enabled when not introns-only)
    #[arg(short = 'S', long = "ssOn")]
    pub splice_sites_on: bool,

    /// Include splice sites hints from the ends of a truncated alignment
    #[arg(short = 'T', long = "trunkSS")]
    pub truncated_splice_sites: bool,

    /// Fill this number in the score column
    #[arg(short = 'v', long = "score", default_value = "0.0")]
    pub score: f64,

    /// Alignments that span more than this are ignored
    #[arg(short = 'G', long = "maxgenelen", default_value = "400000")]
    pub max_gene_len: u32,

    /// Minimum mapping quality (MAPQ) to accept an alignment (0 = no filtering)
    #[arg(short = 'Q', long = "min-mapq", default_value = "0")]
    pub min_mapping_quality: u8,

    /// Filter out multi-mapping reads (reads with NH tag > 1)
    #[arg(short = 'F', long = "filter-multimappers")]
    pub filter_multimappers: bool,

    /// Number of threads to use for parallel processing
    #[arg(short = 't', long = "threads")]
    pub threads: Option<usize>,

    /// Library strandedness specification (FR, RF, UU, F, R, U)
    #[arg(long = "stranded", value_name = "TYPE", required = true)]
    pub stranded: String,

    /// Enable verbose output
    #[arg(long = "verbose")]
    pub verbose: bool,
}

impl Bam2HintsCommand {
    /// Execute the bam2hints command
    pub fn run(&self) -> anyhow::Result<()> {
        init_logger(self.verbose, None)?;

        info!(
            "Starting annorefine bam2hints v{}",
            env!("CARGO_PKG_VERSION")
        );
        info!("Input BAM: {}", self.input.display());
        info!("Output GFF: {}", self.output.display());

        let num_threads = self.threads.unwrap_or(1);
        if num_threads > 1 {
            rayon::ThreadPoolBuilder::new()
                .num_threads(num_threads)
                .build_global()
                .with_context(|| format!("Failed to set thread count: {}", num_threads))?;
            info!("Using {} threads for parallel processing", num_threads);
        } else {
            info!("Using 1 thread (single-threaded mode)");
        }

        self.validate_parameters()?;

        let (library_type, strand_bias) = match self.stranded.to_uppercase().as_str() {
            "FR" => (LibraryType::PairedFR, StrandBias::ForwardStranded),
            "RF" => (LibraryType::PairedRF, StrandBias::ReverseStranded),
            "UU" => (LibraryType::PairedUnstranded, StrandBias::Unstranded),
            "F" => (LibraryType::SingleForward, StrandBias::ForwardStranded),
            "R" => (LibraryType::SingleReverse, StrandBias::ReverseStranded),
            "U" => (LibraryType::SingleUnstranded, StrandBias::Unstranded),
            _ => {
                return Err(anyhow::anyhow!(
                    "Invalid stranded type '{}'. Valid options: FR, RF, UU, F, R, U",
                    self.stranded
                ));
            }
        };
        info!("Using specified library type: {}", library_type);
        info!("Library strandedness determined: {}", strand_bias);

        let config = self.create_config(library_type, strand_bias);
        debug!("Configuration: {:?}", config);

        let output: Box<dyn Write> =
            Box::new(BufWriter::new(File::create(&self.output).with_context(
                || format!("Failed to create output file: {}", self.output.display()),
            )?));

        if num_threads > 1 {
            info!("Processing BAM file with {} threads", num_threads);
            self.process_bam_file_parallel(output, config)?;
        } else {
            info!("Processing BAM file in single-threaded mode");
            self.process_bam_file_single_threaded(output, config)?;
        }

        info!("BAM to hints conversion completed successfully");
        info!("Output written to: {}", self.output.display());
        Ok(())
    }

    /// Validate command-line parameters
    fn validate_parameters(&self) -> anyhow::Result<()> {
        if self.exon_hints && self.introns_only {
            return Err(anyhow::anyhow!(
                "Cannot specify both --exonhints and --intronsonly"
            ));
        }

        if self.max_gap_len >= self.min_intron_len {
            return Err(anyhow::anyhow!(
                "maxgaplen ({}) must be less than minintronlen ({})",
                self.max_gap_len,
                self.min_intron_len
            ));
        }

        if self.min_intron_len > self.max_intron_len {
            return Err(anyhow::anyhow!(
                "minintronlen ({}) must be less than or equal to maxintronlen ({})",
                self.min_intron_len,
                self.max_intron_len
            ));
        }

        Ok(())
    }

    /// Create configuration from command-line arguments
    fn create_config(&self, library_type: LibraryType, strand_bias: StrandBias) -> Bam2HintsConfig {
        let introns_only = self.introns_only && !self.exon_hints;
        Bam2HintsConfig {
            priority: self.priority,
            max_gap_len: self.max_gap_len,
            min_intron_len: self.min_intron_len,
            max_intron_len: self.max_intron_len,
            min_end_block_len: self.min_end_block_len,
            max_query_gap_len: self.max_query_gap_len,
            exonpart_cutoff: self.exonpart_cutoff,
            source: self.source.clone(),
            introns_only,
            no_multiplicity: self.no_multiplicity,
            remove_redundant: self.remove_redundant,
            max_coverage: self.max_coverage,
            min_mapping_quality: self.min_mapping_quality,
            filter_multimappers: self.filter_multimappers,
            splice_sites_on: self.splice_sites_on || self.exon_hints || !introns_only,
            truncated_splice_sites: self.truncated_splice_sites,
            score: self.score,
            max_gene_len: self.max_gene_len,
            library_type,
            strand_bias,
            contig_map: std::collections::HashMap::new(),
        }
    }

    /// Process the BAM file in parallel by streaming each chromosome directly
    fn process_bam_file_parallel(
        &self,
        output: Box<dyn Write>,
        config: Bam2HintsConfig,
    ) -> anyhow::Result<()> {
        let header_reader =
            rust_htslib::bam::IndexedReader::from_path(&self.input).with_context(|| {
                format!("Failed to open indexed BAM file: {}", self.input.display())
            })?;
        let chromosomes: Vec<String> = header_reader
            .header()
            .target_names()
            .iter()
            .map(|name| String::from_utf8_lossy(name).to_string())
            .collect();
        drop(header_reader);

        let mut hints_writer = HintsWriter::new(output);
        let input_name = self.input.display().to_string();
        let config_summary = format!(
            "priority={}, source={}, introns_only={}, max_coverage={}",
            config.priority, config.source, config.introns_only, config.max_coverage
        );
        hints_writer.write_header(&input_name, &config_summary)?;

        let chromosome_results: anyhow::Result<Vec<_>> = chromosomes
            .par_iter()
            .map(|chromosome| self.process_chromosome_parallel(chromosome, &config))
            .collect();

        let mut all_hints = Vec::new();
        let mut total_processed = 0u64;
        let mut total_with_hints = 0u64;

        for (hints, processed, with_hints) in chromosome_results? {
            all_hints.extend(hints);
            total_processed += processed;
            total_with_hints += with_hints;
        }

        if config.remove_redundant {
            all_hints = remove_redundant_hints(all_hints);
        }

        info!(
            "Processed {} alignments total ({} generated hints, {} output hints before coverage filter)",
            total_processed,
            total_with_hints,
            all_hints.len()
        );

        if config.max_coverage > 0 {
            hints_writer.write_hints_with_coverage_filter_ordered(
                all_hints,
                config.max_coverage,
                &chromosomes,
            )?;
        } else {
            hints_writer.write_hints_sorted_by_chromosome_order(all_hints, &chromosomes)?;
        }
        hints_writer.flush()?;

        Ok(())
    }

    /// Stream a single chromosome directly from an indexed BAM without buffering all alignments
    fn process_chromosome_parallel(
        &self,
        chromosome: &str,
        config: &Bam2HintsConfig,
    ) -> anyhow::Result<(Vec<annorefine::types::AugustusHint>, u64, u64)> {
        let mut reader = rust_htslib::bam::IndexedReader::from_path(&self.input)
            .with_context(|| format!("Failed to open BAM file for chromosome {}", chromosome))?;
        let header = reader.header().clone();
        let tid = header
            .tid(chromosome.as_bytes())
            .with_context(|| format!("Chromosome '{}' not found in BAM header", chromosome))?;
        reader
            .fetch(tid)
            .with_context(|| format!("Failed to fetch chromosome {}", chromosome))?;

        let mut converter = Bam2HintsConverter::new(config.clone());
        let mut processed_count = 0u64;
        let mut hints_count = 0u64;

        let mut record = rust_htslib::bam::Record::new();
        while let Some(result) = reader.read(&mut record) {
            result.with_context(|| "Failed to read BAM record")?;
            if !is_valid_primary_record(&record) {
                continue;
            }
            processed_count += 1;

            match converter.process_bam_record(&record, &header, Some(chromosome)) {
                Ok(true) => hints_count += 1,
                Ok(false) => {}
                Err(e) => warn!("Failed to process alignment on {}: {}", chromosome, e),
            }
        }

        let hints = converter.get_hints();
        debug!(
            "Generated {} hints from chromosome {}",
            hints.len(),
            chromosome
        );

        Ok((hints, processed_count, hints_count))
    }

    /// Process the BAM file in single-threaded mode with a single BAM open (no `.bai` required)
    fn process_bam_file_single_threaded(
        &self,
        output: Box<dyn Write>,
        config: Bam2HintsConfig,
    ) -> anyhow::Result<()> {
        let mut converter = Bam2HintsConverter::new(config.clone());

        let mut reader = rust_htslib::bam::Reader::from_path(&self.input)
            .with_context(|| format!("Failed to open BAM file: {}", self.input.display()))?;
        let header = reader.header().clone();
        let chromosomes: Vec<String> = header
            .target_names()
            .iter()
            .map(|name| String::from_utf8_lossy(name).to_string())
            .collect();

        let mut processed_count = 0u64;
        let mut hints_count = 0u64;

        let mut record = rust_htslib::bam::Record::new();
        while let Some(result) = reader.read(&mut record) {
            result.with_context(|| "Failed to read BAM record")?;
            if !is_valid_primary_record(&record) {
                continue;
            }

            processed_count += 1;
            if processed_count.is_multiple_of(100_000) {
                info!("Processed {} alignments so far...", processed_count);
            }

            if let Ok(true) = converter.process_bam_record(&record, &header, None) {
                hints_count += 1;
            }
        }

        info!(
            "Processed {} alignments, {} generated hints",
            processed_count, hints_count
        );

        let mut hints = converter.get_hints();
        if config.remove_redundant {
            hints = remove_redundant_hints(hints);
        }
        info!("Total hints generated: {}", hints.len());

        let mut hints_writer = HintsWriter::new(output);
        let config_summary = format!(
            "priority={}, source={}, introns_only={}, max_coverage={}",
            config.priority, config.source, config.introns_only, config.max_coverage
        );
        hints_writer
            .write_header(self.input.to_string_lossy().as_ref(), &config_summary)
            .with_context(|| "Failed to write hints header")?;

        if config.max_coverage > 0 {
            hints_writer
                .write_hints_with_coverage_filter_ordered(hints, config.max_coverage, &chromosomes)
                .with_context(|| "Failed to write hints with coverage filter")?;
        } else {
            hints_writer
                .write_hints_sorted_by_chromosome_order(hints, &chromosomes)
                .with_context(|| "Failed to write hints")?;
        }
        hints_writer.flush()?;

        Ok(())
    }
}

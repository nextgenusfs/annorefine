use anyhow::Result;
use clap::Parser;
use log::{info, warn};
use std::collections::HashMap;
use std::path::PathBuf;

use annorefine::{
    bam::{get_alignment_stats_with_gene_models, library_type_from_strand_bias},
    fasta::FastaContigIndex,
    gff3::parse_gff3_file,
    logging::init_logger,
    novel_genes::detect_novel_genes_from_fasta,
    output::{validate_gene_models, Gff3Writer},
    types::{AnnoRefineError, LibraryType, RefinementConfig},
};

/// Predict de novo gene models from RNA-seq alignments
#[derive(Parser)]
pub struct DenovoCommand {
    /// Input FASTA file containing genome sequences
    #[arg(short = 'f', long = "fasta", value_name = "FILE")]
    fasta_file: PathBuf,

    /// Input BAM file containing sorted and indexed RNA-seq alignments
    #[arg(short = 'b', long = "bam", value_name = "FILE")]
    bam_file: PathBuf,

    /// Output GFF3 file for predicted de novo gene models
    #[arg(short = 'o', long = "output", value_name = "FILE")]
    output_file: PathBuf,

    /// Optional GFF3 file of existing annotations (excluded from de novo predictions and used for --stranded auto)
    #[arg(short = 'g', long = "gff3", value_name = "FILE")]
    gff3_file: Option<PathBuf>,

    /// Library strandedness specification (auto, F, R, U, RF, FR, UU)
    #[arg(long = "stranded", value_name = "TYPE", default_value = "auto")]
    stranded: String,

    /// Minimum coverage for exon/UTR island boundaries
    #[arg(long = "min-coverage", default_value = "5")]
    min_coverage: u32,

    /// Minimum median exonic coverage for predicted novel genes
    #[arg(long = "min-novel-coverage", default_value = "10")]
    min_novel_coverage: u32,

    /// Minimum spliced transcript length for novel genes (bp)
    #[arg(long = "min-novel-length", default_value = "300")]
    min_novel_length: u32,

    /// Minimum exon length (bp)
    #[arg(long = "min-exon-length", default_value = "50")]
    min_exon_length: u32,

    /// Minimum number of supporting reads for splice junctions
    #[arg(long = "min-splice-support", default_value = "3")]
    min_splice_support: u32,

    /// Skip canonical splice site validation
    #[arg(long = "no-splice-validation")]
    no_splice_validation: bool,

    /// Strand bias threshold for detecting stranded RNA-seq (0.5-1.0)
    #[arg(
        long = "strand-bias-threshold",
        value_name = "THRESHOLD",
        default_value = "0.65"
    )]
    strand_bias_threshold: f64,

    /// Maximum reads to sample for strand detection
    #[arg(
        long = "max-reads-strand-detection",
        value_name = "N",
        default_value = "10000"
    )]
    max_reads_strand_detection: u32,

    /// Number of threads to use for parallel processing
    #[arg(short = 't', long = "threads")]
    threads: Option<usize>,

    /// Verbose output (shows warnings and debug info)
    #[arg(short = 'v', long = "verbose")]
    verbose: bool,
}

impl DenovoCommand {
    pub fn run(self) -> Result<()> {
        init_logger(self.verbose, None)?;

        info!("Starting annorefine denovo v{}", env!("CARGO_PKG_VERSION"));
        info!("Input FASTA: {}", self.fasta_file.display());
        info!("Input BAM: {}", self.bam_file.display());
        if let Some(gff3) = &self.gff3_file {
            info!("Exclusion GFF3: {}", gff3.display());
        }
        info!("Output GFF3: {}", self.output_file.display());

        if let Some(threads) = self.threads {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build_global()
                .map_err(|e| {
                    AnnoRefineError::InvalidInput(format!("Failed to set thread count: {}", e))
                })?;
            info!("Using {} threads for parallel processing", threads);
        } else {
            info!(
                "Using {} threads for parallel processing (auto-detected)",
                rayon::current_num_threads()
            );
        }

        for file in [&self.fasta_file, &self.bam_file] {
            if !file.exists() {
                return Err(AnnoRefineError::InvalidInput(format!(
                    "File not found: {}",
                    file.display()
                ))
                .into());
            }
        }
        if let Some(gff3) = &self.gff3_file {
            if !gff3.exists() {
                return Err(AnnoRefineError::InvalidInput(format!(
                    "File not found: {}",
                    gff3.display()
                ))
                .into());
            }
        }

        let fasta_index = FastaContigIndex::from_path(&self.fasta_file)?;
        info!("Loaded genome: {}", fasta_index.stats);

        let existing_genes = if let Some(gff3) = &self.gff3_file {
            let genes = parse_gff3_file(gff3)?;
            info!("Loaded {} existing gene models for exclusion", genes.len());
            genes
        } else {
            Vec::new()
        };

        let library_type: LibraryType = self.stranded.parse().map_err(|e| {
            AnnoRefineError::InvalidInput(format!("Invalid --stranded option: {}", e))
        })?;

        let final_library_type = if library_type == LibraryType::Auto {
            if !existing_genes.is_empty() {
                info!("Auto-detecting library type using provided GFF3 gene models");
                let stats = get_alignment_stats_with_gene_models(
                    &self.bam_file,
                    &existing_genes,
                    self.strand_bias_threshold,
                    self.max_reads_strand_detection,
                )?;
                let detected = library_type_from_strand_bias(stats.strand_bias);
                info!("Auto-detected library type: {}", detected);
                detected
            } else {
                warn!(
                    "No --gff3 provided for --stranded auto detection; defaulting to unstranded (UU). Pass --stranded RF/FR/F/R for stranded libraries."
                );
                LibraryType::PairedUnstranded
            }
        } else {
            info!("Using specified library type: {}", library_type);
            library_type
        };

        let config = RefinementConfig {
            min_coverage: self.min_coverage,
            min_splice_support: self.min_splice_support,
            max_utr_extension: 0,
            enable_novel_gene_detection: true,
            min_novel_gene_coverage: self.min_novel_coverage,
            min_novel_gene_length: self.min_novel_length as u64,
            min_exon_length: self.min_exon_length as u64,
            validate_splice_sites: !self.no_splice_validation,
            strand_bias_threshold: self.strand_bias_threshold,
            max_reads_for_strand_detection: self.max_reads_strand_detection,
            library_type: final_library_type,
        };

        let contig_map = HashMap::new();
        let novel_genes = detect_novel_genes_from_fasta(
            &config,
            &contig_map,
            &existing_genes,
            &self.bam_file,
            &fasta_index,
            final_library_type,
        )?;

        let multi_exon = novel_genes
            .iter()
            .filter(|g| g.transcripts.first().is_some_and(|t| t.exons.len() > 1))
            .count();
        let single_exon = novel_genes.len().saturating_sub(multi_exon);

        validate_gene_models(&novel_genes)?;
        let mut writer = Gff3Writer::new(&self.output_file)?;
        writer.write_gene_models(&novel_genes)?;

        info!(
            "Predicted {} de novo gene models ({} multi-exon, {} single-exon) -> {}",
            novel_genes.len(),
            multi_exon,
            single_exon,
            self.output_file.display()
        );
        Ok(())
    }
}

//! Python bindings for AnnoRefine using PyO3
#![allow(clippy::useless_conversion)]

#[cfg(feature = "python")]
use pyo3::prelude::*;
#[cfg(feature = "python")]
use pyo3::types::PyDict;
#[cfg(feature = "python")]
use rayon::prelude::*;
#[cfg(feature = "python")]
use rust_htslib::bam::Read;

#[cfg(feature = "python")]
use crate::{
    bam::{
        get_alignment_stats_with_gene_models_mapped, library_type_from_strand_bias,
        strand_bias_from_library_type,
    },
    bam2hints::Bam2HintsConverter,
    gff3::parse_gff3_file,
    hints_output::{utils::remove_redundant_hints, HintsWriter},
    novel_genes::detect_novel_genes_from_fasta,
    output::{validate_gene_models, Gff3Writer},
    refinement::RefinementEngine,
    types::{AugustusHint, Bam2HintsConfig, LibraryType, RefinementConfig, StrandBias},
};

/// Python wrapper for RefinementConfig
#[cfg(feature = "python")]
#[pyclass]
#[derive(Clone)]
pub struct PyRefinementConfig {
    #[pyo3(get, set)]
    pub min_coverage: u32,
    #[pyo3(get, set)]
    pub min_splice_support: u32,
    #[pyo3(get, set)]
    pub max_utr_extension: u32,
    #[pyo3(get, set)]
    pub enable_novel_gene_detection: bool,
    #[pyo3(get, set)]
    pub min_novel_gene_coverage: u32,
    #[pyo3(get, set)]
    pub min_novel_gene_length: u64,
    #[pyo3(get, set)]
    pub min_exon_length: u64,
    #[pyo3(get, set)]
    pub validate_splice_sites: bool,
    #[pyo3(get, set)]
    pub strand_bias_threshold: f64,
    #[pyo3(get, set)]
    pub max_reads_for_strand_detection: u32,
    #[pyo3(get, set)]
    pub library_type: String,
    #[pyo3(get, set)]
    pub long_reads: bool,
}

#[cfg(feature = "python")]
#[pymethods]
impl PyRefinementConfig {
    #[new]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (
        min_coverage = 5,
        min_splice_support = 3,
        max_utr_extension = 1000,
        enable_novel_gene_detection = false,
        min_novel_gene_coverage = 10,
        min_novel_gene_length = 300,
        min_exon_length = 50,
        validate_splice_sites = true,
        strand_bias_threshold = 0.65,
        max_reads_for_strand_detection = 10000,
        library_type = "auto".to_string(),
        long_reads = false
    ))]
    pub fn new(
        min_coverage: u32,
        min_splice_support: u32,
        max_utr_extension: u32,
        enable_novel_gene_detection: bool,
        min_novel_gene_coverage: u32,
        min_novel_gene_length: u64,
        min_exon_length: u64,
        validate_splice_sites: bool,
        strand_bias_threshold: f64,
        max_reads_for_strand_detection: u32,
        library_type: String,
        long_reads: bool,
    ) -> Self {
        Self {
            min_coverage,
            min_splice_support,
            max_utr_extension,
            enable_novel_gene_detection,
            min_novel_gene_coverage,
            min_novel_gene_length,
            min_exon_length,
            validate_splice_sites,
            strand_bias_threshold,
            max_reads_for_strand_detection,
            library_type,
            long_reads,
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "RefinementConfig(min_coverage={}, min_splice_support={}, max_utr_extension={}, enable_novel_gene_detection={}, min_novel_gene_coverage={}, min_novel_gene_length={}, min_exon_length={}, validate_splice_sites={}, strand_bias_threshold={}, max_reads_for_strand_detection={}, long_reads={})",
            self.min_coverage,
            self.min_splice_support,
            self.max_utr_extension,
            self.enable_novel_gene_detection,
            self.min_novel_gene_coverage,
            self.min_novel_gene_length,
            self.min_exon_length,
            self.validate_splice_sites,
            self.strand_bias_threshold,
            self.max_reads_for_strand_detection,
            self.long_reads
        )
    }
}

#[cfg(feature = "python")]
fn try_build_refinement_config(py_config: PyRefinementConfig) -> PyResult<RefinementConfig> {
    let library_type: LibraryType = py_config.library_type.parse().map_err(|_| {
        PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
            "Invalid library_type '{}'. Valid options: auto, F, R, U, RF, FR, UU",
            py_config.library_type
        ))
    })?;

    Ok(RefinementConfig {
        min_coverage: py_config.min_coverage,
        min_splice_support: py_config.min_splice_support,
        max_utr_extension: py_config.max_utr_extension,
        enable_novel_gene_detection: py_config.enable_novel_gene_detection,
        min_novel_gene_coverage: py_config.min_novel_gene_coverage,
        min_novel_gene_length: py_config.min_novel_gene_length,
        min_exon_length: py_config.min_exon_length,
        validate_splice_sites: py_config.validate_splice_sites,
        strand_bias_threshold: py_config.strand_bias_threshold,
        max_reads_for_strand_detection: py_config.max_reads_for_strand_detection,
        library_type,
        long_reads: py_config.long_reads,
    })
}

/// Python wrapper for Bam2HintsConfig
#[cfg(feature = "python")]
#[pyclass]
#[derive(Clone)]
pub struct PyBam2HintsConfig {
    #[pyo3(get, set)]
    pub priority: u32,
    #[pyo3(get, set)]
    pub max_gap_len: u32,
    #[pyo3(get, set)]
    pub min_intron_len: u32,
    #[pyo3(get, set)]
    pub max_intron_len: u32,
    #[pyo3(get, set)]
    pub min_end_block_len: u32,
    #[pyo3(get, set)]
    pub max_query_gap_len: u32,
    #[pyo3(get, set)]
    pub exonpart_cutoff: u32,
    #[pyo3(get, set)]
    pub source: String,
    #[pyo3(get, set)]
    pub introns_only: bool,
    #[pyo3(get, set)]
    pub no_multiplicity: bool,
    #[pyo3(get, set)]
    pub remove_redundant: bool,
    #[pyo3(get, set)]
    pub max_coverage: u32,
    #[pyo3(get, set)]
    pub splice_sites_on: bool,
    #[pyo3(get, set)]
    pub truncated_splice_sites: bool,
    #[pyo3(get, set)]
    pub score: f64,
    #[pyo3(get, set)]
    pub max_gene_len: u32,
    #[pyo3(get, set)]
    pub min_mapping_quality: u8,
    #[pyo3(get, set)]
    pub filter_multimappers: bool,
    #[pyo3(get, set)]
    pub library_type: String,
    #[pyo3(get, set)]
    pub contig_map: std::collections::HashMap<String, String>,
}

#[cfg(feature = "python")]
#[pymethods]
impl PyBam2HintsConfig {
    #[new]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (
        library_type,
        priority = 4,
        max_gap_len = 14,
        min_intron_len = 32,
        max_intron_len = 350000,
        min_end_block_len = 8,
        max_query_gap_len = 5,
        exonpart_cutoff = 10,
        source = "E".to_string(),
        introns_only = false,
        no_multiplicity = false,
        remove_redundant = false,
        max_coverage = 0,
        splice_sites_on = false,
        truncated_splice_sites = false,
        score = 0.0,
        max_gene_len = 400000,
        min_mapping_quality = 0,
        filter_multimappers = false,
        contig_map = None
    ))]
    pub fn new(
        library_type: String,
        priority: u32,
        max_gap_len: u32,
        min_intron_len: u32,
        max_intron_len: u32,
        min_end_block_len: u32,
        max_query_gap_len: u32,
        exonpart_cutoff: u32,
        source: String,
        introns_only: bool,
        no_multiplicity: bool,
        remove_redundant: bool,
        max_coverage: u32,
        splice_sites_on: bool,
        truncated_splice_sites: bool,
        score: f64,
        max_gene_len: u32,
        min_mapping_quality: u8,
        filter_multimappers: bool,
        contig_map: Option<std::collections::HashMap<String, String>>,
    ) -> Self {
        Self {
            priority,
            max_gap_len,
            min_intron_len,
            max_intron_len,
            min_end_block_len,
            max_query_gap_len,
            exonpart_cutoff,
            source,
            introns_only,
            no_multiplicity,
            remove_redundant,
            max_coverage,
            splice_sites_on,
            truncated_splice_sites,
            score,
            max_gene_len,
            min_mapping_quality,
            filter_multimappers,
            library_type,
            contig_map: contig_map.unwrap_or_default(),
        }
    }

    fn __repr__(&self) -> String {
        format!(
            "Bam2HintsConfig(priority={}, max_gap_len={}, min_intron_len={}, max_intron_len={}, source='{}', introns_only={}, splice_sites_on={}, max_coverage={})",
            self.priority,
            self.max_gap_len,
            self.min_intron_len,
            self.max_intron_len,
            self.source,
            self.introns_only,
            self.splice_sites_on,
            self.max_coverage
        )
    }
}

#[cfg(feature = "python")]
fn parse_bam2hints_library_type(raw: &str) -> PyResult<(LibraryType, StrandBias)> {
    let library_type = match raw.to_uppercase().as_str() {
        "FR" => LibraryType::PairedFR,
        "RF" => LibraryType::PairedRF,
        "UU" => LibraryType::PairedUnstranded,
        "F" => LibraryType::SingleForward,
        "R" => LibraryType::SingleReverse,
        "U" => LibraryType::SingleUnstranded,
        _ => {
            return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
                "Invalid library_type '{}'. Valid options: FR, RF, UU, F, R, U",
                raw
            )));
        }
    };

    let strand_bias = strand_bias_from_library_type(library_type);
    Ok((library_type, strand_bias))
}

#[cfg(feature = "python")]
fn try_build_bam2hints_config(py_config: PyBam2HintsConfig) -> PyResult<Bam2HintsConfig> {
    let (library_type, strand_bias) = parse_bam2hints_library_type(&py_config.library_type)?;

    Ok(Bam2HintsConfig {
        priority: py_config.priority,
        max_gap_len: py_config.max_gap_len,
        min_intron_len: py_config.min_intron_len,
        max_intron_len: py_config.max_intron_len,
        min_end_block_len: py_config.min_end_block_len,
        max_query_gap_len: py_config.max_query_gap_len,
        exonpart_cutoff: py_config.exonpart_cutoff,
        source: py_config.source,
        introns_only: py_config.introns_only,
        no_multiplicity: py_config.no_multiplicity,
        remove_redundant: py_config.remove_redundant,
        max_coverage: py_config.max_coverage,
        splice_sites_on: py_config.splice_sites_on,
        truncated_splice_sites: py_config.truncated_splice_sites,
        score: py_config.score,
        max_gene_len: py_config.max_gene_len,
        min_mapping_quality: py_config.min_mapping_quality,
        filter_multimappers: py_config.filter_multimappers,
        library_type,
        strand_bias,
        contig_map: py_config.contig_map,
    })
}

/// Python wrapper for gene model information
#[cfg(feature = "python")]
#[pyclass]
#[derive(Clone)]
pub struct PyGeneModel {
    #[pyo3(get)]
    pub id: String,
    #[pyo3(get)]
    pub chromosome: String,
    #[pyo3(get)]
    pub start: u64,
    #[pyo3(get)]
    pub end: u64,
    #[pyo3(get)]
    pub strand: String,
    #[pyo3(get)]
    pub has_structural_changes: bool,
    #[pyo3(get)]
    pub transcript_count: usize,
}

#[cfg(feature = "python")]
#[pymethods]
impl PyGeneModel {
    fn __repr__(&self) -> String {
        format!(
            "GeneModel(id='{}', chromosome='{}', start={}, end={}, strand='{}', has_structural_changes={}, transcript_count={})",
            self.id, self.chromosome, self.start, self.end, self.strand, self.has_structural_changes, self.transcript_count
        )
    }
}

/// Main Python interface for AnnoRefine
#[cfg(feature = "python")]
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (fasta_file, gff3_file, bam_file, output_file, config = None, threads = None, contig_map = None))]
pub fn refine_annotations<'py>(
    py: Python<'py>,
    fasta_file: &str,
    gff3_file: &str,
    bam_file: &str,
    output_file: &str,
    config: Option<PyRefinementConfig>,
    threads: Option<usize>,
    contig_map: Option<std::collections::HashMap<String, String>>,
) -> PyResult<Bound<'py, PyDict>> {
    let rust_config = try_build_refinement_config(config.unwrap_or_else(|| {
        PyRefinementConfig::new(
            5,
            3,
            1000,
            false,
            10,
            300,
            50,
            true,
            0.65,
            10000,
            "auto".to_string(),
            false,
        )
    }))?;

    let contig_mapping = contig_map.unwrap_or_default();
    let fasta_path = fasta_file.to_string();
    let gff3_path = gff3_file.to_string();
    let bam_path = bam_file.to_string();
    let out_path = output_file.to_string();

    let (summary, gene_models) = py.allow_threads(
        || -> PyResult<(crate::refinement::RefinementSummary, Vec<crate::types::GeneModel>)> {
            let fasta_index = crate::fasta::FastaContigIndex::from_path(&fasta_path).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to index genome: {:?}",
                    e
                ))
            })?;

            let mut gene_models = parse_gff3_file(&gff3_path).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to parse GFF3: {:?}",
                    e
                ))
            })?;

            // Keep gene.chromosome as the GFF3/FASTA name; only map when querying the BAM.
            let strand_bias = if rust_config.library_type == LibraryType::Auto {
                let stats = get_alignment_stats_with_gene_models_mapped(
                    &bam_path,
                    &gene_models,
                    rust_config.strand_bias_threshold,
                    rust_config.max_reads_for_strand_detection,
                    if contig_mapping.is_empty() {
                        None
                    } else {
                        Some(&contig_mapping)
                    },
                )
                .map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                        "Failed to analyze BAM file: {:?}",
                        e
                    ))
                })?;
                stats.strand_bias
            } else {
                strand_bias_from_library_type(rust_config.library_type)
            };

            let engine = RefinementEngine::with_contig_map(rust_config, contig_mapping);

            let summary = if let Some(num_threads) = threads.filter(|&t| t > 1) {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(num_threads)
                    .build()
                    .map_err(|e| {
                        PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!(
                            "Failed to create thread pool: {}",
                            e
                        ))
                    })?;
                pool.install(|| {
                    engine.refine_gene_models_with_strand_bias_from_fasta(
                        &mut gene_models,
                        std::path::Path::new(&bam_path),
                        &fasta_index,
                        strand_bias,
                    )
                })
            } else {
                engine.refine_gene_models_with_strand_bias_from_fasta(
                    &mut gene_models,
                    std::path::Path::new(&bam_path),
                    &fasta_index,
                    strand_bias,
                )
            }
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!(
                    "Refinement failed: {:?}",
                    e
                ))
            })?;

            validate_gene_models(&gene_models).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!(
                    "Gene model validation failed: {:?}",
                    e
                ))
            })?;

            let mut writer = Gff3Writer::new(&out_path).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to create output file: {:?}",
                    e
                ))
            })?;

            writer.write_gene_models(&gene_models).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to write output: {:?}",
                    e
                ))
            })?;

            Ok((summary, gene_models))
        },
    )?;

    let py_gene_models: Vec<PyGeneModel> = gene_models
        .iter()
        .map(|gene| PyGeneModel {
            id: gene.id.clone(),
            chromosome: gene.chromosome.clone(),
            start: gene.start,
            end: gene.end,
            strand: format!("{:?}", gene.strand),
            has_structural_changes: gene.has_structural_changes,
            transcript_count: gene.transcripts.len(),
        })
        .collect();

    let result = PyDict::new_bound(py);
    result.set_item("genes_processed", summary.genes_processed)?;
    result.set_item("genes_failed", summary.genes_failed)?;
    result.set_item(
        "transcripts_with_structure_changes",
        summary.transcripts_with_structure_changes,
    )?;
    result.set_item(
        "transcripts_with_5utr_extension",
        summary.transcripts_with_5utr_extension,
    )?;
    result.set_item(
        "transcripts_with_3utr_extension",
        summary.transcripts_with_3utr_extension,
    )?;
    result.set_item(
        "transcripts_with_5utr_trimming",
        summary.transcripts_with_5utr_trimming,
    )?;
    result.set_item(
        "transcripts_with_3utr_trimming",
        summary.transcripts_with_3utr_trimming,
    )?;
    result.set_item("novel_genes_detected", summary.novel_genes_detected)?;
    result.set_item("gene_models", py_gene_models.into_py(py))?;
    result.set_item("output_file", output_file)?;

    Ok(result)
}

/// Python interface for standalone de novo gene model prediction
#[cfg(feature = "python")]
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (fasta_file, bam_file, output_file, gff3_file = None, config = None, threads = None, contig_map = None))]
pub fn denovo_predict<'py>(
    py: Python<'py>,
    fasta_file: &str,
    bam_file: &str,
    output_file: &str,
    gff3_file: Option<&str>,
    config: Option<PyRefinementConfig>,
    threads: Option<usize>,
    contig_map: Option<std::collections::HashMap<String, String>>,
) -> PyResult<Bound<'py, PyDict>> {
    let mut rust_config = try_build_refinement_config(config.unwrap_or_else(|| {
        PyRefinementConfig::new(
            5,
            3,
            0,
            true,
            10,
            300,
            50,
            true,
            0.65,
            10000,
            "auto".to_string(),
            false,
        )
    }))?;
    rust_config.enable_novel_gene_detection = true;

    let contig_mapping = contig_map.unwrap_or_default();
    let fasta_path = fasta_file.to_string();
    let bam_path = bam_file.to_string();
    let out_path = output_file.to_string();
    let gff3_path = gff3_file.map(str::to_string);

    let (novel_genes, final_lib) = py.allow_threads(
        || -> PyResult<(Vec<crate::types::GeneModel>, LibraryType)> {
            let fasta_index = crate::fasta::FastaContigIndex::from_path(&fasta_path).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to index genome: {:?}",
                    e
                ))
            })?;

            let existing_genes = if let Some(ref gff_p) = gff3_path {
                parse_gff3_file(gff_p).map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                        "Failed to parse GFF3: {:?}",
                        e
                    ))
                })?
            } else {
                Vec::new()
            };

            let effective_lib = if rust_config.library_type == LibraryType::Auto {
                if !existing_genes.is_empty() {
                    let stats = get_alignment_stats_with_gene_models_mapped(
                        &bam_path,
                        &existing_genes,
                        rust_config.strand_bias_threshold,
                        rust_config.max_reads_for_strand_detection,
                        if contig_mapping.is_empty() {
                            None
                        } else {
                            Some(&contig_mapping)
                        },
                    )
                    .map_err(|e| {
                        PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                            "Failed to analyze BAM file: {:?}",
                            e
                        ))
                    })?;
                    library_type_from_strand_bias(stats.strand_bias)
                } else if rust_config.long_reads {
                    log::info!(
                        "Long-read mode without gff3_file: using per-read ts/XS tags and splice motif orientation"
                    );
                    LibraryType::SingleUnstranded
                } else {
                    log::warn!(
                        "No gff3_file provided for library_type='auto'; defaulting to unstranded (UU)"
                    );
                    LibraryType::PairedUnstranded
                }
            } else {
                rust_config.library_type
            };

            let novel_genes = if let Some(num_threads) = threads.filter(|&t| t > 1) {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(num_threads)
                    .build()
                    .map_err(|e| {
                        PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!(
                            "Failed to create thread pool: {}",
                            e
                        ))
                    })?;
                pool.install(|| {
                    detect_novel_genes_from_fasta(
                        &rust_config,
                        &contig_mapping,
                        &existing_genes,
                        std::path::Path::new(&bam_path),
                        &fasta_index,
                        effective_lib,
                    )
                })
            } else {
                detect_novel_genes_from_fasta(
                    &rust_config,
                    &contig_mapping,
                    &existing_genes,
                    std::path::Path::new(&bam_path),
                    &fasta_index,
                    effective_lib,
                )
            }
            .map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!(
                    "De novo prediction failed: {:?}",
                    e
                ))
            })?;

            validate_gene_models(&novel_genes).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!(
                    "Gene model validation failed: {:?}",
                    e
                ))
            })?;

            let mut writer = Gff3Writer::new(&out_path).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to create output file: {:?}",
                    e
                ))
            })?;
            writer.write_gene_models(&novel_genes).map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                    "Failed to write output: {:?}",
                    e
                ))
            })?;

            Ok((novel_genes, effective_lib))
        },
    )?;

    let multi_exon = novel_genes
        .iter()
        .filter(|g| g.transcripts.first().is_some_and(|t| t.exons.len() > 1))
        .count();
    let single_exon = novel_genes.len().saturating_sub(multi_exon);

    let lib_code = match final_lib {
        LibraryType::Auto => "auto",
        LibraryType::SingleForward => "F",
        LibraryType::SingleReverse => "R",
        LibraryType::SingleUnstranded => "U",
        LibraryType::PairedRF => "RF",
        LibraryType::PairedFR => "FR",
        LibraryType::PairedUnstranded => "UU",
    };

    let py_gene_models: Vec<PyGeneModel> = novel_genes
        .iter()
        .map(|gene| PyGeneModel {
            id: gene.id.clone(),
            chromosome: gene.chromosome.clone(),
            start: gene.start,
            end: gene.end,
            strand: format!("{:?}", gene.strand),
            has_structural_changes: gene.has_structural_changes,
            transcript_count: gene.transcripts.len(),
        })
        .collect();

    let result = PyDict::new_bound(py);
    result.set_item("novel_genes_detected", novel_genes.len())?;
    result.set_item("multi_exon_genes", multi_exon)?;
    result.set_item("single_exon_genes", single_exon)?;
    result.set_item("library_type", lib_code)?;
    result.set_item("output_file", output_file)?;
    result.set_item("gene_models", py_gene_models.into_py(py))?;

    Ok(result)
}

/// Python interface for bam2hints conversion
#[cfg(feature = "python")]
#[pyfunction]
#[allow(clippy::too_many_arguments)]
#[pyo3(signature = (bam_file, output_file, library_type, config = None, threads = None, contig = None, region = None))]
pub fn bam2hints_convert<'py>(
    py: Python<'py>,
    bam_file: &str,
    output_file: &str,
    library_type: &str,
    config: Option<PyBam2HintsConfig>,
    threads: Option<usize>,
    contig: Option<&str>,
    region: Option<(String, u64, u64)>,
) -> PyResult<Bound<'py, PyDict>> {
    let py_config = config.unwrap_or_else(|| {
        PyBam2HintsConfig::new(
            library_type.to_string(),
            4,
            14,
            32,
            350000,
            8,
            5,
            10,
            "E".to_string(),
            false,
            false,
            false,
            0,
            false,
            false,
            0.0,
            400000,
            0,
            false,
            None,
        )
    });

    // Validate explicit library_type parameter as well as config.library_type
    parse_bam2hints_library_type(library_type)?;
    let rust_config = try_build_bam2hints_config(py_config.clone())?;

    let filter_contig = if let Some(ref r) = region {
        Some(r.0.clone())
    } else {
        contig.map(|s| s.to_string())
    };
    let filter_region = region.clone();
    let bam_path = bam_file.to_string();
    let out_path = output_file.to_string();

    let (processed_count, hints_count, total_hints) = py
        .allow_threads(|| {
            process_bam_for_hints(
                &bam_path,
                &out_path,
                rust_config,
                filter_contig,
                filter_region,
                threads,
            )
        })
        .map_err(|e: anyhow::Error| {
            PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!(
                "BAM processing failed: {:?}",
                e
            ))
        })?;

    let result = PyDict::new_bound(py);
    result.set_item("alignments_processed", processed_count)?;
    result.set_item("alignments_with_hints", hints_count)?;
    result.set_item("total_hints_generated", total_hints)?;
    result.set_item("output_file", output_file)?;
    result.set_item("config", py_config.into_py(py))?;

    Ok(result)
}

/// Get version information
#[cfg(feature = "python")]
#[pyfunction]
pub fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

/// Get the current number of threads used by rayon
#[cfg(feature = "python")]
#[pyfunction]
pub fn current_num_threads() -> usize {
    rayon::current_num_threads()
}

/// Test function that can be interrupted (for testing Ctrl+C handling)
#[cfg(feature = "python")]
#[pyfunction]
pub fn test_interruptible_operation(py: Python, duration_seconds: u64) -> PyResult<String> {
    let start = std::time::Instant::now();
    let duration = std::time::Duration::from_secs(duration_seconds);

    while start.elapsed() < duration {
        py.check_signals()?;
        std::thread::sleep(std::time::Duration::from_millis(100));
    }

    Ok(format!("Completed {} second operation", duration_seconds))
}

#[cfg(feature = "python")]
struct HintRecord {
    seqid: String,
    source: String,
    feature: String,
    start: u64,
    end: u64,
    score: String,
    strand: String,
    frame: String,
    src: String,
    pri: String,
    other_attrs: String,
    mult: u64,
}

#[cfg(feature = "python")]
fn parse_hint_line(line: &str) -> Option<HintRecord> {
    let mut fields = line.split('\t');
    let seqid = fields.next()?;
    let source = fields.next()?;
    let feature = fields.next()?;
    let start_str = fields.next()?;
    let end_str = fields.next()?;
    let score = fields.next()?;
    let strand = fields.next()?;
    let frame = fields.next()?;
    let attrs = fields.next()?;

    let start = start_str.parse::<u64>().unwrap_or(0);
    let end = end_str.parse::<u64>().unwrap_or(0);

    let mut mult: u64 = 1;
    let mut src = String::new();
    let mut pri = String::new();
    let mut kept_attrs: Vec<&str> = Vec::new();

    for raw_attr in attrs.split(';') {
        let attr = raw_attr.trim();
        if attr.is_empty() {
            continue;
        }
        if let Some(v) = attr.strip_prefix("mult=") {
            mult = v.trim().parse::<u64>().unwrap_or(1);
        } else if attr.starts_with("group=") || attr.starts_with("grp=") || attr.starts_with("gp=")
        {
            continue;
        } else {
            if let Some(v) = attr.strip_prefix("src=") {
                src = v.trim().to_string();
            } else if let Some(v) = attr.strip_prefix("pri=") {
                pri = v.trim().to_string();
            }
            kept_attrs.push(attr);
        }
    }

    Some(HintRecord {
        seqid: seqid.to_string(),
        source: source.to_string(),
        feature: feature.to_string(),
        start,
        end,
        score: score.to_string(),
        strand: strand.to_string(),
        frame: frame.to_string(),
        src,
        pri,
        other_attrs: kept_attrs.join(";"),
        mult,
    })
}

/// Join multiple hint files and merge identical hints (preserving distinct `src=` and `pri=`)
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (input_files, output_file, introns_only = false))]
pub fn join_hints<'py>(
    py: Python<'py>,
    input_files: Vec<String>,
    output_file: &str,
    introns_only: bool,
) -> PyResult<Bound<'py, PyDict>> {
    use std::fs::File;
    use std::io::{BufRead, BufReader, BufWriter, Write};

    let out_path = output_file.to_string();
    let num_input_files = input_files.len();

    let (total_input_hints, output_hints) = py
        .allow_threads(|| -> anyhow::Result<(u64, u64)> {
            let mut records: Vec<HintRecord> = Vec::new();
            let mut total_input_hints = 0u64;

            for input_file in &input_files {
                let file = File::open(input_file).map_err(|e| {
                    anyhow::anyhow!("Failed to open input file {}: {}", input_file, e)
                })?;
                let reader = BufReader::new(file);

                for line in reader.lines() {
                    let line = line.map_err(|e| anyhow::anyhow!("Failed to read line: {}", e))?;
                    if line.trim().is_empty() || line.starts_with('#') {
                        continue;
                    }

                    total_input_hints += 1;
                    let Some(rec) = parse_hint_line(&line) else {
                        continue;
                    };
                    if introns_only && rec.feature != "intron" {
                        continue;
                    }
                    records.push(rec);
                }
            }

            // Total order comparator (never returns Equal spuriously on malformed lines)
            records.sort_by(|a, b| {
                a.seqid
                    .cmp(&b.seqid)
                    .then_with(|| a.start.cmp(&b.start))
                    .then_with(|| a.end.cmp(&b.end))
                    .then_with(|| a.feature.cmp(&b.feature))
                    .then_with(|| a.strand.cmp(&b.strand))
                    .then_with(|| a.frame.cmp(&b.frame))
                    .then_with(|| a.src.cmp(&b.src))
                    .then_with(|| a.pri.cmp(&b.pri))
            });

            let mut merged: Vec<HintRecord> = Vec::with_capacity(records.len());
            for rec in records {
                if let Some(last) = merged.last_mut() {
                    if last.seqid == rec.seqid
                        && last.feature == rec.feature
                        && last.start == rec.start
                        && last.end == rec.end
                        && last.strand == rec.strand
                        && last.frame == rec.frame
                        && last.src == rec.src
                        && last.pri == rec.pri
                    {
                        last.mult = last.mult.saturating_add(rec.mult);
                        continue;
                    }
                }
                merged.push(rec);
            }

            let file = File::create(&out_path)
                .map_err(|e| anyhow::anyhow!("Failed to create output file: {}", e))?;
            let mut writer = BufWriter::new(file);

            writeln!(
                writer,
                "# joined hints from {} input files",
                num_input_files
            )
            .map_err(|e| anyhow::anyhow!("Failed to write header: {}", e))?;

            let mut output_hints = 0u64;
            for rec in &merged {
                if rec.other_attrs.is_empty() {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tmult={};",
                        rec.seqid,
                        rec.source,
                        rec.feature,
                        rec.start,
                        rec.end,
                        rec.score,
                        rec.strand,
                        rec.frame,
                        rec.mult
                    )
                    .map_err(|e| anyhow::anyhow!("Failed to write hint: {}", e))?;
                } else {
                    writeln!(
                        writer,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tmult={};{};",
                        rec.seqid,
                        rec.source,
                        rec.feature,
                        rec.start,
                        rec.end,
                        rec.score,
                        rec.strand,
                        rec.frame,
                        rec.mult,
                        rec.other_attrs
                    )
                    .map_err(|e| anyhow::anyhow!("Failed to write hint: {}", e))?;
                }
                output_hints += 1;
            }

            writer
                .flush()
                .map_err(|e| anyhow::anyhow!("Failed to flush output file: {}", e))?;
            Ok((total_input_hints, output_hints))
        })
        .map_err(|e| PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("{}", e)))?;

    let result = PyDict::new_bound(py);
    result.set_item("input_files", num_input_files)?;
    result.set_item("total_input_hints", total_input_hints)?;
    result.set_item("output_hints", output_hints)?;
    result.set_item("output_file", output_file)?;

    Ok(result)
}

/// Filter hints by type and other criteria
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (input_file, output_file, hint_types = None, min_multiplicity = 1, contig = None))]
pub fn filter_hints<'py>(
    py: Python<'py>,
    input_file: &str,
    output_file: &str,
    hint_types: Option<Vec<String>>,
    min_multiplicity: u32,
    contig: Option<&str>,
) -> PyResult<Bound<'py, PyDict>> {
    use std::fs::File;
    use std::io::{BufRead, BufReader, Write};

    let filter_types: Option<Vec<String>> =
        hint_types.map(|types| types.iter().map(|t| t.to_lowercase()).collect());

    let mut total_hints = 0;
    let mut filtered_hints = 0;
    let mut kept_hints = 0;

    py.allow_threads(|| -> anyhow::Result<()> {
        let input = File::open(input_file)
            .map_err(|e| anyhow::anyhow!("Failed to open input file: {}", e))?;
        let reader = BufReader::new(input);

        let output = File::create(output_file)
            .map_err(|e| anyhow::anyhow!("Failed to create output file: {}", e))?;
        let mut writer = std::io::BufWriter::new(output);

        for line in reader.lines() {
            let line = line.map_err(|e| anyhow::anyhow!("Failed to read line: {}", e))?;

            if line.starts_with('#') || line.trim().is_empty() {
                writeln!(writer, "{}", line)
                    .map_err(|e| anyhow::anyhow!("Failed to write line: {}", e))?;
                continue;
            }

            total_hints += 1;

            let fields: Vec<&str> = line.split('\t').collect();
            if fields.len() < 9 {
                filtered_hints += 1;
                continue;
            }

            let hint_contig = fields[0];
            let hint_type = fields[2].to_lowercase();
            let attributes = fields[8];

            if let Some(filter_contig) = contig {
                if hint_contig != filter_contig {
                    filtered_hints += 1;
                    continue;
                }
            }

            if let Some(ref types) = filter_types {
                if !types.contains(&hint_type) {
                    filtered_hints += 1;
                    continue;
                }
            }

            if min_multiplicity > 1 {
                let mult = attributes
                    .split(';')
                    .map(str::trim)
                    .find_map(|attr| attr.strip_prefix("mult="))
                    .and_then(|v| v.trim().parse::<u32>().ok())
                    .unwrap_or(1);

                if mult < min_multiplicity {
                    filtered_hints += 1;
                    continue;
                }
            }

            writeln!(writer, "{}", line)
                .map_err(|e| anyhow::anyhow!("Failed to write line: {}", e))?;
            kept_hints += 1;
        }

        writer
            .flush()
            .map_err(|e| anyhow::anyhow!("Failed to flush output: {}", e))?;
        Ok(())
    })
    .map_err(|e: anyhow::Error| {
        PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!("Filtering failed: {:?}", e))
    })?;

    let result = PyDict::new_bound(py);
    result.set_item("total_hints", total_hints)?;
    result.set_item("filtered_hints", filtered_hints)?;
    result.set_item("kept_hints", kept_hints)?;
    result.set_item("input_file", input_file)?;
    result.set_item("output_file", output_file)?;

    Ok(result)
}

/// Detect library type/strandedness from BAM file using gene models
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (gff3_file, bam_file, strand_bias_threshold = 0.65, max_reads = 10000, contig_map = None))]
pub fn detect_library_type<'py>(
    py: Python<'py>,
    gff3_file: &str,
    bam_file: &str,
    strand_bias_threshold: f64,
    max_reads: u32,
    contig_map: Option<std::collections::HashMap<String, String>>,
) -> PyResult<Bound<'py, PyDict>> {
    let gff3_path = gff3_file.to_string();
    let bam_path = bam_file.to_string();

    let stats = py
        .allow_threads(|| {
            let gene_models = parse_gff3_file(&gff3_path)
                .map_err(|e| anyhow::anyhow!("Failed to parse GFF3 file: {}", e))?;
            get_alignment_stats_with_gene_models_mapped(
                &bam_path,
                &gene_models,
                strand_bias_threshold,
                max_reads,
                contig_map.as_ref(),
            )
            .map_err(|e| anyhow::anyhow!("Failed to detect library type: {}", e))
        })
        .map_err(|e: anyhow::Error| {
            PyErr::new::<pyo3::exceptions::PyRuntimeError, _>(format!("{}", e))
        })?;

    let library_type = match stats.strand_bias {
        StrandBias::Unstranded => "UU",
        StrandBias::ForwardStranded => "FR",
        StrandBias::ReverseStranded => "RF",
    };

    let strand_bias_str = match stats.strand_bias {
        StrandBias::Unstranded => "Unstranded",
        StrandBias::ForwardStranded => "ForwardStranded",
        StrandBias::ReverseStranded => "ReverseStranded",
    };

    let result = PyDict::new_bound(py);
    result.set_item("library_type", library_type)?;
    result.set_item("strand_bias", strand_bias_str)?;
    result.set_item("strand_bias_ratio", stats.strand_bias_ratio)?;
    result.set_item("total_reads", stats.total_reads)?;
    result.set_item("mapped_reads", stats.mapped_reads)?;

    Ok(result)
}

/// Python module definition
#[cfg(feature = "python")]
#[pymodule]
fn _annorefine(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(refine_annotations, m)?)?;
    m.add_function(wrap_pyfunction!(denovo_predict, m)?)?;
    m.add_function(wrap_pyfunction!(bam2hints_convert, m)?)?;
    m.add_function(wrap_pyfunction!(join_hints, m)?)?;
    m.add_function(wrap_pyfunction!(filter_hints, m)?)?;
    m.add_function(wrap_pyfunction!(detect_library_type, m)?)?;
    m.add_function(wrap_pyfunction!(version, m)?)?;
    m.add_function(wrap_pyfunction!(current_num_threads, m)?)?;
    m.add_function(wrap_pyfunction!(test_interruptible_operation, m)?)?;
    m.add_class::<PyRefinementConfig>()?;
    m.add_class::<PyBam2HintsConfig>()?;
    m.add_class::<PyGeneModel>()?;

    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("__author__", "Jon Palmer")?;
    m.add(
        "__description__",
        "Genome annotation refinement using RNA-seq data",
    )?;

    Ok(())
}

/// Helper function to process BAM file for hints (opening the BAM only once per reader).
#[cfg(feature = "python")]
fn process_bam_for_hints(
    bam_file: &str,
    output_file: &str,
    rust_config: Bam2HintsConfig,
    filter_contig: Option<String>,
    filter_region: Option<(String, u64, u64)>,
    threads: Option<usize>,
) -> anyhow::Result<(u64, u64, usize)> {
    let mut processed_count = 0u64;
    let mut hints_count = 0u64;
    let chromosomes: Vec<String>;
    let mut hints: Vec<AugustusHint>;

    if let Some((chr, start, end)) = filter_region {
        let mut converter = Bam2HintsConverter::new(rust_config.clone());
        let mut reader = rust_htslib::bam::IndexedReader::from_path(bam_file)
            .map_err(|e| anyhow::anyhow!("Failed to open BAM file (indexed): {}", e))?;
        let header = reader.header().clone();
        chromosomes = header
            .target_names()
            .iter()
            .map(|name| String::from_utf8_lossy(name).to_string())
            .collect();

        let tid = header
            .tid(chr.as_bytes())
            .ok_or_else(|| anyhow::anyhow!("Chromosome '{}' not found in BAM header", chr))?;
        reader
            .fetch((tid, start.saturating_sub(1), end))
            .map_err(|e| {
                anyhow::anyhow!("Failed to fetch region {}:{}-{}: {}", chr, start, end, e)
            })?;

        let mut record = rust_htslib::bam::Record::new();
        while let Some(result) = reader.read(&mut record) {
            result.map_err(|e| anyhow::anyhow!("Failed to read BAM record: {}", e))?;
            if !crate::bam::is_valid_primary_record(&record) {
                continue;
            }
            processed_count += 1;
            if let Ok(true) = converter.process_bam_record(&record, &header, Some(&chr)) {
                hints_count += 1;
            }
        }
        hints = converter.get_hints();
    } else if let Some(ref contig) = filter_contig {
        let mut converter = Bam2HintsConverter::new(rust_config.clone());
        let mut reader = rust_htslib::bam::IndexedReader::from_path(bam_file)
            .map_err(|e| anyhow::anyhow!("Failed to open BAM file (indexed): {}", e))?;
        let header = reader.header().clone();
        chromosomes = header
            .target_names()
            .iter()
            .map(|name| String::from_utf8_lossy(name).to_string())
            .collect();

        let tid = header
            .tid(contig.as_bytes())
            .ok_or_else(|| anyhow::anyhow!("Contig '{}' not found in BAM header", contig))?;
        reader
            .fetch(tid)
            .map_err(|e| anyhow::anyhow!("Failed to fetch contig {}: {}", contig, e))?;

        let mut record = rust_htslib::bam::Record::new();
        while let Some(result) = reader.read(&mut record) {
            result.map_err(|e| anyhow::anyhow!("Failed to read BAM record: {}", e))?;
            if !crate::bam::is_valid_primary_record(&record) {
                continue;
            }
            processed_count += 1;
            if let Ok(true) = converter.process_bam_record(&record, &header, Some(contig)) {
                hints_count += 1;
            }
        }
        hints = converter.get_hints();
    } else if let Some(num_threads) = threads.filter(|&t| t > 1) {
        // Attempt parallel per-chromosome streaming using an indexed BAM; fall back if unindexed.
        if let Ok(header_reader) = rust_htslib::bam::IndexedReader::from_path(bam_file) {
            chromosomes = header_reader
                .header()
                .target_names()
                .iter()
                .map(|name| String::from_utf8_lossy(name).to_string())
                .collect();
            drop(header_reader);

            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(num_threads)
                .build()
                .map_err(|e| anyhow::anyhow!("Failed to create thread pool: {}", e))?;

            let per_chr: anyhow::Result<Vec<(Vec<AugustusHint>, u64, u64)>> = pool.install(|| {
                chromosomes
                    .par_iter()
                    .map(|chr| {
                        let mut reader = rust_htslib::bam::IndexedReader::from_path(bam_file)
                            .map_err(|e| {
                                anyhow::anyhow!("Failed to open BAM file (indexed): {}", e)
                            })?;
                        let header = reader.header().clone();
                        let tid = header.tid(chr.as_bytes()).ok_or_else(|| {
                            anyhow::anyhow!("Contig '{}' not found in BAM header", chr)
                        })?;
                        reader.fetch(tid).map_err(|e| {
                            anyhow::anyhow!("Failed to fetch contig {}: {}", chr, e)
                        })?;

                        let mut converter = Bam2HintsConverter::new(rust_config.clone());
                        let mut proc_c = 0u64;
                        let mut hint_c = 0u64;
                        let mut record = rust_htslib::bam::Record::new();
                        while let Some(result) = reader.read(&mut record) {
                            result
                                .map_err(|e| anyhow::anyhow!("Failed to read BAM record: {}", e))?;
                            if !crate::bam::is_valid_primary_record(&record) {
                                continue;
                            }
                            proc_c += 1;
                            if let Ok(true) =
                                converter.process_bam_record(&record, &header, Some(chr))
                            {
                                hint_c += 1;
                            }
                        }
                        Ok((converter.get_hints(), proc_c, hint_c))
                    })
                    .collect()
            });

            hints = Vec::new();
            for (chr_hints, proc_c, hint_c) in per_chr? {
                hints.extend(chr_hints);
                processed_count += proc_c;
                hints_count += hint_c;
            }
        } else {
            let (h, p, hc, chrs) = stream_whole_bam_single_threaded(bam_file, &rust_config)?;
            hints = h;
            processed_count = p;
            hints_count = hc;
            chromosomes = chrs;
        }
    } else {
        let (h, p, hc, chrs) = stream_whole_bam_single_threaded(bam_file, &rust_config)?;
        hints = h;
        processed_count = p;
        hints_count = hc;
        chromosomes = chrs;
    }

    if rust_config.remove_redundant {
        hints = remove_redundant_hints(hints);
    }

    let output_file_handle = std::fs::File::create(output_file)
        .map_err(|e| anyhow::anyhow!("Failed to create output file: {}", e))?;
    let mut writer = HintsWriter::new_with_contig_map(
        std::io::BufWriter::new(output_file_handle),
        rust_config.contig_map.clone(),
    );

    let config_summary = format!(
        "priority={}, source={}, introns_only={}, max_coverage={}",
        rust_config.priority,
        rust_config.source,
        rust_config.introns_only,
        rust_config.max_coverage
    );
    writer
        .write_header(bam_file, &config_summary)
        .map_err(|e| anyhow::anyhow!("Failed to write header: {:?}", e))?;

    if rust_config.max_coverage > 0 {
        writer
            .write_hints_with_coverage_filter_ordered(hints, rust_config.max_coverage, &chromosomes)
            .map_err(|e| anyhow::anyhow!("Failed to write hints: {:?}", e))?;
    } else {
        writer
            .write_hints_sorted_by_chromosome_order(hints, &chromosomes)
            .map_err(|e| anyhow::anyhow!("Failed to write hints: {:?}", e))?;
    }

    writer
        .flush()
        .map_err(|e| anyhow::anyhow!("Failed to flush output: {:?}", e))?;

    Ok((processed_count, hints_count, writer.hints_written))
}

#[cfg(feature = "python")]
fn stream_whole_bam_single_threaded(
    bam_file: &str,
    rust_config: &Bam2HintsConfig,
) -> anyhow::Result<(Vec<AugustusHint>, u64, u64, Vec<String>)> {
    let mut converter = Bam2HintsConverter::new(rust_config.clone());
    let mut reader = rust_htslib::bam::Reader::from_path(bam_file)
        .map_err(|e| anyhow::anyhow!("Failed to open BAM file: {}", e))?;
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
        result.map_err(|e| anyhow::anyhow!("Failed to read BAM record: {}", e))?;
        if !crate::bam::is_valid_primary_record(&record) {
            continue;
        }
        processed_count += 1;
        if let Ok(true) = converter.process_bam_record(&record, &header, None) {
            hints_count += 1;
        }
    }

    Ok((
        converter.get_hints(),
        processed_count,
        hints_count,
        chromosomes,
    ))
}

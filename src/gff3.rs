//! GFF3 file parsing and gene model construction

use crate::types::{
    AnnoRefineError, CdsRegion, Exon, FeatureType, GeneModel, Gff3Feature, Result, Strand,
    Transcript,
};
use log::{debug, info};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::str::FromStr;

/// Parse a GFF3 file and return gene models by streaming lines directly into lookup maps
pub fn parse_gff3_file<P: AsRef<Path>>(path: P) -> Result<Vec<GeneModel>> {
    let path = path.as_ref();
    info!("Parsing GFF3 file: {}", path.display());

    let file = File::open(path).map_err(|e| {
        AnnoRefineError::Gff3Parse(format!(
            "Failed to open GFF3 file {}: {}",
            path.display(),
            e
        ))
    })?;

    let mut reader = BufReader::new(file);
    let mut line = String::new();
    let mut line_number = 0usize;
    let mut feature_count = 0usize;

    let mut gene_order: Vec<String> = Vec::new();
    let mut genes: HashMap<String, Gff3Feature> = HashMap::new();
    let mut transcripts_by_gene: HashMap<String, Vec<Gff3Feature>> = HashMap::new();
    let mut exons_by_tx: HashMap<String, Vec<Exon>> = HashMap::new();
    let mut cds_by_tx: HashMap<String, Vec<CdsRegion>> = HashMap::new();
    let mut transcript_count = 0usize;
    let mut exon_count = 0usize;
    let mut cds_count = 0usize;

    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        line_number += 1;
        let trimmed_end = line.trim_end_matches(['\r', '\n']);

        // Stop at embedded FASTA section per GFF3 spec
        if trimmed_end.trim() == "##FASTA" {
            break;
        }

        // Skip comments and empty lines
        if trimmed_end.starts_with('#') || trimmed_end.trim().is_empty() {
            continue;
        }

        match parse_gff3_line_streaming(
            trimmed_end,
            &mut gene_order,
            &mut genes,
            &mut transcripts_by_gene,
            &mut exons_by_tx,
            &mut cds_by_tx,
            &mut transcript_count,
            &mut exon_count,
            &mut cds_count,
        ) {
            Ok(counted) => {
                if counted {
                    feature_count += 1;
                }
            }
            Err(e) => {
                debug!("Error parsing line {}: {}", line_number, e);
            }
        }
    }

    info!("Parsed {} features from GFF3 file", feature_count);

    finalize_gene_models(
        gene_order,
        genes,
        transcripts_by_gene,
        exons_by_tx,
        cds_by_tx,
        transcript_count,
        exon_count,
        cds_count,
    )
}

#[allow(clippy::too_many_arguments)]
fn parse_gff3_line_streaming(
    line: &str,
    gene_order: &mut Vec<String>,
    genes: &mut HashMap<String, Gff3Feature>,
    transcripts_by_gene: &mut HashMap<String, Vec<Gff3Feature>>,
    exons_by_tx: &mut HashMap<String, Vec<Exon>>,
    cds_by_tx: &mut HashMap<String, Vec<CdsRegion>>,
    transcript_count: &mut usize,
    exon_count: &mut usize,
    cds_count: &mut usize,
) -> Result<bool> {
    let mut fields = line.split('\t');
    let seqid = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let source = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let feature_str = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let start_str = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let end_str = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let score_str = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let strand_str = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let phase_str = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    let attr_str = fields
        .next()
        .ok_or_else(|| AnnoRefineError::Gff3Parse("Expected 9 fields".to_string()))?;
    if fields.next().is_some() {
        return Err(AnnoRefineError::Gff3Parse(
            "Expected 9 fields, found more".to_string(),
        ));
    }

    let feature_type = FeatureType::from_str(feature_str)?;
    if matches!(
        feature_type,
        FeatureType::FivePrimeUtr | FeatureType::ThreePrimeUtr | FeatureType::Other(_)
    ) {
        return Ok(false);
    }

    let start = start_str.parse::<u64>().map_err(|_| {
        AnnoRefineError::Gff3Parse(format!("Invalid start position: {}", start_str))
    })?;
    let end = end_str
        .parse::<u64>()
        .map_err(|_| AnnoRefineError::Gff3Parse(format!("Invalid end position: {}", end_str)))?;
    if start > end {
        return Err(AnnoRefineError::Gff3Parse(format!(
            "Start position {} is greater than end position {}",
            start, end
        )));
    }

    let score = if score_str == "." {
        None
    } else {
        Some(
            score_str
                .parse::<f64>()
                .map_err(|_| AnnoRefineError::Gff3Parse(format!("Invalid score: {}", score_str)))?,
        )
    };
    let strand = Strand::from_str(strand_str)?;
    let phase = if phase_str == "." {
        None
    } else {
        Some(
            phase_str
                .parse::<u8>()
                .map_err(|_| AnnoRefineError::Gff3Parse(format!("Invalid phase: {}", phase_str)))?,
        )
    };

    match feature_type {
        FeatureType::Exon => {
            let (exon_id, parents) = extract_id_and_parents(attr_str)?;
            *exon_count += 1;
            for parent in parents {
                exons_by_tx.entry(parent).or_default().push(Exon {
                    id: exon_id.clone(),
                    start,
                    end,
                });
            }
        }
        FeatureType::Cds => {
            let (cds_id, parents) = extract_id_and_parents(attr_str)?;
            *cds_count += 1;
            for parent in parents {
                cds_by_tx.entry(parent).or_default().push(CdsRegion {
                    id: cds_id.clone(),
                    start,
                    end,
                    phase,
                });
            }
        }
        FeatureType::Gene => {
            let attributes = parse_attributes(attr_str)?;
            let feature = Gff3Feature {
                seqid: seqid.to_string(),
                source: source.to_string(),
                feature_type,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            };
            if let Some(id) = feature.get_id().map(str::to_string) {
                if !genes.contains_key(&id) {
                    gene_order.push(id.clone());
                }
                genes.insert(id, feature);
            }
        }
        FeatureType::Mrna => {
            let attributes = parse_attributes(attr_str)?;
            let feature = Gff3Feature {
                seqid: seqid.to_string(),
                source: source.to_string(),
                feature_type,
                start,
                end,
                score,
                strand,
                phase,
                attributes,
            };
            if feature.get_id().is_some() {
                *transcript_count += 1;
                let parent_count = feature.get_parents().len();
                if parent_count == 1 {
                    let parent = feature.get_parents()[0].clone();
                    transcripts_by_gene.entry(parent).or_default().push(feature);
                } else if parent_count > 1 {
                    let parents: Vec<String> = feature.get_parents().to_vec();
                    for parent in &parents[..parents.len() - 1] {
                        transcripts_by_gene
                            .entry(parent.clone())
                            .or_default()
                            .push(feature.clone());
                    }
                    transcripts_by_gene
                        .entry(parents.last().unwrap().clone())
                        .or_default()
                        .push(feature);
                }
            }
        }
        FeatureType::FivePrimeUtr | FeatureType::ThreePrimeUtr | FeatureType::Other(_) => {
            unreachable!("filtered above")
        }
    }

    Ok(true)
}

/// Extract only `ID` and `Parent` values from column 9 without building a `HashMap`.
fn extract_id_and_parents(attr_str: &str) -> Result<(Option<String>, Vec<String>)> {
    let mut id: Option<String> = None;
    let mut parents = Vec::new();

    if attr_str.trim().is_empty() || attr_str == "." {
        return Ok((id, parents));
    }

    for pair in attr_str.split(';') {
        let pair = pair.trim();
        if pair.is_empty() {
            continue;
        }
        let Some((raw_key, raw_val)) = pair.split_once('=') else {
            return Err(AnnoRefineError::Gff3Parse(format!(
                "Invalid attribute format: {}",
                pair
            )));
        };

        let is_id = if raw_key.contains('%') {
            url_decode(raw_key)? == "ID"
        } else {
            raw_key == "ID"
        };
        if is_id {
            if let Some(first) = raw_val.split(',').next() {
                id = Some(url_decode(first)?);
            }
            continue;
        }

        let is_parent = if raw_key.contains('%') {
            url_decode(raw_key)? == "Parent"
        } else {
            raw_key == "Parent"
        };
        if is_parent {
            for val in raw_val.split(',') {
                parents.push(url_decode(val)?);
            }
        }
    }

    Ok((id, parents))
}

/// Parse GFF3 attributes field
fn parse_attributes(attr_str: &str) -> Result<HashMap<String, Vec<String>>> {
    let mut attributes = HashMap::new();

    if attr_str.trim().is_empty() || attr_str == "." {
        return Ok(attributes);
    }

    for pair in attr_str.split(';') {
        let pair = pair.trim();
        if pair.is_empty() {
            continue;
        }

        let Some((raw_key, raw_val)) = pair.split_once('=') else {
            return Err(AnnoRefineError::Gff3Parse(format!(
                "Invalid attribute format: {}",
                pair
            )));
        };

        let key = url_decode(raw_key)?;
        let values: Vec<String> = raw_val
            .split(',')
            .map(url_decode)
            .collect::<Result<Vec<_>>>()?;

        attributes.insert(key, values);
    }

    Ok(attributes)
}

/// URL-decode GFF3 attribute strings preserving multi-byte UTF-8 sequences
fn url_decode(s: &str) -> Result<String> {
    if !s.contains('%') {
        return Ok(s.to_string());
    }
    let mut bytes = Vec::with_capacity(s.len());
    let raw = s.as_bytes();
    let mut i = 0;

    while i < raw.len() {
        if raw[i] == b'%' {
            if i + 2 >= raw.len() {
                let tail = String::from_utf8_lossy(&raw[i + 1..]);
                return Err(AnnoRefineError::Gff3Parse(format!(
                    "Invalid URL encoding: %{}",
                    tail
                )));
            }

            let hex = std::str::from_utf8(&raw[i + 1..i + 3]).map_err(|_| {
                AnnoRefineError::Gff3Parse("Invalid UTF-8 in URL encoding".to_string())
            })?;

            let byte = u8::from_str_radix(hex, 16).map_err(|_| {
                AnnoRefineError::Gff3Parse(format!("Invalid hex in URL encoding: {}", hex))
            })?;

            bytes.push(byte);
            i += 3;
        } else {
            bytes.push(raw[i]);
            i += 1;
        }
    }

    String::from_utf8(bytes)
        .map_err(|e| AnnoRefineError::Gff3Parse(format!("Invalid UTF-8 after URL decoding: {}", e)))
}

/// Assemble gene models in O(N) from the indexed feature maps
#[allow(clippy::too_many_arguments)]
fn finalize_gene_models(
    gene_order: Vec<String>,
    mut genes: HashMap<String, Gff3Feature>,
    mut transcripts_by_gene: HashMap<String, Vec<Gff3Feature>>,
    exons_by_tx: HashMap<String, Vec<Exon>>,
    cds_by_tx: HashMap<String, Vec<CdsRegion>>,
    transcript_count: usize,
    exon_count: usize,
    cds_count: usize,
) -> Result<Vec<GeneModel>> {
    debug!(
        "Found {} genes, {} transcripts, {} exons, {} CDS regions",
        genes.len(),
        transcript_count,
        exon_count,
        cds_count
    );

    let mut gene_models = Vec::with_capacity(genes.len());

    for gene_id in gene_order {
        let Some(gene_feature) = genes.remove(&gene_id) else {
            continue;
        };

        let Some(raw_transcripts) = transcripts_by_gene.remove(&gene_id) else {
            debug!("Gene {} has no transcripts", gene_id);
            continue;
        };

        let mut gene_transcripts = Vec::with_capacity(raw_transcripts.len());
        let mut original_cds_lengths = HashMap::with_capacity(raw_transcripts.len());

        for transcript_feature in raw_transcripts {
            let Some(transcript_id) = transcript_feature.get_id().map(str::to_string) else {
                continue;
            };

            let mut transcript_exons = exons_by_tx.get(&transcript_id).cloned().unwrap_or_default();
            transcript_exons.sort_by_key(|e| e.start);

            let mut transcript_cds = cds_by_tx.get(&transcript_id).cloned().unwrap_or_default();
            transcript_cds.sort_by_key(|c| c.start);

            let cds_length: u64 = transcript_cds
                .iter()
                .map(|cds| cds.end - cds.start + 1)
                .sum();
            original_cds_lengths.insert(transcript_id.clone(), cds_length);

            let name = transcript_feature.get_name().map(str::to_string);
            gene_transcripts.push(Transcript {
                id: transcript_id,
                name,
                start: transcript_feature.start,
                end: transcript_feature.end,
                exons: transcript_exons,
                cds_regions: transcript_cds,
                five_prime_utr: None,
                three_prime_utr: None,
                original_attributes: transcript_feature.attributes,
            });
        }

        if gene_transcripts.is_empty() {
            debug!("Gene {} has no transcripts", gene_id);
            continue;
        }

        let name = gene_feature.get_name().map(str::to_string);
        gene_models.push(GeneModel {
            id: gene_id,
            name,
            chromosome: gene_feature.seqid,
            start: gene_feature.start,
            end: gene_feature.end,
            strand: gene_feature.strand,
            transcripts: gene_transcripts,
            original_attributes: gene_feature.attributes,
            has_structural_changes: false,
            original_cds_lengths,
        });
    }

    info!("Built {} gene models", gene_models.len());
    Ok(gene_models)
}

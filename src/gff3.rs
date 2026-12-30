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

/// Parse a GFF3 file and return gene models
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

    let reader = BufReader::new(file);
    let mut features = Vec::new();
    let mut line_number = 0;

    for line in reader.lines() {
        line_number += 1;
        let line = line?;

        // Stop at embedded FASTA section per GFF3 spec
        if line.trim() == "##FASTA" {
            break;
        }

        // Skip comments and empty lines
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }

        match parse_gff3_line(&line) {
            Ok(feature) => features.push(feature),
            Err(e) => {
                debug!("Error parsing line {}: {}", line_number, e);
                continue;
            }
        }
    }

    info!("Parsed {} features from GFF3 file", features.len());

    // Build gene models from features
    build_gene_models(features)
}

/// Parse a single GFF3 line into a feature
fn parse_gff3_line(line: &str) -> Result<Gff3Feature> {
    let fields: Vec<&str> = line.split('\t').collect();

    if fields.len() != 9 {
        return Err(AnnoRefineError::Gff3Parse(format!(
            "Expected 9 fields, found {}",
            fields.len()
        )));
    }

    let seqid = fields[0].to_string();
    let source = fields[1].to_string();
    let feature_type = FeatureType::from_str(fields[2])?;

    let start = fields[3].parse::<u64>().map_err(|_| {
        AnnoRefineError::Gff3Parse(format!("Invalid start position: {}", fields[3]))
    })?;

    let end = fields[4]
        .parse::<u64>()
        .map_err(|_| AnnoRefineError::Gff3Parse(format!("Invalid end position: {}", fields[4])))?;

    if start > end {
        return Err(AnnoRefineError::Gff3Parse(format!(
            "Start position {} is greater than end position {}",
            start, end
        )));
    }

    let score = if fields[5] == "." {
        None
    } else {
        Some(
            fields[5]
                .parse::<f64>()
                .map_err(|_| AnnoRefineError::Gff3Parse(format!("Invalid score: {}", fields[5])))?,
        )
    };

    let strand = Strand::from_str(fields[6])?;

    let phase = if fields[7] == "." {
        None
    } else {
        Some(
            fields[7]
                .parse::<u8>()
                .map_err(|_| AnnoRefineError::Gff3Parse(format!("Invalid phase: {}", fields[7])))?,
        )
    };

    let attributes = parse_attributes(fields[8])?;

    Ok(Gff3Feature {
        seqid,
        source,
        feature_type,
        start,
        end,
        score,
        strand,
        phase,
        attributes,
    })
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

        let parts: Vec<&str> = pair.splitn(2, '=').collect();
        if parts.len() != 2 {
            return Err(AnnoRefineError::Gff3Parse(format!(
                "Invalid attribute format: {}",
                pair
            )));
        }

        let key = url_decode(parts[0])?;
        let values: Vec<String> = parts[1]
            .split(',')
            .map(url_decode)
            .collect::<Result<Vec<_>>>()?;

        attributes.insert(key, values);
    }

    Ok(attributes)
}

/// URL-decode GFF3 attribute strings preserving multi-byte UTF-8 sequences
fn url_decode(s: &str) -> Result<String> {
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

/// Build gene models from parsed features in O(N) using Parent indexing
fn build_gene_models(features: Vec<Gff3Feature>) -> Result<Vec<GeneModel>> {
    let mut gene_order: Vec<String> = Vec::new();
    let mut genes: HashMap<String, Gff3Feature> = HashMap::new();
    let mut transcripts_by_gene: HashMap<String, Vec<Gff3Feature>> = HashMap::new();
    let mut exons_by_tx: HashMap<String, Vec<Exon>> = HashMap::new();
    let mut cds_by_tx: HashMap<String, Vec<CdsRegion>> = HashMap::new();
    let mut transcript_count = 0usize;
    let mut exon_count = 0usize;
    let mut cds_count = 0usize;

    for feature in features {
        match feature.feature_type {
            FeatureType::Gene => {
                if let Some(id) = feature.get_id().map(str::to_string) {
                    if !genes.contains_key(&id) {
                        gene_order.push(id.clone());
                    }
                    genes.insert(id, feature);
                }
            }
            FeatureType::Mrna => {
                if feature.get_id().is_some() {
                    transcript_count += 1;
                    for parent in feature.get_parents() {
                        transcripts_by_gene
                            .entry(parent.clone())
                            .or_default()
                            .push(feature.clone());
                    }
                }
            }
            FeatureType::Exon => {
                exon_count += 1;
                let exon_id = feature.get_id().map(str::to_string);
                for parent in feature.get_parents() {
                    exons_by_tx.entry(parent.clone()).or_default().push(Exon {
                        id: exon_id.clone(),
                        start: feature.start,
                        end: feature.end,
                    });
                }
            }
            FeatureType::Cds => {
                cds_count += 1;
                let cds_id = feature.get_id().map(str::to_string);
                for parent in feature.get_parents() {
                    cds_by_tx
                        .entry(parent.clone())
                        .or_default()
                        .push(CdsRegion {
                            id: cds_id.clone(),
                            start: feature.start,
                            end: feature.end,
                            phase: feature.phase,
                        });
                }
            }
            _ => {} // Ignore other feature types for now
        }
    }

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

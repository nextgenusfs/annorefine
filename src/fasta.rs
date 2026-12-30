//! FASTA file parsing and genome sequence handling

use crate::types::{AnnoRefineError, Genome, GenomeSequence, Result};
use bio::io::fasta;
use log::{debug, info};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

/// Parse a FASTA file and return a Genome structure
pub fn parse_fasta_file<P: AsRef<Path>>(path: P) -> Result<Genome> {
    let path = path.as_ref();
    info!("Parsing FASTA file: {}", path.display());

    let file = File::open(path).map_err(|e| {
        AnnoRefineError::FastaParse(format!(
            "Failed to open FASTA file {}: {}",
            path.display(),
            e
        ))
    })?;

    let reader = BufReader::new(file);
    let fasta_reader = fasta::Reader::new(reader);

    let mut genome = Genome::new();
    let mut sequence_count = 0;

    for result in fasta_reader.records() {
        let record = result.map_err(|e| {
            AnnoRefineError::FastaParse(format!("Failed to parse FASTA record: {}", e))
        })?;

        let id = record.id().to_string();
        let description = if record.desc().is_some() {
            Some(record.desc().unwrap().to_string())
        } else {
            None
        };

        let sequence = record.seq().to_vec();

        debug!("Loaded sequence: {} (length: {})", id, sequence.len());

        let genome_sequence = GenomeSequence {
            id: id.clone(),
            description,
            sequence,
        };

        genome.add_sequence(genome_sequence);
        sequence_count += 1;
    }

    info!(
        "Successfully loaded {} sequences from FASTA file",
        sequence_count
    );

    if sequence_count == 0 {
        return Err(AnnoRefineError::FastaParse(
            "No sequences found in FASTA file".to_string(),
        ));
    }

    Ok(genome)
}

/// Validate that a sequence contains only valid DNA bases
pub fn validate_dna_sequence(sequence: &[u8]) -> Result<()> {
    for (i, &base) in sequence.iter().enumerate() {
        match base.to_ascii_uppercase() {
            b'A' | b'T' | b'G' | b'C' | b'N' => continue,
            _ => {
                return Err(AnnoRefineError::FastaParse(format!(
                    "Invalid DNA base '{}' at position {}",
                    base as char,
                    i + 1
                )));
            }
        }
    }
    Ok(())
}

/// Get sequence statistics
pub fn get_sequence_stats(genome: &Genome) -> SequenceStats {
    let mut total_length = 0;
    let mut gc_count = 0;
    let mut n_count = 0;
    let mut sequence_count = 0;

    for sequence in genome.sequences.values() {
        sequence_count += 1;
        total_length += sequence.sequence.len();

        for &base in &sequence.sequence {
            match base.to_ascii_uppercase() {
                b'G' | b'C' => gc_count += 1,
                b'N' => n_count += 1,
                _ => {}
            }
        }
    }

    let gc_content = if total_length > 0 {
        (gc_count as f64 / total_length as f64) * 100.0
    } else {
        0.0
    };

    let n_content = if total_length > 0 {
        (n_count as f64 / total_length as f64) * 100.0
    } else {
        0.0
    };

    SequenceStats {
        sequence_count,
        total_length,
        gc_content,
        n_content,
    }
}

/// Byte-offset index entry for a single FASTA contig.
#[derive(Debug, Clone)]
pub struct FastaContigEntry {
    pub id: String,
    pub description: Option<String>,
    pub data_offset: u64,
    pub raw_byte_len: u64,
    pub seq_len: u64,
}

/// Lightweight FASTA contig index storing only byte offsets and summary statistics
/// so individual contig sequences can be streamed from disk on demand.
#[derive(Debug, Clone)]
pub struct FastaContigIndex {
    pub path: PathBuf,
    pub sequence_order: Vec<String>,
    pub entries: HashMap<String, FastaContigEntry>,
    pub stats: SequenceStats,
}

impl FastaContigIndex {
    /// Scan a FASTA file once, recording contig byte offsets and summary statistics
    /// without keeping sequence bytes in memory.
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path_ref = path.as_ref();
        info!("Indexing FASTA file: {}", path_ref.display());

        let file = File::open(path_ref).map_err(|e| {
            AnnoRefineError::FastaParse(format!(
                "Failed to open FASTA file {}: {}",
                path_ref.display(),
                e
            ))
        })?;
        let mut reader = BufReader::new(file);
        let mut line_buf = Vec::new();

        let mut sequence_order = Vec::new();
        let mut entries: HashMap<String, FastaContigEntry> = HashMap::new();
        let mut current: Option<FastaContigEntry> = None;
        let mut offset: u64 = 0;

        let mut total_length: usize = 0;
        let mut gc_count: usize = 0;
        let mut n_count: usize = 0;

        loop {
            line_buf.clear();
            let bytes_read = reader.read_until(b'\n', &mut line_buf).map_err(|e| {
                AnnoRefineError::FastaParse(format!(
                    "Failed to read FASTA file {}: {}",
                    path_ref.display(),
                    e
                ))
            })?;
            if bytes_read == 0 {
                break;
            }
            offset += bytes_read as u64;

            if line_buf.first() == Some(&b'>') {
                if let Some(entry) = current.take() {
                    debug!("Indexed sequence: {} (length: {})", entry.id, entry.seq_len);
                    sequence_order.push(entry.id.clone());
                    entries.insert(entry.id.clone(), entry);
                }
                let header = std::str::from_utf8(&line_buf[1..])
                    .map_err(|e| {
                        AnnoRefineError::FastaParse(format!(
                            "Invalid UTF-8 in FASTA header in {}: {}",
                            path_ref.display(),
                            e
                        ))
                    })?
                    .trim_end_matches(['\r', '\n']);
                let (id_part, desc_part) = match header.find(|c: char| c.is_ascii_whitespace()) {
                    Some(idx) => {
                        let desc = header[idx..].trim();
                        (&header[..idx], (!desc.is_empty()).then(|| desc.to_string()))
                    }
                    None => (header, None),
                };
                if id_part.is_empty() {
                    return Err(AnnoRefineError::FastaParse(format!(
                        "Empty FASTA record ID in {}",
                        path_ref.display()
                    )));
                }
                current = Some(FastaContigEntry {
                    id: id_part.to_string(),
                    description: desc_part,
                    data_offset: offset,
                    raw_byte_len: 0,
                    seq_len: 0,
                });
            } else if let Some(entry) = current.as_mut() {
                entry.raw_byte_len = offset - entry.data_offset;
                for &b in &line_buf {
                    if b.is_ascii_whitespace() {
                        continue;
                    }
                    entry.seq_len += 1;
                    total_length += 1;
                    match b.to_ascii_uppercase() {
                        b'G' | b'C' => gc_count += 1,
                        b'N' => n_count += 1,
                        _ => {}
                    }
                }
            }
        }

        if let Some(entry) = current.take() {
            debug!("Indexed sequence: {} (length: {})", entry.id, entry.seq_len);
            sequence_order.push(entry.id.clone());
            entries.insert(entry.id.clone(), entry);
        }

        let sequence_count = sequence_order.len();
        if sequence_count == 0 {
            return Err(AnnoRefineError::FastaParse(
                "No sequences found in FASTA file".to_string(),
            ));
        }

        info!(
            "Successfully indexed {} sequences from FASTA file",
            sequence_count
        );

        let gc_content = if total_length > 0 {
            (gc_count as f64 / total_length as f64) * 100.0
        } else {
            0.0
        };
        let n_content = if total_length > 0 {
            (n_count as f64 / total_length as f64) * 100.0
        } else {
            0.0
        };

        Ok(Self {
            path: path_ref.to_path_buf(),
            sequence_order,
            entries,
            stats: SequenceStats {
                sequence_count,
                total_length,
                gc_content,
                n_content,
            },
        })
    }

    /// Return the sequence length (in bases) of `id`, if present.
    pub fn contig_len(&self, id: &str) -> Option<u64> {
        self.entries.get(id).map(|e| e.seq_len)
    }

    /// Load a single contig's sequence bytes from disk, stripping ASCII whitespace.
    pub fn load_sequence(&self, id: &str) -> Result<GenomeSequence> {
        let entry = self.entries.get(id).ok_or_else(|| {
            AnnoRefineError::FastaParse(format!("Sequence '{}' not found in FASTA index", id))
        })?;

        let mut file = File::open(&self.path).map_err(|e| {
            AnnoRefineError::FastaParse(format!(
                "Failed to open FASTA file {}: {}",
                self.path.display(),
                e
            ))
        })?;
        file.seek(SeekFrom::Start(entry.data_offset)).map_err(|e| {
            AnnoRefineError::FastaParse(format!(
                "Failed to seek sequence '{}' in {}: {}",
                id,
                self.path.display(),
                e
            ))
        })?;

        let mut sequence = Vec::with_capacity(entry.seq_len as usize);
        let mut remaining = entry.raw_byte_len;
        let mut chunk = vec![0u8; 64 * 1024];
        while remaining > 0 {
            let to_read = (remaining as usize).min(chunk.len());
            file.read_exact(&mut chunk[..to_read]).map_err(|e| {
                AnnoRefineError::FastaParse(format!(
                    "Failed to read sequence '{}' from {}: {}",
                    id,
                    self.path.display(),
                    e
                ))
            })?;
            for &b in &chunk[..to_read] {
                if !b.is_ascii_whitespace() {
                    sequence.push(b);
                }
            }
            remaining -= to_read as u64;
        }

        Ok(GenomeSequence {
            id: entry.id.clone(),
            description: entry.description.clone(),
            sequence,
        })
    }

    /// Load a `Genome` containing only the requested contig.
    pub fn load_single_contig_genome(&self, id: &str) -> Result<Genome> {
        let seq = self.load_sequence(id)?;
        let mut genome = Genome::new();
        genome.add_sequence(seq);
        Ok(genome)
    }
}

/// Statistics about genome sequences
#[derive(Debug, Clone)]
pub struct SequenceStats {
    pub sequence_count: usize,
    pub total_length: usize,
    pub gc_content: f64,
    pub n_content: f64,
}

impl std::fmt::Display for SequenceStats {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Sequences: {}, Total length: {} bp, GC content: {:.2}%, N content: {:.2}%",
            self.sequence_count, self.total_length, self.gc_content, self.n_content
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    #[test]
    fn test_validate_dna_sequence() {
        assert!(validate_dna_sequence(b"ATGCN").is_ok());
        assert!(validate_dna_sequence(b"atgcn").is_ok());
        assert!(validate_dna_sequence(b"ATGCX").is_err());
    }

    #[test]
    fn test_parse_simple_fasta() {
        let mut temp_file = NamedTempFile::new().unwrap();
        writeln!(temp_file, ">seq1 Test sequence 1").unwrap();
        writeln!(temp_file, "ATGCATGC").unwrap();
        writeln!(temp_file, ">seq2").unwrap();
        writeln!(temp_file, "GCTAGCTA").unwrap();

        let genome = parse_fasta_file(temp_file.path()).unwrap();

        assert_eq!(genome.sequences.len(), 2);
        assert!(genome.get_sequence("seq1").is_some());
        assert!(genome.get_sequence("seq2").is_some());

        let seq1 = genome.get_sequence("seq1").unwrap();
        assert_eq!(seq1.sequence, b"ATGCATGC");
        assert_eq!(seq1.description, Some("Test sequence 1".to_string()));
    }

    #[test]
    fn test_fasta_contig_index_matches_full_parse() {
        let mut temp_file = NamedTempFile::new().unwrap();
        write!(
            temp_file,
            ">chr1 First contig with description\r\nATGCN\r\ngc\r\n\r\nTA\n>chr2\nccggat\ntta\n>chr3 empty-desc  \nACGT"
        )
        .unwrap();
        temp_file.flush().unwrap();

        let full = parse_fasta_file(temp_file.path()).unwrap();
        let full_stats = get_sequence_stats(&full);
        let index = FastaContigIndex::from_path(temp_file.path()).unwrap();

        assert_eq!(index.sequence_order, full.sequence_order);
        assert_eq!(index.stats.sequence_count, full_stats.sequence_count);
        assert_eq!(index.stats.total_length, full_stats.total_length);
        assert!((index.stats.gc_content - full_stats.gc_content).abs() < 1e-9);
        assert!((index.stats.n_content - full_stats.n_content).abs() < 1e-9);

        for id in &full.sequence_order {
            let expected = full.get_sequence(id).unwrap();
            let loaded = index.load_sequence(id).unwrap();
            assert_eq!(index.contig_len(id), Some(expected.sequence.len() as u64));
            assert_eq!(loaded.id, expected.id);
            assert_eq!(loaded.description, expected.description);
            assert_eq!(loaded.sequence, expected.sequence);

            let single = index.load_single_contig_genome(id).unwrap();
            assert_eq!(single.sequence_order, vec![id.clone()]);
            assert_eq!(single.get_sequence(id).unwrap().sequence, expected.sequence);
        }

        let empty_file = NamedTempFile::new().unwrap();
        assert!(FastaContigIndex::from_path(empty_file.path()).is_err());
    }
}

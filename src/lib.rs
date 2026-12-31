//! AnnoRefine: Genome annotation refinement using RNA-seq data
//!
//! This library provides functionality to refine genome annotations by incorporating
//! RNA-seq alignment evidence to improve gene model predictions.

pub mod bam;
pub mod bam2hints;
pub mod fasta;
pub mod gff3;
pub mod hints_output;
pub mod logging;
pub(crate) mod long_reads;
pub mod novel_genes;
pub mod output;
pub mod refinement;
pub mod translation;
pub mod types;

#[cfg(feature = "python")]
pub mod python;

// Re-export Python module for PyO3
#[cfg(feature = "python")]
pub use python::*;

// Re-export main types for library usage
pub use fasta::*;
pub use gff3::*;
pub use output::*;
pub use refinement::*;
pub use types::*;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_basic_types() {
        // Test that basic types can be created
        let config = types::RefinementConfig::default();
        assert_eq!(config.min_coverage, 5);
        assert_eq!(config.min_splice_support, 3);
    }

    #[test]
    fn test_strand_enum() {
        use types::Strand;

        let forward = Strand::Forward;
        let reverse = Strand::Reverse;
        let unknown = Strand::Unknown;

        assert_ne!(forward, reverse);
        assert_ne!(forward, unknown);
        assert_ne!(reverse, unknown);
    }

    #[test]
    fn test_version_info() {
        // Test that version info is available
        let version = env!("CARGO_PKG_VERSION");
        assert!(!version.is_empty());
        // Version should be in CalVer format (YYYY.M.D)
        let parts: Vec<&str> = version.split('.').collect();
        assert_eq!(parts.len(), 3);
        let year: u32 = parts[0].parse().expect("valid year");
        let month: u32 = parts[1].parse().expect("valid month");
        let day: u32 = parts[2].parse().expect("valid day");
        assert!(year >= 2025);
        assert!((1..=12).contains(&month));
        assert!((1..=31).contains(&day));
    }
}

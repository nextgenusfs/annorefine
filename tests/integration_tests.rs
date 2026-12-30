//! End-to-end integration tests for AnnoRefine core fixes.

use annorefine::bam::{
    get_alignment_stats_with_gene_models_mapped, inferred_transcript_strand, BamReader,
};
use annorefine::bam2hints::Bam2HintsConverter;
use annorefine::gff3::parse_gff3_file;
use annorefine::hints_output::{utils::remove_redundant_hints, HintsWriter};
use annorefine::output::{compare_chromosome_names, validate_gene_models, Gff3Writer};
use annorefine::refinement::RefinementEngine;
use annorefine::translation::{validate_cds, GeneticCode};
use annorefine::types::{
    reverse_complement_bytes, AugustusHint, Bam2HintsConfig, CdsRegion, Exon, GeneModel, Genome,
    GenomeSequence, GenomicInterval, HintType, LibraryType, RefinementConfig, Strand, StrandBias,
    Transcript,
};
use rust_htslib::bam::{
    self,
    header::{Header, HeaderRecord},
    record::{Cigar, CigarString},
    Read,
};
use std::collections::HashMap;
use std::io::Write;
use tempfile::tempdir;

fn make_record(
    qname: &[u8],
    tid: i32,
    pos0: i64,
    cigar: CigarString,
    flags: u16,
    mapq: u8,
    nh: Option<u32>,
) -> bam::Record {
    let qlen: usize = cigar
        .iter()
        .map(|op| match *op {
            Cigar::Match(l)
            | Cigar::Ins(l)
            | Cigar::SoftClip(l)
            | Cigar::Equal(l)
            | Cigar::Diff(l) => l as usize,
            _ => 0,
        })
        .sum();
    let mut rec = bam::Record::new();
    let seq = vec![b'A'; qlen.max(1)];
    let qual = vec![30u8; qlen.max(1)];
    rec.set(qname, Some(&cigar), &seq, &qual);
    rec.set_tid(tid);
    rec.set_pos(pos0);
    rec.set_flags(flags);
    rec.set_mapq(mapq);
    if let Some(n) = nh {
        rec.push_aux(b"NH", bam::record::Aux::U32(n)).unwrap();
    }
    rec
}

fn write_indexed_bam(
    path: &std::path::Path,
    contigs: &[(&str, usize)],
    mut records: Vec<bam::Record>,
) {
    let mut header = Header::new();
    for (name, len) in contigs {
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len.to_string());
        header.push_record(&sq);
    }

    records.sort_by_key(|r| (r.tid(), r.pos()));

    {
        let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
        for rec in &records {
            writer.write(rec).unwrap();
        }
    }

    bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
}

#[test]
fn test_gff3_multi_parent_utf8_fasta_directive_and_url_encode_roundtrip() {
    let dir = tempdir().unwrap();
    let gff_in = dir.path().join("in.gff3");
    let gff_out = dir.path().join("out.gff3");

    {
        let mut f = std::fs::File::create(&gff_in).unwrap();
        writeln!(f, "##gff-version 3").unwrap();
        writeln!(
            f,
            "chr1\ttest\tgene\t10\t200\t.\t+\t.\tID=g1;Note=caf%C3%A9%2C%20a%3Bb%3Dc"
        )
        .unwrap();
        writeln!(f, "chr1\ttest\tmRNA\t10\t200\t.\t+\t.\tID=t1;Parent=g1").unwrap();
        writeln!(f, "chr1\ttest\tmRNA\t10\t200\t.\t+\t.\tID=t2;Parent=g1").unwrap();
        // Multi-parent exon & CDS shared by t1 and t2
        writeln!(f, "chr1\ttest\texon\t10\t60\t.\t+\t.\tID=e1;Parent=t1,t2").unwrap();
        writeln!(f, "chr1\ttest\tCDS\t10\t60\t.\t+\t0\tID=c1;Parent=t1,t2").unwrap();
        writeln!(f, "##FASTA").unwrap();
        writeln!(f, ">chr1").unwrap();
        writeln!(f, "chr1\tbad\tgene\t1\t50\t.\t+\t.\tID=ignored").unwrap();
    }

    let mut genes = parse_gff3_file(&gff_in).unwrap();
    assert_eq!(genes.len(), 1);
    assert_eq!(genes[0].id, "g1");
    assert_eq!(genes[0].original_attributes["Note"][0], "café, a;b=c");
    assert_eq!(genes[0].transcripts.len(), 2);
    for tx in &genes[0].transcripts {
        assert_eq!(tx.exons.len(), 1);
        assert_eq!(tx.cds_regions.len(), 1);
    }
    // Inclusive CDS length: 60 - 10 + 1 = 51
    assert_eq!(genes[0].original_cds_lengths["t1"], 51);

    // Mark structural change so CAUTION Note (with commas) gets written & URL-encoded
    genes[0].has_structural_changes = true;
    validate_gene_models(&genes).unwrap();
    let mut writer = Gff3Writer::new(&gff_out).unwrap();
    writer.write_gene_models(&genes).unwrap();

    let reparsed = parse_gff3_file(&gff_out).unwrap();
    assert_eq!(reparsed.len(), 1);
    assert!(reparsed[0].original_attributes["Note"]
        .iter()
        .any(|n| n == "café, a;b=c"));
    assert!(reparsed[0].original_attributes["Note"]
        .iter()
        .any(|n| n.contains("CAUTION:")));
}

#[test]
fn test_compare_chromosome_names_numeric_suffix_and_pure_digits() {
    assert_eq!(
        compare_chromosome_names("2", "10"),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        compare_chromosome_names("chr2", "chr10"),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        compare_chromosome_names("scaffold_1", "scaffold_12"),
        std::cmp::Ordering::Less
    );
    assert_eq!(
        compare_chromosome_names("123", "124"),
        std::cmp::Ordering::Less
    );
}

#[test]
fn test_genome_get_subsequence_guards_invalid_bounds() {
    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: b"ATGTTTAAA".to_vec(),
    });
    assert!(genome
        .get_subsequence(&GenomicInterval {
            chromosome: "chr1".to_string(),
            start: 0,
            end: 3,
            strand: Strand::Forward,
        })
        .is_err());
    assert!(genome
        .get_subsequence(&GenomicInterval {
            chromosome: "chr1".to_string(),
            start: 5,
            end: 3,
            strand: Strand::Forward,
        })
        .is_err());
}

#[test]
fn test_reverse_strand_multi_exon_cds_validation_and_partial_phase() {
    // 5'->3' coding sequence on '-' strand: ATG GCA GAA TTT TAA (15 bp)
    // Split across two exons in transcription order: exonA (9 bp: ATGGCAGAA), exonB (6 bp: TTTTAA)
    let exon_a_rc = reverse_complement_bytes(b"ATGGCAGAA"); // TTCTGCCAT
    let exon_b_rc = reverse_complement_bytes(b"TTTTAA"); // TTAAAA
    let mut seq = vec![b'N'; 100];
    // Genomic order: exonB at 21..=26, intron at 27..=40, exonA at 41..=49
    seq[20..26].copy_from_slice(&exon_b_rc);
    seq[40..49].copy_from_slice(&exon_a_rc);

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });

    let tx = Transcript {
        id: "t_rev".to_string(),
        name: None,
        start: 21,
        end: 49,
        exons: vec![
            Exon {
                id: None,
                start: 21,
                end: 26,
            },
            Exon {
                id: None,
                start: 41,
                end: 49,
            },
        ],
        cds_regions: vec![
            CdsRegion {
                id: None,
                start: 21,
                end: 26,
                phase: Some(0),
            },
            CdsRegion {
                id: None,
                start: 41,
                end: 49,
                phase: Some(0),
            },
        ],
        five_prime_utr: None,
        three_prime_utr: None,
        original_attributes: HashMap::new(),
    };

    let code = GeneticCode::standard();
    let res = validate_cds(&tx, &genome, "chr1", Strand::Reverse, &code).unwrap();
    assert!(res.is_valid, "issues: {:?}", res.issues);
    assert_eq!(res.protein_sequence.as_deref(), Some("MAEF*"));

    // Lowercase codon matching
    assert_eq!(code.translate_codon("atg"), Some('M'));
    assert!(code.is_start_codon("atg"));
    assert!(code.is_stop_codon("tga"));
}

#[test]
fn test_bam_evidence_excludes_introns_and_uses_r1_r2_for_rf() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("reads.bam");

    // BAM uses "NC_000001.1" (len 500)
    // Forward gene on 100..=300:
    // RF library: R1 is Reverse (0x10 | 0x1 | 0x40 = 0x51), R2 is Forward (0x1 | 0x80 = 0x81).
    let r1 = make_record(
        b"pair1",
        0,
        99, // 1-based 100..=119, intron 120..=219 (100N), 220..=239
        CigarString(vec![
            Cigar::Match(20),
            Cigar::RefSkip(100),
            Cigar::Match(20),
        ]),
        0x1 | 0x10 | 0x40,
        60,
        Some(1),
    );
    let r2 = make_record(
        b"pair1",
        0,
        99,
        CigarString(vec![
            Cigar::Match(20),
            Cigar::RefSkip(100),
            Cigar::Match(20),
        ]),
        0x1 | 0x80,
        60,
        Some(1),
    );
    // Antisense noise read (R1 Forward) must be excluded on Forward gene under RF
    let antisense = make_record(
        b"noise",
        0,
        99,
        CigarString(vec![
            Cigar::Match(20),
            Cigar::RefSkip(100),
            Cigar::Match(20),
        ]),
        0x1 | 0x40,
        60,
        Some(1),
    );
    // Supplementary read must be excluded
    let supp = make_record(
        b"supp",
        0,
        99,
        CigarString(vec![Cigar::Match(20)]),
        0x1 | 0x10 | 0x40 | 0x800,
        60,
        Some(1),
    );

    write_indexed_bam(
        &bam_path,
        &[("NC_000001.1", 500)],
        vec![r1, r2, antisense, supp],
    );

    let mut reader = BamReader::new(&bam_path).unwrap();
    let region = GenomicInterval {
        chromosome: "NC_000001.1".to_string(),
        start: 100,
        end: 250,
        strand: Strand::Forward,
    };
    let (junctions, coverage) = reader
        .get_evidence_in_region_with_library_type(&region, LibraryType::PairedRF)
        .unwrap();

    // Both R1 and R2 should contribute to the exact same Forward junction!
    assert_eq!(junctions.len(), 1);
    assert_eq!(junctions[0].donor_pos, 119);
    assert_eq!(junctions[0].acceptor_pos, 220);
    assert_eq!(junctions[0].strand, Strand::Forward);
    assert_eq!(junctions[0].support_count, 2);

    // Exonic bases (100..=119 and 220..=239) have depth 2; intron (120..=219) has depth 0!
    assert_eq!(coverage[0], 2);
    assert_eq!(coverage[19], 2);
    assert_eq!(coverage[20], 0);
    assert_eq!(coverage[119], 0);
    assert_eq!(coverage[120], 2);
    assert_eq!(coverage[139], 2);

    // Strand inference sanity check
    assert_eq!(
        inferred_transcript_strand(Strand::Reverse, true, true, LibraryType::PairedRF),
        Strand::Forward
    );
    assert_eq!(
        inferred_transcript_strand(Strand::Forward, true, false, LibraryType::PairedRF),
        Strand::Forward
    );
}

#[test]
fn test_bam2hints_rf_r2_reverse_splice_sites_gap_discard_and_score() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("b2h.bam");

    // Reverse gene intron: 120..=219 (donor_end = 119, acceptor_start = 220)
    // On RF: R1 Forward => transcript Reverse; R2 Reverse => transcript Reverse
    let r1 = make_record(
        b"rev1",
        0,
        99, // 1-based 100..=119, 100N, 220..=249
        CigarString(vec![
            Cigar::Match(20),
            Cigar::RefSkip(100),
            Cigar::Match(30),
        ]),
        0x1 | 0x40,
        60,
        Some(1),
    );
    let r2 = make_record(
        b"rev2",
        0,
        99,
        CigarString(vec![
            Cigar::Match(20),
            Cigar::RefSkip(100),
            Cigar::Match(30),
        ]),
        0x1 | 0x10 | 0x80,
        60,
        Some(1),
    );
    // Ambiguous gap of 20 bp (max_gap_len=14 < 20 < min_intron_len=32) must be discarded
    let bad_gap = make_record(
        b"bad_gap",
        0,
        299,
        CigarString(vec![Cigar::Match(30), Cigar::RefSkip(20), Cigar::Match(30)]),
        0x1 | 0x40,
        60,
        Some(1),
    );
    // Single-block alignment of exact length 2 * exonpart_cutoff (20 bp) must NOT invert start > end
    let exact_2x = make_record(
        b"exact20",
        0,
        399,
        CigarString(vec![Cigar::Match(20)]),
        0x1 | 0x40,
        60,
        Some(1),
    );

    write_indexed_bam(&bam_path, &[("chr1", 600)], vec![r1, r2, bad_gap, exact_2x]);

    let config = Bam2HintsConfig {
        introns_only: false,
        splice_sites_on: true,
        score: 7.5,
        library_type: LibraryType::PairedRF,
        strand_bias: StrandBias::ReverseStranded,
        exonpart_cutoff: 10,
        ..Bam2HintsConfig::default()
    };

    let mut converter = Bam2HintsConverter::new(config);
    let mut reader = bam::Reader::from_path(&bam_path).unwrap();
    let header = reader.header().clone();
    let mut generated_flags = Vec::new();
    for rec in reader.records() {
        let rec = rec.unwrap();
        let flag = converter.process_bam_record(&rec, &header, None).unwrap();
        generated_flags.push(flag);
    }
    assert_eq!(generated_flags, vec![true, true, false, false]);

    let hints = converter.get_hints();
    let introns: Vec<_> = hints
        .iter()
        .filter(|h| h.hint_type == HintType::Intron)
        .collect();
    assert_eq!(introns.len(), 1);
    assert_eq!(introns[0].strand, Strand::Reverse);
    assert_eq!(introns[0].start, 120);
    assert_eq!(introns[0].end, 219);
    assert_eq!(introns[0].multiplicity, 2); // R1 + R2 combined
    assert_eq!(introns[0].score, 7.5);

    // On Reverse strand: DSS is at intron END (219), ASS is at intron START (120)!
    let dss = hints
        .iter()
        .find(|h| h.hint_type == HintType::DSS)
        .expect("dss hint");
    let ass = hints
        .iter()
        .find(|h| h.hint_type == HintType::ASS)
        .expect("ass hint");
    assert_eq!(dss.start, 219);
    assert_eq!(ass.start, 120);
    assert_eq!(dss.score, 7.5);
    assert_eq!(ass.score, 7.5);

    // Verify calling get_hints() a second time returns empty (intron_hints drained)
    assert!(converter.get_hints().is_empty());
}

#[test]
fn test_coverage_filter_and_remove_redundant_hints() {
    let hints = vec![
        AugustusHint::intron_hint("chr1".into(), 10, 50, Strand::Forward, "E".into(), 4, 2),
        AugustusHint::intron_hint("chr1".into(), 15, 40, Strand::Forward, "E".into(), 4, 1), // contained
        AugustusHint::intron_hint("chr1".into(), 20, 60, Strand::Forward, "E".into(), 4, 3),
        AugustusHint::intron_hint("chr1".into(), 100, 120, Strand::Forward, "E".into(), 4, 1),
    ];

    let dedup = remove_redundant_hints(hints.clone());
    assert_eq!(dedup.len(), 3);
    assert!(!dedup.iter().any(|h| h.start == 15 && h.end == 40));

    let mut buf = Vec::new();
    let mut writer = HintsWriter::new(&mut buf);
    writer.write_hints_with_coverage_filter(hints, 2).unwrap();
    let out = String::from_utf8(buf).unwrap();
    let lines: Vec<&str> = out.lines().collect();
    // At position 20..=40 three hints overlap; max_coverage=2 drops the third one (20..60).
    assert_eq!(lines.len(), 3);
}

#[test]
fn test_refinement_with_contig_map_softmasked_utr_extension_trim_and_reverse_cds_phase() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("refine.bam");

    // Soft-masked lowercase genome (length 600)
    // Forward gene "g_fwd" on GFF contig "contig_1" -> BAM contig "NC_001"
    //   Exon 1: 101..=250 (CDS 121..=249, 129 bp = 43 aa -> ATG ... TAA, Wait let's make 159 bp)
    //   Actually let's build a valid 2-exon forward gene + a valid 1-exon reverse gene
    let mut seq = vec![b'c'; 800]; // soft-masked lowercase filler
                                   // Forward gene: exon1 101..=200 (CDS 121..=200 = 80 bp), intron 201..=260 (gt...ag), exon2 261..=380 (CDS 261..=361 = 101 bp -> total 181, let's do 360 -> 100 bp -> total 180 bp!)
    seq[200..202].copy_from_slice(b"gt"); // lowercase soft-masked canonical donor
    seq[258..260].copy_from_slice(b"ag"); // lowercase soft-masked canonical acceptor
                                          // Put lowercase start codon at 121..=123 and stop codon at 358..=360
    seq[120..123].copy_from_slice(b"atg");
    seq[357..360].copy_from_slice(b"taa");

    // Reverse gene: exon1 501..=680 (180 bp CDS, no UTR), soft-masked
    // On '-' strand: 5' end is 680 (atg -> cat at 678..=680), 3' end is 501 (taa -> tta at 501..=503)
    seq[677..680].copy_from_slice(b"cat");
    seq[500..503].copy_from_slice(b"tta");

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "contig_1".to_string(),
        description: None,
        sequence: seq,
    });

    let mut contig_map = HashMap::new();
    contig_map.insert("contig_1".to_string(), "NC_001".to_string());

    // Build RF paired-end reads covering forward gene from 81..=400 (extending 5' by 20 bp and 3' by 20 bp!)
    // On forward gene, RF R1 is reverse (0x51), R2 is forward (0x81).
    let mut records = Vec::new();
    for i in 0..6 {
        // 5' extension coverage (81..=200) + intron (201..=260) + exon2 (261..=400)
        records.push(make_record(
            format!("f{}_r1", i).as_bytes(),
            0,
            80, // 1-based 81..=200, 60N, 261..=400
            CigarString(vec![
                Cigar::Match(120),
                Cigar::RefSkip(60),
                Cigar::Match(140),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            Some(1),
        ));
        records.push(make_record(
            format!("f{}_r2", i).as_bytes(),
            0,
            80,
            CigarString(vec![
                Cigar::Match(120),
                Cigar::RefSkip(60),
                Cigar::Match(140),
            ]),
            0x1 | 0x80,
            60,
            Some(1),
        ));
        // Reverse gene coverage from 481..=700 (extending both ends by 20 bp!)
        // On reverse gene, RF R1 is forward (0x41).
        records.push(make_record(
            format!("r{}_r1", i).as_bytes(),
            0,
            480,
            CigarString(vec![Cigar::Match(220)]),
            0x1 | 0x40,
            60,
            Some(1),
        ));
    }

    write_indexed_bam(&bam_path, &[("NC_001", 800)], records);

    let g_fwd = GeneModel {
        id: "g_fwd".to_string(),
        name: None,
        chromosome: "contig_1".to_string(),
        start: 101,
        end: 380,
        strand: Strand::Forward,
        transcripts: vec![Transcript {
            id: "g_fwd-T1".to_string(),
            name: None,
            start: 101,
            end: 380,
            exons: vec![
                Exon {
                    id: None,
                    start: 101,
                    end: 200,
                },
                Exon {
                    id: None,
                    start: 261,
                    end: 380,
                },
            ],
            cds_regions: vec![
                CdsRegion {
                    id: None,
                    start: 121,
                    end: 200,
                    phase: Some(0),
                },
                CdsRegion {
                    id: None,
                    start: 261,
                    end: 360,
                    phase: Some(1),
                },
            ],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("g_fwd-T1".to_string(), 180)]),
    };

    let g_rev = GeneModel {
        id: "g_rev".to_string(),
        name: None,
        chromosome: "contig_1".to_string(),
        start: 501,
        end: 680,
        strand: Strand::Reverse,
        transcripts: vec![Transcript {
            id: "g_rev-T1".to_string(),
            name: None,
            start: 501,
            end: 680,
            exons: vec![Exon {
                id: None,
                start: 501,
                end: 680,
            }],
            cds_regions: vec![CdsRegion {
                id: None,
                start: 501,
                end: 680,
                phase: Some(0),
            }],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("g_rev-T1".to_string(), 180)]),
    };

    // Mapped strand detection works even on reverse-strand-only gene set!
    let stats = get_alignment_stats_with_gene_models_mapped(
        &bam_path,
        std::slice::from_ref(&g_rev),
        0.65,
        1000,
        Some(&contig_map),
    )
    .unwrap();
    assert_eq!(stats.strand_bias, StrandBias::ReverseStranded);
    assert!(stats.strand_bias_ratio >= 0.99);

    let mut genes = vec![g_fwd, g_rev];
    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        max_utr_extension: 100,
        library_type: LibraryType::PairedRF,
        validate_splice_sites: true,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::with_contig_map(config, contig_map);
    let summary = engine
        .refine_gene_models_with_strand_bias(
            &mut genes,
            &bam_path,
            &genome,
            StrandBias::ReverseStranded,
        )
        .unwrap();

    assert_eq!(summary.genes_processed, 2);
    assert_eq!(summary.genes_failed, 0);
    assert_eq!(summary.transcripts_with_5utr_extension, 2);
    assert_eq!(summary.transcripts_with_3utr_extension, 2);

    // GFF3 chromosome name MUST remain "contig_1" (never mutated to "NC_001")
    assert_eq!(genes[0].chromosome, "contig_1");
    assert_eq!(genes[0].start, 81);
    assert_eq!(genes[0].end, 400);
    // Valid CDS MUST be preserved untouched during pure UTR extension
    assert_eq!(genes[0].transcripts[0].cds_regions[0].start, 121);
    assert_eq!(genes[0].transcripts[0].cds_regions[1].end, 360);

    assert_eq!(genes[1].chromosome, "contig_1");
    assert_eq!(genes[1].start, 481);
    assert_eq!(genes[1].end, 700);
    assert_eq!(genes[1].transcripts[0].cds_regions[0].start, 501);
    assert_eq!(genes[1].transcripts[0].cds_regions[0].end, 680);

    validate_gene_models(&genes).unwrap();
}

#[test]
fn test_utr_trimming_protects_cds_and_skips_unexpressed_genes() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("trim.bam");

    let mut seq = vec![b'a'; 500];
    seq[120..123].copy_from_slice(b"atg");
    seq[297..300].copy_from_slice(b"taa");
    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });

    // Coverage only on 116..=305 (annotated exon is 101..=330, CDS is 121..=300)
    // 5' UTR tip 101..=115 (15 bp) has 0 coverage -> should trim to 116 (NOT into CDS 121!)
    // 3' UTR tip 306..=330 (25 bp) has 0 coverage -> should trim to 305 (NOT into CDS 300!)
    // Second gene at 350..=450 has 0 coverage -> MUST NOT be trimmed!
    let mut records = Vec::new();
    for i in 0..6 {
        records.push(make_record(
            format!("t{}", i).as_bytes(),
            0,
            115, // 1-based 116..=305 (len 190)
            CigarString(vec![Cigar::Match(190)]),
            0x1 | 0x40,
            60,
            Some(1),
        ));
    }
    write_indexed_bam(&bam_path, &[("chr1", 500)], records);

    let g_expr = GeneModel {
        id: "g_expr".to_string(),
        name: None,
        chromosome: "chr1".to_string(),
        start: 101,
        end: 330,
        strand: Strand::Forward,
        transcripts: vec![Transcript {
            id: "g_expr-T1".to_string(),
            name: None,
            start: 101,
            end: 330,
            exons: vec![Exon {
                id: None,
                start: 101,
                end: 330,
            }],
            cds_regions: vec![CdsRegion {
                id: None,
                start: 121,
                end: 300,
                phase: Some(0),
            }],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("g_expr-T1".to_string(), 180)]),
    };

    let g_unexpr = GeneModel {
        id: "g_unexpr".to_string(),
        name: None,
        chromosome: "chr1".to_string(),
        start: 350,
        end: 450,
        strand: Strand::Forward,
        transcripts: vec![Transcript {
            id: "g_unexpr-T1".to_string(),
            name: None,
            start: 350,
            end: 450,
            exons: vec![Exon {
                id: None,
                start: 350,
                end: 450,
            }],
            cds_regions: vec![CdsRegion {
                id: None,
                start: 370,
                end: 429,
                phase: Some(0),
            }],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("g_unexpr-T1".to_string(), 60)]),
    };

    let mut genes = vec![g_expr, g_unexpr];
    let config = RefinementConfig {
        min_coverage: 5,
        max_utr_extension: 50,
        library_type: LibraryType::PairedFR,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::new(config);
    let summary = engine
        .refine_gene_models_with_strand_bias(
            &mut genes,
            &bam_path,
            &genome,
            StrandBias::ForwardStranded,
        )
        .unwrap();

    assert_eq!(summary.transcripts_with_5utr_trimming, 1);
    assert_eq!(summary.transcripts_with_3utr_trimming, 1);
    assert_eq!(genes[0].start, 116);
    assert_eq!(genes[0].end, 305);
    assert_eq!(genes[0].transcripts[0].cds_regions[0].start, 121);
    assert_eq!(genes[0].transcripts[0].cds_regions[0].end, 300);

    // Unexpressed gene completely untouched
    assert_eq!(genes[1].start, 350);
    assert_eq!(genes[1].end, 450);
    validate_gene_models(&genes).unwrap();
}

#[test]
fn test_splice_junction_utr_extension_adds_single_best_non_overlapping_exon() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("junc_utr.bam");

    let mut seq = vec![b'a'; 600];
    // Existing single-exon forward gene: 101..=250 (CDS 101..=250, 150 bp: ATG...TAA)
    seq[100..103].copy_from_slice(b"atg");
    seq[247..250].copy_from_slice(b"taa");
    // Candidate 3' UTR intron 1: 251..=320 (donor 250, acceptor 321, gt...ag) - support 6
    seq[250..252].copy_from_slice(b"gt");
    seq[318..320].copy_from_slice(b"ag");
    // Candidate 3' UTR intron 2: 251..=340 (donor 250, acceptor 341, gt...ag) - support 3
    seq[338..340].copy_from_slice(b"ag");

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });

    let mut records = Vec::new();
    // 6 spliced reads connecting 250 -> 321..=360 (strongest junction)
    for i in 0..6 {
        records.push(make_record(
            format!("best{}", i).as_bytes(),
            0,
            100, // 1-based 101..=250, 70N (251..=320), 321..=360 (40M)
            CigarString(vec![
                Cigar::Match(150),
                Cigar::RefSkip(70),
                Cigar::Match(40),
            ]),
            0x1 | 0x40,
            60,
            Some(1),
        ));
    }
    // 3 spliced reads connecting 250 -> 341..=360 (weaker junction)
    for i in 0..3 {
        records.push(make_record(
            format!("weak{}", i).as_bytes(),
            0,
            230, // 1-based 231..=250 (20M), 90N (251..=340), 341..=360 (20M)
            CigarString(vec![Cigar::Match(20), Cigar::RefSkip(90), Cigar::Match(20)]),
            0x1 | 0x40,
            60,
            Some(1),
        ));
    }
    write_indexed_bam(&bam_path, &[("chr1", 600)], records);

    let mut genes = vec![GeneModel {
        id: "g_junc".to_string(),
        name: None,
        chromosome: "chr1".to_string(),
        start: 101,
        end: 250,
        strand: Strand::Forward,
        transcripts: vec![Transcript {
            id: "g_junc-T1".to_string(),
            name: None,
            start: 101,
            end: 250,
            exons: vec![Exon {
                id: None,
                start: 101,
                end: 250,
            }],
            cds_regions: vec![CdsRegion {
                id: None,
                start: 101,
                end: 250,
                phase: Some(0),
            }],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("g_junc-T1".to_string(), 150)]),
    }];

    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        max_utr_extension: 200,
        library_type: LibraryType::PairedFR,
        validate_splice_sites: true,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::new(config);
    let summary = engine
        .refine_gene_models_with_strand_bias(
            &mut genes,
            &bam_path,
            &genome,
            StrandBias::ForwardStranded,
        )
        .unwrap();

    assert_eq!(summary.transcripts_with_3utr_extension, 1);
    let exons = &genes[0].transcripts[0].exons;
    // Only the single best junction exon (321..=360, inclusive end!) should be added
    assert_eq!(exons.len(), 2);
    assert_eq!((exons[0].start, exons[0].end), (101, 250));
    assert_eq!((exons[1].start, exons[1].end), (321, 360));
    validate_gene_models(&genes).unwrap();
}

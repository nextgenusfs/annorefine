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

fn build_orf(total_bp: usize) -> Vec<u8> {
    assert!(total_bp >= 6 && total_bp.is_multiple_of(3));
    let mut seq = Vec::with_capacity(total_bp);
    seq.extend_from_slice(b"ATG");
    let middle_codons = (total_bp - 6) / 3;
    for _ in 0..middle_codons {
        seq.extend_from_slice(b"GCA");
    }
    seq.extend_from_slice(b"TAA");
    seq
}

fn write_slice_1based(genome_seq: &mut [u8], start_1based: usize, data: &[u8]) {
    genome_seq[start_1based - 1..start_1based - 1 + data.len()].copy_from_slice(data);
}

#[test]
fn test_novel_genes_stranded_rf_multi_exon_intronless_antisense_and_missing_contig() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("novel_rf.bam");
    let gff_out = dir.path().join("novel_rf_out.gff3");

    let mut seq = vec![b'C'; 3200];

    // 1. Existing '+' gene at 101..=500 (CDS 121..=480 -> 360 bp)
    write_slice_1based(&mut seq, 121, &build_orf(360));

    // 2. Novel antisense '-' gene overlapping existing '+' gene at 131..=490
    //    3' UTR 131..=161, CDS 162..=461 (300 bp on '-'), 5' UTR 462..=490
    //    (Offset by 1 bp from existing '+' CDS so its TAA at 478..=480 doesn't form an in-frame '-' ATG at 476..=478.)
    let anti_cds_rc = reverse_complement_bytes(&build_orf(300));
    write_slice_1based(&mut seq, 162, &anti_cds_rc);

    // 3. Novel 3-exon '+' gene:
    //    Exon 1: 601..=740 (140 bp; 5' UTR 601..=630, CDS 631..=740 = 110 bp, phase 0)
    //    Intron 1: 741..=800 (60 bp, GT-AG)
    //    Exon 2: 801..=910 (110 bp; CDS 801..=910 = 110 bp, phase 1)
    //    Intron 2: 911..=980 (70 bp, GT-AG)
    //    Exon 3: 981..=1120 (140 bp; CDS 981..=1081 = 101 bp, phase 2; 3' UTR 1082..=1120)
    let fwd3_cds = build_orf(321); // 110 + 110 + 101 = 321 bp
    write_slice_1based(&mut seq, 631, &fwd3_cds[..110]);
    write_slice_1based(&mut seq, 741, b"GT");
    write_slice_1based(&mut seq, 799, b"AG");
    write_slice_1based(&mut seq, 801, &fwd3_cds[110..220]);
    write_slice_1based(&mut seq, 911, b"GT");
    write_slice_1based(&mut seq, 979, b"AG");
    write_slice_1based(&mut seq, 981, &fwd3_cds[220..321]);

    // 4. Novel 2-exon '-' gene:
    //    Exon 2 (3' end): 1301..=1450 (150 bp; 3' UTR 1301..=1344, CDS 1345..=1450 = 106 bp, phase 1)
    //    Intron: 1451..=1515 (65 bp, CT-AC)
    //    Exon 1 (5' end): 1516..=1680 (165 bp; CDS 1516..=1649 = 134 bp, phase 0; 5' UTR 1650..=1680)
    let rev2_cds = build_orf(240);
    let rev2_ex1_rc = reverse_complement_bytes(&rev2_cds[..134]);
    let rev2_ex2_rc = reverse_complement_bytes(&rev2_cds[134..240]);
    write_slice_1based(&mut seq, 1345, &rev2_ex2_rc);
    write_slice_1based(&mut seq, 1451, b"CT");
    write_slice_1based(&mut seq, 1514, b"AC");
    write_slice_1based(&mut seq, 1516, &rev2_ex1_rc);

    // 5. Novel intronless '+' gene: 1901..=2280 (5' UTR 1901..=1930, CDS 1931..=2230, 3' UTR 2231..=2280)
    write_slice_1based(&mut seq, 1931, &build_orf(300));

    // 6. Low-coverage '+' locus: 2501..=2850 (depth 6 < min_novel_gene_coverage 10)
    write_slice_1based(&mut seq, 2531, &build_orf(300));

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });
    // Contig absent from BAM header must be skipped without error
    genome.add_sequence(GenomeSequence {
        id: "chr_unmapped".to_string(),
        description: None,
        sequence: vec![b'A'; 500],
    });

    // Under PairedRF: R1 reverse (0x1|0x10|0x40) => Forward; R2 forward (0x1|0x80) => Forward.
    // Reverse transcript: R1 forward (0x1|0x40) => Reverse.
    let mut records = Vec::new();
    for i in 0..12 {
        // Existing '+' gene
        records.push(make_record(
            format!("ex_{i}").as_bytes(),
            0,
            100,
            CigarString(vec![Cigar::Match(400)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        // Novel antisense '-' gene
        records.push(make_record(
            format!("anti_{i}").as_bytes(),
            0,
            130,
            CigarString(vec![Cigar::Match(360)]),
            0x1 | 0x40,
            60,
            None,
        ));
        // Novel 3-exon '+' gene
        records.push(make_record(
            format!("fwd3_{i}").as_bytes(),
            0,
            600,
            CigarString(vec![
                Cigar::Match(140),
                Cigar::RefSkip(60),
                Cigar::Match(110),
                Cigar::RefSkip(70),
                Cigar::Match(140),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        // Novel 2-exon '-' gene
        records.push(make_record(
            format!("rev2_{i}").as_bytes(),
            0,
            1300,
            CigarString(vec![
                Cigar::Match(150),
                Cigar::RefSkip(65),
                Cigar::Match(165),
            ]),
            0x1 | 0x40,
            60,
            None,
        ));
        // Novel intronless '+' gene
        records.push(make_record(
            format!("intronless_{i}").as_bytes(),
            0,
            1900,
            CigarString(vec![Cigar::Match(380)]),
            0x1 | 0x80,
            60,
            None,
        ));
    }
    // Low-coverage locus (6 reads -> above min_coverage 5, below min_novel_gene_coverage 10)
    for i in 0..6 {
        records.push(make_record(
            format!("low_{i}").as_bytes(),
            0,
            2500,
            CigarString(vec![Cigar::Match(350)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    write_indexed_bam(&bam_path, &[("chr1", 3200)], records);

    let mut genes = vec![GeneModel {
        id: "existing_1".to_string(),
        name: None,
        chromosome: "chr1".to_string(),
        start: 101,
        end: 500,
        strand: Strand::Forward,
        transcripts: vec![Transcript {
            id: "existing_1-T1".to_string(),
            name: None,
            start: 101,
            end: 500,
            exons: vec![Exon {
                id: None,
                start: 101,
                end: 500,
            }],
            cds_regions: vec![CdsRegion {
                id: None,
                start: 121,
                end: 480,
                phase: Some(0),
            }],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("existing_1-T1".to_string(), 360)]),
    }];

    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        enable_novel_gene_detection: true,
        min_novel_gene_coverage: 10,
        min_novel_gene_length: 300,
        min_exon_length: 50,
        validate_splice_sites: true,
        library_type: LibraryType::PairedRF,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::new(config);
    let summary = engine
        .refine_gene_models_with_strand_bias(
            &mut genes,
            &bam_path,
            &genome,
            StrandBias::ReverseStranded,
        )
        .unwrap();

    assert_eq!(summary.novel_genes_detected, 4);
    assert_eq!(genes.len(), 5);
    assert!(summary.to_string().contains("Novel genes: 4"));

    let code = GeneticCode::standard();
    let novel_by_start: HashMap<u64, &GeneModel> = genes
        .iter()
        .filter(|g| g.id.starts_with("novel_"))
        .map(|g| (g.start, g))
        .collect();

    // Check antisense '-' gene
    let anti = novel_by_start[&131];
    assert_eq!(anti.strand, Strand::Reverse);
    assert_eq!(anti.end, 490);
    let anti_tx = &anti.transcripts[0];
    assert_eq!(anti_tx.exons.len(), 1);
    assert_eq!(
        (anti_tx.cds_regions[0].start, anti_tx.cds_regions[0].end),
        (162, 461)
    );
    assert!(anti_tx.five_prime_utr.is_some());
    assert!(anti_tx.three_prime_utr.is_some());
    assert!(
        validate_cds(anti_tx, &genome, "chr1", Strand::Reverse, &code)
            .unwrap()
            .is_valid
    );

    // Check 3-exon '+' gene
    let fwd3 = novel_by_start[&601];
    assert_eq!(fwd3.strand, Strand::Forward);
    let fwd3_tx = &fwd3.transcripts[0];
    assert_eq!(
        fwd3_tx
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(601, 740), (801, 910), (981, 1120)]
    );
    assert_eq!(
        fwd3_tx
            .cds_regions
            .iter()
            .map(|c| (c.start, c.end, c.phase))
            .collect::<Vec<_>>(),
        vec![
            (631, 740, Some(0)),
            (801, 910, Some(1)),
            (981, 1081, Some(2))
        ]
    );
    let f3_5 = fwd3_tx.five_prime_utr.as_ref().unwrap();
    let f3_3 = fwd3_tx.three_prime_utr.as_ref().unwrap();
    assert_eq!((f3_5[0].start, f3_5[0].end), (601, 630));
    assert_eq!((f3_3[0].start, f3_3[0].end), (1082, 1120));
    assert!(
        validate_cds(fwd3_tx, &genome, "chr1", Strand::Forward, &code)
            .unwrap()
            .is_valid
    );

    // Check 2-exon '-' gene
    let rev2 = novel_by_start[&1301];
    assert_eq!(rev2.strand, Strand::Reverse);
    let rev2_tx = &rev2.transcripts[0];
    assert_eq!(
        rev2_tx
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(1301, 1450), (1516, 1680)]
    );
    assert_eq!(
        rev2_tx
            .cds_regions
            .iter()
            .map(|c| (c.start, c.end, c.phase))
            .collect::<Vec<_>>(),
        vec![(1345, 1450, Some(1)), (1516, 1649, Some(0))]
    );
    let r2_5 = rev2_tx.five_prime_utr.as_ref().unwrap();
    let r2_3 = rev2_tx.three_prime_utr.as_ref().unwrap();
    assert_eq!((r2_5[0].start, r2_5[0].end), (1650, 1680));
    assert_eq!((r2_3[0].start, r2_3[0].end), (1301, 1344));
    assert!(
        validate_cds(rev2_tx, &genome, "chr1", Strand::Reverse, &code)
            .unwrap()
            .is_valid
    );

    // Check intronless '+' gene
    let intr = novel_by_start[&1901];
    assert_eq!(intr.strand, Strand::Forward);
    let intr_tx = &intr.transcripts[0];
    assert_eq!(intr_tx.exons.len(), 1);
    assert_eq!(
        (intr_tx.cds_regions[0].start, intr_tx.cds_regions[0].end),
        (1931, 2230)
    );
    assert!(intr_tx.five_prime_utr.is_some());
    assert!(intr_tx.three_prime_utr.is_some());
    assert!(
        validate_cds(intr_tx, &genome, "chr1", Strand::Forward, &code)
            .unwrap()
            .is_valid
    );

    // Low-coverage locus must be absent
    assert!(!novel_by_start.contains_key(&2501));

    // Validate and roundtrip through Gff3Writer
    validate_gene_models(&genes).unwrap();
    let mut writer = Gff3Writer::new(&gff_out).unwrap();
    writer.write_gene_models(&genes).unwrap();
    let reparsed = parse_gff3_file(&gff_out).unwrap();
    assert_eq!(reparsed.len(), 5);
}

#[test]
fn test_novel_genes_unstranded_uu_orientations_convergent_split_and_no_duplicate() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("novel_uu.bam");

    let mut seq = vec![b'C'; 2800];

    // 1. Existing '+' gene at 101..=450 — must NOT generate duplicate antisense novel gene under UU
    write_slice_1based(&mut seq, 131, &build_orf(240));

    // 2. Multi-exon '-' gene oriented via CT-AC: 601..=760, intron 761..=820, 821..=980
    let rev_multi = build_orf(240);
    write_slice_1based(
        &mut seq,
        641,
        &reverse_complement_bytes(&rev_multi[120..240]),
    );
    write_slice_1based(&mut seq, 761, b"CT");
    write_slice_1based(&mut seq, 819, b"AC");
    write_slice_1based(&mut seq, 821, &reverse_complement_bytes(&rev_multi[..120]));

    // 3. Intronless '-' gene (no forward ORF): 1151..=1530, reverse CDS 1191..=1490
    write_slice_1based(&mut seq, 1191, &reverse_complement_bytes(&build_orf(300)));

    // 4. Convergent '+' (GT-AG) and '-' (CT-AC) spliced genes connected by a low-coverage bridge
    //    '+' gene: 1701..=1860, intron 1861..=1920 (GT-AG), 1921..=2080
    let conv_fwd = build_orf(240);
    write_slice_1based(&mut seq, 1741, &conv_fwd[..120]);
    write_slice_1based(&mut seq, 1861, b"GT");
    write_slice_1based(&mut seq, 1919, b"AG");
    write_slice_1based(&mut seq, 1921, &conv_fwd[120..240]);

    //    '-' gene: 2101..=2260, intron 2261..=2320 (CT-AC), 2321..=2480
    let conv_rev = build_orf(240);
    write_slice_1based(
        &mut seq,
        2141,
        &reverse_complement_bytes(&conv_rev[120..240]),
    );
    write_slice_1based(&mut seq, 2261, b"CT");
    write_slice_1based(&mut seq, 2319, b"AC");
    write_slice_1based(&mut seq, 2321, &reverse_complement_bytes(&conv_rev[..120]));

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });

    let mut records = Vec::new();
    for i in 0..12 {
        records.push(make_record(
            format!("ex_{i}").as_bytes(),
            0,
            100,
            CigarString(vec![Cigar::Match(350)]),
            0x1 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("rm_{i}").as_bytes(),
            0,
            600,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(60),
                Cigar::Match(160),
            ]),
            0x1 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("ri_{i}").as_bytes(),
            0,
            1150,
            CigarString(vec![Cigar::Match(380)]),
            0x1 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("cf_{i}").as_bytes(),
            0,
            1700,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(60),
                Cigar::Match(160),
            ]),
            0x1 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("cr_{i}").as_bytes(),
            0,
            2100,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(60),
                Cigar::Match(160),
            ]),
            0x1 | 0x40,
            60,
            None,
        ));
    }
    // Depth-5 bridge merging convergent genes into one island (1701..=2480)
    for i in 0..5 {
        records.push(make_record(
            format!("bridge_{i}").as_bytes(),
            0,
            2070,
            CigarString(vec![Cigar::Match(45)]),
            0x1 | 0x40,
            60,
            None,
        ));
    }
    write_indexed_bam(&bam_path, &[("chr1", 2800)], records);

    let mut genes = vec![GeneModel {
        id: "existing_uu".to_string(),
        name: None,
        chromosome: "chr1".to_string(),
        start: 101,
        end: 450,
        strand: Strand::Forward,
        transcripts: vec![Transcript {
            id: "existing_uu-T1".to_string(),
            name: None,
            start: 101,
            end: 450,
            exons: vec![Exon {
                id: None,
                start: 101,
                end: 450,
            }],
            cds_regions: vec![CdsRegion {
                id: None,
                start: 131,
                end: 370,
                phase: Some(0),
            }],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("existing_uu-T1".to_string(), 240)]),
    }];

    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        enable_novel_gene_detection: true,
        min_novel_gene_coverage: 10,
        min_novel_gene_length: 300,
        min_exon_length: 50,
        validate_splice_sites: true,
        library_type: LibraryType::PairedUnstranded,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::new(config);
    let summary = engine
        .refine_gene_models_with_strand_bias(&mut genes, &bam_path, &genome, StrandBias::Unstranded)
        .unwrap();

    assert_eq!(summary.novel_genes_detected, 4);
    let novels: Vec<&GeneModel> = genes
        .iter()
        .filter(|g| g.id.starts_with("novel_"))
        .collect();
    assert!(novels.iter().all(|g| g.strand != Strand::Unknown));

    let code = GeneticCode::standard();
    for g in &novels {
        assert!(
            validate_cds(&g.transcripts[0], &genome, "chr1", g.strand, &code)
                .unwrap()
                .is_valid
        );
    }

    // No duplicate overlapping existing_uu (101..=450)
    assert!(novels.iter().all(|g| g.start > 450));
    // Multi-exon '-' gene
    let rm = novels.iter().find(|g| g.start == 601).unwrap();
    assert_eq!(rm.strand, Strand::Reverse);
    assert_eq!(rm.transcripts[0].exons.len(), 2);
    // Intronless '-' gene resolved via reverse ORF
    let ri = novels.iter().find(|g| g.start == 1151).unwrap();
    assert_eq!(ri.strand, Strand::Reverse);
    assert_eq!(ri.transcripts[0].exons.len(), 1);
    // Convergent '+' and '-' genes split cleanly
    let cf = novels.iter().find(|g| g.start == 1701).unwrap();
    assert_eq!(cf.strand, Strand::Forward);
    assert_eq!(cf.transcripts[0].exons.len(), 2);
    let cr = novels.iter().find(|g| g.end == 2480).unwrap();
    assert_eq!(cr.strand, Strand::Reverse);
    assert_eq!(cr.transcripts[0].exons.len(), 2);
    assert!(cf.end < cr.start);
    validate_gene_models(&genes).unwrap();
}

#[test]
fn test_novel_genes_contig_map_and_min_exon_length() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("novel_map.bam");

    let mut seq = vec![b'C'; 1300];

    // Locus 1: short 40 bp exon 1 (101..=140), intron 141..=200 (GT-AG), exon 2 201..=480 (280 bp)
    // Total spliced len = 320 bp >= 300, but exon 1 < min_exon_length (50) and exon 2 alone < 300 -> must reject!
    write_slice_1based(&mut seq, 141, b"GT");
    write_slice_1based(&mut seq, 199, b"AG");
    write_slice_1based(&mut seq, 211, &build_orf(240));

    // Locus 2: valid 2-exon '+' gene (701..=860, intron 861..=920 GT-AG, 921..=1080)
    let valid_orf = build_orf(240);
    write_slice_1based(&mut seq, 741, &valid_orf[..120]);
    write_slice_1based(&mut seq, 861, b"GT");
    write_slice_1based(&mut seq, 919, b"AG");
    write_slice_1based(&mut seq, 921, &valid_orf[120..240]);

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });

    let mut records = Vec::new();
    for i in 0..12 {
        records.push(make_record(
            format!("short_{i}").as_bytes(),
            0,
            100,
            CigarString(vec![
                Cigar::Match(40),
                Cigar::RefSkip(60),
                Cigar::Match(280),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("valid_{i}").as_bytes(),
            0,
            700,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(60),
                Cigar::Match(160),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    write_indexed_bam(&bam_path, &[("NC_000001.1", 1300)], records);

    let mut genes = Vec::new();
    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        enable_novel_gene_detection: true,
        min_novel_gene_coverage: 10,
        min_novel_gene_length: 300,
        min_exon_length: 50,
        validate_splice_sites: true,
        library_type: LibraryType::PairedRF,
        ..RefinementConfig::default()
    };
    let contig_map = HashMap::from([("chr1".to_string(), "NC_000001.1".to_string())]);
    let engine = RefinementEngine::with_contig_map(config, contig_map);
    let summary = engine
        .refine_gene_models_with_strand_bias(
            &mut genes,
            &bam_path,
            &genome,
            StrandBias::ReverseStranded,
        )
        .unwrap();

    assert_eq!(summary.novel_genes_detected, 1);
    assert_eq!(genes.len(), 1);
    assert_eq!(genes[0].chromosome, "chr1");
    assert_eq!((genes[0].start, genes[0].end), (701, 1080));
    assert_eq!(
        genes[0].transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(701, 860), (921, 1080)]
    );
    validate_gene_models(&genes).unwrap();
}

#[test]
fn test_novel_genes_filters_rf_strand_leakage_and_recovers_micro_exon_and_3prime_stop() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("novel_v2.bam");

    let mut seq = vec![b'C'; 2200];

    // 1. High-depth '+' locus (100x) with 10x '-' strand leakage (10/110 = 0.091 < 0.30).
    //    Place a valid ORF only on '-' to verify leakage filtering rejects the '-' call.
    write_slice_1based(&mut seq, 131, &reverse_complement_bytes(&build_orf(300)));

    // 2. 3-exon '+' gene with a 12 bp internal micro-exon under default min_exon_length = 50:
    //    Exon 1: 601..=740 (5' UTR 601..=630, CDS 631..=740 = 110 bp, phase 0)
    //    Intron 1: 741..=800 (60 bp, GT-AG)
    //    Exon 2: 801..=812 (12 bp micro-exon, CDS 801..=812 = 12 bp, phase 1)
    //    Intron 2: 813..=872 (60 bp, GT-AG)
    //    Exon 3: 873..=1030 (CDS 873..=990 = 118 bp, phase 1; 3' UTR 991..=1030)
    let micro_orf = build_orf(240);
    write_slice_1based(&mut seq, 631, &micro_orf[..110]);
    write_slice_1based(&mut seq, 741, b"GT");
    write_slice_1based(&mut seq, 799, b"AG");
    write_slice_1based(&mut seq, 801, &micro_orf[110..122]);
    write_slice_1based(&mut seq, 813, b"GT");
    write_slice_1based(&mut seq, 871, b"AG");
    write_slice_1based(&mut seq, 873, &micro_orf[122..240]);

    // 3. 2-exon '+' gene whose read coverage terminates 45 bp before its true stop codon:
    //    Exon 1: 1301..=1450 (5' UTR 1301..=1330, CDS 1331..=1450 = 120 bp, phase 0)
    //    Intron: 1451..=1510 (60 bp, GT-AG)
    //    Covered Exon 2: 1511..=1660 (150 bp; CDS 1511..=1660, no stop yet)
    //    True downstream stop codon ends at 1705 (+45 bp)
    let open_orf = build_orf(315); // 120 + 150 + 45 = 315 bp
    write_slice_1based(&mut seq, 1331, &open_orf[..120]);
    write_slice_1based(&mut seq, 1451, b"GT");
    write_slice_1based(&mut seq, 1509, b"AG");
    write_slice_1based(&mut seq, 1511, &open_orf[120..315]);

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });

    let mut records = Vec::new();
    // 100x '+' reads vs 10x '-' leakage reads on locus 1
    for i in 0..100 {
        records.push(make_record(
            format!("sense_{i}").as_bytes(),
            0,
            100,
            CigarString(vec![Cigar::Match(350)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    for i in 0..10 {
        records.push(make_record(
            format!("leak_{i}").as_bytes(),
            0,
            100,
            CigarString(vec![Cigar::Match(350)]),
            0x1 | 0x40,
            60,
            None,
        ));
    }
    // 12x reads for micro-exon gene and 3'-truncated gene
    for i in 0..12 {
        records.push(make_record(
            format!("micro_{i}").as_bytes(),
            0,
            600,
            CigarString(vec![
                Cigar::Match(140),
                Cigar::RefSkip(60),
                Cigar::Match(12),
                Cigar::RefSkip(60),
                Cigar::Match(158),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("trunc3_{i}").as_bytes(),
            0,
            1300,
            CigarString(vec![
                Cigar::Match(150),
                Cigar::RefSkip(60),
                Cigar::Match(150),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    write_indexed_bam(&bam_path, &[("chr1", 2200)], records);

    let mut genes = Vec::new();
    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        enable_novel_gene_detection: true,
        min_novel_gene_coverage: 10,
        min_novel_gene_length: 300,
        min_exon_length: 50,
        validate_splice_sites: true,
        library_type: LibraryType::PairedRF,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::new(config);
    let summary = engine
        .refine_gene_models_with_strand_bias(
            &mut genes,
            &bam_path,
            &genome,
            StrandBias::ReverseStranded,
        )
        .unwrap();

    assert_eq!(summary.novel_genes_detected, 2);
    assert!(genes.iter().all(|g| g.start > 450));

    let code = GeneticCode::standard();
    let micro = genes.iter().find(|g| g.start == 601).unwrap();
    assert_eq!(
        micro.transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(601, 740), (801, 812), (873, 1030)]
    );
    assert_eq!(
        micro.transcripts[0]
            .cds_regions
            .iter()
            .map(|c| (c.start, c.end, c.phase))
            .collect::<Vec<_>>(),
        vec![
            (631, 740, Some(0)),
            (801, 812, Some(1)),
            (873, 990, Some(1))
        ]
    );
    assert!(
        validate_cds(
            &micro.transcripts[0],
            &genome,
            "chr1",
            Strand::Forward,
            &code
        )
        .unwrap()
        .is_valid
    );

    let ext = genes.iter().find(|g| g.start == 1301).unwrap();
    assert_eq!(ext.end, 1705);
    assert_eq!(
        ext.transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(1301, 1450), (1511, 1705)]
    );
    assert_eq!(
        ext.transcripts[0]
            .cds_regions
            .iter()
            .map(|c| (c.start, c.end, c.phase))
            .collect::<Vec<_>>(),
        vec![(1331, 1450, Some(0)), (1511, 1705, Some(0))]
    );
    assert!(
        validate_cds(&ext.transcripts[0], &genome, "chr1", Strand::Forward, &code)
            .unwrap()
            .is_valid
    );
    validate_gene_models(&genes).unwrap();
}

#[test]
fn test_novel_genes_v3_pe_bridge_single_exon_orf_floor_taper_5prime_and_relative_junction() {
    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("novel_v3.bam");

    let mut seq = vec![b'C'; 3200];

    // 1. Single-exon '+' gene (101..=500, 300 bp CDS 131..=430) with a 60 bp 0x dip (261..=320)
    //    bridged by 4 proper-pair fragments.
    write_slice_1based(&mut seq, 131, &build_orf(300));

    // 2a. Single-exon '+' locus (701..=1020) with 210 bp ORF (< 300 bp single-exon floor) -> rejected
    write_slice_1based(&mut seq, 741, &build_orf(210));

    // 2b. Spliced 2-exon '+' gene (1201..=1360, GT-AG 1361..=1420, 1421..=1580) with 210 bp CDS
    //     (>= 150 bp multi-exon floor) -> accepted
    let short_spliced_orf = build_orf(210);
    write_slice_1based(&mut seq, 1256, &short_spliced_orf[..105]);
    write_slice_1based(&mut seq, 1361, b"GT");
    write_slice_1based(&mut seq, 1419, b"AG");
    write_slice_1based(&mut seq, 1421, &short_spliced_orf[105..210]);

    // 3. Single-exon '+' gene (1801..=2200, 330 bp CDS 1811..=2140) where high-depth (12x) reads
    //    start at 1831 (cutting off ATG at 1811) and 3x tapering reads extend leftward to 1801.
    write_slice_1based(&mut seq, 1811, &build_orf(330));

    // 4. Deep 150x single-exon '+' gene (2401..=2850, 399 bp CDS 2431..=2829) with 4 noisy
    //    canonical GT-AG split reads spanning 2551..=2610 (4/154 < 0.05 relative support).
    write_slice_1based(&mut seq, 2431, &build_orf(399));
    write_slice_1based(&mut seq, 2551, b"GT");
    write_slice_1based(&mut seq, 2609, b"AG");

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });

    let mut records = Vec::new();
    // Locus 1: 12x left (101..=260), 12x right (321..=500); 4 left reads are proper pairs spanning 101..=500
    for i in 0..12 {
        let mut rec = make_record(
            format!("pe_l_{i}").as_bytes(),
            0,
            100,
            CigarString(vec![Cigar::Match(160)]),
            if i < 4 {
                0x1 | 0x2 | 0x10 | 0x40
            } else {
                0x1 | 0x10 | 0x40
            },
            60,
            None,
        );
        if i < 4 {
            rec.set_mtid(0);
            rec.set_mpos(320);
            rec.set_insert_size(400);
        }
        records.push(rec);
        records.push(make_record(
            format!("pe_r_{i}").as_bytes(),
            0,
            320,
            CigarString(vec![Cigar::Match(180)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }

    // Locus 2a & 2b: 12x reads each
    for i in 0..12 {
        records.push(make_record(
            format!("short_single_{i}").as_bytes(),
            0,
            700,
            CigarString(vec![Cigar::Match(320)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("short_multi_{i}").as_bytes(),
            0,
            1200,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(60),
                Cigar::Match(160),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }

    // Locus 3: 12x core reads (1831..=2200) + 3x tapering reads (1801..=1860)
    for i in 0..12 {
        records.push(make_record(
            format!("taper_core_{i}").as_bytes(),
            0,
            1830,
            CigarString(vec![Cigar::Match(370)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    for i in 0..3 {
        records.push(make_record(
            format!("taper_left_{i}").as_bytes(),
            0,
            1800,
            CigarString(vec![Cigar::Match(60)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }

    // Locus 4: 150x unspliced reads (2401..=2850) + 4 noisy split reads (2551..=2610 intron)
    for i in 0..150 {
        records.push(make_record(
            format!("deep_{i}").as_bytes(),
            0,
            2400,
            CigarString(vec![Cigar::Match(450)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    for i in 0..4 {
        records.push(make_record(
            format!("noise_junc_{i}").as_bytes(),
            0,
            2400,
            CigarString(vec![
                Cigar::Match(150),
                Cigar::RefSkip(60),
                Cigar::Match(240),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    write_indexed_bam(&bam_path, &[("chr1", 3200)], records);

    let mut genes = Vec::new();
    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        enable_novel_gene_detection: true,
        min_novel_gene_coverage: 10,
        min_novel_gene_length: 300,
        min_exon_length: 50,
        validate_splice_sites: true,
        library_type: LibraryType::PairedRF,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::new(config);
    let summary = engine
        .refine_gene_models_with_strand_bias(
            &mut genes,
            &bam_path,
            &genome,
            StrandBias::ReverseStranded,
        )
        .unwrap();

    assert_eq!(summary.novel_genes_detected, 4);
    let by_start: HashMap<u64, &GeneModel> = genes.iter().map(|g| (g.start, g)).collect();
    let code = GeneticCode::standard();

    // 1. PE-bridged gene healed into 1 intact single-exon model
    let pe = by_start[&101];
    assert_eq!((pe.start, pe.end), (101, 500));
    assert_eq!(pe.transcripts[0].exons.len(), 1);
    assert_eq!(
        (
            pe.transcripts[0].cds_regions[0].start,
            pe.transcripts[0].cds_regions[0].end
        ),
        (131, 430)
    );
    assert!(
        validate_cds(&pe.transcripts[0], &genome, "chr1", Strand::Forward, &code)
            .unwrap()
            .is_valid
    );

    // 2a. Short single-exon ORF (< 300 bp) rejected
    assert!(!by_start.contains_key(&701));

    // 2b. Short spliced gene (210 bp CDS >= 150 bp) accepted
    let sm = by_start[&1201];
    assert_eq!(sm.transcripts[0].exons.len(), 2);
    assert_eq!(
        sm.transcripts[0]
            .cds_regions
            .iter()
            .map(|c| (c.start, c.end, c.phase))
            .collect::<Vec<_>>(),
        vec![(1256, 1360, Some(0)), (1421, 1525, Some(0))]
    );
    assert!(
        validate_cds(&sm.transcripts[0], &genome, "chr1", Strand::Forward, &code)
            .unwrap()
            .is_valid
    );

    // 3. 5' taper extension recovers ATG at 1811
    let tp = by_start[&1801];
    assert_eq!((tp.start, tp.end), (1801, 2200));
    assert_eq!(
        (
            tp.transcripts[0].cds_regions[0].start,
            tp.transcripts[0].cds_regions[0].end
        ),
        (1811, 2140)
    );
    assert!(
        validate_cds(&tp.transcripts[0], &genome, "chr1", Strand::Forward, &code)
            .unwrap()
            .is_valid
    );

    // 4. Relative junction filter rejects 4/154 noisy split reads -> emitted as single-exon
    let dp = by_start[&2401];
    assert_eq!((dp.start, dp.end), (2401, 2850));
    assert_eq!(dp.transcripts[0].exons.len(), 1);
    assert_eq!(
        (
            dp.transcripts[0].cds_regions[0].start,
            dp.transcripts[0].cds_regions[0].end
        ),
        (2431, 2829)
    );
    assert!(
        validate_cds(&dp.transcripts[0], &genome, "chr1", Strand::Forward, &code)
            .unwrap()
            .is_valid
    );
    validate_gene_models(&genes).unwrap();
}

#[test]
fn test_detect_novel_genes_from_fasta_matches_in_memory_across_bundles() {
    use annorefine::fasta::FastaContigIndex;
    use annorefine::novel_genes::{detect_novel_genes, detect_novel_genes_from_fasta};

    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("bundles.bam");
    let fasta_path = dir.path().join("bundles.fa");

    let mut seq = vec![b'C'; 4200];

    // Bundle 1: Overlapping '+' and '-' genes (101..=480)
    // '+' gene: 101..=480 (300 bp CDS 131..=430)
    write_slice_1based(&mut seq, 131, &build_orf(300));
    // '-' antisense gene: 101..=480 (300 bp CDS shifted by 1 bp to avoid upstream in-frame ATG)
    let anti_orf = build_orf(300);
    // Keep separate antisense region (105..=485) with valid RC ORF so both strands emit inside bundle 1
    write_slice_1based(&mut seq, 152, &reverse_complement_bytes(&anti_orf));

    // Bundle 2 (> 600 bp gap after 480): spliced '+' gene with a 900 bp intron (> BUNDLE_FLUSH_GAP 600)
    // Exon 1: 1401..=1560 (CDS 1441..=1560 = 120 bp)
    // Intron: 1561..=2460 (900 bp, GT-AG)
    // Exon 2: 2461..=2620 (CDS 2461..=2580 = 120 bp)
    let long_intron_orf = build_orf(240);
    write_slice_1based(&mut seq, 1441, &long_intron_orf[..120]);
    write_slice_1based(&mut seq, 1561, b"GT");
    write_slice_1based(&mut seq, 2459, b"AG");
    write_slice_1based(&mut seq, 2461, &long_intron_orf[120..240]);

    // Bundle 3 (> 600 bp gap after 2620): single-exon '+' gene at 3501..=3880 (300 bp CDS 3531..=3830)
    write_slice_1based(&mut seq, 3531, &build_orf(300));

    let mut f = std::fs::File::create(&fasta_path).unwrap();
    writeln!(f, ">chr1 bundle test").unwrap();
    for chunk in seq.chunks(80) {
        f.write_all(chunk).unwrap();
        writeln!(f).unwrap();
    }
    writeln!(f, ">chr_missing").unwrap();
    writeln!(f, "ACGTACGTACGT").unwrap();
    f.flush().unwrap();

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: Some("bundle test".to_string()),
        sequence: seq,
    });
    genome.add_sequence(GenomeSequence {
        id: "chr_missing".to_string(),
        description: None,
        sequence: b"ACGTACGTACGT".to_vec(),
    });

    let mut records = Vec::new();
    for i in 0..12 {
        // Bundle 1 '+' and '-'
        records.push(make_record(
            format!("b1p_{i}").as_bytes(),
            0,
            100,
            CigarString(vec![Cigar::Match(380)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("b1m_{i}").as_bytes(),
            0,
            110,
            CigarString(vec![Cigar::Match(375)]),
            0x1 | 0x40,
            60,
            None,
        ));
        // Bundle 2 spliced '+' across 900 bp intron
        records.push(make_record(
            format!("b2_{i}").as_bytes(),
            0,
            1400,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(900),
                Cigar::Match(160),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        // Bundle 3 single-exon '+'
        records.push(make_record(
            format!("b3_{i}").as_bytes(),
            0,
            3500,
            CigarString(vec![Cigar::Match(380)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    // Lone 1x intergenic read spanning bundle boundary 1 -> 2
    records.push(make_record(
        b"bg_1x",
        0,
        600,
        CigarString(vec![Cigar::Match(700)]),
        0x1 | 0x10 | 0x40,
        60,
        None,
    ));
    write_indexed_bam(&bam_path, &[("chr1", 4200)], records);

    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        enable_novel_gene_detection: true,
        min_novel_gene_coverage: 10,
        min_novel_gene_length: 300,
        min_exon_length: 50,
        validate_splice_sites: true,
        library_type: LibraryType::PairedRF,
        ..RefinementConfig::default()
    };
    let contig_map = HashMap::new();
    let fasta_index = FastaContigIndex::from_path(&fasta_path).unwrap();

    let in_mem = detect_novel_genes(
        &config,
        &contig_map,
        &[],
        &bam_path,
        &genome,
        LibraryType::PairedRF,
    )
    .unwrap();
    let streamed = detect_novel_genes_from_fasta(
        &config,
        &contig_map,
        &[],
        &bam_path,
        &fasta_index,
        LibraryType::PairedRF,
    )
    .unwrap();

    assert!(in_mem.len() >= 3);
    assert_eq!(in_mem.len(), streamed.len());
    for (a, b) in in_mem.iter().zip(streamed.iter()) {
        assert_eq!(a.id, b.id);
        assert_eq!(a.chromosome, b.chromosome);
        assert_eq!((a.start, a.end, a.strand), (b.start, b.end, b.strand));
        assert_eq!(
            a.transcripts[0]
                .exons
                .iter()
                .map(|e| (e.start, e.end))
                .collect::<Vec<_>>(),
            b.transcripts[0]
                .exons
                .iter()
                .map(|e| (e.start, e.end))
                .collect::<Vec<_>>()
        );
        assert_eq!(
            a.transcripts[0]
                .cds_regions
                .iter()
                .map(|c| (c.start, c.end, c.phase))
                .collect::<Vec<_>>(),
            b.transcripts[0]
                .cds_regions
                .iter()
                .map(|c| (c.start, c.end, c.phase))
                .collect::<Vec<_>>()
        );
    }
    // Verify bundle 2 (900 bp intron > 600 bp flush gap) was assembled intact
    assert!(streamed
        .iter()
        .any(|g| g.start == 1401 && g.end == 2620 && g.transcripts[0].exons.len() == 2));
    // Verify bundle 3 was emitted after bundle 2 flush
    assert!(streamed.iter().any(|g| g.start == 3501 && g.end == 3880));
    validate_gene_models(&streamed).unwrap();
}

#[test]
fn test_refine_streaming_and_from_fasta_matches_per_gene_in_memory() {
    use annorefine::fasta::FastaContigIndex;

    let dir = tempdir().unwrap();
    let bam_path = dir.path().join("refine_stream.bam");
    let fasta_path = dir.path().join("refine_stream.fa");

    let chrom_len = 30_000usize;
    let mut seq = vec![b'C'; chrom_len];
    let mut genes = Vec::new();
    let mut records = Vec::new();

    // Helper to push a simple single-exon '+' gene with 240 bp CDS
    let add_single_gene = |id: &str,
                           g_start: usize,
                           g_end: usize,
                           cds_start: usize,
                           seq: &mut [u8],
                           genes: &mut Vec<GeneModel>| {
        write_slice_1based(seq, cds_start, &build_orf(240));
        genes.push(GeneModel {
            id: id.to_string(),
            name: None,
            chromosome: "chr1".to_string(),
            start: g_start as u64,
            end: g_end as u64,
            strand: Strand::Forward,
            transcripts: vec![Transcript {
                id: format!("{id}-T1"),
                name: None,
                start: g_start as u64,
                end: g_end as u64,
                exons: vec![Exon {
                    id: None,
                    start: g_start as u64,
                    end: g_end as u64,
                }],
                cds_regions: vec![CdsRegion {
                    id: None,
                    start: cds_start as u64,
                    end: (cds_start + 239) as u64,
                    phase: Some(0),
                }],
                five_prime_utr: None,
                three_prime_utr: None,
                original_attributes: HashMap::new(),
            }],
            original_attributes: HashMap::new(),
            has_structural_changes: false,
            original_cds_lengths: HashMap::from([(format!("{id}-T1"), 240)]),
        });
    };

    // 1. Gene 0: multi-exon '+' gene (1001..=1460) with 5' UTR extension (1001 -> 921) and 3' UTR trimming (1460 -> 1410)
    let g0_orf = build_orf(240);
    write_slice_1based(&mut seq, 1021, &g0_orf[..120]);
    write_slice_1based(&mut seq, 1141, b"GT");
    write_slice_1based(&mut seq, 1199, b"AG");
    write_slice_1based(&mut seq, 1201, &g0_orf[120..240]);
    genes.push(GeneModel {
        id: "g0".to_string(),
        name: None,
        chromosome: "chr1".to_string(),
        start: 1001,
        end: 1460,
        strand: Strand::Forward,
        transcripts: vec![Transcript {
            id: "g0-T1".to_string(),
            name: None,
            start: 1001,
            end: 1460,
            exons: vec![
                Exon {
                    id: None,
                    start: 1001,
                    end: 1140,
                },
                Exon {
                    id: None,
                    start: 1201,
                    end: 1460,
                },
            ],
            cds_regions: vec![
                CdsRegion {
                    id: None,
                    start: 1021,
                    end: 1140,
                    phase: Some(0),
                },
                CdsRegion {
                    id: None,
                    start: 1201,
                    end: 1320,
                    phase: Some(0),
                },
            ],
            five_prime_utr: None,
            three_prime_utr: None,
            original_attributes: HashMap::new(),
        }],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths: HashMap::from([("g0-T1".to_string(), 240)]),
    });
    for i in 0..8 {
        records.push(make_record(
            format!("g0_{i}").as_bytes(),
            0,
            920, // 1-based 921..=1140, intron 1141..=1200, 1201..=1410
            CigarString(vec![
                Cigar::Match(220),
                Cigar::RefSkip(60),
                Cigar::Match(210),
            ]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }

    // 2. Genes 1 & 2: adjacent/overlapping extended windows (3001..=3340 and 3501..=3840)
    add_single_gene("g1", 3001, 3340, 3051, &mut seq, &mut genes);
    add_single_gene("g2", 3501, 3840, 3551, &mut seq, &mut genes);
    // Add a long-intron read spanning across gene 1 into gene 2 (triggers early activation of g2)
    for i in 0..6 {
        records.push(make_record(
            format!("g1_{i}").as_bytes(),
            0,
            2960, // 1-based 2961..=3340 (5' extends g1 to 2961)
            CigarString(vec![Cigar::Match(380)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
        records.push(make_record(
            format!("g2_{i}").as_bytes(),
            0,
            3500, // 1-based 3501..=3900 (3' extends g2 to 3900)
            CigarString(vec![Cigar::Match(400)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }
    // Single long-intron read starting at 2800 and ending at 6600 (activates a downstream gene early)
    records.push(make_record(
        b"long_span",
        0,
        2799,
        CigarString(vec![
            Cigar::Match(100),
            Cigar::RefSkip(3600),
            Cigar::Match(100),
        ]),
        0x1 | 0x10 | 0x40,
        60,
        None,
    ));

    // 3. Gene 3: zero-coverage gene (5001..=5340) — must remain untouched
    add_single_gene("g3_zero", 5001, 5340, 5051, &mut seq, &mut genes);

    // 4. Gene 4: downstream gene touched by the long-intron read's right block (6450..=6790)
    add_single_gene("g4_downstream", 6451, 6790, 6501, &mut seq, &mut genes);
    for i in 0..6 {
        records.push(make_record(
            format!("g4_{i}").as_bytes(),
            0,
            6450,
            CigarString(vec![Cigar::Match(380)]),
            0x1 | 0x10 | 0x40,
            60,
            None,
        ));
    }

    // 5. Pad to 18 genes total (>= STREAMING_MIN_GENES_PER_CHROM = 16)
    for k in 5..18 {
        let start = 8001 + (k - 5) * 1500;
        add_single_gene(
            &format!("g{k}"),
            start,
            start + 339,
            start + 50,
            &mut seq,
            &mut genes,
        );
        if k % 2 == 0 {
            for i in 0..6 {
                records.push(make_record(
                    format!("g{k}_{i}").as_bytes(),
                    0,
                    (start - 40 - 1) as i64,
                    CigarString(vec![Cigar::Match(420)]),
                    0x1 | 0x10 | 0x40,
                    60,
                    None,
                ));
            }
        }
    }

    let mut f = std::fs::File::create(&fasta_path).unwrap();
    writeln!(f, ">chr1").unwrap();
    for chunk in seq.chunks(80) {
        f.write_all(chunk).unwrap();
        writeln!(f).unwrap();
    }
    f.flush().unwrap();
    write_indexed_bam(&bam_path, &[("chr1", chrom_len)], records);

    let mut genome = Genome::new();
    genome.add_sequence(GenomeSequence {
        id: "chr1".to_string(),
        description: None,
        sequence: seq,
    });
    let fasta_index = FastaContigIndex::from_path(&fasta_path).unwrap();

    let config = RefinementConfig {
        min_coverage: 5,
        min_splice_support: 3,
        max_utr_extension: 200,
        enable_novel_gene_detection: false,
        library_type: LibraryType::PairedRF,
        ..RefinementConfig::default()
    };
    let engine = RefinementEngine::new(config);

    let mut genes_mem = genes.clone();
    let mut genes_fasta = genes;
    let sum_mem = engine
        .refine_gene_models_with_strand_bias(
            &mut genes_mem,
            &bam_path,
            &genome,
            StrandBias::ReverseStranded,
        )
        .unwrap();
    let sum_fasta = engine
        .refine_gene_models_with_strand_bias_from_fasta(
            &mut genes_fasta,
            &bam_path,
            &fasta_index,
            StrandBias::ReverseStranded,
        )
        .unwrap();

    assert_eq!(sum_mem.to_string(), sum_fasta.to_string());
    assert_eq!(sum_fasta.genes_processed, 18);
    assert_eq!(sum_fasta.genes_failed, 0);
    for (a, b) in genes_mem.iter().zip(genes_fasta.iter()) {
        assert_eq!(a.id, b.id);
        assert_eq!((a.start, a.end), (b.start, b.end));
        assert_eq!(
            a.transcripts[0]
                .exons
                .iter()
                .map(|e| (e.start, e.end))
                .collect::<Vec<_>>(),
            b.transcripts[0]
                .exons
                .iter()
                .map(|e| (e.start, e.end))
                .collect::<Vec<_>>()
        );
    }

    // Spot-check key streaming edge cases
    let by_id: HashMap<&str, &GeneModel> = genes_fasta.iter().map(|g| (g.id.as_str(), g)).collect();
    assert_eq!(
        by_id["g0"].transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(921, 1140), (1201, 1410)]
    );
    assert_eq!((by_id["g1"].start, by_id["g1"].end), (2961, 3340));
    assert_eq!((by_id["g2"].start, by_id["g2"].end), (3501, 3900));
    assert_eq!((by_id["g3_zero"].start, by_id["g3_zero"].end), (5001, 5340));
    assert_eq!(
        (by_id["g4_downstream"].start, by_id["g4_downstream"].end),
        (6451, 6830)
    );
    validate_gene_models(&genes_fasta).unwrap();
}

#[test]
fn test_long_read_ont_denovo_pipeline() {
    use annorefine::fasta::FastaContigIndex;
    use annorefine::novel_genes::detect_novel_genes_from_fasta;
    use rust_htslib::bam::record::Aux;

    let tmp = tempdir().unwrap();
    let fasta_path = tmp.path().join("ont_genome.fa");
    let bam_path = tmp.path().join("ont_reads.bam");

    let chrom_len = 3600usize;
    let mut seq = vec![b'C'; chrom_len];

    // Gene 1: 3-exon '+' gene (101..=220, intron 221..=280, 281..=400, intron 401..=460, 461..=580)
    // CDS: 300 bp across exons 1-3 (40bp 5'UTR, 80+120+100=300bp CDS, 20bp 3'UTR)
    let mut orf3 = Vec::new();
    orf3.extend_from_slice(b"ATG");
    for _ in 0..98 {
        orf3.extend_from_slice(b"GCA");
    }
    orf3.extend_from_slice(b"TAA");
    assert_eq!(orf3.len(), 300);
    seq[140..220].copy_from_slice(&orf3[0..80]);
    seq[220..222].copy_from_slice(b"GT");
    seq[278..280].copy_from_slice(b"AG");
    seq[280..400].copy_from_slice(&orf3[80..200]);
    seq[400..402].copy_from_slice(b"GT");
    seq[458..460].copy_from_slice(b"AG");
    seq[460..560].copy_from_slice(&orf3[200..300]);

    // Gene 2: adjacent 2-exon '+' gene (901..=1060, intron 1061..=1120, 1121..=1280)
    // CDS: 240 bp (40bp 5'UTR, 120+120=240bp CDS, 40bp 3'UTR)
    let mut orf2 = Vec::new();
    orf2.extend_from_slice(b"ATG");
    for _ in 0..78 {
        orf2.extend_from_slice(b"GCA");
    }
    orf2.extend_from_slice(b"TAA");
    assert_eq!(orf2.len(), 240);
    seq[940..1060].copy_from_slice(&orf2[0..120]);
    seq[1060..1062].copy_from_slice(b"GT");
    seq[1118..1120].copy_from_slice(b"AG");
    seq[1120..1240].copy_from_slice(&orf2[120..240]);

    // Gene 3: 2-exon '-' gene (1801..=1960, intron 1961..=2020 [CT-AC], 2021..=2180)
    let rev_orf2 = annorefine::types::reverse_complement_bytes(&orf2);
    seq[1840..1960].copy_from_slice(&rev_orf2[0..120]);
    seq[1960..1962].copy_from_slice(b"CT");
    seq[2018..2020].copy_from_slice(b"AC");
    seq[2020..2140].copy_from_slice(&rev_orf2[120..240]);

    // Gene 4: single-exon '+' gene without ts tag (2701..=3080, CDS 2731..=3030 = 300 bp)
    seq[2730..3030].copy_from_slice(&orf3);

    let mut f = std::fs::File::create(&fasta_path).unwrap();
    writeln!(f, ">chr1").unwrap();
    for chunk in seq.chunks(80) {
        f.write_all(chunk).unwrap();
        writeln!(f).unwrap();
    }
    f.flush().unwrap();

    let mut records = Vec::new();
    // Gene 1: 2 full-length reads + 1 jittered (-2 bp on intron 1) + 1 5'-truncated read (intron 2 only)
    for i in 0..2 {
        let mut r = make_record(
            format!("g1_full_{}", i).as_bytes(),
            0,
            100,
            CigarString(vec![
                Cigar::Match(120),
                Cigar::RefSkip(60),
                Cigar::Match(120),
                Cigar::RefSkip(60),
                Cigar::Match(120),
            ]),
            0,
            60,
            None,
        );
        r.push_aux(b"ts", Aux::Char(b'+')).unwrap();
        records.push(r);
    }
    let mut r_jit = make_record(
        b"g1_jit",
        0,
        100,
        CigarString(vec![
            Cigar::Match(118),
            Cigar::RefSkip(60),
            Cigar::Match(122),
            Cigar::RefSkip(60),
            Cigar::Match(120),
        ]),
        0,
        60,
        None,
    );
    r_jit.push_aux(b"ts", Aux::Char(b'+')).unwrap();
    records.push(r_jit);

    let mut r_trunc = make_record(
        b"g1_trunc",
        0,
        300,
        CigarString(vec![
            Cigar::Match(100),
            Cigar::RefSkip(60),
            Cigar::Match(120),
        ]),
        0,
        60,
        None,
    );
    r_trunc.push_aux(b"ts", Aux::Char(b'+')).unwrap();
    records.push(r_trunc);

    // Gene 2: 3 full-length '+' reads (reverse-aligned with ts:A:- => genomic '+')
    for i in 0..3 {
        let mut r = make_record(
            format!("g2_{}", i).as_bytes(),
            0,
            900,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(60),
                Cigar::Match(160),
            ]),
            0x10,
            60,
            None,
        );
        r.push_aux(b"ts", Aux::Char(b'-')).unwrap();
        records.push(r);
    }

    // 1-read chimeric read-through bridging Gene 1 and Gene 2 (must be suppressed)
    let mut r_chim = make_record(
        b"chim_1_2",
        0,
        100,
        CigarString(vec![
            Cigar::Match(120),
            Cigar::RefSkip(60),
            Cigar::Match(120),
            Cigar::RefSkip(60),
            Cigar::Match(600),
            Cigar::RefSkip(60),
            Cigar::Match(160),
        ]),
        0,
        60,
        None,
    );
    r_chim.push_aux(b"ts", Aux::Char(b'+')).unwrap();
    records.push(r_chim);

    // Gene 3: 3 full-length '-' reads (reverse-aligned with ts:A:+ => genomic '-')
    for i in 0..3 {
        let mut r = make_record(
            format!("g3_{}", i).as_bytes(),
            0,
            1800,
            CigarString(vec![
                Cigar::Match(160),
                Cigar::RefSkip(60),
                Cigar::Match(160),
            ]),
            0x10,
            60,
            None,
        );
        r.push_aux(b"ts", Aux::Char(b'+')).unwrap();
        records.push(r);
    }

    // Gene 4: 3 unspliced reads with NO ts tag (resolved via ORF)
    for i in 0..3 {
        records.push(make_record(
            format!("g4_{}", i).as_bytes(),
            0,
            2700,
            CigarString(vec![Cigar::Match(380)]),
            0,
            60,
            None,
        ));
    }

    write_indexed_bam(&bam_path, &[("chr1", chrom_len)], records);
    let fasta_index = FastaContigIndex::from_path(&fasta_path).unwrap();

    let config = RefinementConfig {
        min_coverage: 2,
        min_novel_gene_coverage: 3,
        min_splice_support: 2,
        min_novel_gene_length: 300,
        min_exon_length: 50,
        validate_splice_sites: true,
        library_type: LibraryType::SingleUnstranded,
        long_reads: true,
        ..RefinementConfig::default()
    };

    let genes = detect_novel_genes_from_fasta(
        &config,
        &HashMap::new(),
        &[],
        &bam_path,
        &fasta_index,
        LibraryType::SingleUnstranded,
    )
    .unwrap();
    validate_gene_models(&genes).unwrap();

    assert_eq!(
        genes.len(),
        4,
        "expected 4 separate genes, got: {:?}",
        genes
    );
    assert_eq!(genes[0].strand, Strand::Forward);
    assert_eq!(
        genes[0].transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(101, 220), (281, 400), (461, 580)]
    );
    assert_eq!(genes[1].strand, Strand::Forward);
    assert_eq!(
        genes[1].transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(901, 1060), (1121, 1280)]
    );
    assert_eq!(genes[2].strand, Strand::Reverse);
    assert_eq!(
        genes[2].transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(1801, 1960), (2021, 2180)]
    );
    assert_eq!(genes[3].strand, Strand::Forward);
    assert_eq!(
        genes[3].transcripts[0]
            .exons
            .iter()
            .map(|e| (e.start, e.end))
            .collect::<Vec<_>>(),
        vec![(2701, 3080)]
    );
}

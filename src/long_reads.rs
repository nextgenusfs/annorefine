//! Streaming Oxford Nanopore / long-read de novo gene model builder.
//!
//! Unlike short-read coverage+junction DAG assembly, each long read preserves a phased
//! intron chain and near-full-length span. This module streams coordinate-sorted BAM
//! records in bounded locus bundles, snaps/merges jittered splice junctions, suppresses
//! rare read-through chimeras, stitches overlapping/long-exon-bridged chains, absorbs
//! truncated subchains, clamps neighboring 5'/3' UTR tails at coverage valleys, and
//! emits validated coding `GeneModel`s via the shared ORF/UTR pipeline.

use crate::bam::{extract_tag_transcript_strand, BamReader};
use crate::novel_genes::{
    candidate_to_gene_model, compute_confidence_score, coverage_stats_for_exons,
    covered_fraction_in_interval, deduplicate_same_strand, extract_high_islands,
    find_min_coverage_pos, is_stranded_library, mean_depth_in_interval, min_depth_in_interval,
    CoverageIsland, CoverageRun, ExistingIntervals, SweepLineCoverage, BUNDLE_FLUSH_GAP,
    MAX_NOVEL_INTRON_LEN, MIN_INTERNAL_MICRO_EXON_UNVALIDATED, MIN_INTERNAL_MICRO_EXON_VALIDATED,
    MIN_NOVEL_INTRON_LEN, MIN_STRAND_DOMINANCE,
};
use crate::refinement::validate_splice_sites;
use crate::types::{
    AnnoRefineError, Exon, GeneModel, Genome, LibraryType, NovelGeneCandidate, RefinementConfig,
    Result, SpliceJunction, Strand,
};
use log::debug;
use std::collections::{BTreeMap, HashMap};

/// Maximum per-end shift (bp) for canonical splice snapping and fuzzy junction merging.
const MAX_ONT_SPLICE_SNAP: u64 = 5;
/// Maximum combined `|dd| + |da|` shift during canonical splice snapping.
const MAX_SNAP_TOTAL_SHIFT: i64 = 6;
/// Drop tiny terminal exon overhangs shorter than this adjacent to a terminal `N`.
const MIN_READ_END_ANCHOR: u64 = 6;
/// Minimum `support / (support + mean_intron_depth)` for long-read splice junctions.
const MIN_ONT_SPLICE_FRACTION: f64 = 0.15;
/// Minimum `support / min(left_flank, right_flank)` for long-read splice junctions.
const MIN_ONT_RELATIVE_JUNCTION_SUPPORT: f64 = 0.08;
/// Margin (bp) a read exon block must extend past a coordinate to count as bridging it.
const BRIDGE_MARGIN: u64 = 50;
/// Minimum `bridge_min / min(left_flank, right_flank)` to avoid flagging a valley/chimera.
const MIN_BRIDGE_VALLEY_RATIO: f64 = 0.15;
/// Maximum gap (bp) between adjacent non-overlapping spliced chains stitched via continuous coverage.
const MAX_LONG_EXON_BRIDGE_GAP: u64 = 5_000;
/// Maximum terminal coordinate samples retained per exact chain via deterministic reservoir sampling.
const MAX_ENDPOINT_SAMPLES: usize = 512;
/// Maximum unspliced read spans retained per bundle for terminal boundary refinement.
const MAX_UNSPLICED_SAMPLES: usize = 2_048;
/// Minimum fraction of introns agreeing on one canonical strand to orient an untagged read.
const MIN_MOTIF_VOTE_FRACTION: f64 = 0.80;
/// Minimum internal exon length (bp) checked for a bridge valley in chimera detection.
const MIN_CHIMERA_EXON_LEN: u64 = 150;
/// Require isolated outlier terminal end to be farther than this (bp) from the next read to trim.
const OUTLIER_END_GAP: u64 = 200;

/// Deterministic xorshift/LCG reservoir sampler with bounded memory.
#[derive(Debug, Clone)]
struct SampledCoords {
    values: Vec<u64>,
    seen: u64,
    cap: usize,
    rng: u64,
}

impl SampledCoords {
    fn new(cap: usize, seed: u64) -> Self {
        Self {
            values: Vec::new(),
            seen: 0,
            cap,
            rng: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        }
    }

    fn push(&mut self, val: u64) {
        self.seen += 1;
        if self.values.len() < self.cap {
            self.values.push(val);
            return;
        }
        self.rng = self
            .rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let idx = (self.rng % self.seen) as usize;
        if idx < self.cap {
            self.values[idx] = val;
        }
    }

    fn extend_from(&mut self, other: &Self) {
        for &v in &other.values {
            self.push(v);
        }
    }
}

#[derive(Debug, Clone)]
struct SampledSpans {
    values: Vec<(u64, u64)>,
    seen: u64,
    cap: usize,
    rng: u64,
}

impl SampledSpans {
    fn new(cap: usize, seed: u64) -> Self {
        Self {
            values: Vec::new(),
            seen: 0,
            cap,
            rng: seed.wrapping_add(0xD1B5_4A32_D192_ED03),
        }
    }

    fn push(&mut self, start: u64, end: u64) {
        self.seen += 1;
        if self.values.len() < self.cap {
            self.values.push((start, end));
            return;
        }
        self.rng = self
            .rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let idx = (self.rng % self.seen) as usize;
        if idx < self.cap {
            self.values[idx] = (start, end);
        }
    }

    fn clear(&mut self) {
        self.values.clear();
        self.seen = 0;
    }
}

#[derive(Debug, Clone)]
struct RawChainAcc {
    count: u32,
    starts: SampledCoords,
    ends: SampledCoords,
}

impl RawChainAcc {
    fn new(seed: u64) -> Self {
        Self {
            count: 0,
            starts: SampledCoords::new(MAX_ENDPOINT_SAMPLES, seed),
            ends: SampledCoords::new(MAX_ENDPOINT_SAMPLES, seed ^ 0xA5A5_A5A5_5A5A_5A5A),
        }
    }

    fn add_read(&mut self, start: u64, end: u64) {
        self.count = self.count.saturating_add(1);
        self.starts.push(start);
        self.ends.push(end);
    }

    fn merge_from(&mut self, other: RawChainAcc) {
        self.count = self.count.saturating_add(other.count);
        self.starts.extend_from(&other.starts);
        self.ends.extend_from(&other.ends);
    }
}

#[derive(Debug, Clone)]
struct ChainGroup {
    introns: Vec<(u64, u64)>,
    exact_count: u32,
    total_support: u32,
    starts: SampledCoords,
    ends: SampledCoords,
    rep_start: u64,
    rep_end: u64,
    is_chimera: bool,
}

impl ChainGroup {
    fn from_raw(introns: Vec<(u64, u64)>, acc: RawChainAcc) -> Self {
        let rep_start = percentile_start(&acc.starts.values);
        let rep_end = percentile_end(&acc.ends.values);
        Self {
            introns,
            exact_count: acc.count,
            total_support: acc.count,
            starts: acc.starts,
            ends: acc.ends,
            rep_start,
            rep_end,
            is_chimera: false,
        }
    }

    fn refresh_rep_bounds(&mut self) {
        self.rep_start = percentile_start(&self.starts.values);
        self.rep_end = percentile_end(&self.ends.values);
    }
}

/// Parsed exon/intron layout from a packed BAM CIGAR slice.
struct ParsedLongRead {
    start: u64,
    end: u64,
    exons: Vec<(u64, u64)>,
    introns: Vec<(u64, u64)>,
}

/// Parse packed BAM CIGAR words into 1-based inclusive exon blocks (merging `D` gaps)
/// and valid introns `(donor_pos, acceptor_pos)`. Returns `None` for empty alignments
/// or alignments containing an implausibly large `N` skip (> `MAX_NOVEL_INTRON_LEN`).
fn parse_raw_cigar_long_read(
    raw_cigar: &[u32],
    alignment_start: u64,
    chrom_len: u64,
) -> Option<ParsedLongRead> {
    if chrom_len == 0 || alignment_start == 0 || alignment_start > chrom_len {
        return None;
    }

    let mut cur_pos = alignment_start;
    let mut exon_start = alignment_start;
    let mut exon_has_aligned = false;
    let mut exons: Vec<(u64, u64)> = Vec::new();

    for &c in raw_cigar {
        let len = (c >> 4) as u64;
        if len == 0 {
            continue;
        }
        match c & 0b1111 {
            0 | 7 | 8 => {
                // M, =, X
                exon_has_aligned = true;
                cur_pos = cur_pos.saturating_add(len);
            }
            2 => {
                // D (Del): keep inside the same exon span for error-tolerant long reads
                cur_pos = cur_pos.saturating_add(len);
            }
            3 => {
                // N (RefSkip)
                if len > MAX_NOVEL_INTRON_LEN {
                    return None;
                }
                if len >= MIN_NOVEL_INTRON_LEN && exon_has_aligned && cur_pos > exon_start {
                    let exon_end = (cur_pos - 1).min(chrom_len);
                    if exon_start <= exon_end {
                        exons.push((exon_start, exon_end));
                    }
                    cur_pos = cur_pos.saturating_add(len);
                    exon_start = cur_pos;
                    exon_has_aligned = false;
                } else {
                    cur_pos = cur_pos.saturating_add(len);
                }
            }
            _ => {
                // I, S, H, P do not consume reference
            }
        }
    }

    if exon_has_aligned && cur_pos > exon_start && exon_start <= chrom_len {
        let exon_end = (cur_pos - 1).min(chrom_len);
        if exon_start <= exon_end {
            exons.push((exon_start, exon_end));
        }
    }

    if exons.is_empty() {
        return None;
    }

    // Trim tiny spurious terminal overhangs adjacent to terminal N operations.
    while exons.len() > 1 && exons[0].1 - exons[0].0 + 1 < MIN_READ_END_ANCHOR {
        exons.remove(0);
    }
    while exons.len() > 1 {
        let last = exons[exons.len() - 1];
        if last.1 - last.0 + 1 < MIN_READ_END_ANCHOR {
            exons.pop();
        } else {
            break;
        }
    }

    let start = exons[0].0;
    let end = exons[exons.len() - 1].1;
    let mut introns = Vec::with_capacity(exons.len().saturating_sub(1));
    for pair in exons.windows(2) {
        let donor = pair[0].1;
        let acceptor = pair[1].0;
        if acceptor > donor + 1 {
            let ilen = acceptor - donor - 1;
            if (MIN_NOVEL_INTRON_LEN..=MAX_NOVEL_INTRON_LEN).contains(&ilen) {
                introns.push((donor, acceptor));
            }
        }
    }

    Some(ParsedLongRead {
        start,
        end,
        exons,
        introns,
    })
}

/// Rank canonical splice dinucleotide motifs (`0` = GT-AG/CT-AC, `1` = GC-AG/CT-GC, `2` = AT-AC/GT-AT).
fn splice_motif_rank(
    donor_pos: u64,
    acceptor_pos: u64,
    strand: Strand,
    chromosome: &str,
    genome: &Genome,
) -> Option<u8> {
    let seq = &genome.sequences.get(chromosome)?.sequence;
    if donor_pos == 0 || acceptor_pos < donor_pos.saturating_add(5) {
        return None;
    }
    let left_start = donor_pos as usize;
    let right_start = (acceptor_pos - 3) as usize;
    if left_start + 2 > seq.len() || right_start + 2 > seq.len() {
        return None;
    }
    let left = [
        seq[left_start].to_ascii_uppercase(),
        seq[left_start + 1].to_ascii_uppercase(),
    ];
    let right = [
        seq[right_start].to_ascii_uppercase(),
        seq[right_start + 1].to_ascii_uppercase(),
    ];
    match strand {
        Strand::Forward => match (left, right) {
            ([b'G', b'T'], [b'A', b'G']) => Some(0),
            ([b'G', b'C'], [b'A', b'G']) => Some(1),
            ([b'A', b'T'], [b'A', b'C']) => Some(2),
            _ => None,
        },
        Strand::Reverse => match (left, right) {
            ([b'C', b'T'], [b'A', b'C']) => Some(0),
            ([b'C', b'T'], [b'G', b'C']) => Some(1),
            ([b'G', b'T'], [b'A', b'T']) => Some(2),
            _ => None,
        },
        Strand::Unknown => None,
    }
}

/// Vote transcript strand across a read's introns using canonical splice dinucleotides.
fn vote_strand_from_introns(introns: &[(u64, u64)], chromosome: &str, genome: &Genome) -> Strand {
    let mut fwd = 0usize;
    let mut rev = 0usize;
    for &(d, a) in introns {
        let ok_f = validate_splice_sites(d, a, Strand::Forward, chromosome, genome);
        let ok_r = validate_splice_sites(d, a, Strand::Reverse, chromosome, genome);
        match (ok_f, ok_r) {
            (true, false) => fwd += 1,
            (false, true) => rev += 1,
            _ => {}
        }
    }
    let total = fwd + rev;
    if total == 0 {
        return Strand::Unknown;
    }
    if (fwd as f64) / (total as f64) >= MIN_MOTIF_VOTE_FRACTION {
        Strand::Forward
    } else if (rev as f64) / (total as f64) >= MIN_MOTIF_VOTE_FRACTION {
        Strand::Reverse
    } else {
        Strand::Unknown
    }
}

/// Snap a single intron `(donor, acceptor)` within `±MAX_ONT_SPLICE_SNAP` to a unique
/// best canonical splice motif, preferring GT-AG, frame-preserving slides (`|dd - da|`),
/// and smaller total shift (`|dd| + |da|`).
fn snap_intron_to_canonical(
    donor: u64,
    acceptor: u64,
    prev_exon_start: u64,
    next_exon_end: u64,
    strand: Strand,
    chromosome: &str,
    genome: &Genome,
) -> (u64, u64, Option<Strand>) {
    // Already exact canonical?
    match strand {
        Strand::Forward | Strand::Reverse => {
            if validate_splice_sites(donor, acceptor, strand, chromosome, genome) {
                return (donor, acceptor, Some(strand));
            }
        }
        Strand::Unknown => {
            let ok_f = validate_splice_sites(donor, acceptor, Strand::Forward, chromosome, genome);
            let ok_r = validate_splice_sites(donor, acceptor, Strand::Reverse, chromosome, genome);
            if ok_f || ok_r {
                let oriented = match (ok_f, ok_r) {
                    (true, false) => Some(Strand::Forward),
                    (false, true) => Some(Strand::Reverse),
                    _ => None,
                };
                return (donor, acceptor, oriented);
            }
        }
    }

    let max_snap = MAX_ONT_SPLICE_SNAP as i64;
    let mut best_key: Option<(u8, i64, i64)> = None;
    let mut best_val: Option<(u64, u64, Option<Strand>)> = None;
    let mut tied = false;

    for dd in -max_snap..=max_snap {
        for da in -max_snap..=max_snap {
            let total_shift = dd.abs() + da.abs();
            if total_shift == 0 || total_shift > MAX_SNAP_TOTAL_SHIFT {
                continue;
            }
            let Some(nd) = donor.checked_add_signed(dd) else {
                continue;
            };
            let Some(na) = acceptor.checked_add_signed(da) else {
                continue;
            };
            if nd < prev_exon_start || na > next_exon_end || na <= nd + 1 {
                continue;
            }
            let ilen = na - nd - 1;
            if !(MIN_NOVEL_INTRON_LEN..=MAX_NOVEL_INTRON_LEN).contains(&ilen) {
                continue;
            }

            let cand = match strand {
                Strand::Forward | Strand::Reverse => {
                    splice_motif_rank(nd, na, strand, chromosome, genome).map(|r| (r, Some(strand)))
                }
                Strand::Unknown => {
                    let rf = splice_motif_rank(nd, na, Strand::Forward, chromosome, genome);
                    let rr = splice_motif_rank(nd, na, Strand::Reverse, chromosome, genome);
                    match (rf, rr) {
                        (Some(r), None) => Some((r, Some(Strand::Forward))),
                        (None, Some(r)) => Some((r, Some(Strand::Reverse))),
                        _ => None,
                    }
                }
            };
            let Some((motif_rank, oriented)) = cand else {
                continue;
            };
            let key = (motif_rank, (dd - da).abs(), total_shift);
            match best_key {
                None => {
                    best_key = Some(key);
                    best_val = Some((nd, na, oriented));
                    tied = false;
                }
                Some(bk) if key < bk => {
                    best_key = Some(key);
                    best_val = Some((nd, na, oriented));
                    tied = false;
                }
                Some(bk) if key == bk => {
                    tied = true;
                }
                _ => {}
            }
        }
    }

    if !tied {
        if let Some(v) = best_val {
            return v;
        }
    }
    (donor, acceptor, None)
}

/// Apply Stage 1 canonical snapping to a read's exons/introns and resolve strand if `Unknown`.
fn snap_read_introns(
    parsed: &mut ParsedLongRead,
    strand: &mut Strand,
    chromosome: &str,
    genome: &Genome,
) {
    if parsed.introns.is_empty() {
        return;
    }
    if *strand == Strand::Unknown {
        let voted = vote_strand_from_introns(&parsed.introns, chromosome, genome);
        if voted != Strand::Unknown {
            *strand = voted;
        }
    }

    let mut fwd_votes = 0usize;
    let mut rev_votes = 0usize;
    let num_introns = parsed.introns.len();
    for i in 0..num_introns {
        let (d, a) = parsed.introns[i];
        let prev_start = parsed.exons[i].0;
        let next_end = parsed.exons[i + 1].1;
        let (nd, na, oriented) =
            snap_intron_to_canonical(d, a, prev_start, next_end, *strand, chromosome, genome);
        // Preserve monotonicity with previously snapped intron on this read.
        let mono_ok =
            (i == 0 || nd >= parsed.introns[i - 1].1) && nd >= prev_start && na <= next_end;
        if mono_ok {
            parsed.introns[i] = (nd, na);
            parsed.exons[i].1 = nd;
            parsed.exons[i + 1].0 = na;
        }
        match oriented {
            Some(Strand::Forward) => fwd_votes += 1,
            Some(Strand::Reverse) => rev_votes += 1,
            _ => {}
        }
    }

    if *strand == Strand::Unknown {
        let total = fwd_votes + rev_votes;
        if total > 0 {
            if (fwd_votes as f64) / (total as f64) >= MIN_MOTIF_VOTE_FRACTION {
                *strand = Strand::Forward;
            } else if (rev_votes as f64) / (total as f64) >= MIN_MOTIF_VOTE_FRACTION {
                *strand = Strand::Reverse;
            }
        }
    }
}

/// Merge two sorted, non-overlapping `CoverageIsland` lists by summing depths.
fn merge_coverage_islands(a: &[CoverageIsland], b: &[CoverageIsland]) -> Vec<CoverageIsland> {
    if a.is_empty() {
        return b.to_vec();
    }
    if b.is_empty() {
        return a.to_vec();
    }
    let mut deltas: BTreeMap<u64, i64> = BTreeMap::new();
    for list in [a, b] {
        for isl in list {
            for run in &isl.runs {
                let d = run.depth as i64;
                *deltas.entry(run.start).or_insert(0) += d;
                *deltas.entry(run.end().saturating_add(1)).or_insert(0) -= d;
            }
        }
    }

    let mut out: Vec<CoverageIsland> = Vec::new();
    let mut cur_depth: i64 = 0;
    let mut prev_pos: u64 = 0;
    let mut open: Option<CoverageIsland> = None;

    for (pos, delta) in deltas {
        if cur_depth > 0 && pos > prev_pos {
            let depth = cur_depth.min(u32::MAX as i64) as u32;
            let run_start = prev_pos;
            let run_end = pos - 1;
            let run = CoverageRun::from_range(run_start, run_end, depth);
            if let Some(isl) = open.as_mut() {
                if let Some(last) = isl.runs.last_mut() {
                    if last.depth == depth
                        && run_start == last.end().saturating_add(1)
                        && u64::from(last.len) + u64::from(run.len) <= u64::from(u32::MAX)
                    {
                        last.len += run.len;
                        isl.end = run_end;
                    } else {
                        isl.runs.push(run);
                        isl.end = run_end;
                    }
                } else {
                    isl.runs.push(run);
                    isl.end = run_end;
                }
            } else {
                open = Some(CoverageIsland {
                    start: run_start,
                    end: run_end,
                    runs: vec![run],
                });
            }
        }
        cur_depth += delta;
        prev_pos = pos;
        if cur_depth <= 0 {
            if let Some(isl) = open.take() {
                out.push(isl);
            }
        }
    }
    if let Some(isl) = open {
        out.push(isl);
    }
    out
}

/// Subtract `[s, e]` exclusion spans from `islands`, dropping residual tail pieces
/// that were clipped from an island overlapping an excluded spliced span and directly abut it.
fn subtract_spans_from_islands(
    islands: Vec<CoverageIsland>,
    mut spans: Vec<(u64, u64)>,
) -> Vec<CoverageIsland> {
    const ABUT_DROP_GAP: u64 = 25;
    if islands.is_empty() || spans.is_empty() {
        return islands;
    }
    spans.sort_unstable();
    let mut merged_spans: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
    for (s, e) in spans {
        if s > e {
            continue;
        }
        if let Some(last) = merged_spans.last_mut() {
            if s <= last.1.saturating_add(1) {
                last.1 = last.1.max(e);
                continue;
            }
        }
        merged_spans.push((s, e));
    }

    let mut out = Vec::new();
    for isl in islands {
        let mut cursor = isl.start;
        let mut clipped_any = false;
        let idx = merged_spans.partition_point(|&(_, se)| se < isl.start);
        for &(ss, se) in &merged_spans[idx..] {
            if ss > isl.end {
                break;
            }
            clipped_any = true;
            if ss > cursor {
                if let Some(piece) = clip_island(&isl, cursor, ss - 1) {
                    let abuts_right = ss.saturating_sub(piece.end) <= ABUT_DROP_GAP;
                    if !abuts_right
                        && !merged_spans.iter().any(|&(_, ose)| {
                            piece.start > ose && piece.start - ose <= ABUT_DROP_GAP
                        })
                    {
                        out.push(piece);
                    }
                }
            }
            cursor = se.saturating_add(1);
            if cursor > isl.end {
                break;
            }
        }
        if cursor <= isl.end {
            if let Some(piece) = clip_island(&isl, cursor, isl.end) {
                let abuts_any = clipped_any
                    && merged_spans.iter().any(|&(os, oe)| {
                        (piece.start > oe && piece.start - oe <= ABUT_DROP_GAP)
                            || (os > piece.end && os - piece.end <= ABUT_DROP_GAP)
                    });
                if !abuts_any {
                    out.push(piece);
                }
            }
        }
    }
    out
}

fn clip_island(isl: &CoverageIsland, clip_start: u64, clip_end: u64) -> Option<CoverageIsland> {
    let ov_start = isl.start.max(clip_start);
    let ov_end = isl.end.min(clip_end);
    if ov_start > ov_end {
        return None;
    }
    let mut runs = Vec::new();
    let first = isl.runs.partition_point(|r| r.end() < ov_start);
    for run in &isl.runs[first..] {
        if run.start > ov_end {
            break;
        }
        let rs = run.start.max(ov_start);
        let re = run.end().min(ov_end);
        if rs <= re {
            runs.push(CoverageRun::from_range(rs, re, run.depth));
        }
    }
    if runs.is_empty() {
        return None;
    }
    let start = runs[0].start;
    let end = runs[runs.len() - 1].end();
    Some(CoverageIsland { start, end, runs })
}

/// Consensus 5'-most (left) coordinate: 5th percentile, skipping an isolated >200 bp outlier.
fn percentile_start(raw: &[u64]) -> u64 {
    if raw.is_empty() {
        return 0;
    }
    let mut s = raw.to_vec();
    s.sort_unstable();
    if s.len() >= 4 && s[1].saturating_sub(s[0]) > OUTLIER_END_GAP {
        s.remove(0);
    }
    let idx = (s.len().saturating_sub(1)) * 5 / 100;
    s[idx]
}

/// Consensus 3'-most (right) coordinate: 95th percentile, skipping an isolated >200 bp outlier.
fn percentile_end(raw: &[u64]) -> u64 {
    if raw.is_empty() {
        return 0;
    }
    let mut s = raw.to_vec();
    s.sort_unstable();
    if s.len() >= 4 && s[s.len() - 1].saturating_sub(s[s.len() - 2]) > OUTLIER_END_GAP {
        s.pop();
    }
    let idx = ((s.len().saturating_sub(1)) * 95).div_ceil(100);
    s[idx.min(s.len() - 1)]
}

struct OntStrandCtx<'a> {
    chromosome: &'a str,
    chrom_len: u64,
    strand: Strand,
    config: &'a RefinementConfig,
    genome: &'a Genome,
    existing: &'a ExistingIntervals,
    cov_islands: &'a [CoverageIsland],
    sense_spliced_cov: &'a [CoverageIsland],
    bridge_islands: &'a [CoverageIsland],
    opp_islands: Option<&'a [CoverageIsland]>,
    unspliced_ends: &'a [(u64, u64)],
    boundary_cov: u32,
}

/// Stage 2: merge minor jittered splice junctions within `±MAX_ONT_SPLICE_SNAP` into
/// stronger canonical/high-support junctions, validate merged junctions, and remap chains.
fn merge_and_validate_chains(
    raw_chains: BTreeMap<Vec<(u64, u64)>, RawChainAcc>,
    ctx: &OntStrandCtx<'_>,
) -> (Vec<ChainGroup>, BTreeMap<(u64, u64), u32>) {
    if raw_chains.is_empty() {
        return (Vec::new(), BTreeMap::new());
    }

    let mut junc_counts: BTreeMap<(u64, u64), u32> = BTreeMap::new();
    for (introns, acc) in &raw_chains {
        for &j in introns {
            *junc_counts.entry(j).or_insert(0) += acc.count;
        }
    }

    // Sort candidates: canonical first, GT-AG first, higher support first, deterministic coords.
    let mut ordered_juncs: Vec<((u64, u64), u32, Option<u8>)> = junc_counts
        .into_iter()
        .map(|((d, a), sup)| {
            let rank = splice_motif_rank(d, a, ctx.strand, ctx.chromosome, ctx.genome);
            ((d, a), sup, rank)
        })
        .collect();
    ordered_juncs.sort_by_key(|&((d, a), sup, rank)| {
        (
            std::cmp::Reverse(rank.is_some()),
            rank.unwrap_or(9),
            std::cmp::Reverse(sup),
            d,
            a,
        )
    });

    let mut kept_juncs: Vec<((u64, u64), u32, bool)> = Vec::new();
    let mut fuzzy_map: BTreeMap<(u64, u64), (u64, u64)> = BTreeMap::new();

    for ((d, a), sup, rank) in ordered_juncs {
        let is_canon = rank.is_some();
        let mut merged_into: Option<usize> = None;
        for (idx, &((kd, ka), ksup, kcanon)) in kept_juncs.iter().enumerate() {
            if d.abs_diff(kd) <= MAX_ONT_SPLICE_SNAP && a.abs_diff(ka) <= MAX_ONT_SPLICE_SNAP {
                let can_merge =
                    (ksup >= sup.saturating_mul(2)) || (kcanon && !is_canon && ksup >= sup);
                if can_merge {
                    merged_into = Some(idx);
                    break;
                }
            }
        }
        if let Some(idx) = merged_into {
            let target = kept_juncs[idx].0;
            kept_juncs[idx].1 = kept_juncs[idx].1.saturating_add(sup);
            fuzzy_map.insert((d, a), target);
        } else {
            fuzzy_map.insert((d, a), (d, a));
            kept_juncs.push(((d, a), sup, is_canon));
        }
    }

    // Validate merged junctions against support, canonical dinucleotides, intron depth, and flanks.
    let mut valid_juncs: BTreeMap<(u64, u64), u32> = BTreeMap::new();
    for ((d, a), sup, is_canon) in kept_juncs {
        if sup < ctx.config.min_splice_support {
            continue;
        }
        if ctx.config.validate_splice_sites && !is_canon {
            continue;
        }
        if a <= d + 1 {
            continue;
        }
        let ilen = a - d - 1;
        if !(MIN_NOVEL_INTRON_LEN..=MAX_NOVEL_INTRON_LEN).contains(&ilen) {
            continue;
        }
        let intron_depth = mean_depth_in_interval(ctx.cov_islands, d + 1, a - 1);
        let splice_frac = sup as f64 / (sup as f64 + intron_depth);
        if splice_frac < MIN_ONT_SPLICE_FRACTION {
            continue;
        }
        let left_flank = mean_depth_in_interval(ctx.cov_islands, d.saturating_sub(9).max(1), d);
        let right_flank =
            mean_depth_in_interval(ctx.cov_islands, a, a.saturating_add(9).min(ctx.chrom_len));
        let flank_min = left_flank.min(right_flank);
        if (sup as f64) < MIN_ONT_RELATIVE_JUNCTION_SUPPORT * flank_min {
            continue;
        }
        valid_juncs.insert((d, a), sup);
    }

    // Remap chains through fuzzy_map, drop chains containing invalidated/non-monotonic junctions.
    let mut remapped: BTreeMap<Vec<(u64, u64)>, RawChainAcc> = BTreeMap::new();
    for (introns, acc) in raw_chains {
        let mut new_introns = Vec::with_capacity(introns.len());
        let mut ok = true;
        for j in introns {
            let Some(&mj) = fuzzy_map.get(&j) else {
                ok = false;
                break;
            };
            if !valid_juncs.contains_key(&mj) {
                ok = false;
                break;
            }
            if let Some(&(pd, pa)) = new_introns.last() {
                if mj.0 < pa || (mj.0 == pd && mj.1 == pa) {
                    ok = false;
                    break;
                }
            }
            new_introns.push(mj);
        }
        if !ok || new_introns.is_empty() {
            continue;
        }
        let seed = new_introns[0].0 ^ new_introns[new_introns.len() - 1].1;
        remapped
            .entry(new_introns)
            .or_insert_with(|| RawChainAcc::new(seed))
            .merge_from(acc);
    }

    let mut groups: Vec<ChainGroup> = remapped
        .into_iter()
        .map(|(introns, acc)| ChainGroup::from_raw(introns, acc))
        .collect();
    groups.sort_by(|a, b| a.introns.cmp(&b.introns));
    (groups, valid_juncs)
}

fn check_internal_exon_chimera(
    chain_count: u32,
    exon_start: u64,
    exon_end: u64,
    ctx: &OntStrandCtx<'_>,
) -> bool {
    if exon_end < exon_start || exon_end - exon_start + 1 < MIN_CHIMERA_EXON_LEN {
        return false;
    }
    let left_flank = mean_depth_in_interval(
        ctx.cov_islands,
        exon_start,
        exon_start.saturating_add(49).min(exon_end),
    );
    let right_flank = mean_depth_in_interval(
        ctx.cov_islands,
        exon_end.saturating_sub(49).max(exon_start),
        exon_end,
    );
    let flank_min = left_flank.min(right_flank);
    if flank_min <= 0.0 || (chain_count as f64) >= MIN_BRIDGE_VALLEY_RATIO * flank_min {
        return false;
    }
    let b_start = exon_start.saturating_add(BRIDGE_MARGIN);
    let b_end = exon_end.saturating_sub(BRIDGE_MARGIN);
    let bridge_min = if b_start <= b_end {
        min_depth_in_interval(ctx.bridge_islands, b_start, b_end)
    } else {
        min_depth_in_interval(ctx.cov_islands, exon_start, exon_end)
    };
    (bridge_min as f64) < MIN_BRIDGE_VALLEY_RATIO * flank_min
}

fn flag_chimeric_chains(groups: &mut [ChainGroup], ctx: &OntStrandCtx<'_>) {
    let min_cov = ctx.config.min_novel_gene_coverage;
    // Build fast prefix-ending-at and suffix-starting-at max exact_count maps.
    let mut max_end_at: HashMap<(u64, u64), u32> = HashMap::new();
    let mut max_start_at: HashMap<(u64, u64), u32> = HashMap::new();
    for g in groups.iter() {
        if let Some(&last) = g.introns.last() {
            let e = max_end_at.entry(last).or_insert(0);
            *e = (*e).max(g.exact_count);
        }
        if let Some(&first) = g.introns.first() {
            let e = max_start_at.entry(first).or_insert(0);
            *e = (*e).max(g.exact_count);
        }
    }

    for g in groups.iter_mut() {
        if g.introns.len() < 2 {
            continue;
        }
        for j in 0..g.introns.len() - 1 {
            let left_j = g.introns[j];
            let right_j = g.introns[j + 1];
            let p_max = max_end_at.get(&left_j).copied().unwrap_or(0);
            let q_max = max_start_at.get(&right_j).copied().unwrap_or(0);
            let independent_break = p_max >= min_cov
                && q_max >= min_cov
                && p_max >= g.exact_count.saturating_mul(3)
                && q_max >= g.exact_count.saturating_mul(3);
            if independent_break
                || check_internal_exon_chimera(g.exact_count, left_j.1, right_j.0, ctx)
            {
                g.is_chimera = true;
                break;
            }
        }
    }
}

/// Check if non-chimeric chains `a` and `b` share a suffix/prefix of `k >= 1` introns
/// with strictly positive overhangs on both sides and compatible outer bounds.
fn find_strict_overhang_overlap(a: &ChainGroup, b: &ChainGroup) -> Option<usize> {
    let max_k = a.introns.len().min(b.introns.len()).saturating_sub(1);
    for k in (1..=max_k).rev() {
        if a.introns[a.introns.len() - k..] == b.introns[..k] {
            // Check that A's rep_end doesn't extend unspliced past B's next intron donor,
            // and B's rep_start doesn't extend unspliced before A's previous intron acceptor.
            let b_next_donor = b.introns[k].0;
            let a_prev_acc = a.introns[a.introns.len() - k - 1].1;
            if a.rep_end <= b_next_donor && b.rep_start >= a_prev_acc {
                return Some(k);
            }
        }
    }
    None
}

/// Stitch compatible non-chimeric chains for genes longer than single ONT reads:
/// first via strict-overhang shared introns, then via continuous long-exon bridging.
fn stitch_long_gene_chains(mut groups: Vec<ChainGroup>, ctx: &OntStrandCtx<'_>) -> Vec<ChainGroup> {
    // 1. Strict-overhang shared-intron stitching
    loop {
        let mut best_pair: Option<(usize, usize, usize, u32)> = None;
        for i in 0..groups.len() {
            if groups[i].is_chimera {
                continue;
            }
            for j in 0..groups.len() {
                if i == j || groups[j].is_chimera {
                    continue;
                }
                if let Some(k) = find_strict_overhang_overlap(&groups[i], &groups[j]) {
                    let combined_sup = groups[i]
                        .total_support
                        .saturating_add(groups[j].total_support);
                    // Reject if junction exon would look chimeric
                    let a_last_intron = groups[i].introns[groups[i].introns.len() - 1];
                    let b_next_donor = groups[j].introns[k].0;
                    if check_internal_exon_chimera(
                        groups[i].exact_count.min(groups[j].exact_count),
                        a_last_intron.1,
                        b_next_donor,
                        ctx,
                    ) {
                        continue;
                    }
                    if best_pair.is_none_or(|(_, _, bk, bsup)| (k, combined_sup) > (bk, bsup)) {
                        best_pair = Some((i, j, k, combined_sup));
                    }
                }
            }
        }
        let Some((i, j, k, _)) = best_pair else {
            break;
        };
        let mut new_introns = groups[i].introns.clone();
        new_introns.extend_from_slice(&groups[j].introns[k..]);
        let right = groups.remove(j);
        let left_idx = if j < i { i - 1 } else { i };
        let left = &mut groups[left_idx];
        left.introns = new_introns;
        left.total_support = left.total_support.saturating_add(right.total_support);
        left.exact_count = left.exact_count.min(right.exact_count).max(1);
        left.ends = right.ends;
        left.refresh_rep_bounds();
    }

    // 2. Long-exon bridging stitching between adjacent non-overlapping non-chimeric chains
    groups.sort_by_key(|g| (g.introns[0].0, g.introns[g.introns.len() - 1].1));
    loop {
        let active_indices: Vec<usize> = groups
            .iter()
            .enumerate()
            .filter_map(|(i, g)| (!g.is_chimera).then_some(i))
            .collect();
        let mut stitch_at: Option<(usize, usize)> = None;
        for w in active_indices.windows(2) {
            let (i, j) = (w[0], w[1]);
            let a_last_acc = groups[i].introns[groups[i].introns.len() - 1].1;
            let b_first_don = groups[j].introns[0].0;
            if a_last_acc >= b_first_don {
                continue;
            }
            let gap = b_first_don - a_last_acc;
            if gap > MAX_LONG_EXON_BRIDGE_GAP {
                continue;
            }
            let cov_frac = covered_fraction_in_interval(ctx.cov_islands, a_last_acc, b_first_don);
            if cov_frac < 0.90 {
                continue;
            }
            let left_flank = mean_depth_in_interval(
                ctx.cov_islands,
                a_last_acc,
                a_last_acc.saturating_add(49).min(b_first_don),
            );
            let right_flank = mean_depth_in_interval(
                ctx.cov_islands,
                b_first_don.saturating_sub(49).max(a_last_acc),
                b_first_don,
            );
            let req = (MIN_BRIDGE_VALLEY_RATIO * left_flank.min(right_flank))
                .ceil()
                .max(2.0) as u32;
            let b_start = a_last_acc.saturating_add(BRIDGE_MARGIN);
            let b_end = b_first_don.saturating_sub(BRIDGE_MARGIN);
            let bridge_min = if b_start <= b_end {
                min_depth_in_interval(ctx.bridge_islands, b_start, b_end)
            } else {
                min_depth_in_interval(ctx.cov_islands, a_last_acc, b_first_don)
            };
            if bridge_min >= req {
                stitch_at = Some((i, j));
                break;
            }
        }
        let Some((i, j)) = stitch_at else {
            break;
        };
        let right = groups.remove(j);
        let left_idx = if j < i { i - 1 } else { i };
        let left = &mut groups[left_idx];
        left.introns.extend_from_slice(&right.introns);
        left.total_support = left.total_support.saturating_add(right.total_support);
        left.exact_count = left.exact_count.min(right.exact_count).max(1);
        left.ends = right.ends;
        left.refresh_rep_bounds();
    }

    groups
}

/// Find contiguous subarray offset `k` if `sub` is strictly contained within `parent`
/// and satisfies boundary containment (no retained-intron conflict).
fn find_compatible_subchain(sub: &ChainGroup, parent: &ChainGroup) -> Option<usize> {
    let m = sub.introns.len();
    let n = parent.introns.len();
    if m >= n || m == 0 {
        return None;
    }
    for k in 0..=(n - m) {
        if parent.introns[k..k + m] == sub.introns[..] {
            let left_ok = k == 0 || sub.rep_start > parent.introns[k - 1].0;
            let right_ok = k + m == n || sub.rep_end < parent.introns[k + m].1;
            if left_ok && right_ok {
                return Some(k);
            }
        }
    }
    None
}

fn absorb_compatible_subchains(
    mut groups: Vec<ChainGroup>,
    valid_juncs: &BTreeMap<(u64, u64), u32>,
) -> Vec<ChainGroup> {
    groups.sort_by_key(|g| {
        (
            g.is_chimera,
            std::cmp::Reverse(g.introns.len()),
            std::cmp::Reverse(g.exact_count),
            g.introns[0].0,
        )
    });

    let mut absorbed = vec![false; groups.len()];
    for s_idx in 0..groups.len() {
        let mut best_parent: Option<(usize, u32, usize)> = None;
        for p_idx in 0..groups.len() {
            if p_idx == s_idx || absorbed[p_idx] || groups[p_idx].is_chimera {
                continue;
            }
            if let Some(offset) = find_compatible_subchain(&groups[s_idx], &groups[p_idx]) {
                let sub_len = groups[s_idx].introns.len();
                let sub_exact = groups[s_idx].exact_count;
                let extra_ok = groups[p_idx].introns.iter().enumerate().all(|(idx, j)| {
                    if idx >= offset && idx < offset + sub_len {
                        true
                    } else {
                        let jsup = valid_juncs.get(j).copied().unwrap_or(0);
                        sub_exact <= jsup.saturating_mul(3)
                    }
                });
                if !extra_ok {
                    continue;
                }
                let score = (groups[p_idx].total_support, groups[p_idx].introns.len());
                if best_parent.is_none_or(|(bp, bsup, _)| score > (bsup, groups[bp].introns.len()))
                {
                    best_parent = Some((p_idx, score.0, offset));
                }
            }
        }
        if let Some((p_idx, _, offset)) = best_parent {
            let sub_count = groups[s_idx].exact_count;
            let sub_len = groups[s_idx].introns.len();
            let parent_len = groups[p_idx].introns.len();
            let sub_starts = groups[s_idx].starts.clone();
            let sub_ends = groups[s_idx].ends.clone();
            let parent = &mut groups[p_idx];
            parent.total_support = parent.total_support.saturating_add(sub_count);
            if offset == 0 {
                parent.starts.extend_from(&sub_starts);
            }
            if offset + sub_len == parent_len {
                parent.ends.extend_from(&sub_ends);
            }
            absorbed[s_idx] = true;
        }
    }

    groups
        .into_iter()
        .enumerate()
        .filter_map(|(i, g)| (!absorbed[i] && !g.is_chimera).then_some(g))
        .collect()
}

fn find_valley_split_pos(
    cov_islands: &[CoverageIsland],
    bridge_islands: &[CoverageIsland],
    start: u64,
    end: u64,
) -> u64 {
    if start >= end {
        return start;
    }
    let b_start = start.saturating_add(BRIDGE_MARGIN);
    let b_end = end.saturating_sub(BRIDGE_MARGIN);
    if b_start < b_end && min_depth_in_interval(bridge_islands, b_start, b_end) == 0 {
        return find_min_coverage_pos(bridge_islands, b_start, b_end);
    }
    find_min_coverage_pos(cov_islands, start, end)
}

fn exon_covered_fraction(islands: &[CoverageIsland], exons: &[Exon]) -> f64 {
    let mut total_len = 0u64;
    let mut covered = 0.0f64;
    for e in exons {
        if e.start == 0 || e.start > e.end {
            continue;
        }
        let len = e.end - e.start + 1;
        total_len += len;
        covered += covered_fraction_in_interval(islands, e.start, e.end) * (len as f64);
    }
    if total_len == 0 {
        0.0
    } else {
        covered / (total_len as f64)
    }
}

type SplicedAssembly = (Vec<(GeneModel, f64, u64)>, Vec<(u64, u64)>);

fn assemble_spliced_models(
    raw_chains: BTreeMap<Vec<(u64, u64)>, RawChainAcc>,
    ctx: &OntStrandCtx<'_>,
) -> Result<SplicedAssembly> {
    let (mut groups, valid_juncs) = merge_and_validate_chains(raw_chains, ctx);
    if groups.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    flag_chimeric_chains(&mut groups, ctx);
    let stitched = stitch_long_gene_chains(groups, ctx);
    let mut chains = absorb_compatible_subchains(stitched, &valid_juncs);
    if chains.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }

    // Neighbor clamping: prevent 5'/3' UTR read-through tails from fusing adjacent genes.
    chains.sort_by_key(|c| (c.introns[0].0, c.introns[c.introns.len() - 1].1));
    let mut min_bounds = vec![1u64; chains.len()];
    let mut max_bounds = vec![ctx.chrom_len; chains.len()];
    for i in 0..chains.len().saturating_sub(1) {
        let prev_acc = chains[i].introns[chains[i].introns.len() - 1].1;
        let next_don = chains[i + 1].introns[0].0;
        if prev_acc < next_don {
            let split_pos =
                find_valley_split_pos(ctx.cov_islands, ctx.bridge_islands, prev_acc, next_don);
            max_bounds[i] = max_bounds[i].min(split_pos);
            min_bounds[i + 1] = min_bounds[i + 1].max(split_pos.saturating_add(1));
        }
    }

    let min_internal_exon_len = if ctx.config.validate_splice_sites {
        ctx.config
            .min_exon_length
            .min(MIN_INTERNAL_MICRO_EXON_VALIDATED)
    } else {
        ctx.config
            .min_exon_length
            .min(MIN_INTERNAL_MICRO_EXON_UNVALIDATED)
    };

    let mut accepted = Vec::new();
    let mut candidate_spans = Vec::new();
    for (idx, chain) in chains.into_iter().enumerate() {
        let min_left = min_bounds[idx];
        let max_right = max_bounds[idx];
        let first_don = chain.introns[0].0;
        let last_acc = chain.introns[chain.introns.len() - 1].1;

        let mut starts: Vec<u64> = chain
            .starts
            .values
            .into_iter()
            .filter(|&s| s <= first_don)
            .map(|s| s.max(min_left))
            .collect();
        let mut ends: Vec<u64> = chain
            .ends
            .values
            .into_iter()
            .filter(|&e| e >= last_acc)
            .map(|e| e.min(max_right))
            .collect();

        if starts.is_empty() || ends.is_empty() {
            continue;
        }
        let orig_tx_start = percentile_start(&starts).max(min_left).min(first_don);
        let orig_tx_end = percentile_end(&ends).min(max_right).max(last_acc);

        // Refine 5'/3' ends using overlapping unspliced reads confined to terminal exons.
        for &(us, ue) in ctx.unspliced_ends {
            if us >= min_left
                && us < first_don
                && ue >= orig_tx_start
                && ue <= first_don.saturating_add(5)
            {
                starts.push(us);
            }
            if ue <= max_right
                && ue > last_acc
                && us <= orig_tx_end
                && us >= last_acc.saturating_sub(5)
            {
                ends.push(ue);
            }
        }

        let tx_start = percentile_start(&starts).max(min_left).min(first_don);
        let tx_end = percentile_end(&ends).min(max_right).max(last_acc);

        let mut exons = Vec::with_capacity(chain.introns.len() + 1);
        let mut exon_start = tx_start;
        for &(don, acc) in &chain.introns {
            exons.push(Exon {
                start: exon_start,
                end: don,
                id: None,
            });
            exon_start = acc;
        }
        exons.push(Exon {
            start: exon_start,
            end: tx_end,
            id: None,
        });

        let last_idx = exons.len() - 1;
        if exons.iter().enumerate().any(|(i, e)| {
            let min_len = if i == 0 || i == last_idx {
                ctx.config.min_exon_length
            } else {
                min_internal_exon_len
            };
            e.start == 0
                || e.start > e.end
                || e.end > ctx.chrom_len
                || e.end - e.start + 1 < min_len
        }) {
            continue;
        }

        let spliced_len: u64 = exons.iter().map(|e| e.end - e.start + 1).sum();
        if spliced_len < ctx.config.min_novel_gene_length {
            continue;
        }

        if chain.total_support < ctx.config.min_novel_gene_coverage {
            continue;
        }

        let (mean_cov, median_cov) = coverage_stats_for_exons(ctx.cov_islands, &exons);
        if ctx.existing.overlaps(tx_start, tx_end, ctx.strand) {
            continue;
        }

        // Antisense spliced-dominance filter (suppresses RT-switching/leakage artifacts
        // while protecting convergent 3'-UTR overlaps spanning < 50% of exonic bases).
        if let Some(opp) = ctx.opp_islands {
            let opp_cov_frac = exon_covered_fraction(opp, &exons);
            if opp_cov_frac >= 0.50 {
                let (sense_mean, _) = coverage_stats_for_exons(ctx.sense_spliced_cov, &exons);
                let (opp_mean, _) = coverage_stats_for_exons(opp, &exons);
                let min_dom = if chain.introns.len() == 1 { 0.25 } else { 0.15 };
                if opp_mean > 0.0 && (sense_mean / (sense_mean + opp_mean)) < min_dom {
                    continue;
                }
            }
        }

        candidate_spans.push((tx_start, tx_end));

        let num_introns = chain.introns.len();
        let total_support = chain.total_support;
        let splice_junctions: Vec<SpliceJunction> = chain
            .introns
            .iter()
            .map(|&(donor_pos, acceptor_pos)| SpliceJunction {
                chromosome: ctx.chromosome.to_string(),
                donor_pos,
                acceptor_pos,
                strand: ctx.strand,
                support_count: total_support,
            })
            .collect();

        let candidate = NovelGeneCandidate {
            chromosome: ctx.chromosome.to_string(),
            start: tx_start,
            end: tx_end,
            strand: ctx.strand,
            exons,
            confidence_score: compute_confidence_score(
                total_support.max(median_cov.min(total_support)),
                ctx.config.min_novel_gene_coverage,
                splice_junctions.len(),
            ),
            splice_junctions,
            coverage: mean_cov,
        };

        if let Some((model, _, slen)) =
            candidate_to_gene_model(candidate, ctx.config, ctx.genome, ctx.existing, ctx.strand)?
        {
            let rank_score =
                (total_support as f64).ln_1p() + 0.5 + 0.05 * (num_introns.min(6) as f64);
            accepted.push((model, rank_score, slen));
        }
    }

    Ok((accepted, candidate_spans))
}

/// Recursively split a single-exon coverage island at internal bridging valleys so touching
/// adjacent single-exon genes do not fuse.
fn split_island_at_bridge_valleys(
    island: CoverageIsland,
    bridge_islands: &[CoverageIsland],
    min_seg_len: u64,
    out: &mut Vec<CoverageIsland>,
) {
    let min_split_total = min_seg_len.saturating_mul(2);
    if island.end.saturating_sub(island.start) + 1 < min_split_total {
        out.push(island);
        return;
    }

    let search_lo = island.start.saturating_add(min_seg_len);
    let search_hi = island.end.saturating_sub(min_seg_len);
    if search_lo >= search_hi {
        out.push(island);
        return;
    }

    let split_pos = find_min_coverage_pos(bridge_islands, search_lo, search_hi);
    let bridge_min = min_depth_in_interval(bridge_islands, split_pos, split_pos);
    let left_flank = mean_depth_in_interval(
        std::slice::from_ref(&island),
        island.start,
        split_pos.saturating_sub(1).max(island.start),
    );
    let right_flank = mean_depth_in_interval(
        std::slice::from_ref(&island),
        split_pos.saturating_add(1).min(island.end),
        island.end,
    );
    let flank_min = left_flank.min(right_flank);

    let should_split = flank_min >= 6.0
        && (bridge_min == 0 || (bridge_min as f64) < MIN_BRIDGE_VALLEY_RATIO * flank_min);

    if !should_split || split_pos <= island.start || split_pos >= island.end {
        out.push(island);
        return;
    }

    if let Some(left) = clip_island(&island, island.start, split_pos) {
        split_island_at_bridge_valleys(left, bridge_islands, min_seg_len, out);
    }
    if let Some(right) = clip_island(&island, split_pos.saturating_add(1), island.end) {
        split_island_at_bridge_valleys(right, bridge_islands, min_seg_len, out);
    }
}

fn assemble_single_exon_models(
    raw_islands: &[CoverageIsland],
    bridge_islands: &[CoverageIsland],
    exclude_spans: Vec<(u64, u64)>,
    spliced_cov_islands: Option<&[CoverageIsland]>,
    strand: Strand,
    ctx: &OntStrandCtx<'_>,
) -> Result<Vec<(GeneModel, f64, u64)>> {
    let high = extract_high_islands(raw_islands, ctx.boundary_cov);
    let filtered = subtract_spans_from_islands(high, exclude_spans);
    let mut split = Vec::with_capacity(filtered.len());
    for isl in filtered {
        split_island_at_bridge_valleys(
            isl,
            bridge_islands,
            ctx.config.min_novel_gene_length,
            &mut split,
        );
    }

    let mut accepted = Vec::new();
    for isl in split {
        let len = isl.end.saturating_sub(isl.start) + 1;
        if len < ctx.config.min_novel_gene_length || len < ctx.config.min_exon_length {
            continue;
        }
        let exons = vec![Exon {
            start: isl.start,
            end: isl.end,
            id: None,
        }];
        let (mean_cov, median_cov) = coverage_stats_for_exons(raw_islands, &exons);
        if median_cov < ctx.config.min_novel_gene_coverage {
            continue;
        }
        if ctx.existing.overlaps(isl.start, isl.end, strand) {
            continue;
        }
        if let Some(sp_cov) = spliced_cov_islands {
            let sp_mean = mean_depth_in_interval(sp_cov, isl.start, isl.end);
            if sp_mean >= 2.0 && mean_cov > 0.0 && sp_mean >= 0.35 * mean_cov {
                continue;
            }
        }
        if let Some(opp) = ctx.opp_islands {
            let (opp_mean, _) = coverage_stats_for_exons(opp, &exons);
            if opp_mean > 0.0 && (mean_cov / (mean_cov + opp_mean)) < MIN_STRAND_DOMINANCE {
                continue;
            }
        }
        let candidate = NovelGeneCandidate {
            chromosome: ctx.chromosome.to_string(),
            start: isl.start,
            end: isl.end,
            strand,
            exons,
            confidence_score: compute_confidence_score(
                median_cov,
                ctx.config.min_novel_gene_coverage,
                0,
            ),
            splice_junctions: Vec::new(),
            coverage: mean_cov,
        };
        if let Some((model, _, slen)) =
            candidate_to_gene_model(candidate, ctx.config, ctx.genome, ctx.existing, strand)?
        {
            accepted.push((model, (median_cov as f64).ln_1p(), slen));
        }
    }
    Ok(accepted)
}

struct LongReadBundleCtx<'a> {
    chromosome: &'a str,
    chrom_len: u64,
    boundary_cov: u32,
    stranded: bool,
    existing: &'a ExistingIntervals,
    config: &'a RefinementConfig,
    genome: &'a Genome,
}

#[allow(clippy::too_many_arguments)]
fn process_long_read_bundle(
    bctx: &LongReadBundleCtx<'_>,
    fwd_chains: BTreeMap<Vec<(u64, u64)>, RawChainAcc>,
    rev_chains: BTreeMap<Vec<(u64, u64)>, RawChainAcc>,
    fwd_cov: Vec<CoverageIsland>,
    rev_cov: Vec<CoverageIsland>,
    unk_cov: Vec<CoverageIsland>,
    fwd_bridge: Vec<CoverageIsland>,
    rev_bridge: Vec<CoverageIsland>,
    unk_bridge: Vec<CoverageIsland>,
    unspliced_fwd: &[(u64, u64)],
    unspliced_rev: &[(u64, u64)],
    unspliced_unk: &[(u64, u64)],
    accepted: &mut Vec<(GeneModel, f64, u64)>,
) -> Result<()> {
    if fwd_cov.is_empty() && rev_cov.is_empty() && unk_cov.is_empty() {
        return Ok(());
    }

    if bctx.stranded {
        let fwd_ctx = OntStrandCtx {
            chromosome: bctx.chromosome,
            chrom_len: bctx.chrom_len,
            strand: Strand::Forward,
            config: bctx.config,
            genome: bctx.genome,
            existing: bctx.existing,
            cov_islands: &fwd_cov,
            sense_spliced_cov: &fwd_cov,
            bridge_islands: &fwd_bridge,
            opp_islands: Some(&rev_cov),
            unspliced_ends: unspliced_fwd,
            boundary_cov: bctx.boundary_cov,
        };
        let rev_ctx = OntStrandCtx {
            chromosome: bctx.chromosome,
            chrom_len: bctx.chrom_len,
            strand: Strand::Reverse,
            config: bctx.config,
            genome: bctx.genome,
            existing: bctx.existing,
            cov_islands: &rev_cov,
            sense_spliced_cov: &rev_cov,
            bridge_islands: &rev_bridge,
            opp_islands: Some(&fwd_cov),
            unspliced_ends: unspliced_rev,
            boundary_cov: bctx.boundary_cov,
        };

        let (fwd_spliced, fwd_spans) = assemble_spliced_models(fwd_chains, &fwd_ctx)?;
        let (rev_spliced, rev_spans) = assemble_spliced_models(rev_chains, &rev_ctx)?;

        accepted.extend(fwd_spliced);
        accepted.extend(rev_spliced);
        accepted.extend(assemble_single_exon_models(
            &fwd_cov,
            &fwd_bridge,
            fwd_spans,
            None,
            Strand::Forward,
            &fwd_ctx,
        )?);
        accepted.extend(assemble_single_exon_models(
            &rev_cov,
            &rev_bridge,
            rev_spans,
            None,
            Strand::Reverse,
            &rev_ctx,
        )?);
    } else {
        let fwd_total_cov = merge_coverage_islands(&fwd_cov, &unk_cov);
        let rev_total_cov = merge_coverage_islands(&rev_cov, &unk_cov);
        let fwd_total_bridge = merge_coverage_islands(&fwd_bridge, &unk_bridge);
        let rev_total_bridge = merge_coverage_islands(&rev_bridge, &unk_bridge);

        let fwd_ctx = OntStrandCtx {
            chromosome: bctx.chromosome,
            chrom_len: bctx.chrom_len,
            strand: Strand::Forward,
            config: bctx.config,
            genome: bctx.genome,
            existing: bctx.existing,
            cov_islands: &fwd_total_cov,
            sense_spliced_cov: &fwd_cov,
            bridge_islands: &fwd_total_bridge,
            opp_islands: Some(&rev_cov),
            unspliced_ends: unspliced_unk,
            boundary_cov: bctx.boundary_cov,
        };
        let rev_ctx = OntStrandCtx {
            chromosome: bctx.chromosome,
            chrom_len: bctx.chrom_len,
            strand: Strand::Reverse,
            config: bctx.config,
            genome: bctx.genome,
            existing: bctx.existing,
            cov_islands: &rev_total_cov,
            sense_spliced_cov: &rev_cov,
            bridge_islands: &rev_total_bridge,
            opp_islands: Some(&fwd_cov),
            unspliced_ends: unspliced_unk,
            boundary_cov: bctx.boundary_cov,
        };

        let (fwd_spliced, mut all_spliced_spans) = assemble_spliced_models(fwd_chains, &fwd_ctx)?;
        let (rev_spliced, rev_spans) = assemble_spliced_models(rev_chains, &rev_ctx)?;
        all_spliced_spans.extend(rev_spans);
        all_spliced_spans.sort_unstable();

        accepted.extend(fwd_spliced);
        accepted.extend(rev_spliced);

        if !unk_cov.is_empty() {
            let spliced_cov = merge_coverage_islands(&fwd_cov, &rev_cov);
            let unk_ctx = OntStrandCtx {
                chromosome: bctx.chromosome,
                chrom_len: bctx.chrom_len,
                strand: Strand::Unknown,
                config: bctx.config,
                genome: bctx.genome,
                existing: bctx.existing,
                cov_islands: &unk_cov,
                sense_spliced_cov: &spliced_cov,
                bridge_islands: &unk_bridge,
                opp_islands: None,
                unspliced_ends: unspliced_unk,
                boundary_cov: bctx.boundary_cov,
            };
            accepted.extend(assemble_single_exon_models(
                &unk_cov,
                &unk_bridge,
                all_spliced_spans,
                (!spliced_cov.is_empty()).then_some(spliced_cov.as_slice()),
                Strand::Unknown,
                &unk_ctx,
            )?);
        }
    }

    Ok(())
}

/// Detect novel genes from ONT / long-read alignments on a single chromosome using streaming
/// locus bundles and phased read-chain clustering.
#[allow(clippy::too_many_arguments)]
pub(crate) fn detect_long_read_novel_genes_on_chromosome(
    bam_reader: &mut BamReader,
    existing_genes: &[GeneModel],
    config: &RefinementConfig,
    effective_library_type: LibraryType,
    genome: &Genome,
    chromosome: &str,
    bam_chrom: &str,
    chrom_len: u64,
) -> Result<Vec<GeneModel>> {
    if chrom_len == 0 {
        return Ok(Vec::new());
    }

    let boundary_cov = config
        .min_coverage
        .min(config.min_novel_gene_coverage)
        .max(1);
    let stranded = is_stranded_library(effective_library_type);
    let existing = ExistingIntervals::from_genes(existing_genes, chromosome);
    let bctx = LongReadBundleCtx {
        chromosome,
        chrom_len,
        boundary_cov,
        stranded,
        existing: &existing,
        config,
        genome,
    };

    let mut fwd_cov = SweepLineCoverage::new(chrom_len, 1);
    let mut rev_cov = SweepLineCoverage::new(chrom_len, 1);
    let mut unk_cov = SweepLineCoverage::new(chrom_len, 1);
    let mut fwd_bridge = SweepLineCoverage::new(chrom_len, 1);
    let mut rev_bridge = SweepLineCoverage::new(chrom_len, 1);
    let mut unk_bridge = SweepLineCoverage::new(chrom_len, 1);

    let mut fwd_chains: BTreeMap<Vec<(u64, u64)>, RawChainAcc> = BTreeMap::new();
    let mut rev_chains: BTreeMap<Vec<(u64, u64)>, RawChainAcc> = BTreeMap::new();
    let mut unspliced_fwd = SampledSpans::new(MAX_UNSPLICED_SAMPLES, 1);
    let mut unspliced_rev = SampledSpans::new(MAX_UNSPLICED_SAMPLES, 2);
    let mut unspliced_unk = SampledSpans::new(MAX_UNSPLICED_SAMPLES, 3);

    let mut bundle_max_end = 0u64;
    let mut accepted = Vec::new();
    let mut bundle_err: Option<AnnoRefineError> = None;

    bam_reader.visit_chromosome_records(
        bam_chrom,
        effective_library_type,
        |start, lib_strand, record| {
            if bundle_err.is_some() {
                return;
            }

            if bundle_max_end > 0 && start > bundle_max_end.saturating_add(BUNDLE_FLUSH_GAP) {
                fwd_cov.advance_record_start(start);
                rev_cov.advance_record_start(start);
                unk_cov.advance_record_start(start);
                fwd_bridge.advance_record_start(start);
                rev_bridge.advance_record_start(start);
                unk_bridge.advance_record_start(start);

                let res = process_long_read_bundle(
                    &bctx,
                    std::mem::take(&mut fwd_chains),
                    std::mem::take(&mut rev_chains),
                    fwd_cov.take_emitted_islands(),
                    rev_cov.take_emitted_islands(),
                    unk_cov.take_emitted_islands(),
                    fwd_bridge.take_emitted_islands(),
                    rev_bridge.take_emitted_islands(),
                    unk_bridge.take_emitted_islands(),
                    &unspliced_fwd.values,
                    &unspliced_rev.values,
                    &unspliced_unk.values,
                    &mut accepted,
                );
                unspliced_fwd.clear();
                unspliced_rev.clear();
                unspliced_unk.clear();
                bundle_max_end = 0;

                if let Err(err) = res {
                    bundle_err = Some(err);
                    return;
                }
            }

            let Some(mut parsed) = parse_raw_cigar_long_read(record.raw_cigar(), start, chrom_len)
            else {
                return;
            };

            let mut strand = if stranded {
                lib_strand
            } else {
                extract_tag_transcript_strand(record)
            };

            if stranded && strand == Strand::Unknown {
                return;
            }

            if !parsed.introns.is_empty() {
                if config.validate_splice_sites {
                    snap_read_introns(&mut parsed, &mut strand, chromosome, genome);
                } else if strand == Strand::Unknown {
                    strand = vote_strand_from_introns(&parsed.introns, chromosome, genome);
                }
            }

            if parsed.end > bundle_max_end {
                bundle_max_end = parsed.end;
            }

            fwd_cov.advance_record_start(start);
            rev_cov.advance_record_start(start);
            unk_cov.advance_record_start(start);
            fwd_bridge.advance_record_start(start);
            rev_bridge.advance_record_start(start);
            unk_bridge.advance_record_start(start);

            let (cov, bridge) = match strand {
                Strand::Forward => (&mut fwd_cov, &mut fwd_bridge),
                Strand::Reverse => (&mut rev_cov, &mut rev_bridge),
                Strand::Unknown => (&mut unk_cov, &mut unk_bridge),
            };
            for &(es, ee) in &parsed.exons {
                cov.add_block(es, ee);
                if ee >= es.saturating_add(BRIDGE_MARGIN.saturating_mul(2)) {
                    bridge.add_block(es + BRIDGE_MARGIN, ee - BRIDGE_MARGIN);
                }
            }

            if parsed.introns.is_empty() {
                match strand {
                    Strand::Forward => unspliced_fwd.push(parsed.start, parsed.end),
                    Strand::Reverse => unspliced_rev.push(parsed.start, parsed.end),
                    Strand::Unknown => unspliced_unk.push(parsed.start, parsed.end),
                }
            } else {
                let seed = parsed.start ^ parsed.end;
                match strand {
                    Strand::Forward => fwd_chains
                        .entry(parsed.introns)
                        .or_insert_with(|| RawChainAcc::new(seed))
                        .add_read(parsed.start, parsed.end),
                    Strand::Reverse => rev_chains
                        .entry(parsed.introns)
                        .or_insert_with(|| RawChainAcc::new(seed))
                        .add_read(parsed.start, parsed.end),
                    Strand::Unknown => {
                        debug!(
                            "Skipping unoriented spliced long read at {}:{}-{}",
                            chromosome, parsed.start, parsed.end
                        );
                    }
                }
            }
        },
    )?;

    if let Some(err) = bundle_err {
        return Err(err);
    }

    process_long_read_bundle(
        &bctx,
        fwd_chains,
        rev_chains,
        fwd_cov.finish_raw(),
        rev_cov.finish_raw(),
        unk_cov.finish_raw(),
        fwd_bridge.finish_raw(),
        rev_bridge.finish_raw(),
        unk_bridge.finish_raw(),
        &unspliced_fwd.values,
        &unspliced_rev.values,
        &unspliced_unk.values,
        &mut accepted,
    )?;

    Ok(deduplicate_same_strand(accepted))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::GenomeSequence;

    fn make_genome(seq: &[u8]) -> Genome {
        let mut g = Genome::new();
        g.add_sequence(GenomeSequence {
            id: "chr1".to_string(),
            description: None,
            sequence: seq.to_vec(),
        });
        g
    }

    #[test]
    fn test_canonical_splice_snapping_within_3bp() {
        let mut seq = vec![b'A'; 400];
        // True canonical forward intron: donor=100, acceptor=161 (1-based intron 101..=160)
        seq[100..102].copy_from_slice(b"GT");
        seq[158..160].copy_from_slice(b"AG");
        let genome = make_genome(&seq);

        // Shifted by -2 bp on both donor and acceptor (frame-preserving slide)
        let (nd, na, oriented) =
            snap_intron_to_canonical(98, 159, 50, 220, Strand::Forward, "chr1", &genome);
        assert_eq!((nd, na), (100, 161));
        assert_eq!(oriented, Some(Strand::Forward));

        // Unknown strand still resolves uniquely to Forward
        let (nd2, na2, oriented2) =
            snap_intron_to_canonical(102, 162, 50, 220, Strand::Unknown, "chr1", &genome);
        assert_eq!((nd2, na2), (100, 161));
        assert_eq!(oriented2, Some(Strand::Forward));
    }

    #[test]
    fn test_fuzzy_junction_merging_canonical_jitter() {
        let mut seq = vec![b'C'; 500];
        // Dominant canonical intron (100, 161) and minor canonical shifted (102, 163)
        seq[100..102].copy_from_slice(b"GT");
        seq[158..160].copy_from_slice(b"AG");
        seq[102..104].copy_from_slice(b"GT");
        seq[160..162].copy_from_slice(b"AG");
        let genome = make_genome(&seq);
        let config = RefinementConfig {
            min_coverage: 2,
            min_novel_gene_coverage: 3,
            min_splice_support: 2,
            long_reads: true,
            ..RefinementConfig::default()
        };
        let existing = ExistingIntervals::default();
        let cov = vec![
            CoverageIsland {
                start: 1,
                end: 100,
                runs: vec![CoverageRun::from_range(1, 100, 12)],
            },
            CoverageIsland {
                start: 161,
                end: 300,
                runs: vec![CoverageRun::from_range(161, 300, 12)],
            },
        ];
        let ctx = OntStrandCtx {
            chromosome: "chr1",
            chrom_len: 500,
            strand: Strand::Forward,
            config: &config,
            genome: &genome,
            existing: &existing,
            cov_islands: &cov,
            sense_spliced_cov: &cov,
            bridge_islands: &[],
            opp_islands: None,
            unspliced_ends: &[],
            boundary_cov: 2,
        };

        let mut raw = BTreeMap::new();
        let mut maj = RawChainAcc::new(1);
        for _ in 0..10 {
            maj.add_read(10, 290);
        }
        let mut min = RawChainAcc::new(2);
        for _ in 0..2 {
            min.add_read(10, 290);
        }
        raw.insert(vec![(100, 161)], maj);
        raw.insert(vec![(102, 163)], min);

        let (merged, valid_juncs) = merge_and_validate_chains(raw, &ctx);
        assert_eq!(merged.len(), 1);
        assert_eq!(merged[0].introns, vec![(100, 161)]);
        assert_eq!(merged[0].exact_count, 12);
        assert_eq!(valid_juncs.get(&(100, 161)).copied(), Some(12));
    }

    #[test]
    fn test_subchain_absorption_and_strict_overhang_stitching() {
        let mut a_acc = RawChainAcc::new(1);
        for _ in 0..4 {
            a_acc.add_read(10, 420);
        }
        let mut b_acc = RawChainAcc::new(2);
        for _ in 0..4 {
            b_acc.add_read(180, 620);
        }
        let a = ChainGroup::from_raw(vec![(100, 161), (260, 321)], a_acc);
        let b = ChainGroup::from_raw(vec![(260, 321), (440, 501)], b_acc);
        assert_eq!(find_strict_overhang_overlap(&a, &b), Some(1));

        let seq = vec![b'A'; 800];
        let genome = make_genome(&seq);
        let config = RefinementConfig {
            min_coverage: 2,
            min_novel_gene_coverage: 3,
            min_splice_support: 2,
            long_reads: true,
            ..RefinementConfig::default()
        };
        let existing = ExistingIntervals::default();
        let ctx = OntStrandCtx {
            chromosome: "chr1",
            chrom_len: 800,
            strand: Strand::Forward,
            config: &config,
            genome: &genome,
            existing: &existing,
            cov_islands: &[],
            sense_spliced_cov: &[],
            bridge_islands: &[],
            opp_islands: None,
            unspliced_ends: &[],
            boundary_cov: 2,
        };
        let stitched = stitch_long_gene_chains(vec![a, b], &ctx);
        assert_eq!(stitched.len(), 1);
        assert_eq!(
            stitched[0].introns,
            vec![(100, 161), (260, 321), (440, 501)]
        );
        assert_eq!(stitched[0].total_support, 8);

        let mut sub_acc = RawChainAcc::new(3);
        for _ in 0..2 {
            sub_acc.add_read(180, 400);
        }
        let sub = ChainGroup::from_raw(vec![(260, 321)], sub_acc);
        let mut valid_juncs = BTreeMap::new();
        valid_juncs.insert((100, 161), 4);
        valid_juncs.insert((260, 321), 10);
        valid_juncs.insert((440, 501), 4);
        let absorbed = absorb_compatible_subchains(vec![stitched[0].clone(), sub], &valid_juncs);
        assert_eq!(absorbed.len(), 1);
        assert_eq!(absorbed[0].total_support, 10);
    }

    #[test]
    fn test_major_isoform_not_absorbed_into_rare_extra_intron_isoform() {
        let mut maj_acc = RawChainAcc::new(1);
        for _ in 0..80 {
            maj_acc.add_read(200, 700);
        }
        let mut min_acc = RawChainAcc::new(2);
        for _ in 0..3 {
            min_acc.add_read(50, 700);
        }
        let maj = ChainGroup::from_raw(vec![(300, 361), (500, 561)], maj_acc);
        let min = ChainGroup::from_raw(vec![(100, 161), (300, 361), (500, 561)], min_acc);
        let mut valid_juncs = BTreeMap::new();
        valid_juncs.insert((100, 161), 3);
        valid_juncs.insert((300, 361), 83);
        valid_juncs.insert((500, 561), 83);

        let kept = absorb_compatible_subchains(vec![min, maj], &valid_juncs);
        assert_eq!(kept.len(), 2);
        let maj_rank = (80.0f64).ln_1p() + 0.5 + 0.05 * 2.0;
        let min_rank = (3.0f64).ln_1p() + 0.5 + 0.05 * 3.0;
        assert!(maj_rank > min_rank);
    }

    #[test]
    fn test_antisense_spliced_artifact_suppressed_by_opposite_strand() {
        let mut seq = vec![b'C'; 1000];
        let mut orf = Vec::new();
        orf.extend_from_slice(b"ATG");
        for _ in 0..78 {
            orf.extend_from_slice(b"GCA");
        }
        orf.extend_from_slice(b"TAA");
        let rev_orf = crate::types::reverse_complement_bytes(&orf);
        // Valid 2-exon '-' gene: 101..=260, intron 261..=320 [CT-AC], 321..=480
        seq[140..260].copy_from_slice(&rev_orf[0..120]);
        seq[260..262].copy_from_slice(b"CT");
        seq[318..320].copy_from_slice(b"AC");
        seq[320..440].copy_from_slice(&rev_orf[120..240]);
        let genome = make_genome(&seq);
        let config = RefinementConfig {
            min_coverage: 2,
            min_novel_gene_coverage: 3,
            min_splice_support: 2,
            long_reads: true,
            ..RefinementConfig::default()
        };
        let existing = ExistingIntervals::default();
        let sense_cov = vec![
            CoverageIsland {
                start: 101,
                end: 260,
                runs: vec![CoverageRun::from_range(101, 260, 3)],
            },
            CoverageIsland {
                start: 321,
                end: 480,
                runs: vec![CoverageRun::from_range(321, 480, 3)],
            },
        ];
        let opp_cov = vec![CoverageIsland {
            start: 101,
            end: 480,
            runs: vec![CoverageRun::from_range(101, 480, 100)],
        }];
        let ctx = OntStrandCtx {
            chromosome: "chr1",
            chrom_len: 1000,
            strand: Strand::Reverse,
            config: &config,
            genome: &genome,
            existing: &existing,
            cov_islands: &sense_cov,
            sense_spliced_cov: &sense_cov,
            bridge_islands: &[],
            opp_islands: Some(&opp_cov),
            unspliced_ends: &[],
            boundary_cov: 2,
        };
        let mut raw = BTreeMap::new();
        let mut acc = RawChainAcc::new(1);
        for _ in 0..3 {
            acc.add_read(101, 480);
        }
        raw.insert(vec![(260, 321)], acc);
        let (models, _) = assemble_spliced_models(raw, &ctx).unwrap();
        assert!(models.is_empty());
    }

    #[test]
    fn test_chimera_flagged_and_dropped() {
        let mut p_acc = RawChainAcc::new(1);
        for _ in 0..10 {
            p_acc.add_read(10, 260);
        }
        let mut q_acc = RawChainAcc::new(2);
        for _ in 0..10 {
            q_acc.add_read(520, 760);
        }
        let mut c_acc = RawChainAcc::new(3);
        c_acc.add_read(10, 760);
        let p = ChainGroup::from_raw(vec![(100, 161)], p_acc);
        let q = ChainGroup::from_raw(vec![(600, 661)], q_acc);
        let chim = ChainGroup::from_raw(vec![(100, 161), (600, 661)], c_acc);

        let seq = vec![b'A'; 900];
        let genome = make_genome(&seq);
        let config = RefinementConfig {
            min_coverage: 2,
            min_novel_gene_coverage: 3,
            min_splice_support: 2,
            long_reads: true,
            ..RefinementConfig::default()
        };
        let existing = ExistingIntervals::default();
        let ctx = OntStrandCtx {
            chromosome: "chr1",
            chrom_len: 900,
            strand: Strand::Forward,
            config: &config,
            genome: &genome,
            existing: &existing,
            cov_islands: &[],
            sense_spliced_cov: &[],
            bridge_islands: &[],
            opp_islands: None,
            unspliced_ends: &[],
            boundary_cov: 2,
        };
        let mut groups = vec![p, q, chim];
        flag_chimeric_chains(&mut groups, &ctx);
        assert!(!groups[0].is_chimera);
        assert!(!groups[1].is_chimera);
        assert!(groups[2].is_chimera);

        let mut valid_juncs = BTreeMap::new();
        valid_juncs.insert((100, 161), 11);
        valid_juncs.insert((600, 661), 11);
        let kept = absorb_compatible_subchains(groups, &valid_juncs);
        assert_eq!(kept.len(), 2);
        assert_eq!(kept[0].introns, vec![(100, 161)]);
        assert_eq!(kept[1].introns, vec![(600, 661)]);
    }

    #[test]
    fn test_single_exon_bridge_valley_splitting() {
        let island = CoverageIsland {
            start: 1,
            end: 1000,
            runs: vec![CoverageRun::from_range(1, 1000, 12)],
        };
        let bridge = vec![
            CoverageIsland {
                start: 51,
                end: 450,
                runs: vec![CoverageRun::from_range(51, 450, 10)],
            },
            CoverageIsland {
                start: 551,
                end: 950,
                runs: vec![CoverageRun::from_range(551, 950, 10)],
            },
        ];
        let mut out = Vec::new();
        split_island_at_bridge_valleys(island, &bridge, 300, &mut out);
        assert_eq!(out.len(), 2);
        assert!(out[0].end >= 450 && out[0].end <= 550);
        assert_eq!(out[1].start, out[0].end + 1);
    }

    #[test]
    fn test_parse_raw_cigar_trims_tiny_overhang_and_keeps_dels() {
        // 3M 60N 100M 2D 50M 50N 4M
        let cigar = vec![
            (3 << 4),
            (60 << 4) | 3,
            (100 << 4),
            (2 << 4) | 2,
            (50 << 4),
            (50 << 4) | 3,
            (4 << 4),
        ];
        let parsed = parse_raw_cigar_long_read(&cigar, 100, 1000).unwrap();
        assert_eq!(parsed.exons, vec![(163, 314)]);
        assert!(parsed.introns.is_empty());
        assert_eq!((parsed.start, parsed.end), (163, 314));
    }

    #[test]
    fn test_single_exon_spliced_depth_ratio_filter() {
        let mut seq = vec![b'C'; 1000];
        let mut orf = Vec::new();
        orf.extend_from_slice(b"ATG");
        for _ in 0..98 {
            orf.extend_from_slice(b"GCA");
        }
        orf.extend_from_slice(b"TAA");
        seq[130..430].copy_from_slice(&orf);
        let genome = make_genome(&seq);
        let config = RefinementConfig {
            min_coverage: 2,
            min_novel_gene_coverage: 3,
            min_splice_support: 2,
            long_reads: true,
            ..RefinementConfig::default()
        };
        let existing = ExistingIntervals::default();

        // 20x single-exon gene overlapped by a 1x stray spliced read -> KEEP
        let unk_20x = vec![CoverageIsland {
            start: 101,
            end: 480,
            runs: vec![CoverageRun::from_range(101, 480, 20)],
        }];
        let sp_1x = vec![CoverageIsland {
            start: 101,
            end: 480,
            runs: vec![CoverageRun::from_range(101, 480, 1)],
        }];
        let ctx_keep = OntStrandCtx {
            chromosome: "chr1",
            chrom_len: 1000,
            strand: Strand::Unknown,
            config: &config,
            genome: &genome,
            existing: &existing,
            cov_islands: &unk_20x,
            sense_spliced_cov: &sp_1x,
            bridge_islands: &[],
            opp_islands: None,
            unspliced_ends: &[],
            boundary_cov: 2,
        };
        let kept = assemble_single_exon_models(
            &unk_20x,
            &[],
            Vec::new(),
            Some(&sp_1x),
            Strand::Unknown,
            &ctx_keep,
        )
        .unwrap();
        assert_eq!(kept.len(), 1);

        // 10x unspliced island overlapped by 6x spliced coverage -> SKIP
        let unk_10x = vec![CoverageIsland {
            start: 101,
            end: 480,
            runs: vec![CoverageRun::from_range(101, 480, 10)],
        }];
        let sp_6x = vec![CoverageIsland {
            start: 101,
            end: 480,
            runs: vec![CoverageRun::from_range(101, 480, 6)],
        }];
        let ctx_skip = OntStrandCtx {
            chromosome: "chr1",
            chrom_len: 1000,
            strand: Strand::Unknown,
            config: &config,
            genome: &genome,
            existing: &existing,
            cov_islands: &unk_10x,
            sense_spliced_cov: &sp_6x,
            bridge_islands: &[],
            opp_islands: None,
            unspliced_ends: &[],
            boundary_cov: 2,
        };
        let skipped = assemble_single_exon_models(
            &unk_10x,
            &[],
            Vec::new(),
            Some(&sp_6x),
            Strand::Unknown,
            &ctx_skip,
        )
        .unwrap();
        assert!(skipped.is_empty());
    }
}

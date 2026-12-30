//! De novo (novel) gene model building from RNA-seq coverage islands and splice junctions.

use crate::bam::BamReader;
use crate::refinement::{
    cds_regions_within_exons, find_longest_orf, transcript_to_genomic_coords, validate_splice_sites,
};
use crate::translation::{validate_cds, GeneticCode};
use crate::types::{
    reverse_complement_str, CdsRegion, Exon, GeneModel, Genome, GenomicInterval, LibraryType,
    NovelGeneCandidate, RefinementConfig, Result, SpliceJunction, Strand, Transcript,
};
use log::{debug, info};
use rayon::prelude::*;
use rust_htslib::bam::record::Cigar;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

const MIN_NOVEL_INTRON_LEN: u64 = 20;
const MAX_NOVEL_INTRON_LEN: u64 = 50_000;
/// Merge adjacent coverage islands separated by at most this many uncovered bases.
/// Must remain strictly smaller than `MIN_NOVEL_INTRON_LEN`.
const MAX_SMALL_EXON_GAP: u64 = 18;
/// Allow splice junction endpoints slightly outside a coverage island boundary to snap.
const MAX_SPLICE_ANCHOR_GAP: u64 = 25;
/// Require `support / (support + mean_intron_depth) >= MIN_SPLICE_FRACTION`.
const MIN_SPLICE_FRACTION: f64 = 0.10;
/// Minimum fraction of an internal exon's bases covered at `>= boundary_cov`.
const MIN_INTERNAL_EXON_COV_FRACTION: f64 = 0.70;
/// Minimum length for internal exons bounded by canonical validated splice junctions.
const MIN_INTERNAL_MICRO_EXON_VALIDATED: u64 = 3;
/// Minimum length for internal exons when splice site validation is disabled.
const MIN_INTERNAL_MICRO_EXON_UNVALIDATED: u64 = 15;
/// Minimum sense/(sense+antisense) coverage fraction for unspliced/unvalidated stranded calls.
const MIN_STRAND_DOMINANCE: f64 = 0.30;
/// Maximum downstream bases to scan when completing a 3'-open ORF to an in-frame stop codon.
const MAX_3PRIME_STOP_EXTENSION: u64 = 300;
/// Cap junctions per donor/acceptor site when a locus exceeds `MAX_LOCUS_JUNCTIONS_BEFORE_PRUNE`.
const MAX_LOCUS_JUNCTIONS_BEFORE_PRUNE: usize = 500;
const MAX_JUNCTIONS_PER_SITE: usize = 3;
/// Minimum ORF length floor (bp), capped downward by `config.min_novel_gene_length`.
const DEFAULT_MIN_NOVEL_ORF_LEN: usize = 150;

/// Run-length encoded coverage segment (`1`-based inclusive, `depth >= min_cov`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct CoverageRun {
    pub start: u64,
    pub end: u64,
    pub depth: u32,
}

/// Contiguous transcribed island (`1`-based inclusive) with its RLE depth runs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CoverageIsland {
    pub start: u64,
    pub end: u64,
    pub runs: Vec<CoverageRun>,
}

impl CoverageIsland {
    fn push_run(&mut self, start: u64, end: u64, depth: u32) {
        if start > end {
            return;
        }
        if let Some(last) = self.runs.last_mut() {
            if last.depth == depth && start == last.end.saturating_add(1) {
                last.end = end;
                self.end = end;
                return;
            }
        }
        self.runs.push(CoverageRun { start, end, depth });
        self.end = end;
    }

    fn clip(&self, clip_start: u64, clip_end: u64) -> Option<Self> {
        let ov_start = self.start.max(clip_start);
        let ov_end = self.end.min(clip_end);
        if ov_start > ov_end {
            return None;
        }
        let mut runs = Vec::new();
        let first_idx = self.runs.partition_point(|r| r.end < ov_start);
        for run in &self.runs[first_idx..] {
            if run.start > ov_end {
                break;
            }
            let rs = run.start.max(ov_start);
            let re = run.end.min(ov_end);
            if rs <= re {
                runs.push(CoverageRun {
                    start: rs,
                    end: re,
                    depth: run.depth,
                });
            }
        }
        if runs.is_empty() {
            return None;
        }
        let start = runs.first().unwrap().start;
        let end = runs.last().unwrap().end;
        Some(Self { start, end, runs })
    }
}

/// Memory-efficient sweep-line coverage island builder for coordinate-sorted BAM streams.
pub(crate) struct SweepLineCoverage {
    deltas: BTreeMap<u64, i32>,
    sweep_pos: u64,
    current_depth: i32,
    open_island: Option<CoverageIsland>,
    islands: Vec<CoverageIsland>,
    chrom_len: u64,
    min_cov: u32,
    last_record_start: u64,
}

impl SweepLineCoverage {
    pub(crate) fn new(chrom_len: u64, min_cov: u32) -> Self {
        Self {
            deltas: BTreeMap::new(),
            sweep_pos: 1,
            current_depth: 0,
            open_island: None,
            islands: Vec::new(),
            chrom_len,
            min_cov: min_cov.max(1),
            last_record_start: 0,
        }
    }

    pub(crate) fn advance_record_start(&mut self, record_start: u64) {
        if record_start > self.last_record_start {
            self.flush_before(record_start);
            self.last_record_start = record_start;
        }
    }

    pub(crate) fn add_block(&mut self, raw_start: u64, raw_end: u64) {
        if self.chrom_len == 0 {
            return;
        }
        let start = raw_start.max(1);
        let end = raw_end.min(self.chrom_len);
        if start > end {
            return;
        }
        *self.deltas.entry(start).or_insert(0) += 1;
        *self.deltas.entry(end.saturating_add(1)).or_insert(0) -= 1;
    }

    fn flush_before(&mut self, limit: u64) {
        let min_depth = self.min_cov as i32;
        while let Some((&pos, _)) = self.deltas.first_key_value() {
            if pos >= limit {
                break;
            }
            let (_, delta) = self.deltas.pop_first().expect("key exists");
            if self.current_depth >= min_depth && pos > self.sweep_pos {
                let run_start = self.sweep_pos;
                let run_end = pos - 1;
                let depth = self.current_depth as u32;
                if let Some(island) = self.open_island.as_mut() {
                    island.push_run(run_start, run_end, depth);
                } else {
                    self.open_island = Some(CoverageIsland {
                        start: run_start,
                        end: run_end,
                        runs: vec![CoverageRun {
                            start: run_start,
                            end: run_end,
                            depth,
                        }],
                    });
                }
            }
            self.current_depth += delta;
            self.sweep_pos = pos;
            if self.current_depth < min_depth {
                if let Some(island) = self.open_island.take() {
                    self.islands.push(island);
                }
            }
        }
    }

    pub(crate) fn finish(mut self) -> Vec<CoverageIsland> {
        self.flush_before(u64::MAX);
        if let Some(island) = self.open_island.take() {
            self.islands.push(island);
        }

        let mut merged: Vec<CoverageIsland> = Vec::with_capacity(self.islands.len());
        for island in self.islands {
            if let Some(prev) = merged.last_mut() {
                if island.start > prev.end && island.start - prev.end - 1 <= MAX_SMALL_EXON_GAP {
                    prev.end = island.end;
                    prev.runs.extend(island.runs);
                    continue;
                }
            }
            merged.push(island);
        }
        merged
    }
}

/// Union-Find structure for clustering islands linked by splice junctions.
struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl UnionFind {
    fn new(len: usize) -> Self {
        Self {
            parent: (0..len).collect(),
            rank: vec![0; len],
        }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            let p = self.parent[x];
            self.parent[x] = self.parent[p];
            x = p;
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra == rb {
            return;
        }
        match self.rank[ra].cmp(&self.rank[rb]) {
            std::cmp::Ordering::Less => self.parent[ra] = rb,
            std::cmp::Ordering::Greater => self.parent[rb] = ra,
            std::cmp::Ordering::Equal => {
                self.parent[rb] = ra;
                self.rank[ra] += 1;
            }
        }
    }
}

/// Merged sorted intervals of existing annotations on a single chromosome.
#[derive(Debug, Default)]
struct ExistingIntervals {
    fwd: Vec<(u64, u64)>,
    rev: Vec<(u64, u64)>,
    all: Vec<(u64, u64)>,
}

impl ExistingIntervals {
    fn from_genes(existing_genes: &[GeneModel], chromosome: &str) -> Self {
        let mut fwd = Vec::new();
        let mut rev = Vec::new();
        let mut all = Vec::new();

        for gene in existing_genes {
            if gene.chromosome != chromosome || gene.start == 0 || gene.start > gene.end {
                continue;
            }
            let interval = (gene.start, gene.end);
            all.push(interval);
            match gene.strand {
                Strand::Forward => fwd.push(interval),
                Strand::Reverse => rev.push(interval),
                Strand::Unknown => {
                    fwd.push(interval);
                    rev.push(interval);
                }
            }
        }

        Self {
            fwd: merge_intervals(fwd),
            rev: merge_intervals(rev),
            all: merge_intervals(all),
        }
    }

    fn overlaps(&self, start: u64, end: u64, strand: Strand) -> bool {
        let list = match strand {
            Strand::Forward => &self.fwd,
            Strand::Reverse => &self.rev,
            Strand::Unknown => &self.all,
        };
        let idx = list.partition_point(|&(_, iv_end)| iv_end < start);
        idx < list.len() && list[idx].0 <= end
    }
}

fn merge_intervals(mut intervals: Vec<(u64, u64)>) -> Vec<(u64, u64)> {
    intervals.sort_unstable();
    let mut merged: Vec<(u64, u64)> = Vec::with_capacity(intervals.len());
    for (s, e) in intervals {
        if let Some(last) = merged.last_mut() {
            if s <= last.1.saturating_add(1) {
                last.1 = last.1.max(e);
                continue;
            }
        }
        merged.push((s, e));
    }
    merged
}

#[inline]
fn is_stranded_library(lib: LibraryType) -> bool {
    matches!(
        lib,
        LibraryType::SingleForward
            | LibraryType::SingleReverse
            | LibraryType::PairedFR
            | LibraryType::PairedRF
    )
}

fn mean_depth_in_interval(islands: &[CoverageIsland], start: u64, end: u64) -> f64 {
    if start > end || islands.is_empty() {
        return 0.0;
    }
    let total_len = (end - start + 1) as f64;
    let mut sum_depth: u128 = 0;

    let first_isl = islands.partition_point(|isl| isl.end < start);
    for isl in &islands[first_isl..] {
        if isl.start > end {
            break;
        }
        let first_run = isl.runs.partition_point(|r| r.end < start);
        for run in &isl.runs[first_run..] {
            if run.start > end {
                break;
            }
            let ov_start = run.start.max(start);
            let ov_end = run.end.min(end);
            if ov_start <= ov_end {
                sum_depth += (ov_end - ov_start + 1) as u128 * run.depth as u128;
            }
        }
    }

    sum_depth as f64 / total_len
}

fn covered_fraction_in_interval(islands: &[CoverageIsland], start: u64, end: u64) -> f64 {
    if start > end || islands.is_empty() {
        return 0.0;
    }
    let total_len = (end - start + 1) as f64;
    let mut covered: u64 = 0;

    let first_isl = islands.partition_point(|isl| isl.end < start);
    for isl in &islands[first_isl..] {
        if isl.start > end {
            break;
        }
        let first_run = isl.runs.partition_point(|r| r.end < start);
        for run in &isl.runs[first_run..] {
            if run.start > end {
                break;
            }
            let ov_start = run.start.max(start);
            let ov_end = run.end.min(end);
            if ov_start <= ov_end {
                covered += ov_end - ov_start + 1;
            }
        }
    }

    covered as f64 / total_len
}

/// Compute `(mean_coverage, exact_lower_median_coverage)` over all exonic bases,
/// treating uncovered bases as depth `0`.
pub(crate) fn coverage_stats_for_exons(islands: &[CoverageIsland], exons: &[Exon]) -> (f64, u32) {
    let mut total_len: u64 = 0;
    let mut covered_len: u64 = 0;
    let mut sum_depth: u128 = 0;
    let mut hist: Vec<(u32, u64)> = Vec::new();

    for exon in exons {
        if exon.start == 0 || exon.start > exon.end {
            continue;
        }
        total_len += exon.end - exon.start + 1;
        let first_isl = islands.partition_point(|isl| isl.end < exon.start);
        for isl in &islands[first_isl..] {
            if isl.start > exon.end {
                break;
            }
            let first_run = isl.runs.partition_point(|r| r.end < exon.start);
            for run in &isl.runs[first_run..] {
                if run.start > exon.end {
                    break;
                }
                let ov_start = run.start.max(exon.start);
                let ov_end = run.end.min(exon.end);
                if ov_start <= ov_end {
                    let len = ov_end - ov_start + 1;
                    covered_len += len;
                    sum_depth += len as u128 * run.depth as u128;
                    hist.push((run.depth, len));
                }
            }
        }
    }

    if total_len == 0 {
        return (0.0, 0);
    }

    let zero_len = total_len.saturating_sub(covered_len);
    if zero_len > 0 {
        hist.push((0, zero_len));
    }
    hist.sort_unstable_by_key(|&(depth, _)| depth);

    let median_idx = (total_len - 1) / 2;
    let mut acc: u64 = 0;
    let mut median_depth = 0u32;
    for (depth, count) in hist {
        acc += count;
        if acc > median_idx {
            median_depth = depth;
            break;
        }
    }

    (sum_depth as f64 / total_len as f64, median_depth)
}

fn find_donor_island(islands: &[CoverageIsland], donor_pos: u64) -> Option<usize> {
    let idx = islands.partition_point(|isl| isl.start <= donor_pos);
    if idx == 0 {
        return None;
    }
    let isl = &islands[idx - 1];
    if donor_pos <= isl.end || donor_pos - isl.end <= MAX_SPLICE_ANCHOR_GAP {
        Some(idx - 1)
    } else {
        None
    }
}

fn find_acceptor_island(islands: &[CoverageIsland], acceptor_pos: u64) -> Option<usize> {
    let idx = islands.partition_point(|isl| isl.end < acceptor_pos);
    if idx >= islands.len() {
        return None;
    }
    let isl = &islands[idx];
    if acceptor_pos >= isl.start || isl.start - acceptor_pos <= MAX_SPLICE_ANCHOR_GAP {
        Some(idx)
    } else {
        None
    }
}

/// Find a low-coverage split position in `[start, end]`, choosing the midpoint of the
/// longest uncovered gap (or the longest minimum-depth run if fully covered).
fn find_min_coverage_pos(islands: &[CoverageIsland], start: u64, end: u64) -> u64 {
    if start >= end {
        return start;
    }

    let mut cursor = start;
    let mut best_zero_len: u64 = 0;
    let mut best_zero_mid: Option<u64> = None;
    let mut best_cov_depth: u32 = u32::MAX;
    let mut best_cov_len: u64 = 0;
    let mut best_cov_mid: u64 = start + (end - start) / 2;

    let first_isl = islands.partition_point(|isl| isl.end < start);
    for isl in &islands[first_isl..] {
        if isl.start > end {
            break;
        }
        let first_run = isl.runs.partition_point(|r| r.end < start);
        for run in &isl.runs[first_run..] {
            if run.start > end {
                break;
            }
            let rs = run.start.max(start);
            let re = run.end.min(end);
            if rs > cursor {
                let gap_len = rs - cursor;
                if gap_len > best_zero_len {
                    best_zero_len = gap_len;
                    best_zero_mid = Some(cursor + (gap_len - 1) / 2);
                }
            }
            let rlen = re - rs + 1;
            if run.depth < best_cov_depth || (run.depth == best_cov_depth && rlen > best_cov_len) {
                best_cov_depth = run.depth;
                best_cov_len = rlen;
                best_cov_mid = rs + (rlen - 1) / 2;
            }
            cursor = re.saturating_add(1);
            if cursor > end {
                break;
            }
        }
        if cursor > end {
            break;
        }
    }

    if cursor <= end {
        let gap_len = end - cursor + 1;
        if gap_len > best_zero_len {
            best_zero_mid = Some(cursor + (gap_len - 1) / 2);
        }
    }

    best_zero_mid.unwrap_or(best_cov_mid)
}

#[derive(Debug, Clone)]
struct AnchoredJunction {
    junction: SpliceJunction,
    donor_island: usize,
    acceptor_island: usize,
}

fn prune_locus_junctions(junctions: Vec<AnchoredJunction>) -> Vec<AnchoredJunction> {
    if junctions.len() <= MAX_LOCUS_JUNCTIONS_BEFORE_PRUNE {
        return junctions;
    }

    let mut by_donor: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut by_acceptor: HashMap<u64, Vec<usize>> = HashMap::new();
    for (idx, aj) in junctions.iter().enumerate() {
        by_donor.entry(aj.junction.donor_pos).or_default().push(idx);
        by_acceptor
            .entry(aj.junction.acceptor_pos)
            .or_default()
            .push(idx);
    }

    let mut keep = vec![false; junctions.len()];
    for indices in by_donor.values_mut().chain(by_acceptor.values_mut()) {
        indices.sort_by_key(|&i| {
            let j = &junctions[i].junction;
            (
                std::cmp::Reverse(j.support_count),
                j.donor_pos,
                j.acceptor_pos,
            )
        });
        for &i in indices.iter().take(MAX_JUNCTIONS_PER_SITE) {
            keep[i] = true;
        }
    }

    let mut pruned: Vec<AnchoredJunction> = junctions
        .into_iter()
        .enumerate()
        .filter_map(|(i, aj)| keep[i].then_some(aj))
        .collect();
    pruned.sort_by_key(|aj| (aj.junction.donor_pos, aj.junction.acceptor_pos));
    pruned
}

/// Deduplicate identical `(donor_pos, acceptor_pos)` junctions (keeping highest support)
/// and find the highest-supported compatible exon chain via weighted DAG dynamic programming.
pub(crate) fn assemble_locus_exons(
    islands: &[CoverageIsland],
    raw_junctions: Vec<SpliceJunction>,
    min_terminal_exon_length: u64,
    min_internal_exon_length: u64,
) -> Vec<(Vec<Exon>, Vec<SpliceJunction>)> {
    let mut dedup: BTreeMap<(u64, u64), SpliceJunction> = BTreeMap::new();
    for j in raw_junctions {
        dedup
            .entry((j.donor_pos, j.acceptor_pos))
            .and_modify(|existing| {
                if j.support_count > existing.support_count {
                    *existing = j.clone();
                }
            })
            .or_insert(j);
    }

    let mut anchored: Vec<AnchoredJunction> = dedup
        .into_values()
        .filter_map(|j| {
            let di = find_donor_island(islands, j.donor_pos)?;
            let ai = find_acceptor_island(islands, j.acceptor_pos)?;
            Some(AnchoredJunction {
                junction: j,
                donor_island: di,
                acceptor_island: ai,
            })
        })
        .collect();
    anchored.sort_by_key(|aj| (aj.junction.donor_pos, aj.junction.acceptor_pos));
    anchored = prune_locus_junctions(anchored);

    if anchored.is_empty() {
        return islands
            .iter()
            .filter(|isl| isl.end.saturating_sub(isl.start) + 1 >= min_terminal_exon_length)
            .map(|isl| {
                (
                    vec![Exon {
                        start: isl.start,
                        end: isl.end,
                        id: None,
                    }],
                    Vec::new(),
                )
            })
            .collect();
    }

    let n = anchored.len();
    let mut dp: Vec<Option<(u64, usize)>> = vec![None; n];
    let mut prev: Vec<Option<usize>> = vec![None; n];

    for i in 0..n {
        let ji = &anchored[i].junction;
        let di = &islands[anchored[i].donor_island];
        let mut best_score: Option<(u64, usize)> = None;
        let mut best_prev: Option<usize> = None;

        if di.start <= ji.donor_pos && ji.donor_pos - di.start + 1 >= min_terminal_exon_length {
            best_score = Some((ji.support_count as u64, 1));
        }

        for p in 0..i {
            let Some((p_sup, p_len)) = dp[p] else {
                continue;
            };
            let jp = &anchored[p].junction;
            if ji.donor_pos < jp.acceptor_pos {
                continue;
            }
            let exon_len = ji.donor_pos - jp.acceptor_pos + 1;
            if exon_len < min_internal_exon_length {
                continue;
            }
            let cov_frac = covered_fraction_in_interval(islands, jp.acceptor_pos, ji.donor_pos);
            if cov_frac < MIN_INTERNAL_EXON_COV_FRACTION {
                continue;
            }
            let cand = (p_sup + ji.support_count as u64, p_len + 1);
            if best_score.is_none_or(|b| cand > b) {
                best_score = Some(cand);
                best_prev = Some(p);
            }
        }

        dp[i] = best_score;
        prev[i] = best_prev;
    }

    let mut best_end: Option<(usize, (u64, usize))> = None;
    for i in 0..n {
        let Some(score) = dp[i] else {
            continue;
        };
        let ji = &anchored[i].junction;
        let ai = &islands[anchored[i].acceptor_island];
        if ji.acceptor_pos > ai.end || ai.end - ji.acceptor_pos + 1 < min_terminal_exon_length {
            continue;
        }
        if best_end.is_none_or(|(_, b)| score > b) {
            best_end = Some((i, score));
        }
    }

    if let Some((mut cur, _)) = best_end {
        let mut chain_indices = vec![cur];
        while let Some(p) = prev[cur] {
            chain_indices.push(p);
            cur = p;
        }
        chain_indices.reverse();

        let first = &anchored[chain_indices[0]];
        let last = &anchored[*chain_indices.last().unwrap()];
        let first_start = islands[first.donor_island].start;
        let last_end = islands[last.acceptor_island].end;

        let mut exons = Vec::with_capacity(chain_indices.len() + 1);
        let mut chain_junctions = Vec::with_capacity(chain_indices.len());
        let mut exon_start = first_start;

        for idx in chain_indices {
            let j = &anchored[idx].junction;
            exons.push(Exon {
                start: exon_start,
                end: j.donor_pos,
                id: None,
            });
            exon_start = j.acceptor_pos;
            chain_junctions.push(j.clone());
        }
        exons.push(Exon {
            start: exon_start,
            end: last_end,
            id: None,
        });

        vec![(exons, chain_junctions)]
    } else {
        // Fallback: no junction chain satisfied exon-length and continuity constraints.
        islands
            .iter()
            .filter(|isl| isl.end.saturating_sub(isl.start) + 1 >= min_terminal_exon_length)
            .map(|isl| {
                (
                    vec![Exon {
                        start: isl.start,
                        end: isl.end,
                        id: None,
                    }],
                    Vec::new(),
                )
            })
            .collect()
    }
}

/// Split 5' and 3' UTR intervals from sorted non-overlapping exons and CDS regions.
pub(crate) fn compute_utr_regions(
    chromosome: &str,
    strand: Strand,
    exons: &[Exon],
    cds_regions: &[CdsRegion],
) -> (Option<Vec<GenomicInterval>>, Option<Vec<GenomicInterval>>) {
    if exons.is_empty() || cds_regions.is_empty() {
        return (None, None);
    }

    let mut sorted_exons: Vec<&Exon> = exons.iter().collect();
    sorted_exons.sort_by_key(|e| e.start);
    let cds_min = cds_regions.iter().map(|c| c.start).min().unwrap();
    let cds_max = cds_regions.iter().map(|c| c.end).max().unwrap();

    let mut left_utrs = Vec::new();
    let mut right_utrs = Vec::new();

    for exon in sorted_exons {
        if exon.start < cds_min {
            let utr_end = exon.end.min(cds_min.saturating_sub(1));
            if exon.start <= utr_end {
                left_utrs.push(GenomicInterval {
                    chromosome: chromosome.to_string(),
                    start: exon.start,
                    end: utr_end,
                    strand,
                });
            }
        }
        if exon.end > cds_max {
            let utr_start = exon.start.max(cds_max.saturating_add(1));
            if utr_start <= exon.end {
                right_utrs.push(GenomicInterval {
                    chromosome: chromosome.to_string(),
                    start: utr_start,
                    end: exon.end,
                    strand,
                });
            }
        }
    }

    let left_opt = (!left_utrs.is_empty()).then_some(left_utrs);
    let right_opt = (!right_utrs.is_empty()).then_some(right_utrs);

    if strand == Strand::Reverse {
        (right_opt, left_opt)
    } else {
        (left_opt, right_opt)
    }
}

fn compute_confidence_score(median_cov: u32, min_novel_cov: u32, num_junctions: usize) -> f64 {
    let cov_ratio = median_cov as f64 / min_novel_cov.max(1) as f64;
    let cov_score = (cov_ratio / (cov_ratio + 1.0)).clamp(0.0, 1.0);
    let splice_bonus = (num_junctions as f64 * 0.1).min(0.3);
    (0.7 * cov_score + splice_bonus).clamp(0.0, 1.0)
}

fn extract_spliced_sequence(exons: &[Exon], chromosome: &str, genome: &Genome) -> Option<String> {
    let genome_seq = genome.sequences.get(chromosome)?;
    let mut sorted_exons: Vec<&Exon> = exons.iter().collect();
    sorted_exons.sort_by_key(|e| e.start);

    let mut seq = String::new();
    for exon in sorted_exons {
        if exon.start == 0 || exon.start > exon.end {
            return None;
        }
        let start_idx = (exon.start - 1) as usize;
        let end_idx = exon.end as usize;
        if end_idx > genome_seq.sequence.len() || start_idx >= end_idx {
            return None;
        }
        for &b in &genome_seq.sequence[start_idx..end_idx] {
            seq.push(b.to_ascii_uppercase() as char);
        }
    }
    (!seq.is_empty()).then_some(seq)
}

/// Find the longest 3'-open ORF (`ATG` with no in-frame stop codon to end of sequence).
/// Stops tracking across codons containing non-`ACGT` bases so ambiguous gaps are not extended.
fn find_longest_open_orf(sequence: &str) -> Option<usize> {
    let bytes = sequence.as_bytes();
    let mut best_start: Option<usize> = None;
    let mut best_len = 0usize;

    for frame in 0..3 {
        let mut start_pos: Option<usize> = None;
        let mut i = frame;
        while i + 3 <= bytes.len() {
            let codon = [
                bytes[i].to_ascii_uppercase(),
                bytes[i + 1].to_ascii_uppercase(),
                bytes[i + 2].to_ascii_uppercase(),
            ];
            let valid_bases = codon
                .iter()
                .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'));
            if !valid_bases {
                start_pos = None;
                i += 3;
                continue;
            }
            if start_pos.is_none() && &codon == b"ATG" {
                start_pos = Some(i);
            } else if start_pos.is_some() && matches!(&codon, b"TAA" | b"TAG" | b"TGA") {
                start_pos = None;
            }
            i += 3;
        }
        if let Some(s) = start_pos {
            let len = bytes.len() - s;
            if len > best_len {
                best_len = len;
                best_start = Some(s);
            }
        }
    }

    best_start
}

#[inline]
fn complement_acgt(b: u8) -> Option<u8> {
    match b.to_ascii_uppercase() {
        b'A' => Some(b'T'),
        b'C' => Some(b'G'),
        b'G' => Some(b'C'),
        b'T' => Some(b'A'),
        _ => None,
    }
}

struct OrfExtensionCtx<'a> {
    chromosome: &'a str,
    genome: &'a Genome,
    existing: &'a ExistingIntervals,
    check_strand: Strand,
}

/// Attempt to extend the 3' terminal exon up to `MAX_3PRIME_STOP_EXTENSION` bp downstream
/// in transcription order to close an open ORF at an in-frame stop codon without overlapping
/// existing annotations.
fn try_extend_3prime_to_stop(
    exons: &[Exon],
    strand: Strand,
    tx_seq: &str,
    open_start: usize,
    ext_ctx: &OrfExtensionCtx<'_>,
) -> Option<(Vec<Exon>, usize, usize)> {
    let &OrfExtensionCtx {
        chromosome,
        genome,
        existing,
        check_strand,
    } = ext_ctx;
    if exons.is_empty() || open_start >= tx_seq.len() {
        return None;
    }
    let genome_seq = &genome.sequences.get(chromosome)?.sequence;
    let open_len = tx_seq.len() - open_start;
    let rem = open_len % 3;

    let mut sorted_exons = exons.to_vec();
    sorted_exons.sort_by_key(|e| e.start);

    let mut tail = Vec::with_capacity(rem + MAX_3PRIME_STOP_EXTENSION as usize);
    for &b in &tx_seq.as_bytes()[tx_seq.len() - rem..] {
        let up = b.to_ascii_uppercase();
        if !matches!(up, b'A' | b'C' | b'G' | b'T') {
            return None;
        }
        tail.push(up);
    }

    match strand {
        Strand::Forward => {
            let last_end = sorted_exons.last()?.end as usize;
            let limit = (last_end + MAX_3PRIME_STOP_EXTENSION as usize).min(genome_seq.len());
            for &b in &genome_seq[last_end..limit] {
                let up = b.to_ascii_uppercase();
                if !matches!(up, b'A' | b'C' | b'G' | b'T') {
                    break;
                }
                tail.push(up);
            }
        }
        Strand::Reverse => {
            let first_start = sorted_exons.first()?.start;
            if first_start <= 1 {
                return None;
            }
            let ext_low = first_start.saturating_sub(MAX_3PRIME_STOP_EXTENSION).max(1);
            for pos_1based in (ext_low..first_start).rev() {
                let idx = (pos_1based - 1) as usize;
                let Some(comp) = complement_acgt(genome_seq[idx]) else {
                    break;
                };
                tail.push(comp);
            }
        }
        Strand::Unknown => return None,
    }

    let mut k = 0usize;
    while k + 3 <= tail.len() {
        let codon = [tail[k], tail[k + 1], tail[k + 2]];
        if matches!(&codon, b"TAA" | b"TAG" | b"TGA") {
            let codon_end = k + 3;
            if codon_end <= rem {
                return None;
            }
            let ext_bp = (codon_end - rem) as u64;
            if ext_bp == 0 || ext_bp > MAX_3PRIME_STOP_EXTENSION {
                return None;
            }
            match strand {
                Strand::Forward => {
                    let last = sorted_exons.last_mut()?;
                    let new_end = last.end.saturating_add(ext_bp);
                    if new_end > genome_seq.len() as u64 {
                        return None;
                    }
                    last.end = new_end;
                }
                Strand::Reverse => {
                    let first = sorted_exons.first_mut()?;
                    if first.start <= ext_bp {
                        return None;
                    }
                    first.start -= ext_bp;
                }
                Strand::Unknown => return None,
            }
            let new_start = sorted_exons.first()?.start;
            let new_end = sorted_exons.last()?.end;
            if existing.overlaps(new_start, new_end, check_strand) {
                return None;
            }
            return Some((sorted_exons, open_start, tx_seq.len() + ext_bp as usize));
        }
        k += 3;
    }

    None
}

fn best_orf_for_orientation(
    base_exons: &[Exon],
    strand: Strand,
    oriented_seq: &str,
    min_orf_len: usize,
    ext_ctx: &OrfExtensionCtx<'_>,
) -> Option<(Vec<Exon>, Strand, usize, usize)> {
    let complete = find_longest_orf(oriented_seq).filter(|&(s, e)| e - s >= min_orf_len);
    let complete_len = complete.map_or(0, |(s, e)| e - s);

    if let Some(open_start) = find_longest_open_orf(oriented_seq) {
        let open_len = oriented_seq.len() - open_start;
        if open_len >= min_orf_len && open_len > complete_len {
            if let Some((ext_exons, s, e)) =
                try_extend_3prime_to_stop(base_exons, strand, oriented_seq, open_start, ext_ctx)
            {
                return Some((ext_exons, strand, s, e));
            }
        }
    }

    complete.map(|(s, e)| (base_exons.to_vec(), strand, s, e))
}

fn candidate_to_gene_model(
    candidate: NovelGeneCandidate,
    config: &RefinementConfig,
    genome: &Genome,
    existing: &ExistingIntervals,
    overlap_check_strand: Strand,
) -> Result<Option<(GeneModel, f64, u64)>> {
    let min_orf_len = DEFAULT_MIN_NOVEL_ORF_LEN.min(config.min_novel_gene_length as usize);
    let fwd_seq = match extract_spliced_sequence(&candidate.exons, &candidate.chromosome, genome) {
        Some(s) => s,
        None => return Ok(None),
    };
    let ext_ctx = OrfExtensionCtx {
        chromosome: &candidate.chromosome,
        genome,
        existing,
        check_strand: overlap_check_strand,
    };

    let best = match candidate.strand {
        Strand::Forward => best_orf_for_orientation(
            &candidate.exons,
            Strand::Forward,
            &fwd_seq,
            min_orf_len,
            &ext_ctx,
        ),
        Strand::Reverse => {
            let rev_seq = reverse_complement_str(&fwd_seq);
            best_orf_for_orientation(
                &candidate.exons,
                Strand::Reverse,
                &rev_seq,
                min_orf_len,
                &ext_ctx,
            )
        }
        Strand::Unknown => {
            let fwd_best = best_orf_for_orientation(
                &candidate.exons,
                Strand::Forward,
                &fwd_seq,
                min_orf_len,
                &ext_ctx,
            );
            let rev_seq = reverse_complement_str(&fwd_seq);
            let rev_best = best_orf_for_orientation(
                &candidate.exons,
                Strand::Reverse,
                &rev_seq,
                min_orf_len,
                &ext_ctx,
            );
            match (fwd_best, rev_best) {
                (Some(f), Some(r)) => {
                    if r.3 - r.2 > f.3 - f.2 {
                        Some(r)
                    } else {
                        Some(f)
                    }
                }
                (Some(f), None) => Some(f),
                (None, Some(r)) => Some(r),
                (None, None) => None,
            }
        }
    };

    let Some((mut exons, resolved_strand, orf_start, orf_end)) = best else {
        return Ok(None);
    };
    exons.sort_by_key(|e| e.start);

    let mut cds_regions =
        transcript_to_genomic_coords(orf_start, orf_end, &exons, resolved_strand)?;
    if cds_regions.is_empty() || !cds_regions_within_exons(&cds_regions, &exons) {
        return Ok(None);
    }

    let start = exons.first().unwrap().start;
    let end = exons.last().unwrap().end;
    let strand_label = match resolved_strand {
        Strand::Forward => "plus",
        Strand::Reverse => "minus",
        Strand::Unknown => unreachable!("novel gene strand is always resolved"),
    };
    let gene_id = format!(
        "novel_{}_{}_{}_{}",
        candidate.chromosome, start, end, strand_label
    );
    let tx_id = format!("{}-T1", gene_id);

    for (i, exon) in exons.iter_mut().enumerate() {
        exon.id = Some(format!("{}.exon{}", tx_id, i + 1));
    }
    for (i, cds) in cds_regions.iter_mut().enumerate() {
        cds.id = Some(format!("{}.cds{}", tx_id, i + 1));
    }

    let (five_prime_utr, three_prime_utr) =
        compute_utr_regions(&candidate.chromosome, resolved_strand, &exons, &cds_regions);

    let cds_len: u64 = cds_regions.iter().map(|c| c.end - c.start + 1).sum();
    let spliced_len: u64 = exons.iter().map(|e| e.end - e.start + 1).sum();

    let transcript = Transcript {
        id: tx_id.clone(),
        name: Some("Novel transcript".to_string()),
        start,
        end,
        exons,
        cds_regions,
        five_prime_utr,
        three_prime_utr,
        original_attributes: HashMap::new(),
    };

    let genetic_code = GeneticCode::standard();
    let is_valid = validate_cds(
        &transcript,
        genome,
        &candidate.chromosome,
        resolved_strand,
        &genetic_code,
    )
    .map(|r| r.is_valid)
    .unwrap_or(false);
    if !is_valid {
        debug!("Novel gene candidate {} failed CDS validation", gene_id);
        return Ok(None);
    }

    let mut original_cds_lengths = HashMap::new();
    original_cds_lengths.insert(tx_id, cds_len);

    let gene = GeneModel {
        id: gene_id,
        name: Some("Novel gene".to_string()),
        chromosome: candidate.chromosome,
        start,
        end,
        strand: resolved_strand,
        transcripts: vec![transcript],
        original_attributes: HashMap::new(),
        has_structural_changes: false,
        original_cds_lengths,
    };

    Ok(Some((gene, candidate.confidence_score, spliced_len)))
}

/// Deduplicate accepted novel genes that overlap on the same strand.
/// Opposite-strand (antisense) genes are preserved.
fn deduplicate_same_strand(mut accepted: Vec<(GeneModel, f64, u64)>) -> Vec<GeneModel> {
    accepted.sort_by(|(ga, ca, la), (gb, cb, lb)| {
        cb.partial_cmp(ca)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| lb.cmp(la))
            .then_with(|| ga.start.cmp(&gb.start))
            .then_with(|| ga.end.cmp(&gb.end))
    });

    let mut kept_fwd: Vec<(u64, u64)> = Vec::new();
    let mut kept_rev: Vec<(u64, u64)> = Vec::new();
    let mut out = Vec::with_capacity(accepted.len());

    for (gene, _, _) in accepted {
        let intervals = match gene.strand {
            Strand::Forward => &mut kept_fwd,
            Strand::Reverse => &mut kept_rev,
            Strand::Unknown => continue,
        };
        if intervals
            .iter()
            .any(|&(s, e)| gene.start <= e && gene.end >= s)
        {
            continue;
        }
        intervals.push((gene.start, gene.end));
        out.push(gene);
    }

    out.sort_by_key(|a| (a.start, a.end, a.strand as u8));
    out
}

struct ChannelCtx<'a> {
    chromosome: &'a str,
    chrom_len: u64,
    existing: &'a ExistingIntervals,
    config: &'a RefinementConfig,
    genome: &'a Genome,
    opp_islands: Option<&'a [CoverageIsland]>,
}

fn process_channel(
    ctx: &ChannelCtx<'_>,
    channel_strand: Strand,
    islands: Vec<CoverageIsland>,
    raw_junctions: HashMap<(u64, u64), u32>,
) -> Result<Vec<(GeneModel, f64, u64)>> {
    let &ChannelCtx {
        chromosome,
        chrom_len,
        existing,
        config,
        genome,
        opp_islands,
    } = ctx;
    if islands.is_empty() {
        return Ok(Vec::new());
    }

    let mut anchored_junctions: Vec<(SpliceJunction, usize, usize)> = Vec::new();
    for ((donor_pos, acceptor_pos), support_count) in raw_junctions {
        if support_count < config.min_splice_support {
            continue;
        }
        if acceptor_pos <= donor_pos + 1 {
            continue;
        }
        let intron_len = acceptor_pos - donor_pos - 1;
        if !(MIN_NOVEL_INTRON_LEN..=MAX_NOVEL_INTRON_LEN).contains(&intron_len) {
            continue;
        }

        let mut j_strand = channel_strand;
        if config.validate_splice_sites {
            if channel_strand == Strand::Unknown {
                let fwd = validate_splice_sites(
                    donor_pos,
                    acceptor_pos,
                    Strand::Forward,
                    chromosome,
                    genome,
                );
                let rev = validate_splice_sites(
                    donor_pos,
                    acceptor_pos,
                    Strand::Reverse,
                    chromosome,
                    genome,
                );
                match (fwd, rev) {
                    (true, false) => j_strand = Strand::Forward,
                    (false, true) => j_strand = Strand::Reverse,
                    _ => continue,
                }
            } else if !validate_splice_sites(
                donor_pos,
                acceptor_pos,
                channel_strand,
                chromosome,
                genome,
            ) {
                continue;
            }
        }

        let Some(di) = find_donor_island(&islands, donor_pos) else {
            continue;
        };
        let Some(ai) = find_acceptor_island(&islands, acceptor_pos) else {
            continue;
        };

        let intron_depth = mean_depth_in_interval(&islands, donor_pos + 1, acceptor_pos - 1);
        let splice_frac = support_count as f64 / (support_count as f64 + intron_depth);
        if splice_frac < MIN_SPLICE_FRACTION {
            continue;
        }

        anchored_junctions.push((
            SpliceJunction {
                chromosome: chromosome.to_string(),
                donor_pos,
                acceptor_pos,
                strand: j_strand,
                support_count,
            },
            di,
            ai,
        ));
    }

    let mut uf = UnionFind::new(islands.len());
    for &(_, di, ai) in &anchored_junctions {
        uf.union(di, ai);
    }

    let mut comp_island_indices: HashMap<usize, Vec<usize>> = HashMap::new();
    for idx in 0..islands.len() {
        let root = uf.find(idx);
        comp_island_indices.entry(root).or_default().push(idx);
    }

    let mut comp_junctions: HashMap<usize, Vec<SpliceJunction>> = HashMap::new();
    for (j, di, _) in anchored_junctions {
        let root = uf.find(di);
        comp_junctions.entry(root).or_default().push(j);
    }

    let mut roots: Vec<usize> = comp_island_indices.keys().copied().collect();
    roots.sort_unstable();

    let mut accepted = Vec::new();

    for root in roots {
        let comp_islands: Vec<CoverageIsland> = comp_island_indices[&root]
            .iter()
            .map(|&idx| islands[idx].clone())
            .collect();
        let junctions = comp_junctions.remove(&root).unwrap_or_default();

        let sub_loci: Vec<(Strand, Vec<CoverageIsland>, Vec<SpliceJunction>)> =
            if channel_strand == Strand::Unknown && !junctions.is_empty() {
                let fwd_j: Vec<SpliceJunction> = junctions
                    .iter()
                    .filter(|j| j.strand == Strand::Forward)
                    .cloned()
                    .collect();
                let rev_j: Vec<SpliceJunction> = junctions
                    .iter()
                    .filter(|j| j.strand == Strand::Reverse)
                    .cloned()
                    .collect();

                if !fwd_j.is_empty() && !rev_j.is_empty() {
                    let comp_start = comp_islands.first().unwrap().start;
                    let comp_end = comp_islands.last().unwrap().end;
                    let fwd_min_don = fwd_j.iter().map(|j| j.donor_pos).min().unwrap();
                    let fwd_max_acc = fwd_j.iter().map(|j| j.acceptor_pos).max().unwrap();
                    let rev_min_don = rev_j.iter().map(|j| j.donor_pos).min().unwrap();
                    let rev_max_acc = rev_j.iter().map(|j| j.acceptor_pos).max().unwrap();

                    if fwd_max_acc < rev_min_don {
                        let split_pos =
                            find_min_coverage_pos(&comp_islands, fwd_max_acc, rev_min_don - 1);
                        let left_isl: Vec<CoverageIsland> = comp_islands
                            .iter()
                            .filter_map(|isl| isl.clip(comp_start, split_pos))
                            .collect();
                        let right_isl: Vec<CoverageIsland> = comp_islands
                            .iter()
                            .filter_map(|isl| isl.clip(split_pos.saturating_add(1), comp_end))
                            .collect();
                        vec![
                            (Strand::Forward, left_isl, fwd_j),
                            (Strand::Reverse, right_isl, rev_j),
                        ]
                    } else if rev_max_acc < fwd_min_don {
                        let split_pos =
                            find_min_coverage_pos(&comp_islands, rev_max_acc, fwd_min_don - 1);
                        let left_isl: Vec<CoverageIsland> = comp_islands
                            .iter()
                            .filter_map(|isl| isl.clip(comp_start, split_pos))
                            .collect();
                        let right_isl: Vec<CoverageIsland> = comp_islands
                            .iter()
                            .filter_map(|isl| isl.clip(split_pos.saturating_add(1), comp_end))
                            .collect();
                        vec![
                            (Strand::Reverse, left_isl, rev_j),
                            (Strand::Forward, right_isl, fwd_j),
                        ]
                    } else {
                        let fwd_sup: u64 = fwd_j.iter().map(|j| j.support_count as u64).sum();
                        let rev_sup: u64 = rev_j.iter().map(|j| j.support_count as u64).sum();
                        if rev_sup > fwd_sup {
                            vec![(Strand::Reverse, comp_islands, rev_j)]
                        } else {
                            vec![(Strand::Forward, comp_islands, fwd_j)]
                        }
                    }
                } else if !fwd_j.is_empty() {
                    vec![(Strand::Forward, comp_islands, fwd_j)]
                } else if !rev_j.is_empty() {
                    vec![(Strand::Reverse, comp_islands, rev_j)]
                } else {
                    vec![(Strand::Unknown, comp_islands, junctions)]
                }
            } else {
                vec![(channel_strand, comp_islands, junctions)]
            };

        for (locus_strand, sub_islands, sub_junctions) in sub_loci {
            if sub_islands.is_empty() {
                continue;
            }
            let min_internal_exon_len = if config.validate_splice_sites {
                config
                    .min_exon_length
                    .min(MIN_INTERNAL_MICRO_EXON_VALIDATED)
            } else {
                config
                    .min_exon_length
                    .min(MIN_INTERNAL_MICRO_EXON_UNVALIDATED)
            };
            let assembled = assemble_locus_exons(
                &sub_islands,
                sub_junctions,
                config.min_exon_length,
                min_internal_exon_len,
            );
            for (exons, chain_junctions) in assembled {
                if exons.is_empty() {
                    continue;
                }
                let last_idx = exons.len() - 1;
                if exons.iter().enumerate().any(|(i, e)| {
                    let min_len = if i == 0 || i == last_idx {
                        config.min_exon_length
                    } else {
                        min_internal_exon_len
                    };
                    e.start == 0
                        || e.start > e.end
                        || e.end > chrom_len
                        || e.end - e.start + 1 < min_len
                }) {
                    continue;
                }
                let spliced_len: u64 = exons.iter().map(|e| e.end - e.start + 1).sum();
                if spliced_len < config.min_novel_gene_length {
                    continue;
                }

                let (mean_cov, median_cov) = coverage_stats_for_exons(&sub_islands, &exons);
                if median_cov < config.min_novel_gene_coverage {
                    continue;
                }

                if let Some(opp) = opp_islands {
                    if chain_junctions.is_empty() || !config.validate_splice_sites {
                        let (opp_mean, _) = coverage_stats_for_exons(opp, &exons);
                        if opp_mean > 0.0
                            && (mean_cov / (mean_cov + opp_mean)) < MIN_STRAND_DOMINANCE
                        {
                            continue;
                        }
                    }
                }

                let start = exons.first().unwrap().start;
                let end = exons.last().unwrap().end;
                if existing.overlaps(start, end, locus_strand) {
                    continue;
                }

                let candidate = NovelGeneCandidate {
                    chromosome: chromosome.to_string(),
                    start,
                    end,
                    strand: locus_strand,
                    exons,
                    confidence_score: compute_confidence_score(
                        median_cov,
                        config.min_novel_gene_coverage,
                        chain_junctions.len(),
                    ),
                    splice_junctions: chain_junctions,
                    coverage: mean_cov,
                };

                if let Some(model) =
                    candidate_to_gene_model(candidate, config, genome, existing, locus_strand)?
                {
                    accepted.push(model);
                }
            }
        }
    }

    Ok(accepted)
}

fn process_cigar_for_novel<'a>(
    ops: impl Iterator<Item = &'a Cigar>,
    alignment_start: u64,
    cov_builder: &mut SweepLineCoverage,
    junction_counts: &mut HashMap<(u64, u64), u32>,
) {
    let mut current_pos = alignment_start;
    for op in ops {
        match *op {
            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                let len = len as u64;
                if len > 0 {
                    cov_builder.add_block(current_pos, current_pos + len - 1);
                    current_pos += len;
                }
            }
            Cigar::RefSkip(len) => {
                let len = len as u64;
                if (MIN_NOVEL_INTRON_LEN..=MAX_NOVEL_INTRON_LEN).contains(&len) && current_pos > 1 {
                    let donor_pos = current_pos - 1;
                    let acceptor_pos = current_pos + len;
                    *junction_counts
                        .entry((donor_pos, acceptor_pos))
                        .or_insert(0) += 1;
                }
                current_pos += len;
            }
            Cigar::Del(len) => {
                current_pos += len as u64;
            }
            Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
}

struct NovelRunCtx<'a> {
    existing_genes: &'a [GeneModel],
    bam_file_path: &'a Path,
    genome: &'a Genome,
    config: &'a RefinementConfig,
    effective_library_type: LibraryType,
}

fn detect_novel_genes_on_chromosome(
    run_ctx: &NovelRunCtx<'_>,
    chromosome: &str,
    bam_chrom: &str,
    chrom_len: u64,
) -> Result<Vec<GeneModel>> {
    let &NovelRunCtx {
        existing_genes,
        bam_file_path,
        genome,
        config,
        effective_library_type,
    } = run_ctx;

    if chrom_len == 0 {
        return Ok(Vec::new());
    }

    let mut bam_reader = BamReader::new(bam_file_path)?;
    if !bam_reader.has_chromosome(bam_chrom) {
        debug!(
            "Skipping novel gene detection on '{}' (BAM contig '{}' not in header)",
            chromosome, bam_chrom
        );
        return Ok(Vec::new());
    }

    let boundary_cov = config
        .min_coverage
        .min(config.min_novel_gene_coverage)
        .max(1);
    let stranded = is_stranded_library(effective_library_type);

    let mut fwd_cov = SweepLineCoverage::new(chrom_len, boundary_cov);
    let mut rev_cov = SweepLineCoverage::new(chrom_len, boundary_cov);
    let mut unk_cov = SweepLineCoverage::new(chrom_len, boundary_cov);
    let mut fwd_junctions: HashMap<(u64, u64), u32> = HashMap::new();
    let mut rev_junctions: HashMap<(u64, u64), u32> = HashMap::new();
    let mut unk_junctions: HashMap<(u64, u64), u32> = HashMap::new();

    bam_reader.visit_chromosome_records(
        bam_chrom,
        effective_library_type,
        |start, tx_strand, record| {
            let (cov, juncs) = if stranded {
                match tx_strand {
                    Strand::Forward => (&mut fwd_cov, &mut fwd_junctions),
                    Strand::Reverse => (&mut rev_cov, &mut rev_junctions),
                    Strand::Unknown => return,
                }
            } else {
                (&mut unk_cov, &mut unk_junctions)
            };
            cov.advance_record_start(start);
            if let Some(cigar_view) = record.cigar_cached() {
                process_cigar_for_novel(cigar_view.iter(), start, cov, juncs);
            } else {
                let cigar_owned = record.cigar();
                process_cigar_for_novel(cigar_owned.iter(), start, cov, juncs);
            }
        },
    )?;

    let existing = ExistingIntervals::from_genes(existing_genes, chromosome);
    let mut accepted = Vec::new();

    if stranded {
        let fwd_islands = fwd_cov.finish();
        let rev_islands = rev_cov.finish();
        let fwd_ctx = ChannelCtx {
            chromosome,
            chrom_len,
            existing: &existing,
            config,
            genome,
            opp_islands: Some(&rev_islands),
        };
        let rev_ctx = ChannelCtx {
            chromosome,
            chrom_len,
            existing: &existing,
            config,
            genome,
            opp_islands: Some(&fwd_islands),
        };
        accepted.extend(process_channel(
            &fwd_ctx,
            Strand::Forward,
            fwd_islands.clone(),
            fwd_junctions,
        )?);
        accepted.extend(process_channel(
            &rev_ctx,
            Strand::Reverse,
            rev_islands,
            rev_junctions,
        )?);
    } else {
        let unk_ctx = ChannelCtx {
            chromosome,
            chrom_len,
            existing: &existing,
            config,
            genome,
            opp_islands: None,
        };
        accepted.extend(process_channel(
            &unk_ctx,
            Strand::Unknown,
            unk_cov.finish(),
            unk_junctions,
        )?);
    }

    Ok(deduplicate_same_strand(accepted))
}

/// Detect novel multi-exon and intronless genes across all chromosomes in parallel.
pub fn detect_novel_genes(
    config: &RefinementConfig,
    contig_map: &HashMap<String, String>,
    existing_genes: &[GeneModel],
    bam_file_path: &Path,
    genome: &Genome,
    effective_library_type: LibraryType,
) -> Result<Vec<GeneModel>> {
    info!("Scanning chromosomes for novel gene candidates...");

    let run_ctx = NovelRunCtx {
        existing_genes,
        bam_file_path,
        genome,
        config,
        effective_library_type,
    };

    let chrom_results: Result<Vec<(usize, Vec<GeneModel>)>> = genome
        .sequence_order
        .par_iter()
        .enumerate()
        .map(|(idx, chromosome)| {
            let Some(sequence) = genome.sequences.get(chromosome) else {
                return Ok((idx, Vec::new()));
            };
            let bam_chrom = contig_map
                .get(chromosome)
                .map(String::as_str)
                .unwrap_or(chromosome.as_str());
            let genes = detect_novel_genes_on_chromosome(
                &run_ctx,
                chromosome,
                bam_chrom,
                sequence.sequence.len() as u64,
            )?;
            Ok((idx, genes))
        })
        .collect();

    let mut ordered = chrom_results?;
    ordered.sort_by_key(|(idx, _)| *idx);

    let mut novel_genes = Vec::new();
    for (_, genes) in ordered {
        novel_genes.extend(genes);
    }

    info!(
        "Novel gene detection complete: {} candidates found",
        novel_genes.len()
    );
    Ok(novel_genes)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sweep_line_coverage_spliced_and_plateaus() {
        let mut cov = SweepLineCoverage::new(200, 3);
        // Reads covering 10..=29 and 50..=69 (depth 3), plus an overlapping read on 15..=24 (depth 4)
        for _ in 0..3 {
            cov.advance_record_start(10);
            cov.add_block(10, 29);
            cov.add_block(50, 69);
        }
        cov.advance_record_start(15);
        cov.add_block(15, 24);
        // Small 5 bp gap between 69 and 75 should merge islands
        for _ in 0..3 {
            cov.advance_record_start(75);
            cov.add_block(75, 90);
        }

        let islands = cov.finish();
        assert_eq!(islands.len(), 2);
        assert_eq!((islands[0].start, islands[0].end), (10, 29));
        assert_eq!(
            islands[0].runs,
            vec![
                CoverageRun {
                    start: 10,
                    end: 14,
                    depth: 3
                },
                CoverageRun {
                    start: 15,
                    end: 24,
                    depth: 4
                },
                CoverageRun {
                    start: 25,
                    end: 29,
                    depth: 3
                },
            ]
        );
        // Second island merged across the 5-bp gap 70..=74
        assert_eq!((islands[1].start, islands[1].end), (50, 90));
        assert_eq!(islands[1].runs.len(), 2);
        assert!((mean_depth_in_interval(&islands, 30, 49) - 0.0).abs() < 1e-9);
    }

    #[test]
    fn test_coverage_stats_mean_median_tapered_and_spike() {
        let islands = vec![CoverageIsland {
            start: 1,
            end: 100,
            runs: vec![
                CoverageRun {
                    start: 1,
                    end: 20,
                    depth: 5,
                },
                CoverageRun {
                    start: 21,
                    end: 70,
                    depth: 10,
                },
                CoverageRun {
                    start: 71,
                    end: 90,
                    depth: 100,
                },
                // 91..=100 uncovered (depth 0)
            ],
        }];
        let exons = vec![Exon {
            start: 1,
            end: 100,
            id: None,
        }];
        let (mean, median) = coverage_stats_for_exons(&islands, &exons);
        // Sum = 20*5 + 50*10 + 20*100 + 10*0 = 2600 => mean 26.0
        assert!((mean - 26.0).abs() < 1e-9);
        // Sorted 100 bases: 10 zeros, 20 fives, 50 tens, 20 hundreds -> idx 49 is 10
        assert_eq!(median, 10);
    }

    #[test]
    fn test_dag_exon_assembly_multi_exon_retained_intron_and_alt_splicing() {
        // 3-exon locus with alternative stronger splice junction on intron 1
        let islands = vec![
            CoverageIsland {
                start: 100,
                end: 199,
                runs: vec![CoverageRun {
                    start: 100,
                    end: 199,
                    depth: 15,
                }],
            },
            CoverageIsland {
                start: 260,
                end: 359,
                runs: vec![CoverageRun {
                    start: 260,
                    end: 359,
                    depth: 15,
                }],
            },
            CoverageIsland {
                start: 420,
                end: 519,
                runs: vec![CoverageRun {
                    start: 420,
                    end: 519,
                    depth: 15,
                }],
            },
        ];
        let junctions = vec![
            SpliceJunction {
                chromosome: "chr1".to_string(),
                donor_pos: 199,
                acceptor_pos: 260,
                strand: Strand::Forward,
                support_count: 10,
            },
            SpliceJunction {
                chromosome: "chr1".to_string(),
                donor_pos: 199,
                acceptor_pos: 270, // weaker alternative acceptor
                strand: Strand::Forward,
                support_count: 4,
            },
            SpliceJunction {
                chromosome: "chr1".to_string(),
                donor_pos: 359,
                acceptor_pos: 420,
                strand: Strand::Forward,
                support_count: 9,
            },
        ];

        let assembled = assemble_locus_exons(&islands, junctions, 50, 3);
        assert_eq!(assembled.len(), 1);
        let (exons, used_j) = &assembled[0];
        assert_eq!(
            exons.iter().map(|e| (e.start, e.end)).collect::<Vec<_>>(),
            vec![(100, 199), (260, 359), (420, 519)]
        );
        assert_eq!(used_j.len(), 2);
        assert_eq!(used_j[0].acceptor_pos, 260);

        // Micro-exon (12 bp: 260..=271) retained when min_internal_exon_length=3, min_terminal=50
        let micro_islands = vec![
            CoverageIsland {
                start: 100,
                end: 199,
                runs: vec![CoverageRun {
                    start: 100,
                    end: 199,
                    depth: 12,
                }],
            },
            CoverageIsland {
                start: 260,
                end: 271,
                runs: vec![CoverageRun {
                    start: 260,
                    end: 271,
                    depth: 12,
                }],
            },
            CoverageIsland {
                start: 332,
                end: 431,
                runs: vec![CoverageRun {
                    start: 332,
                    end: 431,
                    depth: 12,
                }],
            },
        ];
        let micro_junctions = vec![
            SpliceJunction {
                chromosome: "chr1".to_string(),
                donor_pos: 199,
                acceptor_pos: 260,
                strand: Strand::Forward,
                support_count: 8,
            },
            SpliceJunction {
                chromosome: "chr1".to_string(),
                donor_pos: 271,
                acceptor_pos: 332,
                strand: Strand::Forward,
                support_count: 8,
            },
        ];
        let micro_assembled = assemble_locus_exons(&micro_islands, micro_junctions, 50, 3);
        assert_eq!(micro_assembled.len(), 1);
        assert_eq!(
            micro_assembled[0]
                .0
                .iter()
                .map(|e| (e.start, e.end))
                .collect::<Vec<_>>(),
            vec![(100, 199), (260, 271), (332, 431)]
        );
    }

    #[test]
    fn test_compute_utr_regions_forward_and_reverse_multi_exon() {
        let exons = vec![
            Exon {
                start: 10,
                end: 50,
                id: None,
            },
            Exon {
                start: 100,
                end: 200,
                id: None,
            },
        ];
        let cds = vec![
            CdsRegion {
                start: 30,
                end: 50,
                phase: Some(0),
                id: None,
            },
            CdsRegion {
                start: 100,
                end: 170,
                phase: Some(0),
                id: None,
            },
        ];

        let (fwd5, fwd3) = compute_utr_regions("chr1", Strand::Forward, &exons, &cds);
        let fwd5 = fwd5.unwrap();
        let fwd3 = fwd3.unwrap();
        assert_eq!((fwd5[0].start, fwd5[0].end), (10, 29));
        assert_eq!((fwd3[0].start, fwd3[0].end), (171, 200));

        let (rev5, rev3) = compute_utr_regions("chr1", Strand::Reverse, &exons, &cds);
        let rev5 = rev5.unwrap();
        let rev3 = rev3.unwrap();
        assert_eq!((rev5[0].start, rev5[0].end), (171, 200));
        assert_eq!((rev3[0].start, rev3[0].end), (10, 29));
    }

    #[test]
    fn test_3prime_open_orf_stop_completion_forward_and_reverse() {
        use crate::types::GenomeSequence;

        // 240 bp complete ORF: ATG + 78*GCA + TAA
        let mut orf = Vec::with_capacity(240);
        orf.extend_from_slice(b"ATG");
        for _ in 0..78 {
            orf.extend_from_slice(b"GCA");
        }
        orf.extend_from_slice(b"TAA");

        // Forward strand: exon covers first 180 bp of ORF (missing last 60 bp incl. TAA)
        let mut fwd_chrom = vec![b'C'; 500];
        fwd_chrom[100..340].copy_from_slice(&orf);
        let mut genome = Genome::new();
        genome.add_sequence(GenomeSequence {
            id: "chr1".to_string(),
            description: None,
            sequence: fwd_chrom,
        });
        let existing = ExistingIntervals::default();
        let fwd_exons = vec![Exon {
            start: 101,
            end: 280, // 180 bp covered, stop ends at 340
            id: None,
        }];
        let fwd_seq = extract_spliced_sequence(&fwd_exons, "chr1", &genome).unwrap();
        let open_start = find_longest_open_orf(&fwd_seq).unwrap();
        assert_eq!(open_start, 0);
        let fwd_ctx = OrfExtensionCtx {
            chromosome: "chr1",
            genome: &genome,
            existing: &existing,
            check_strand: Strand::Forward,
        };
        let (ext, s, e) =
            try_extend_3prime_to_stop(&fwd_exons, Strand::Forward, &fwd_seq, open_start, &fwd_ctx)
                .unwrap();
        assert_eq!((ext[0].start, ext[0].end), (101, 340));
        assert_eq!((s, e), (0, 240));

        // Reverse strand: full RC ORF at 101..=340, covered exon only 161..=340 (missing 60 bp 3' tail)
        let rev_orf = crate::types::reverse_complement_bytes(&orf);
        let mut rev_chrom = vec![b'C'; 500];
        rev_chrom[100..340].copy_from_slice(&rev_orf);
        genome.sequences.get_mut("chr1").unwrap().sequence = rev_chrom;
        let rev_exons = vec![Exon {
            start: 161,
            end: 340,
            id: None,
        }];
        let rev_seq =
            reverse_complement_str(&extract_spliced_sequence(&rev_exons, "chr1", &genome).unwrap());
        let rev_open = find_longest_open_orf(&rev_seq).unwrap();
        assert_eq!(rev_open, 0);
        let rev_ctx = OrfExtensionCtx {
            chromosome: "chr1",
            genome: &genome,
            existing: &existing,
            check_strand: Strand::Reverse,
        };
        let (rev_ext, rs, re) =
            try_extend_3prime_to_stop(&rev_exons, Strand::Reverse, &rev_seq, rev_open, &rev_ctx)
                .unwrap();
        assert_eq!((rev_ext[0].start, rev_ext[0].end), (101, 340));
        assert_eq!((rs, re), (0, 240));
    }
}

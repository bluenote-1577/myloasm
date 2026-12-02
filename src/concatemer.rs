//! Detection and trimming of tandem concatemer reads.
//!
//! A read that spans >= 2 copies of a small circular element (e.g. a plasmid multimer or a
//! rolling-circle artifact) contains every other read of that element. Containment removal then
//! leaves the concatemer as the only outer read, and the string graph has no way to recover the
//! monomer. We detect such reads by self-periodicity of their minimizers. Once contigs exist,
//! any concatemer whose monomer is missing from them triggers a local re-assembly of that monomer's
//! reads with the concatemers trimmed to a single period.

use crate::cli::Cli;
use crate::constants::{MIN_READ_LENGTH, QUALITY_SEQ_BIN};
use crate::seeding::overlap_hang_length;
use crate::graph::GraphNode;
use crate::constants::{CIRC_STRICT_STRING, ID_THRESHOLD_ITERS, POLISHED_CONTIGS_NAME};
use crate::map_processing;
use crate::mapping;
use crate::polishing_mod;
use crate::small_genomes;
use crate::twin_graph;
use crate::types::*;
use crate::unitig::{NodeSequence, UnitigGraph, UnitigNode};
use crate::utils;
use fxhash::{FxHashMap, FxHashSet};
use rayon::prelude::*;
use std::fs::File;
use std::path::{Path, PathBuf};

/// Smallest tandem monomer we consider. Monomers must survive as reads after trimming.
const MIN_PERIOD: usize = MIN_READ_LENGTH + 1;
/// A read must self-overlap by at least this many bases at offset = period...
const MIN_SELF_OVERLAP: usize = 1000;
/// ...and by at least this fraction of the period. Keeps reads that merely start and end in
/// two copies of a dispersed repeat (IS elements, rRNA operons) from being called.
const MIN_SELF_OVERLAP_FRAC: f64 = 0.2;
/// Minimum number of minimizers that recur at offset = period.
const MIN_SUPPORT: usize = 30;
/// The recurring minimizers must span this fraction of the self-overlap, i.e. the periodicity
/// has to run end-to-end through the read rather than sit in one local repeat.
const MIN_SPAN_FRAC: f64 = 0.8;
/// No stretch of the self-overlap longer than this fraction may be free of recurring minimizers.
const MAX_GAP_FRAC: f64 = 0.25;
/// K-mers occurring more often than this within one read are ignored (low complexity).
const MAX_OCC_IN_READ: usize = 64;

#[derive(Debug, Clone, PartialEq)]
/// A circle recovered for one monomer.
pub struct RescuedMonomer {
    /// Name (index of the first read, within the rescue's reads) of the circle.
    contig: usize,
    pub period: usize,
    /// Names of the contigs of the normal assembly that this circle replaces.
    superseded_contigs: Vec<usize>,
}

/// Result of the rescue: a small assembly of its own, on its own copy of the reads.
pub struct ConcatemerRescue {
    graph: UnitigGraph,
    reads: Vec<TwinRead>,
    /// Index of each of `reads` in the reads of the normal assembly.
    global_index: Vec<usize>,
    pub rescued: Vec<RescuedMonomer>,
}

pub struct ConcatemerCall {
    pub period: usize,
    pub support: usize,
    pub copies: f64,
}

fn period_tolerance(period: usize) -> usize {
    (period / 50).max(50)
}

/// Detect whole-read tandem periodicity from `(position, stranded k-mer)` minimizers.
pub fn detect_period(minis: &[(u32, FlagKmer48)], read_length: usize) -> Option<ConcatemerCall> {
    if read_length < MIN_PERIOD + MIN_SELF_OVERLAP {
        return None;
    }

    // Same k-mer on the same strand => direct (tandem) repeat. Inverted repeats, e.g. from
    // fold-back chimeras, have opposite strand flags and never pair up here.
    let mut occurrences: FxHashMap<FlagKmer48, Vec<u32>> = FxHashMap::default();
    for &(pos, kmer) in minis {
        occurrences.entry(kmer).or_default().push(pos);
    }

    // Distances between consecutive occurrences: the fundamental period, not its multiples.
    let mut deltas: Vec<(u32, u32)> = vec![]; // (delta, left position)
    for positions in occurrences.values() {
        if positions.len() < 2 || positions.len() > MAX_OCC_IN_READ {
            continue;
        }
        for w in positions.windows(2) {
            deltas.push((w[1] - w[0], w[0]));
        }
    }
    if deltas.len() < MIN_SUPPORT {
        return None;
    }
    deltas.sort_unstable();

    // Densest window of deltas (two-pointer); window width scales with the delta itself.
    let mut best: (usize, usize, usize) = (0, 0, 0); // (count, lo, hi)
    let mut lo = 0;
    for hi in 0..deltas.len() {
        while (deltas[hi].0 - deltas[lo].0) as usize > period_tolerance(deltas[hi].0 as usize) {
            lo += 1;
        }
        if hi + 1 - lo > best.0 {
            best = (hi + 1 - lo, lo, hi);
        }
    }
    let (support, lo, hi) = best;
    let period = deltas[(lo + hi) / 2].0 as usize;
    if support < MIN_SUPPORT || period < MIN_PERIOD || period >= read_length {
        return None;
    }

    let self_overlap = read_length - period;
    if self_overlap < MIN_SELF_OVERLAP
        || (self_overlap as f64) < MIN_SELF_OVERLAP_FRAC * period as f64
    {
        return None;
    }

    // The periodic signal must run through the entire self-overlap [0, read_length - period).
    let mut lefts: Vec<usize> = deltas[lo..=hi].iter().map(|x| x.1 as usize).collect();
    lefts.sort_unstable();
    let span = lefts[lefts.len() - 1] - lefts[0];
    if (span as f64) < MIN_SPAN_FRAC * self_overlap as f64 {
        return None;
    }
    let max_gap = lefts.windows(2).map(|w| w[1] - w[0]).max().unwrap_or(0);
    if max_gap as f64 > (MAX_GAP_FRAC * self_overlap as f64).max(MIN_SELF_OVERLAP as f64) {
        return None;
    }

    Some(ConcatemerCall {
        period,
        support,
        copies: read_length as f64 / period as f64,
    })
}

/// Replace `read` by the sub-read `[start, end)`.
fn trim_twin_read(read: &TwinRead, start: usize, end: usize, call: &ConcatemerCall) -> TwinRead {
    let k = read.k as usize;
    let mut new_read = TwinRead::default();
    new_read.shift_and_retain(read, start, end, k);
    new_read.id = format!("{}+concat{:.1}x", &read.id, call.copies);
    new_read.base_id = read.base_id.clone();
    new_read.split_start = start as u32;
    new_read.k = read.k;
    new_read.dna_seq = read.dna_seq[start..end].to_owned();
    new_read.est_id = read.est_id;
    if let Some(qual_seq) = read.qual_seq.as_ref() {
        let start_qual = utils::div_rounded(start, QUALITY_SEQ_BIN);
        let end_qual = utils::div_rounded(end, QUALITY_SEQ_BIN).min(qual_seq.len());
        new_read.qual_seq = Some(qual_seq[start_qual..end_qual].to_owned());
    }
    new_read.base_length = new_read.dna_seq.len();
    overlap_hang_length(&mut new_read);
    new_read.compact();
    new_read
}

/// A monomer counts as already assembled if at least this fraction of the concatemer read's
/// minimizers occur...
const PRESENT_KMER_FRAC: f64 = 0.5;
/// ...in a single contig at least this long relative to the period.
const PRESENT_LENGTH_FRAC: f64 = 0.95;
/// Two concatemer reads describe the same monomer if they share this fraction of minimizers.
const CLUSTER_KMER_FRAC: f64 = 0.5;
/// A read is recruited to a monomer if this fraction of its minimizers occur in the monomer.
const RECRUIT_KMER_FRAC: f64 = 0.5;
const RECRUIT_MIN_KMERS: usize = 10;
/// Reads sharing at least this fraction of their minimizers with a monomer are mapped during its
/// local re-assembly (for coverage estimates), even if they are not recruited.
const MAP_KMER_FRAC: f64 = 0.3;
/// A circular contig shorter than this many monomer lengths is a circle of one monomer.
const MONOMER_CIRCLE_MAX_LENGTH: f64 = 1.5;
/// A contig holds a monomer as part of something larger (e.g. a chromosome) if monomer sequence
/// makes up at most this fraction of it.
const LARGER_MAX_MONOMER_FRACTION: f64 = 0.5;
/// A contig can be replaced by the rescued circle only if monomer sequence makes up at least
/// this fraction of it (a multimer). A contig with more other sequence may be a different,
/// related element and is left to the dereplication.
const REPLACE_MIN_MONOMER_FRACTION: f64 = 0.8;
/// Neighbouring k-mer hits of a monomer in a contig further apart than this are not joined when
/// measuring how much of the contig is monomer sequence.
const MONOMER_HIT_MAX_GAP: u32 = 500;
/// A larger contig is the source of a monomer's concatemer reads only if those reads, piled on
/// the monomer sequence of the contig, are at most this many times deeper than the contig.
const HOST_MAX_DEPTH_RATIO: f64 = 2.0;
/// Minimizers that must recur at a known period for a recruited read to be trimmed to it.
const MIN_SUPPORT_KNOWN_PERIOD: usize = 3;
/// Two-cycle retrieval, which closes the rescued circles, only handles components shorter
/// than this (see `small_genomes::two_cycle_retrieval`).
const MAX_PERIOD: usize = 100_000;
/// ...and with fewer than 100 reads. At extreme depth enough reads escape containment through
/// sequencing errors to exceed that, so a monomer is assembled from at most this many of its
/// reads (all of them are still used for polishing and for its depth).
const MAX_ASSEMBLY_READS: usize = 20_000;
/// A rescued circle must have the length of the monomer, within this relative tolerance.
/// Longer circles are multimers, shorter ones fragments.
const MONOMER_LENGTH_TOLERANCE: f64 = 0.1;

fn trim_to_monomer(read: &TwinRead, call: &ConcatemerCall) -> TwinRead {
    // Any window of one period is a full rotation of the monomer; take the central one, away
    // from the (typically noisier) read ends.
    let start = (read.base_length - call.period) / 2;
    trim_twin_read(read, start, start + call.period, call)
}

/// Placeholder for a read of the private copy that is no longer needed: frees its memory while
/// keeping the indices of the other reads valid. It has no minimizers, so it never maps.
fn empty_read() -> TwinRead {
    let mut read = TwinRead::default();
    read.overlap_hang_length = Some((0, 0));
    read
}

fn kmer_set(read: &TwinRead) -> FxHashSet<Kmer48> {
    read.minimizer_kmers().into_iter().collect()
}

/// Minimizers that occur at least twice (same strand) in a concatemer read. A sequencing error
/// rarely repeats in two copies, so these are monomer k-mers almost free of error k-mers,
/// whereas the read's full minimizer set gains one copy's worth of error k-mers per copy.
fn recurring_kmers(read: &TwinRead) -> FxHashSet<Kmer48> {
    let mut counts: FxHashMap<FlagKmer48, u32> = FxHashMap::default();
    for (_, kmer) in read.minimizers_vec_strand() {
        *counts.entry(kmer).or_default() += 1;
    }
    counts
        .into_iter()
        .filter(|(_, count)| *count >= 2)
        .map(|(kmer, _)| kmer.kmer())
        .collect()
}

/// Does the read repeat itself at (about) `period`? A weaker test than `detect_period`, for
/// reads already recruited to a monomer of known period: it also accepts reads that go round
/// the monomer only slightly more than once.
fn supports_period(minis: &[(u32, FlagKmer48)], period: usize) -> bool {
    let mut occurrences: FxHashMap<FlagKmer48, Vec<u32>> = FxHashMap::default();
    for &(pos, kmer) in minis {
        occurrences.entry(kmer).or_default().push(pos);
    }
    let tolerance = period_tolerance(period);
    let support = occurrences
        .values()
        .filter(|positions| positions.len() >= 2 && positions.len() <= MAX_OCC_IN_READ)
        .flat_map(|positions| positions.windows(2))
        .filter(|w| ((w[1] - w[0]) as usize).abs_diff(period) <= tolerance)
        .count();
    support >= MIN_SUPPORT_KNOWN_PERIOD
}

/// Median depth of the alignments of the reads mapped to a contig, over `[margin, length -
/// margin)`. The margin keeps the ends of a circular contig out, where its closing overlap is
/// present twice and split alignments are dropped.
fn median_mapped_depth(node: &UnitigNode, margin: usize) -> Option<f64> {
    let intervals = node.mapping_info.max_alignment_boundaries.as_ref()?;
    let full_length = node.mapping_info.length;
    if full_length <= 2 * margin {
        return None;
    }
    let (window_start, window_end) = (margin as u32, (full_length - margin) as u32);
    let length = (window_end - window_start) as u64;
    let mut events: Vec<(u32, i32)> = vec![];
    for interval in intervals.iter() {
        let start = interval.start.clamp(window_start, window_end);
        let stop = interval.stop.clamp(window_start, window_end);
        if stop > start {
            events.push((start, 1));
            events.push((stop, -1));
        }
    }
    events.sort_unstable();
    // Bases covered at each depth.
    let mut bases_at_depth: FxHashMap<i32, u64> = FxHashMap::default();
    let (mut position, mut depth) = (window_start, 0i32);
    for (next, change) in events {
        *bases_at_depth.entry(depth).or_default() += (next - position) as u64;
        position = next;
        depth += change;
    }
    *bases_at_depth.entry(0).or_default() += (window_end - position) as u64;
    let mut depths: Vec<(i32, u64)> = bases_at_depth.into_iter().collect();
    depths.sort_unstable();
    let mut seen = 0;
    for (depth, bases) in depths {
        seen += bases;
        if 2 * seen >= length {
            return Some(depth as f64);
        }
    }
    None
}

/// Rescue small circular elements that are missing from `contig_graph` because a tandem
/// concatemer read contained all of their reads.
///
/// Nothing is changed: neither the contigs nor the reads. Concatemer reads are detected on the
/// final reads; a rescue is attempted only for those whose monomer is absent from the current
/// contigs. For each such monomer we recruit its reads, and on a private copy of them trim the
/// concatemers to one period and rerun containment, coverage, overlap and two-cycle retrieval.
/// Only a circle of monomer length is kept. The result is polished separately, after the normal
/// assembly, by `polish_rescued_concatemers`.
pub fn rescue_lost_concatemers(
    contig_graph: &UnitigGraph,
    twin_reads: &[TwinRead],
    kmer_info: &KmerGlobalInfo,
    temp_dir: &PathBuf,
    args: &Cli,
) -> Option<ConcatemerRescue> {
    // (1) Detect concatemer reads.
    let calls: FxHashMap<usize, ConcatemerCall> = twin_reads
        .par_iter()
        .enumerate()
        .filter_map(|(i, read)| {
            if read.base_length < MIN_PERIOD + MIN_SELF_OVERLAP {
                return None;
            }
            detect_period(&read.minimizers_vec_strand(), read.base_length).map(|call| (i, call))
        })
        .collect();
    log::info!("Concatemer rescue: {} tandem concatemer reads detected.", calls.len());
    if calls.is_empty() {
        return None;
    }

    // (2) Which of them have a monomer that is absent from the contigs?
    // Each concatemer read stands for its monomer through its recurring minimizers.
    let core_kmers: FxHashMap<usize, FxHashSet<Kmer48>> = calls
        .par_iter()
        .map(|(&i, _)| (i, recurring_kmers(&twin_reads[i])))
        .collect();
    let mut kmer_to_tagged: FxHashMap<Kmer48, Vec<usize>> = FxHashMap::default();
    for (&i, kmers) in core_kmers.iter() {
        for &kmer in kmers.iter() {
            kmer_to_tagged.entry(kmer).or_default().push(i);
        }
    }
    // All minimizers of the concatemer reads, to measure how much of a contig is monomer sequence.
    let mut kmer_to_tagged_all: FxHashMap<Kmer48, Vec<usize>> = FxHashMap::default();
    let mut tagged: Vec<usize> = calls.keys().copied().collect();
    tagged.sort_unstable();
    for i in tagged {
        for kmer in kmer_set(&twin_reads[i]) {
            kmer_to_tagged_all.entry(kmer).or_default().push(i);
        }
    }
    let contig_sketches = mapping::unitigs_to_twin_reads(contig_graph, kmer_info, args);
    // For every concatemer read: among the surviving contigs long enough to hold a whole monomer,
    // the one sharing most of its minimizers, as (shared minimizers, contig length).
    // For every pair of a concatemer read and a contig sharing its k-mers:
    // (read, contig, shared distinct k-mers, contig length, monomer fraction, holds the monomer).
    let pairs: Vec<(usize, NodeIndex, usize, usize, f64, bool, bool)> = contig_sketches
        .par_iter()
        .flat_map_iter(|(id, sketch)| {
            let node = &contig_graph.nodes[id];
            // Only a contig that will survive can hold the monomer. A contig built only from
            // concatemer reads (typically the lone concatemer that swallowed everything else)
            // is not an assembly of the monomer.
            let survives = UnitigGraph::unitig_pass_filter(node, args)
                && node.passes_abundance_thresholds(args)
                && node.read_indices_ori.iter().any(|(read, _)| !calls.contains_key(read));
            // The sequence of a circular contig still carries its closing overlap twice. Its
            // real length is without that overlap.
            let circular_length = node
                .get_circular_edge()
                .and_then(|edge| contig_graph.edges[edge].as_ref())
                .map(|edge| node.cut_length().saturating_sub(edge.overlap.overlap_len_bases) as f64);
            let mut contig_kmers: FxHashMap<Kmer48, usize> = FxHashMap::default();
            for kmer in sketch.minimizer_kmers() {
                *contig_kmers.entry(kmer).or_default() += 1;
            }
            // Per concatemer read: (its distinct k-mers in this contig, their occurrences).
            let mut shared: FxHashMap<usize, (usize, usize)> = FxHashMap::default();
            for (kmer, &occurrences) in contig_kmers.iter() {
                if let Some(tagged) = kmer_to_tagged.get(kmer) {
                    for &i in tagged.iter() {
                        let hit = shared.entry(i).or_insert((0, 0));
                        hit.0 += 1;
                        hit.1 += occurrences;
                    }
                }
            }
            // Per concatemer read: the stretch of this contig covered by its k-mers (all of them:
            // the recurring ones only span the whole monomer if the read goes round it twice),
            // counting the distance between neighbouring hits unless they are far apart. Unlike a count
            // of k-mer occurrences, this does not shrink when the copies in an unpolished
            // contig carry different sequencing errors.
            let mut covered: FxHashMap<usize, (u32, u32)> = FxHashMap::default(); // (last hit, bases)
            for (position, kmer) in sketch.minimizers_vec() {
                if let Some(tagged) = kmer_to_tagged_all.get(&kmer) {
                    for &i in tagged.iter() {
                        let state = covered.entry(i).or_insert((position, 0));
                        let gap = position - state.0;
                        if gap <= MONOMER_HIT_MAX_GAP {
                            state.1 += gap;
                        }
                        state.0 = position;
                    }
                }
            }
            let length = sketch.base_length as f64;
            let real_length = circular_length.unwrap_or(length);
            shared
                .into_iter()
                .map(|(i, (distinct, _occurrences))| {
                    let period = calls[&i].period as f64;
                    // Share of the contig that consists of monomer sequence.
                    let monomer_bases = covered.get(&i).map_or(0, |state| state.1);
                    let monomer_fraction = (monomer_bases as f64 / length).min(1.0);
                    // The contig holds the monomer if it is a circle of about one monomer, or
                    // something larger in which the monomer is a minor part (e.g. a chromosome).
                    // A fragment, a linear monomer-length contig, a multimer or a fold-back of
                    // the monomer consists mostly of monomer sequence without being a monomer
                    // circle, and is not an assembly of it: the concatemer read shows that the
                    // monomer is that long and closes on itself.
                    let monomer_circle = circular_length.is_some()
                        && real_length < MONOMER_CIRCLE_MAX_LENGTH * period;
                    let larger = !monomer_circle && monomer_fraction <= LARGER_MAX_MONOMER_FRACTION;
                    let holds = survives
                        && real_length >= PRESENT_LENGTH_FRAC * period
                        && (monomer_circle || larger);
                    log::trace!(
                        "CONCATEMER PRESENCE: read {} period {} vs contig u{}: length {} real {} circular {} distinct {} monomer fraction {:.2} holds {}",
                        twin_reads[i].id,
                        period,
                        node.node_id,
                        length,
                        real_length,
                        circular_length.is_some(),
                        distinct,
                        monomer_fraction,
                        holds
                    );
                    (i, *id, distinct, sketch.base_length, monomer_fraction, holds, larger)
                })
                .collect::<Vec<_>>()
        })
        .collect();
    // Best contig holding each read's monomer, as (shared distinct k-mers, contig length), and
    // the monomer fraction of every contig that shares most of a read's recurring minimizers.
    let mut best_contig: FxHashMap<usize, (usize, usize)> = FxHashMap::default();
    let mut monomer_fractions: FxHashMap<(usize, NodeIndex), f64> = FxHashMap::default();
    // Per contig: the concatemer reads whose monomer it contains, as (period, read length,
    // bases of the contig that are monomer sequence).
    let mut reads_held: FxHashMap<NodeIndex, Vec<(f64, f64, f64)>> = FxHashMap::default();
    for &(i, node_id, distinct, length, monomer_fraction, ..) in pairs.iter() {
        // Recorded for every pair: a contig built from a noisy concatemer read can share less
        // than half of another read's recurring minimizers and still be a multimer.
        monomer_fractions.insert((i, node_id), monomer_fraction);
        if distinct as f64 >= PRESENT_KMER_FRAC * core_kmers[&i].len() as f64 {
            reads_held.entry(node_id).or_default().push((
                calls[&i].period as f64,
                twin_reads[i].base_length as f64,
                monomer_fraction * length as f64,
            ));
        }
    }
    let mut reported_shallow: FxHashSet<NodeIndex> = FxHashSet::default();
    for (i, node_id, distinct, length, _, holds, larger) in pairs {
        if (distinct as f64) < PRESENT_KMER_FRAC * core_kmers[&i].len() as f64 {
            continue;
        }
        // A larger contig is where the monomer lives only if it is deep enough to be the source
        // of its concatemer reads. A chimeric read that fuses a copy of an abundant plasmid to
        // other sequence can survive as a contig of depth one or two, while hundreds of
        // concatemer reads carry that plasmid.
        let depth = contig_graph.nodes[&node_id]
            .min_read_depth_multi
            .map_or(0.0, |depths| depths[0]);
        // The concatemer reads of this monomer (other monomers on the same contig are told
        // apart by their period) would pile up on the monomer sequence of the contig; the
        // contig is too shallow if that pile is clearly deeper than the contig itself.
        let period = calls[&i].period as f64;
        let (read_bases, monomer_bases, num_held) = reads_held[&node_id]
            .iter()
            .filter(|(other, ..)| (other - period).abs() <= MONOMER_LENGTH_TOLERANCE * period)
            .fold((0.0, 1.0_f64, 0), |(bases, monomer, n), &(_, read_length, monomer_bases)| {
                (bases + read_length, monomer.max(monomer_bases), n + 1)
            });
        let implied_depth = read_bases / monomer_bases;
        let too_shallow = larger && implied_depth > HOST_MAX_DEPTH_RATIO * depth;
        if too_shallow && reported_shallow.insert(node_id) {
            log::debug!(
                "CONCATEMER: contig u{} (depth {}) contains the monomer of {} concatemer reads (depth {:.0} on the monomer); too shallow to be their source",
                contig_graph.nodes[&node_id].node_id,
                depth,
                num_held,
                implied_depth
            );
        }
        if holds && !too_shallow {
            let best = best_contig.entry(i).or_insert((distinct, length));
            if (distinct, length) > *best {
                *best = (distinct, length);
            }
        }
    }
    drop(contig_sketches);
    drop(kmer_to_tagged);
    drop(kmer_to_tagged_all);

    // The monomer is assembled if a contig that holds it (see above) shares most of the read's
    // recurring minimizers.
    let mut absent: Vec<usize> = vec![];
    for (&i, kmers) in core_kmers.iter() {
        let (shared, contig_length) = best_contig.get(&i).copied().unwrap_or((0, 0));
        let shared_frac = shared as f64 / kmers.len().max(1) as f64;
        let present = shared_frac >= PRESENT_KMER_FRAC;
        log::debug!(
            "CONCATEMER: read {} len {} period {} ({:.2} copies); best monomer-holding contig shares {:.2} of recurring minimizers, length {} => {}",
            twin_reads[i].id,
            twin_reads[i].base_length,
            calls[&i].period,
            calls[&i].copies,
            shared_frac,
            contig_length,
            if present { "assembled" } else { "missing" }
        );
        if !present && !kmers.is_empty() {
            absent.push(i);
        }
    }
    log::info!(
        "Concatemer rescue: {} concatemer reads have a monomer that is missing from the contigs.",
        absent.len()
    );
    if absent.is_empty() {
        return None;
    }

    // (3) Group concatemer reads of the same monomer; best-supported read represents the group.
    absent.sort_by_key(|i| (std::cmp::Reverse(calls[i].support), *i));
    let mut representatives: Vec<usize> = vec![];
    // All minimizers of each representative. A read that goes round the monomer less than twice
    // only recurs over part of it, so two such reads can have disjoint recurring minimizers;
    // the representative's full set covers the whole monomer whatever the rotation.
    let mut representative_kmers: FxHashMap<usize, FxHashSet<Kmer48>> = FxHashMap::default();
    for &i in absent.iter() {
        let kmers = &core_kmers[&i];
        let known = representatives.iter().any(|rep| {
            // Same monomer only if the periods agree: a plasmid and a larger one built on the
            // same backbone share most k-mers but are different monomers.
            let (period, rep_period) = (calls[&i].period as f64, calls[rep].period as f64);
            if (period - rep_period).abs() > MONOMER_LENGTH_TOLERANCE * rep_period {
                return false;
            }
            let shared = kmers.iter().filter(|k| representative_kmers[rep].contains(k)).count();
            shared as f64 >= CLUSTER_KMER_FRAC * kmers.len() as f64
        });
        if !known {
            representatives.push(i);
            representative_kmers.insert(i, kmer_set(&twin_reads[i]));
        }
    }

    // (4) Recruit the reads of each monomer in one pass over all reads.
    // A k-mer may belong to several monomers (plasmids sharing an IS element or a backbone).
    let mut kmer_to_monomer: FxHashMap<Kmer48, Vec<usize>> = FxHashMap::default();
    for (monomer, rep) in representatives.iter().enumerate() {
        for &kmer in representative_kmers[rep].iter() {
            kmer_to_monomer.entry(kmer).or_default().push(monomer);
        }
    }
    drop(core_kmers);
    drop(representative_kmers);
    let recruited: Vec<(usize, usize, bool)> = twin_reads
        .par_iter()
        .enumerate()
        .filter_map(|(i, read)| {
            let kmers = read.minimizer_kmers();
            if kmers.len() < RECRUIT_MIN_KMERS {
                return None;
            }
            let mut counts: FxHashMap<usize, usize> = FxHashMap::default();
            for kmer in kmers.iter() {
                if let Some(monomers) = kmer_to_monomer.get(kmer) {
                    for &monomer in monomers.iter() {
                        *counts.entry(monomer).or_default() += 1;
                    }
                }
            }
            // Ties go to the better supported monomer (lower index).
            let (&monomer, &count) = counts
                .iter()
                .max_by_key(|(&monomer, &count)| (count, std::cmp::Reverse(monomer)))?;
            let frac = count as f64 / kmers.len() as f64;
            (frac >= MAP_KMER_FRAC).then_some((monomer, i, frac >= RECRUIT_KMER_FRAC))
        })
        .collect();
    let mut monomer_reads: Vec<Vec<usize>> = vec![vec![]; representatives.len()];
    let mut partial_reads: Vec<Vec<usize>> = vec![vec![]; representatives.len()];
    for (monomer, i, recruit) in recruited {
        if recruit {
            monomer_reads[monomer].push(i);
        } else {
            partial_reads[monomer].push(i);
        }
    }

    // Reads already used by a contig.
    let mut read_to_node: FxHashMap<usize, NodeIndex> = FxHashMap::default();
    for (&node_id, node) in contig_graph.nodes.iter() {
        for (read, _) in node.read_indices_ori.iter() {
            read_to_node.insert(*read, node_id);
        }
    }

    // (5) Local assembly per monomer, on a private copy of the reads of all monomers. From here on
    // reads are addressed by their index in `reads`; `global_index` maps back.
    let min_reads = args.min_reads_contig.max(args.concatemer_min_reads);
    let mut global_index: Vec<usize> = (0..representatives.len())
        .filter(|&monomer| monomer_reads[monomer].len() >= min_reads)
        .flat_map(|monomer| monomer_reads[monomer].iter().chain(partial_reads[monomer].iter()))
        .copied()
        .collect();
    global_index.sort_unstable();
    global_index.dedup();
    let local_index: FxHashMap<usize, usize> = global_index
        .iter()
        .enumerate()
        .map(|(local, &global)| (global, local))
        .collect();
    let mut reads: Vec<TwinRead> = global_index.iter().map(|&i| twin_reads[i].clone()).collect();
    let mut rescue_graph: Option<UnitigGraph> = None;
    let mut rescued: Vec<RescuedMonomer> = vec![];

    for (monomer, mut read_ids) in monomer_reads.into_iter().enumerate() {
        read_ids.sort_unstable();
        let rep = representatives[monomer];
        let rep_id = twin_reads[rep].id.clone();
        let period = calls[&rep].period;
        if read_ids.len() < min_reads {
            log::debug!(
                "CONCATEMER RESCUE: monomer of {} (period {}) has only {} reads; skipping",
                rep_id,
                period,
                read_ids.len()
            );
            continue;
        }
        // Reads of this monomer in the private copy; emptied once they are no longer needed.
        let all_local: Vec<usize> = read_ids
            .iter()
            .chain(partial_reads[monomer].iter())
            .map(|i| local_index[i])
            .collect();
        if period >= MAX_PERIOD {
            log::debug!(
                "CONCATEMER RESCUE: monomer of {} (period {}) is too long for two-cycle retrieval; skipping",
                rep_id,
                period
            );
            for &i in all_local.iter() {
                reads[i] = empty_read();
            }
            continue;
        }

        // A contig built from a concatemer read of this monomer is replaced by the rescued circle
        // if all of its reads belong to this monomer (it is a multimer or a fragment of the monomer).
        // Otherwise the contig is something larger: keep it, and keep its concatemer reads out
        // of the rescue.
        let recruited_set: FxHashSet<usize> = read_ids.iter().copied().collect();
        let mut superseded_nodes: FxHashSet<NodeIndex> = FxHashSet::default();
        let mut protected_reads: FxHashSet<usize> = FxHashSet::default();
        for i in read_ids.iter().filter(|i| calls.contains_key(*i)) {
            let Some(node_id) = read_to_node.get(i) else {
                continue;
            };
            let node = &contig_graph.nodes[node_id];
            // Only a contig that stands alone can be replaced: one joined to other contigs may
            // still be merged with them downstream.
            let stands_alone = node.in_edges().iter().chain(node.out_edges().iter()).all(|&e| {
                contig_graph.edges[e]
                    .as_ref()
                    .map_or(true, |edge| edge.from_unitig == edge.to_unitig)
            });
            let node_reads = &node.read_indices_ori;
            let mostly_monomer = [rep, *i].iter().any(|read| {
                monomer_fractions
                    .get(&(*read, *node_id))
                    .is_some_and(|fraction| *fraction >= REPLACE_MIN_MONOMER_FRACTION)
            });
            if stands_alone
                && mostly_monomer
                && node_reads.iter().all(|(read, _)| recruited_set.contains(read))
            {
                superseded_nodes.insert(*node_id);
            } else {
                protected_reads.insert(*i);
            }
        }
        read_ids.retain(|i| !protected_reads.contains(i));
        log::debug!(
            "CONCATEMER RESCUE: monomer of {} (period {}): {} reads recruited, {} more share 30-50% of their minimizers, {} concatemer reads left in larger contigs, {} contigs to replace",
            rep_id,
            period,
            read_ids.len(),
            partial_reads[monomer].len(),
            protected_reads.len(),
            superseded_nodes.len()
        );
        if read_ids.len() < min_reads || !read_ids.iter().any(|i| calls.contains_key(i)) {
            log::debug!(
                "CONCATEMER RESCUE: monomer of {} (period {}): too few reads, or no concatemer read, outside larger contigs; skipping",
                rep_id,
                period
            );
            for &i in all_local.iter() {
                reads[i] = empty_read();
            }
            continue;
        }

        // If a contig built from these reads already is a circle of about one monomer, the monomer is
        // assembled (from reads spanning it slightly more than once); nothing to rescue.
        let already_circle = superseded_nodes.iter().find_map(|node_id| {
            let node = &contig_graph.nodes[node_id];
            let edge = contig_graph.edges[node.get_circular_edge()?].as_ref()?;
            let length = node.cut_length().saturating_sub(edge.overlap.overlap_len_bases) as f64;
            let tolerance = 2.0 * MONOMER_LENGTH_TOLERANCE * period as f64;
            ((length - period as f64).abs() <= tolerance).then_some((node.node_id, length))
        });
        if let Some((contig, length)) = already_circle {
            log::debug!(
                "CONCATEMER RESCUE: monomer of {} (period {}) is already assembled as circular contig u{} (~{} bp); skipping",
                rep_id,
                period,
                contig,
                length
            );
            for &i in all_local.iter() {
                reads[i] = empty_read();
            }
            continue;
        }
        let superseded_contigs: Vec<usize> = superseded_nodes
            .iter()
            .map(|node_id| contig_graph.nodes[node_id].node_id)
            .collect();
        let read_ids: Vec<usize> = read_ids.iter().map(|i| local_index[i]).collect();
        let twin_reads = &mut reads;

        // No read longer than one monomer may enter the local assembly, or it would contain the
        // trimmed reads again. A longer read is trimmed to one period if it repeats itself at
        // that period (a concatemer, including ones too short or too noisy to be detected on
        // their own); otherwise it is something else (e.g. a chimera) and only counts towards
        // coverage.
        let max_untrimmed = (1.0 + MONOMER_LENGTH_TOLERANCE) * period as f64;
        let mut assembly_ids: Vec<usize> = vec![];
        let mut coverage_only: Vec<usize> = vec![];
        for &i in read_ids.iter() {
            let length = twin_reads[i].base_length;
            if length as f64 <= max_untrimmed {
                assembly_ids.push(i);
                continue;
            }
            let own_period = calls.get(&global_index[i]).map(|call| call.period).filter(|&own| {
                (own as f64 - period as f64).abs() <= MONOMER_LENGTH_TOLERANCE * period as f64
            });
            let trim_period = match own_period {
                Some(own) => Some(own),
                None => supports_period(&twin_reads[i].minimizers_vec_strand(), period)
                    .then_some(period),
            };
            match trim_period {
                Some(trim_period) => {
                    let window = ConcatemerCall {
                        period: trim_period,
                        support: 0,
                        copies: length as f64 / trim_period as f64,
                    };
                    twin_reads[i] = trim_to_monomer(&twin_reads[i], &window);
                    assembly_ids.push(i);
                }
                None => coverage_only.push(i),
            }
        }
        log::debug!(
            "CONCATEMER RESCUE: monomer of {} (period {}): {} reads to assemble, {} over-long reads used for coverage only",
            rep_id,
            period,
            assembly_ids.len(),
            coverage_only.len()
        );
        // Evenly spaced subsample for the assembly itself.
        fn subsample(ids: &[usize], step: usize) -> Vec<usize> {
            ids.iter().copied().step_by(step).collect()
        }
        let step = assembly_ids.len().div_ceil(MAX_ASSEMBLY_READS).max(1);
        let all_assembly_ids = assembly_ids;
        let read_ids = subsample(&all_assembly_ids, step);
        if step > 1 {
            log::debug!(
                "CONCATEMER RESCUE: monomer of {} (period {}): assembling from {} of {} reads",
                rep_id,
                period,
                read_ids.len(),
                all_assembly_ids.len()
            );
        }

        let outer = twin_graph::remove_contained_reads_twin_no_masking(
            Some(read_ids.clone()),
            Some(read_ids.clone()),
            twin_reads,
            temp_dir,
            &format!("concatemer-rescue-{}-cont.txt.gz", monomer),
            args,
        );
        // Coverage of the outer reads comes from the reads of this monomer only; mapping every read
        // of a metagenome for each monomer would dominate the runtime.
        let query_reads: FxHashSet<usize> = read_ids
            .iter()
            .copied()
            .chain(subsample(&coverage_only, step))
            .chain(
                partial_reads[monomer]
                    .iter()
                    .step_by(step)
                    .map(|i| local_index[i]),
            )
            .collect();
        let plans = mapping::map_reads_to_outer_reads_subset(
            &outer,
            twin_reads,
            Some(&query_reads),
            args,
            false,
        );
        let mut outer_with_cov = vec![];
        for plan in plans.iter() {
            if let Some(cov_stats) = plan.coverage_stats.first() {
                let read = &mut twin_reads[plan.read_index];
                read.min_depth_multi = Some(cov_stats.min_depth_multi);
                read.median_depth = Some(cov_stats.median_depth);
                read.snpmer_id_threshold = Some(cov_stats.snpmer_id_threshold);
                read.outer = true;
                outer_with_cov.push(plan.read_index);
            }
        }
        outer_with_cov.sort_unstable();
        if outer_with_cov.len() >= 100 {
            log::debug!(
                "CONCATEMER RESCUE: monomer of {} has {} outer reads; two-cycle retrieval skips components of 100 or more reads",
                rep_id,
                outer_with_cov.len()
            );
        }

        let overlaps =
            twin_graph::get_overlaps_outer_reads_twin(twin_reads, &outer_with_cov, args, None, None);
        let (mut local_graph, _) =
            UnitigGraph::from_overlaps(twin_reads, overlaps, Some(&outer_with_cov), None, args);
        small_genomes::two_cycle_retrieval(&mut local_graph, twin_reads, args, temp_dir);

        // Accept a single circle of one monomer length.
        let mut seq_config = GetSequenceInfoConfig::default();
        seq_config.dna_seq_info = true;
        seq_config.blunted = true;
        local_graph.get_sequence_info(twin_reads, &seq_config);
        // Twice the tolerance here: the length of an unpolished circle of two short reads is only
        // approximate. The polished circle is held to the tolerance itself in step 10.5.
        let min_length = (1.0 - 2.0 * MONOMER_LENGTH_TOLERANCE) * period as f64;
        let max_length = (1.0 + 2.0 * MONOMER_LENGTH_TOLERANCE) * period as f64;
        for (id, node) in local_graph.nodes.iter() {
            log::debug!(
                "CONCATEMER RESCUE: candidate {} for monomer of {}: circular {} (strict {}), length {}, {} reads",
                id,
                rep_id,
                node.has_circular_walk(),
                node.is_circular_strict(),
                node.cut_length(),
                node.read_indices_ori.len()
            );
        }
        let best = local_graph
            .nodes
            .iter()
            .filter(|(_, node)| {
                let length = node.cut_length() as f64;
                // Judged before the other nodes are removed: removing them strips the branches
                // off a branched loop and would make it look like a clean circle.
                let circular = node.is_circular_strict()
                    || (args.concatemer_allow_possibly_circular && node.has_circular_walk());
                circular && length >= min_length && length <= max_length
            })
            // Prefer a circle within the tolerance itself (the polished circle has to be), then
            // the one built from the most reads, then the one closest to the monomer length.
            .max_by_key(|(&id, node)| {
                let off = (node.cut_length() as f64 - period as f64).abs();
                (
                    off <= MONOMER_LENGTH_TOLERANCE * period as f64,
                    node.read_indices_ori.len(),
                    std::cmp::Reverse(off as usize),
                    std::cmp::Reverse(id),
                )
            })
            .map(|(&id, _)| id);
        let rejected: Vec<_> = local_graph
            .nodes
            .keys()
            .copied()
            .filter(|id| Some(*id) != best)
            .collect();
        local_graph.remove_nodes(&rejected, false);

        if local_graph.nodes.is_empty() {
            log::debug!(
                "CONCATEMER RESCUE: no circular contig of monomer length from {} reads for monomer of {} (period {})",
                read_ids.len(),
                rep_id,
                period
            );
            for &i in all_local.iter() {
                twin_reads[i] = empty_read();
            }
            continue;
        }
        // Only the reads fit for assembly (all of them, not just the subsample) go on to polishing.
        let kept: FxHashSet<usize> = all_assembly_ids.iter().copied().collect();
        for &i in all_local.iter().filter(|i| !kept.contains(i)) {
            twin_reads[i] = empty_read();
        }

        log::info!(
            "Concatemer rescue: recovered {} circular contig(s) for the ~{} bp monomer of read {} from {} reads ({} outer).",
            local_graph.nodes.len(),
            period,
            rep_id,
            all_assembly_ids.len(),
            outer_with_cov.len()
        );
        let circle = local_graph.nodes.values().next().unwrap();
        rescued.push(RescuedMonomer {
            contig: circle.node_id,
            period,
            superseded_contigs,
        });
        match rescue_graph.as_mut() {
            Some(graph) => graph.concatenate(local_graph),
            None => rescue_graph = Some(local_graph),
        }
    }
    let mut graph = rescue_graph?;
    let mut seq_config = GetSequenceInfoConfig::default();
    seq_config.dna_seq_info = true;
    seq_config.blunted = false;
    graph.get_sequence_info(&reads, &seq_config);
    Some(ConcatemerRescue {
        graph,
        reads,
        global_index,
        rescued,
    })
}

/// Map the rescue's own reads to the rescued circles, polish them, and merge them into the
/// polished contigs of the normal assembly (written before, untouched by the rescue). Contigs
/// that a surviving circle replaces are dropped from that file. Returns the names of the circles
/// added (`u<number>ctg`).
pub fn polish_rescued_concatemers(
    rescue: ConcatemerRescue,
    kmer_info: &KmerGlobalInfo,
    num_reads: usize,
    args: &Cli,
) -> Vec<String> {
    use std::io::{BufRead, BufReader, BufWriter, Write};

    let ConcatemerRescue {
        mut graph,
        reads,
        global_index,
        rescued,
    } = rescue;

    let rescue_dir = Path::new(&args.output_dir).join("concatemer_rescue");
    std::fs::create_dir_all(&rescue_dir).expect("Could not create directory for concatemer rescue");
    let mut rescue_args = args.clone();
    rescue_args.output_dir = rescue_dir.to_str().unwrap().to_string();

    mapping::map_reads_to_unitigs(&mut graph, kmer_info, &reads, &rescue_dir, &rescue_args);
    // Depth of a rescued circle: the median depth of its own reads mapped to it. The depth
    // carried over from the local assembly is measured on linear outer reads and is too low
    // near their ends, which on a small circle is most of the sequence.
    let margins: FxHashMap<NodeIndex, usize> = graph
        .nodes
        .iter()
        .map(|(&id, node)| {
            let overlap = node
                .get_circular_edge()
                .and_then(|edge| graph.edges[edge].as_ref())
                .map_or(0, |edge| edge.overlap.overlap_len_bases);
            (id, overlap / 2)
        })
        .collect();
    for (id, node) in graph.nodes.iter_mut() {
        if let Some(depth) = median_mapped_depth(node, margins[id]) {
            node.min_read_depth_multi = Some([depth; ID_THRESHOLD_ITERS]);
            node.median_read_depth = Some(depth);
        }
    }
    map_processing::filter_low_coverage_unitigs(&mut graph, &rescue_dir, &rescue_args);
    polishing_mod::polish_assembly(graph, reads, &rescue_args);

    // A polished contig is named after the index of its first read: "u<index>ctg_...".
    fn contig_number(header: &str) -> Option<usize> {
        let digits: String = header
            .strip_prefix(">u")?
            .chars()
            .take_while(|c| c.is_ascii_digit())
            .collect();
        digits.parse().ok()
    }
    let read_fasta = |path: &Path| -> Vec<(String, String)> {
        let mut records: Vec<(String, String)> = vec![];
        for line in BufReader::new(File::open(path).unwrap()).lines() {
            let line = line.unwrap();
            if line.starts_with('>') {
                records.push((line, String::new()));
            } else if let Some(record) = records.last_mut() {
                record.1.push_str(line.trim_end());
            }
        }
        records
    };

    let polished_rescue = read_fasta(&rescue_dir.join(POLISHED_CONTIGS_NAME));
    let by_contig: FxHashMap<usize, &RescuedMonomer> =
        rescued.iter().map(|monomer| (monomer.contig, monomer)).collect();
    // Replaced contig -> period of the monomer whose circle replaces it.
    let mut superseded: FxHashMap<usize, usize> = FxHashMap::default();
    let mut to_add: Vec<(usize, &String, &String)> = vec![];
    let mut added: Vec<String> = vec![];
    for (header, seq) in polished_rescue.iter() {
        let Some(monomer) = contig_number(header).and_then(|contig| by_contig.get(&contig)) else {
            continue;
        };
        // The polished circle must still be one monomer long, and a confident circle by the
        // assembler's own criteria (which include a minimum depth), unless the user also
        // accepts the less confident "circular-possibly" ones.
        let deviation = (seq.len() as f64 - monomer.period as f64).abs();
        let circular = header.contains(CIRC_STRICT_STRING)
            || (args.concatemer_allow_possibly_circular && header.contains("circular-possibly"));
        if deviation > MONOMER_LENGTH_TOLERANCE * monomer.period as f64 || !circular {
            log::info!(
                "Concatemer rescue: discarding {} for the ~{} bp monomer (not a confident circle of monomer length).",
                header.trim_start_matches('>'),
                monomer.period
            );
            continue;
        }
        for &contig in monomer.superseded_contigs.iter() {
            superseded.insert(contig, monomer.period);
        }
        to_add.push((global_index[monomer.contig], header, seq));
    }
    if !to_add.is_empty() {
        let main_path = Path::new(&args.output_dir).join(POLISHED_CONTIGS_NAME);
        let main_records = read_fasta(&main_path);
        let merged_path = rescue_dir.join("merged.fa");
        {
            let mut writer = BufWriter::new(File::create(&merged_path).unwrap());
            let mut used: FxHashSet<usize> = FxHashSet::default();
            for (header, seq) in main_records.iter() {
                let number = contig_number(header);
                if let Some(period) = number.and_then(|number| superseded.get(&number)) {
                    log::info!(
                        "Concatemer rescue: contig {} is replaced by the rescued circle of the ~{} bp monomer.",
                        header.trim_start_matches('>'),
                        period
                    );
                    continue;
                }
                used.extend(number);
                writeln!(writer, "{}\n{}", header, seq).unwrap();
            }
            let mut spare = num_reads;
            for (global, header, seq) in to_add.iter() {
                // Same naming as every other contig; avoid a clash with an existing contig that
                // starts with the same read.
                let mut number = *global;
                while !used.insert(number) {
                    number = spare;
                    spare += 1;
                }
                let rest = header[2..].trim_start_matches(|c: char| c.is_ascii_digit());
                log::info!("Concatemer rescue: adding circle u{}{}", number, rest);
                added.push(format!("u{}ctg", number));
                writeln!(writer, ">u{}{}\n{}", number, rest, seq).unwrap();
            }
        }
        std::fs::rename(&merged_path, &main_path).expect("Could not replace polished contigs");
    }
    if args.clean_dir {
        let _ = std::fs::remove_dir_all(&rescue_dir);
    }
    added
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 20
    }

    /// Minimizers every ~`spacing` bp over `monomer_len`, tiled `copies` times, truncated to `len`.
    fn tandem(monomer_len: u32, len: u32, spacing: u32, seed: u64) -> Vec<(u32, FlagKmer48)> {
        let mut state = seed;
        let monomer: Vec<(u32, FlagKmer48)> = (0..monomer_len / spacing)
            .map(|i| {
                let kmer = Kmer48::from_u64(lcg(&mut state) & ((1 << 40) - 1));
                (i * spacing, FlagKmer48::new(kmer, false))
            })
            .collect();
        let mut out = vec![];
        let mut offset = 0;
        while offset < len {
            for &(p, kmer) in monomer.iter() {
                if offset + p < len {
                    out.push((offset + p, kmer));
                }
            }
            offset += monomer_len;
        }
        out
    }

    #[test]
    fn known_period_accepts_slightly_more_than_one_copy() {
        // 1.2 copies of a 2 kb monomer: too little self-overlap for `detect_period`, but
        // enough to trim a read already recruited to a monomer of that period.
        let minis = tandem(2_000, 2_400, 20, 3);
        assert!(detect_period(&minis, 2_400).is_none());
        assert!(supports_period(&minis, 2_000));
        assert!(!supports_period(&minis, 3_000));
    }

    #[test]
    fn known_period_rejects_single_copy() {
        let minis = tandem(10_000, 9_000, 20, 4);
        assert!(!supports_period(&minis, 5_000));
    }

    #[test]
    fn detects_four_copies() {
        let minis = tandem(10_300, 41_200, 50, 1);
        let call = detect_period(&minis, 41_200).unwrap();
        assert_eq!(call.period, 10_300);
    }

    #[test]
    fn detects_one_and_a_half_copies() {
        let minis = tandem(10_300, 15_450, 50, 2);
        let call = detect_period(&minis, 15_450).unwrap();
        assert_eq!(call.period, 10_300);
    }

    #[test]
    fn ignores_single_copy() {
        let minis = tandem(10_300, 10_300, 50, 3);
        assert!(detect_period(&minis, 10_300).is_none());
    }

    #[test]
    fn ignores_short_terminal_repeat() {
        // 1.1 copies: looks like a read starting and ending in two copies of an IS element.
        let minis = tandem(10_300, 11_330, 50, 4);
        assert!(detect_period(&minis, 11_330).is_none());
    }

    #[test]
    fn ignores_internal_tandem_with_unique_flanks() {
        // 20 kb unique flank, then 2 copies of a 5 kb monomer, then 20 kb unique flank.
        let mut minis = tandem(20_000, 20_000, 50, 5);
        minis.extend(
            tandem(5_000, 10_000, 50, 6)
                .into_iter()
                .map(|(p, k)| (p + 20_000, k)),
        );
        minis.extend(
            tandem(20_000, 20_000, 50, 7)
                .into_iter()
                .map(|(p, k)| (p + 30_000, k)),
        );
        assert!(detect_period(&minis, 50_000).is_none());
    }
}

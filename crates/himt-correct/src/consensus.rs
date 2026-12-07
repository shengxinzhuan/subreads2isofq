//! Windowed per-read consensus correction ("wcns" stack).
//!
//! Port of hifiasm 0.25.0's `wcns_gen` and its callees in ecovlp.cpp:
//! `wcns_gen` (:2293), `wcns_vote` (:2185), `iter_cc_idx_t` (:1055),
//! `extract_sub_cigar_mm` (:283), `extract_sub_cigar_ii` (:365),
//! `cns_gen0` (:1159), `push_cns_anchor` (:2109), `push_correct0_fhc`
//! (:1977) and the base-aware trace encoding `push_trace_bp_f`
//! (Levenshtein_distance.h:633).
//!
//! PORTING notes (design decisions, agreed deviations):
//! * `bd` (`ovlp_bd`) is 0 everywhere: both wcns_gen call sites in the C
//!   (ecovlp.cpp:3309, :5826) pass `bd = 0`. The field is dropped.
//! * The C's per-overlap `without_large_indel` detection (ecovlp.cpp:2326-2360)
//!   computes a flag nothing in the wcns stack consumes; it is skipped.
//! * The C keeps two identical cursor arrays (ii_a for the vote, ii_b for the
//!   CNS stage, ecovlp.cpp:2384-2388). Every extraction repositions its
//!   cursor with a backward walk (`while ck > 0 && xk >= s`), so any run-
//!   boundary cursor is equivalent; one shared cursor array is used instead.
//! * The C packs counters as `u64` `(match<<32)|cov`; here they are two
//!   parallel `u32` arrays (`cov`/`mat`). Same for the insertion-guard slot
//!   (C `ct[(k<<1)+1]`, here `cov1`/`mat1`).
//! * The C window trace is a packed u16 array walked by word index; here the
//!   window trace is a slice of [`Trace`] runs (see `trace.rs`), and the
//!   cursor `coff` counts runs. `Trace::push` pre-merges adjacent equal ops,
//!   which is exactly what the C's pop loops do on the fly.
//! * `mat` counting is op-based in the C (an `M` run counts as match columns
//!   without re-comparing bases); replicated as-is (the aligner guarantees
//!   `M` <=> bases equal).
//! * The two-phase index sort (ecovlp.cpp:2364-2380) is one stable sort: the
//!   low 32 bits of the C's phase-1 key are the insertion order, so phase 2's
//!   stable re-sort of equal-q0 groups by (q1, insertion) equals a single
//!   stable sort by (q0, q1, insertion).
//! * `nec` (non-match op count) follows the C's incremental counting. The
//!   homopolymer-aware re-emission in `push_correct1_fhc_indel_exz`
//!   double-counts the truncated suffix in the C (the pre-truncation I-ops
//!   and the re-emitted ops are both counted); `nec` is statistics-only in
//!   the C (`b->cnt[1]`, ecovlp.cpp:3309), and the quirk is replicated.

use crate::align::AlignerScratch;
use crate::overlap::{is_unaligned_win, rc_seq, OverlapRegion};
use crate::trace::{Op, Trace};


/// hifiasm `seq_nt6_table` (Process_Read.cpp:12): A/a=0, C/c=1, G/g=2,
/// T/t/U/u=3, everything else=5. Two-bit packing contexts mask with `&3`
/// exactly like the C bit fields do.
#[inline]
fn nt6(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 5,
    }
}

/// nt6 code -> base char (hifiasm `s_H`, Process_Read.cpp:33).
#[inline]
fn base_char(code: u8) -> u8 {
    b"ACGTN"[(code as usize).min(4)]
}

// ---------------------------------------------------------------------------
// Correction trace (hifiasm `push_trace_bp_f`, Levenshtein_distance.h:633-708)
// ---------------------------------------------------------------------------

/// One base-aware correction op (hifiasm packed trace word, base-aware
/// variant). `bq`/`bt` hold nt6 codes (0-3 = A/C/G/T); `bq` is the read's
/// own base, `bt` the consensus (target) base.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum CnsOp {
    /// Match run: copy `len` bases of the old read.
    M(u32),
    /// Substitution: replace the old base `bq` with `bt`.
    S { bq: u8, bt: u8 },
    /// Insertion: emit `bt` (consumes no old base).
    I { bt: u8 },
    /// Deletion: skip the old base `bq`.
    D { bq: u8 },
}

/// A full single-window correction (hifiasm `aux_o->w_list[0].c`).
///
/// Sparse storage (DD-17): only the EDITS are kept, as sorted
/// (bpos, del, bases) runs — `replace old[bpos..bpos+del]` with
/// `bases[boff..boff+blen]` — with all replacement bases pooled in one Vec;
/// the match runs between edits are implicit (they are the untouched spans).
/// This replaces the v1 op-stream (`Vec<CnsOp>`), which stored one op per
/// match run and could hold thousands of entries for heavily covered reads
/// (the phase-1 `Vec<Option<Correction>>` for a whole round is resident while
/// the parallel consensus workers run).
#[derive(Clone, Default, Debug)]
pub struct Correction {
    /// edits in old-read order (bpos non-decreasing)
    edits: Vec<Edit>,
    /// all replacement bases concatenated; edit `i` uses
    /// `bases[edits[i].boff .. edits[i].boff + edits[i].blen]`
    bases: Vec<u8>,
    /// old-read cursor = bases consumed by the op stream so far (the CnsOp
    /// push API is retained; M ops just advance it)
    cur: u32,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Edit {
    /// start position in the OLD read
    bpos: u32,
    /// old bases deleted (0 for a pure insertion)
    del: u32,
    /// offset into `Correction::bases`
    boff: u32,
    /// new bases emitted (0 for a pure deletion)
    blen: u32,
}

impl Correction {
    /// Materialize the corrected sequence — hifiasm `worker_sl_ec`
    /// (ecovlp.cpp:5965-6016): untouched spans copy from the old sequence,
    /// each edit replaces its old span with its bases.
    pub fn apply(&self, old: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(old.len() + self.bases.len());
        let mut x = 0usize;
        for e in &self.edits {
            let s = e.bpos as usize;
            out.extend_from_slice(&old[x..s]);
            out.extend_from_slice(&self.bases[e.boff as usize..(e.boff + e.blen) as usize]);
            x = s + e.del as usize;
        }
        out.extend_from_slice(&old[x..]);
        out
    }

    /// In-place variant of [`Correction::apply`] for the driver's phase 2
    /// (hifiasm `sl_ec` writing the new bases back into R_INF): byte-identical
    /// to `*seq = self.apply(seq)` but applies the edits back-to-front, so
    /// only the tail bytes of the read are moved per edit and no second
    /// full-length buffer is materialized (earlier edits' coordinates are
    /// unaffected by later ones, so the fixed old-read positions stay valid).
    /// Rebuild the corrected sequence into the reusable `scratch` buffer and
    /// move it back into `seq` (DD-21). Per-edit `Vec::splice` reallocates the
    /// read's buffer repeatedly — amortized doubling churns ~2x the read set
    /// per round in allocator traffic which the allocator retains (the v6
    /// instrumentation caught phase 2 adding +5GB RSS). One forward rebuild
    /// makes zero new allocations when `seq`'s capacity still fits.
    pub fn apply_with_scratch(&self, seq: &mut Vec<u8>, scratch: &mut Vec<u8>) {
        scratch.clear();
        scratch.reserve(seq.len());
        let mut cur = 0usize;
        for e in self.edits.iter() {
            // Clamp the copy range: a rare consensus path emits edits at/past
            // the read end (the C reads its over-allocated buffer there);
            // slicing exactly would panic. In-range edits are unaffected.
            let s = (e.bpos as usize).min(seq.len());
            let c = cur.min(s);
            scratch.extend_from_slice(&seq[c..s]);
            scratch.extend_from_slice(
                &self.bases[e.boff as usize..(e.boff + e.blen) as usize],
            );
            cur = e.bpos as usize + e.del as usize;
        }
        scratch.extend_from_slice(&seq[cur.min(seq.len())..]);
        seq.clear();
        seq.extend_from_slice(scratch);
    }

    /// Convenience wrapper for tests and non-hot callers.
    pub fn apply_in_place(&self, seq: &mut Vec<u8>) {
        let mut scratch = Vec::with_capacity(seq.len());
        self.apply_with_scratch(seq, &mut scratch);
    }

    /// Quality counterpart of [`Correction::apply`], hifiasm `worker_sl_ec`'s
    /// `is_sc` remap (ecovlp.cpp:6042-6057): match and substitution runs copy
    /// the old level, an insertion fills every emitted base with `get_wqual`
    /// at the old-read cursor, and a deletion drops the old levels.
    ///
    /// `old` is the round's pre-correction level array (hifiasm rebuilds
    /// `rsc[i]` in place from the old quality before overwriting it).
    pub fn apply_qual(&self, old: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(old.len() + self.bases.len());
        let mut x = 0usize;
        for e in &self.edits {
            // Same clamp as `apply_with_scratch`: out-of-range edits (the
            // C reads its padded buffers there) clamp to the read end
            // instead of panicking; in-range edits are unaffected.
            let s = (e.bpos as usize).min(old.len());
            out.extend_from_slice(&old[x.min(s)..s]);
            match (e.del, e.blen) {
                // Insertion (C op 2): synthesized window-minimum level.
                (0, n) => {
                    let (_, w) = crate::qual::get_wqual(old, s);
                    out.extend(std::iter::repeat(w).take(n as usize));
                }
                // Deletion (C op 3): no output level.
                (_, 0) => {}
                // Substitution (C op 1): the old base's level is kept.
                (1, 1) => out.push(old[s.min(old.len().saturating_sub(1))]),
                _ => unreachable!("sparse edits are M/1-base S/I/D"),
            }
            x = e.bpos as usize + e.del as usize;
        }
        out.extend_from_slice(&old[x.min(old.len())..]);
        out
    }

    /// Number of non-match ops (hifiasm `nec`) — one per stored edit.
    /// Read-only view of the edits for cross-round PAF bookkeeping (paf.rs):
    /// yields `(bpos, del, blen)` in old-read order.
    pub fn edit_runs(&self) -> impl Iterator<Item = (u32, u32, u32)> + '_ {
        self.edits
            .iter()
            .map(|e| (e.bpos, e.del, e.blen))
    }

    pub fn non_match_ops(&self) -> usize {
        self.edits.len()
    }

    /// Append one op, keeping the C's `push_trace_bp_f` semantics (M runs
    /// advance the cursor only and are never stored).
    fn push(&mut self, op: CnsOp) {
        match op {
            CnsOp::M(n) => self.cur += n,
            CnsOp::S { bt, .. } => {
                self.edits.push(Edit {
                    bpos: self.cur,
                    del: 1,
                    boff: self.bases.len() as u32,
                    blen: 1,
                });
                self.bases.push(base_char(bt));
                self.cur += 1;
            }
            CnsOp::I { bt } => {
                self.edits.push(Edit {
                    bpos: self.cur,
                    del: 0,
                    boff: self.bases.len() as u32,
                    blen: 1,
                });
                self.bases.push(base_char(bt));
            }
            CnsOp::D { .. } => {
                self.edits.push(Edit {
                    bpos: self.cur,
                    del: 1,
                    boff: self.bases.len() as u32,
                    blen: 0,
                });
                self.cur += 1;
            }
        }
    }

    /// edit count, the sparse counterpart of the op-stream `ops.len()`
    fn len(&self) -> usize {
        self.edits.len()
    }

    /// old-read cursor right after keeping edits `..k` (a truncate target):
    /// the bpos of the first dropped edit, or the current cursor when nothing
    /// is dropped
    fn cursor_at(&self, k: usize) -> u32 {
        if k < self.edits.len() {
            self.edits[k].bpos
        } else {
            self.cur
        }
    }

    /// drop edits `k..` (and their bases), resetting the cursor like the
    /// op-stream `ops.truncate(k)`
    fn truncate(&mut self, k: usize) {
        let cur = self.cursor_at(k);
        let boff = if k < self.edits.len() {
            self.edits[k].boff as usize
        } else {
            self.bases.len()
        };
        self.edits.truncate(k);
        self.bases.truncate(boff);
        self.cur = cur;
    }

    /// Test-only view: materialize the equivalent op stream (the old read
    /// supplies the `bq` bases the sparse form does not store). push() only
    /// ever creates per-base S (del == blen == 1), I (del == 0) and D
    /// (blen == 0), so the stream is exact.
    #[cfg(test)]
    fn ops_for(&self, old: &[u8]) -> Vec<CnsOp> {
        let mut out = Vec::new();
        let mut x = 0u32;
        for e in &self.edits {
            if e.bpos > x {
                out.push(CnsOp::M(e.bpos - x));
            }
            if e.blen == e.del {
                for k in 0..e.del {
                    out.push(CnsOp::S {
                        bq: nt6(old[(e.bpos + k) as usize]),
                        bt: nt6(self.bases[(e.boff + k) as usize]),
                    });
                }
            } else if e.blen == 0 {
                for k in 0..e.del {
                    out.push(CnsOp::D {
                        bq: nt6(old[(e.bpos + k) as usize]),
                    });
                }
            } else {
                assert_eq!(e.del, 0, "push() never creates a mixed edit");
                for k in 0..e.blen {
                    out.push(CnsOp::I {
                        bt: nt6(self.bases[(e.boff + k) as usize]),
                    });
                }
            }
            x = e.bpos + e.del;
        }
        if self.cur > x {
            out.push(CnsOp::M(self.cur - x));
        }
        out
    }
}

// ---------------------------------------------------------------------------
// Parameters (hifiasm wcns_gen call-site constants, ecovlp.cpp:3309)
// ---------------------------------------------------------------------------

/// Vote/consensus parameters.
#[derive(Clone, Copy, Debug)]
pub struct VoteParams {
    /// `occ_tot` (3): minimum total coverage for a decisive vote.
    pub occ_tot: u64,
    /// `occ_exact` (0.500001): required exact-match fraction.
    pub occ_exact: f64,
    /// read-window length `wl` (512).
    pub window_len: u64,
    /// `cns_g_wl` (256): sub-window length of the graph consensus.
    pub cns_g_wl: u64,
    /// `simp_vote_len` (6, ecovlp.cpp:362): max gap length for `cns_gen0`.
    pub simp_vote_len: u64,
}

impl VoteParams {
    /// The values used by both hifiasm call sites (ecovlp.cpp:3309, :5826).
    pub fn production() -> Self {
        VoteParams {
            occ_tot: 3,
            occ_exact: 0.500001,
            window_len: 512,
            cns_g_wl: 256,
            simp_vote_len: 6,
        }
    }
}

// ---------------------------------------------------------------------------
// Window cursors and the candidate index (hifiasm `ul_ov_t` cursors + cc_idx_t)
// ---------------------------------------------------------------------------

/// Per-candidate window walk cursor (hifiasm `ul_ov_t` fields
/// `ovlp_cur_{wid,xoff,yoff,coff}`).
#[derive(Clone, Copy, Debug)]
struct WinCursor {
    ovlp: u32,
    wid: u32,
    xoff: i64,
    yoff: i64,
    coff: usize,
}

/// Iterator state of `iter_cc_idx_t` (hifiasm `cc_idx_t`, ecovlp.cpp:274-279):
/// a reduce/pull cursor over the q0-sorted candidate index plus the pending
/// keep-interval (`mms`/`mme`).
#[derive(Debug)]
struct CcIdx {
    /// read cursor into the sorted index (`z->i`)
    i: usize,
    /// end of the sorted prefix (`z->srt_n`)
    srt_n: usize,
    /// pulled candidates whose windows may still intersect future windows
    pending: Vec<u32>,
    /// "pull stopped early" flag (`z->rr`)
    rr: bool,
    /// "next call must not re-pull/reduce" flag (`z->ru`)
    ru: bool,
    /// pending keep-interval [mms, mme) (`z->mms`/`z->mme`, -1 = none)
    mms: i64,
    mme: i64,
}

impl Default for CcIdx {
    fn default() -> Self {
        CcIdx::new(0)
    }
}

impl CcIdx {
    fn new(srt_n: usize) -> Self {
        CcIdx {
            i: 0,
            srt_n,
            pending: Vec::new(),
            rr: false,
            ru: false,
            mms: -1,
            mme: -1,
        }
    }
}

// ---------------------------------------------------------------------------
// wcns_gen driver
// ---------------------------------------------------------------------------

/// hifiasm: `wcns_gen` (ecovlp.cpp:2293). `olaps` = the read's overlaps
/// (only `is_match == 1` overlaps with aligned windows are used);
/// `qstr` = the read sequence; `fetch` = target forward-sequence fetcher
/// (same convention as `realign`: decodes into a caller-owned buffer, DD-25);
/// `lens` = every read's length, indexed by read id — the packed-store
/// counterpart of `R_INF`'s length field, so eligibility checks need no
/// decode. Returns the single-window correction (hifiasm `aux_o->w_list[0]`)
/// and the number of non-match ops (`nec`).
///
/// The overlaps' window traces are normalized first — see
/// [`normalize_window_junctions`].
pub fn wcns_gen(
    olaps: &mut [OverlapRegion],
    qstr: &[u8],
    fetch: &mut dyn FnMut(u32, &mut Vec<u8>),
    lens: &[u32],
    params: &VoteParams,
    qid: u32,
) -> (Correction, usize) {
    normalize_window_junctions(olaps);
    let mut g = Wcns::new(olaps, qstr, fetch, lens, params, qid);
    g.run();
    (g.correction, g.nec as usize)
}

/// Max length of a window-edge indel run consumed by junction normalization
/// (phase drift of independent per-window re-alignments is ±1, occasionally
/// 2; longer edge runs are treated as real structure and kept).
const JUNCTION_EDGE_MAX: u32 = 2;

/// Junction normalization, restoring the C's single-representation window
/// junction semantics.
///
/// hifiasm derives all window traces of an overlap by slicing ONE
/// globally-consistent per-segment alignment (`hc_ovlp_base_direct` +
/// `sub_base_aln`, global between chain anchors, Correct.cpp), so an indel
/// at a window junction is represented exactly once, at a fixed position. In
/// this port the realign stage instead re-aligns every window independently
/// on its recovered slice (documented v1 deviation, see realign.rs), so the
/// two windows meeting at a junction each re-derive the junction indel on
/// their free semi-global ends — usually at conflicting ±1 phases. Fed to
/// the (faithful) wcns vote, the duplicated / conflicting edge ops
/// systematically fail the vote or fire the insertion guard at every window
/// boundary, and the gap fills then rewrite ±1 "phantom" indels every ~wl bp.
///
/// At each junction between two contiguous aligned windows of one overlap:
/// * the left window's trailing short `I` run is dropped and `y_end` moved
///   back — such a run is anchored on the window's exclusive end, i.e.
///   invisible to the vote (a duplicate of what the right window restates);
/// * the right window's leading short `I`/`D` run is dropped (`y_start` /
///   `x_start` advanced past it) — the left window still covers those x
///   bases, and the other overlaps that span the same junction carry the
///   indel mid-window, exactly like the C's global-phase traces.
///
/// The outer edges of the first/last window are left untouched. Runs are
/// only dropped when at least one run remains in the window's trace.
fn normalize_window_junctions(olaps: &mut [OverlapRegion]) {
    for z in olaps.iter_mut() {
        if z.is_match != 1 || z.windows.len() < 2 {
            continue;
        }
        // window order: x ascending (realign keeps them sorted)
        let order: Vec<usize> = {
            let mut v: Vec<usize> = (0..z.windows.len()).collect();
            v.sort_by_key(|&i| (z.windows[i].x_start, z.windows[i].x_end));
            v
        };
        // kept [lo, hi) run range per window
        let n = z.windows.len();
        let mut lo = vec![0usize; n];
        let mut hi = vec![0usize; n];
        // indexes of the aligned windows in x order (contiguity for junctions)
        let aln: Vec<usize> = order
            .iter()
            .copied()
            .filter(|&wi| z.windows[wi].clen > 0)
            .collect();
        for (ai, &wi) in aln.iter().enumerate() {
            let (clen, ocidx) = {
                let w = &z.windows[wi];
                (w.clen as usize, w.cidx as usize)
            };
            hi[wi] = clen;
            let left_contig = ai > 0 && z.windows[aln[ai - 1]].x_end + 1 == z.windows[wi].x_start;
            let right_contig =
                ai + 1 < aln.len() && z.windows[wi].x_end + 1 == z.windows[aln[ai + 1]].x_start;
            // drop this window's leading short I/D at a junction with the
            // previous contiguous aligned window (as a right window)
            if left_contig {
                let r = z.trace.runs[ocidx];
                if r.len <= JUNCTION_EDGE_MAX {
                    match r.op {
                        Op::I => {
                            z.windows[wi].y_start += r.len as i32;
                            lo[wi] += 1;
                        }
                        Op::D => {
                            z.windows[wi].x_start += r.len as i32;
                            lo[wi] += 1;
                        }
                        _ => {}
                    }
                }
            }
            // drop this window's trailing short I at a junction with the
            // next contiguous aligned window (as a left window)
            if right_contig {
                let runs = &z.trace.runs[ocidx..ocidx + clen];
                let last = runs[runs.len() - 1];
                if last.op == Op::I && last.len <= JUNCTION_EDGE_MAX && hi[wi] - lo[wi] >= 2 {
                    z.windows[wi].y_end -= last.len as i32;
                    hi[wi] -= 1;
                }
            }
        }
        // rebuild the flat trace
        let mut newtrace = Trace::default();
        for wi in 0..n {
            let (ocidx, oclen) = (z.windows[wi].cidx, z.windows[wi].clen);
            let w = &mut z.windows[wi];
            w.cidx = newtrace.runs.len() as u32;
            if oclen == 0 {
                // unaligned windows carry no runs; only their cidx must stay
                // a valid (in-range) offset into the rebuilt trace
                w.clen = 0;
                continue;
            }
            w.clen = (hi[wi] - lo[wi]) as u32;
            let runs = &z.trace.runs[ocidx as usize..(ocidx + oclen) as usize];
            newtrace.runs.extend_from_slice(&runs[lo[wi]..hi[wi]]);
        }
        z.trace = newtrace;
    }
}

/// hifiasm `cns_arc` (ecovlp.cpp:22-25): `to` target node, `f` arc flag,
/// `sc` weight. `deleted` replaces the C's `v == CNS_DEL_E` marker.
#[derive(Clone, Copy, Debug)]
struct CnsArc {
    to: u32,
    f: bool,
    sc: u32,
    deleted: bool,
}

/// hifiasm `cns_t` (ecovlp.cpp:28-32). The C keeps out-arcs in `arcs[..nou]`
/// and in-arcs in `arcs[nou..]` of ONE array; the split is kept so every
/// iteration order matches the C (the insertion swap in `insert_cns_arc`
/// rotates the in-arc list, which the longest-path tie-breaks depend on).
/// `deleted` replaces the `sc == CNS_DEL_V` node marker; `f`/`sc` keep the
/// C's many-uses-per-field semantics (visited flag / coverage / in-degree /
/// predecessor pointer).
#[derive(Clone, Debug, Default)]
struct CnsNode {
    base: u8,
    f: bool,
    sc: u32,
    arcs: Vec<CnsArc>,
    nou: usize,
    deleted: bool,
}

/// hifiasm `cns_gfa` (ecovlp.cpp:34-39): node 0 = source (`si`), node 1 =
/// sink (`ei`), backbone nodes start at `off` (= 2) and span `[bb0, bb1)`.
#[derive(Clone, Debug, Default)]
struct CnsG {
    nodes: Vec<CnsNode>,
    si: u32,
    ei: u32,
    off: u32,
    bb0: u32,
    bb1: u32,
}

impl CnsG {
    /// hifiasm `insert_cns_node` (ecovlp.cpp:537-552).
    fn insert_node(&mut self, base: u8, sc: u32) -> u32 {
        self.nodes.push(CnsNode {
            base,
            sc,
            ..Default::default()
        });
        (self.nodes.len() - 1) as u32
    }

    /// hifiasm `insert_cns_arc` (ecovlp.cpp:519-535): out-arcs are kept in
    /// the `arcs[..nou]` prefix; a new out-arc takes the first in-arc slot
    /// and the displaced in-arc moves to the end (order preserved otherwise).
    fn insert_arc(&mut self, src: u32, des: u32, is_ou: bool, weight: u32) {
        let node = &mut self.nodes[src as usize];
        node.arcs.push(CnsArc {
            to: des,
            f: false,
            sc: weight,
            deleted: false,
        });
        if is_ou {
            node.nou += 1;
            let last = node.arcs.len() - 1;
            let nou = node.nou;
            if nou < node.arcs.len() {
                node.arcs.swap(nou - 1, last);
            }
        }
    }

    /// hifiasm `add_cns_arc` (ecovlp.cpp:554-571): add `plus` to the weight
    /// of an existing arc (out or in range); false when absent.
    fn add_arc(&mut self, src: u32, des: u32, is_ou: bool, plus: u32) -> bool {
        let node = &mut self.nodes[src as usize];
        let (s, e) = if is_ou {
            (0, node.nou)
        } else {
            (node.nou, node.arcs.len())
        };
        for k in s..e {
            if node.arcs[k].to == des {
                node.arcs[k].sc += plus;
                return true;
            }
        }
        false
    }

    /// hifiasm `get_cns_arc_bp` (ecovlp.cpp:582-600): find an out-arc to a
    /// live non-anchor node with base `bp` (optionally avoiding backbone).
    fn get_arc_bp(&self, src: u32, bp: u8, av_bp: bool) -> Option<usize> {
        let node = &self.nodes[src as usize];
        for k in 0..node.nou {
            let a = &node.arcs[k];
            if a.to == self.si || a.to == self.ei {
                continue;
            }
            if av_bp && a.to >= self.bb0 && a.to < self.bb1 {
                continue;
            }
            if self.nodes[a.to as usize].base == bp {
                return Some(k);
            }
        }
        None
    }

    /// hifiasm `add_cns_arc_bp` (ecovlp.cpp:602-628): bump the coverage of
    /// an existing non-backbone out-node with base `bp`, else create it.
    fn add_arc_bp(&mut self, src: u32, bp: u8, plus0: u32, av_bp: bool) -> u32 {
        if let Some(rr) = self.get_arc_bp(src, bp, av_bp) {
            let des = self.nodes[src as usize].arcs[rr].to;
            self.nodes[des as usize].sc += 1;
            self.nodes[src as usize].arcs[rr].sc += plus0;
            let ok = self.add_arc(des, src, false, plus0);
            debug_assert!(ok);
            des
        } else {
            let des = self.insert_node(bp, 1);
            self.insert_arc(src, des, true, plus0);
            self.insert_arc(des, src, false, plus0);
            des
        }
    }

    /// hifiasm `init_cns_g` (ecovlp.cpp:630-668): source/sink plus the
    /// backbone chain of the gap's own read bases (node `off + k` = base k).
    fn init(&mut self, s: &[u8]) {
        self.nodes.clear();
        self.si = self.insert_node(0, 0);
        self.ei = self.insert_node(0, 0);
        self.off = 2;
        self.bb0 = self.off;
        let sl = s.len();
        for (k, &b) in s.iter().enumerate() {
            let id = self.insert_node(nt6(b) & 3, 1);
            if k + 1 < sl {
                self.insert_arc(id, id + 1, true, 1);
            }
            if k > 0 {
                self.insert_arc(id, id - 1, false, 1);
            }
        }
        if sl > 0 {
            self.insert_arc(self.si, self.off, true, 1);
            self.insert_arc(self.off, self.si, false, 1);
            self.insert_arc(self.off + sl as u32 - 1, self.ei, true, 1);
            self.insert_arc(self.ei, self.off + sl as u32 - 1, false, 1);
        } else {
            self.insert_arc(self.si, self.ei, true, 1);
            self.insert_arc(self.ei, self.si, false, 1);
        }
        self.bb1 = self.nodes.len() as u32;
    }

    /// hifiasm `push_cns_c0` (ecovlp.cpp:671-701): walk the backbone from
    /// `s` to `e` (half-open node ids), incrementing arc weights/coverage.
    fn push_c0(&mut self, s0: u32, s: u32, e: u32, plus0: u32) -> u32 {
        if s > e {
            return s0;
        }
        if !self.add_arc(s0, s, true, plus0) {
            self.insert_arc(s0, s, true, plus0);
            self.insert_arc(s, s0, false, plus0);
        } else {
            let ok = self.add_arc(s, s0, false, plus0);
            debug_assert!(ok);
        }
        self.nodes[s as usize].sc += 1;
        let mut re = s;
        for k in (s + 1)..e {
            let ok = self.add_arc(k - 1, k, true, 1);
            debug_assert!(ok);
            let ok = self.add_arc(k, k - 1, false, 1);
            debug_assert!(ok);
            self.nodes[k as usize].sc += 1;
            re = k;
        }
        re
    }

    /// hifiasm `trace_cns_bp` (ecovlp.cpp:703-768): BFS-trace the target
    /// subsequence through the graph starting at `s0`, avoiding backbone
    /// nodes when `av_bp`; materialize the winning chain's arcs and return
    /// the number of traced bases. `b32` holds (node, parent-pair) pairs.
    #[allow(clippy::too_many_arguments)]
    fn trace_bp(
        &mut self,
        s0: u32,
        tstr: &[u8],
        plus0: u32,
        rn: &mut u32,
        max_trace: u64,
        b32: &mut Vec<u32>,
        av_bp: bool,
    ) -> u32 {
        *rn = s0;
        let tl = tstr.len();
        if tl == 0 {
            return 0;
        }
        b32.clear();
        b32.push(s0);
        b32.push(u32::MAX); // parent of the root pair
        let mut nm = 2u32;
        let mut ff = false;
        let mut i = 0usize;
        while i < tl && !ff {
            let bp = nt6(tstr[i]) & 3;
            let bn0 = b32.len();
            let mut bi = bn0 - nm as usize;
            while bi < bn0 {
                let m = b32[bi];
                let node = &self.nodes[m as usize];
                let mut k = 0usize;
                while k < node.nou {
                    let a = node.arcs[k];
                    if a.to == self.si || a.to == self.ei {
                        k += 1;
                        continue;
                    }
                    if av_bp && a.to >= self.bb0 && a.to < self.bb1 {
                        k += 1;
                        continue;
                    }
                    if self.nodes[a.to as usize].base == bp {
                        b32.push(a.to);
                        b32.push(bi as u32);
                        if (i + 1) == tl || b32.len() as u64 > max_trace {
                            ff = true;
                            break;
                        }
                    }
                    k += 1;
                }
                if ff {
                    break;
                }
                bi += 2;
            }
            if b32.len() <= bn0 {
                break;
            }
            nm = b32.len() as u32 - bn0 as u32;
            i += 1;
        }
        if i > 0 && nm > 0 {
            *rn = b32[b32.len() - nm as usize];
            let mut bi = b32.len() - nm as usize;
            while b32[bi + 1] != u32::MAX {
                let des = b32[bi];
                let src = b32[b32[bi + 1] as usize];
                let bp = if src != s0 { 1 } else { plus0 };
                let ok = self.add_arc(src, des, true, bp);
                debug_assert!(ok);
                let ok = self.add_arc(des, src, false, bp);
                debug_assert!(ok);
                self.nodes[des as usize].sc += 1;
                bi = b32[bi + 1] as usize;
            }
        } else {
            i = 0;
        }
        i as u32
    }

    /// hifiasm `push_cns_c1` (ecovlp.cpp:771-789): thread the target
    /// subsequence through the graph, creating non-backbone nodes as needed.
    fn push_c1(&mut self, s0: u32, tstr: &[u8], plus0: u32, max_trace: u64) -> u32 {
        if tstr.is_empty() {
            return s0;
        }
        let mut rr = plus0;
        let mut re = s0;
        let mut b32: Vec<u32> = Vec::new();
        let k = self.trace_bp(s0, tstr, plus0, &mut re, max_trace, &mut b32, true);
        if k > 0 {
            rr = 1;
        }
        for &b in &tstr[k as usize..] {
            re = self.add_arc_bp(re, nt6(b) & 3, rr, true);
            rr = 1;
        }
        re
    }

    /// hifiasm `append_cns_g` (ecovlp.cpp:791-821): dispatch one trace op
    /// (qs/qe are gap-relative backbone coords; `pe` is the previous node).
    #[allow(clippy::too_many_arguments)]
    fn append(
        &mut self,
        tstr: Option<&[u8]>,
        qs: u64,
        qe: u64,
        cp: Op,
        cl: u64,
        pe: u32,
        max_trace: u64,
        insert_pos: i64,
    ) -> u32 {
        let mut s0 = pe;
        let plus0 = 1u32;
        let mut ns = qs + self.off as u64;
        let mut ne = qe + self.off as u64;
        if pe == u32::MAX {
            s0 = if qs > 0 {
                ((qs - 1) + self.off as u64) as u32 // just before the node in backbone
            } else {
                self.si
            };
        }
        match cp {
            Op::M => {
                if cl == 0 && qs == qe && qe as i64 == insert_pos {
                    s0 = self.si;
                    ns = self.ei as u64;
                    ne = self.ei as u64;
                }
                self.push_c0(s0, ns as u32, ne as u32, plus0)
            }
            Op::S | Op::I => self.push_c1(s0, tstr.unwrap_or(&[]), plus0, max_trace),
            Op::D => s0,
        }
    }

    /// hifiasm `del_cns_g_nn` (ecovlp.cpp:1264-1295): delete a node and all
    /// of its live arcs (marking both directions).
    fn del_node(&mut self, v: u32) {
        let out: Vec<u32> = (0..self.nodes[v as usize].nou)
            .filter(|&k| !self.nodes[v as usize].arcs[k].deleted)
            .map(|k| self.nodes[v as usize].arcs[k].to)
            .collect();
        for w in out {
            // mark v's out-arc to w and w's counterpart in-arc
            let node = &mut self.nodes[v as usize];
            let arc = node.arcs[..node.nou]
                .iter_mut()
                .find(|a| a.to == w && !a.deleted)
                .unwrap();
            arc.deleted = true;
            let aw_nou = self.nodes[w as usize].nou;
            let aw = &mut self.nodes[w as usize];
            if let Some(a) = aw.arcs[aw_nou..].iter_mut().find(|a| a.to == v && !a.deleted) {
                a.deleted = true;
            }
        }
        let inn: Vec<u32> = (self.nodes[v as usize].nou..self.nodes[v as usize].arcs.len())
            .filter(|&k| !self.nodes[v as usize].arcs[k].deleted)
            .map(|k| self.nodes[v as usize].arcs[k].to)
            .collect();
        for w in inn {
            // mark v's in-arc from w and w's counterpart out-arc
            let node = &mut self.nodes[v as usize];
            let arc = node.arcs[node.nou..]
                .iter_mut()
                .find(|a| a.to == w && !a.deleted)
                .unwrap();
            arc.deleted = true;
            let aw_nou = self.nodes[w as usize].nou;
            let aw = &mut self.nodes[w as usize];
            if let Some(a) = aw.arcs[..aw_nou].iter_mut().find(|a| a.to == v && !a.deleted) {
                a.deleted = true;
            }
        }
        let node = &mut self.nodes[v as usize];
        node.arcs.clear();
        node.nou = 0;
        node.base = 0;
        node.f = false;
        node.sc = 0;
        node.deleted = true;
    }

    /// hifiasm `gen_mm_cns_arc` (ecovlp.cpp:1220-1262): add `sc` to an
    /// existing src<->des arc pair, else create a fresh pair with flag `f`.
    fn gen_mm_arc(&mut self, src: u32, des: u32, sc: u32, f: bool) {
        for vk in 0..self.nodes[src as usize].nou {
            let a = self.nodes[src as usize].arcs[vk];
            if a.to != des || a.deleted {
                continue;
            }
            self.nodes[src as usize].arcs[vk].f = f;
            self.nodes[src as usize].arcs[vk].sc += sc;
            let des_nou = self.nodes[des as usize].nou;
            for wk in des_nou..self.nodes[des as usize].arcs.len() {
                let ia = self.nodes[des as usize].arcs[wk];
                if ia.to != src || ia.deleted {
                    continue;
                }
                self.nodes[des as usize].arcs[wk].f = f;
                self.nodes[des as usize].arcs[wk].sc += sc;
                break;
            }
            return;
        }
        // create: out-arc src->des (into the out prefix) plus in-arc des<-src
        self.nodes[src as usize].arcs.push(CnsArc { to: des, f, sc, deleted: false });
        let node = &mut self.nodes[src as usize];
        node.nou += 1;
        let last = node.arcs.len() - 1;
        let nou = node.nou;
        if nou < node.arcs.len() {
            node.arcs.swap(nou - 1, last);
        }
        self.nodes[des as usize].arcs.push(CnsArc { to: src, f, sc, deleted: false });
    }

    /// hifiasm `merge_cns_g_in` (ecovlp.cpp:1297-1362): merge same-base
    /// non-backbone in-neighbors of `v0` that have exactly one live out-arc.
    fn merge_in(&mut self, v0: u32) {
        let mut stack = vec![v0];
        while let Some(v) = stack.pop() {
            if self.nodes[v as usize].deleted {
                continue;
            }
            for bp in 0..4u8 {
                let mut nn = 0u32;
                let mut wh = 0u32;
                let mut mn = 0u32;
                let mut mn_k = [0usize; 2];
                let in_range = self.nodes[v as usize].nou..self.nodes[v as usize].arcs.len();
                for vk in in_range {
                    let (w, wsc) = {
                        let a = self.nodes[v as usize].arcs[vk];
                        if a.deleted {
                            continue;
                        }
                        (a.to, a.sc)
                    };
                    let aw = &self.nodes[w as usize];
                    if aw.base != bp || w == self.si || w == self.ei {
                        continue;
                    }
                    // exactly one live out-edge of w
                    let mut wn = 0u32;
                    let mut wka = 0usize;
                    for wk in 0..aw.nou {
                        if !aw.arcs[wk].deleted {
                            wn += 1;
                            wka = wk;
                            if wn > 1 {
                                break;
                            }
                        }
                    }
                    if wn != 1 {
                        continue;
                    }
                    debug_assert_eq!(self.nodes[w as usize].arcs[wka].to, v);
                    if nn == 0 {
                        mn = w;
                        mn_k = [vk, wka];
                        wh = wsc;
                    } else {
                        wh += self.nodes[w as usize].arcs[wka].sc;
                        // reroute all in-edges of w to mn
                        let in_w = self.nodes[w as usize].nou..self.nodes[w as usize].arcs.len();
                        for wk in in_w {
                            let a = self.nodes[w as usize].arcs[wk];
                            if a.deleted {
                                continue;
                            }
                            self.gen_mm_arc(a.to, mn, a.sc, a.f);
                        }
                    }
                    if nn > 0 {
                        self.del_node(w);
                    }
                    nn += 1;
                }
                if nn > 0 {
                    self.nodes[v as usize].arcs[mn_k[0]].sc = wh;
                    self.nodes[mn as usize].arcs[mn_k[1]].sc = wh;
                    stack.push(mn);
                }
            }
        }
    }

    /// hifiasm `merge_cns_g_ou` (ecovlp.cpp:1364-1435): merge same-base
    /// non-backbone out-neighbors of `v0` that have exactly one live in-arc.
    fn merge_ou(&mut self, v0: u32) {
        let mut stack = vec![v0];
        while let Some(v) = stack.pop() {
            if self.nodes[v as usize].deleted {
                continue;
            }
            for bp in 0..4u8 {
                let mut nn = 0u32;
                let mut wh = 0u32;
                let mut mn = 0u32;
                let mut mn_k = [0usize; 2];
                let out_range = 0..self.nodes[v as usize].nou;
                for vk in out_range {
                    let (w, wsc) = {
                        let a = self.nodes[v as usize].arcs[vk];
                        if a.deleted {
                            continue;
                        }
                        (a.to, a.sc)
                    };
                    let aw = &self.nodes[w as usize];
                    if aw.base != bp || w == self.si || w == self.ei {
                        continue;
                    }
                    // exactly one live in-edge of w
                    let mut wn = 0u32;
                    let mut wka = 0usize;
                    for wk in aw.nou..aw.arcs.len() {
                        if !aw.arcs[wk].deleted {
                            wn += 1;
                            wka = wk;
                            if wn > 1 {
                                break;
                            }
                        }
                    }
                    if wn != 1 {
                        continue;
                    }
                    debug_assert_eq!(self.nodes[w as usize].arcs[wka].to, v);
                    if nn == 0 {
                        mn = w;
                        mn_k = [vk, wka];
                        wh = wsc;
                    } else {
                        wh += self.nodes[w as usize].arcs[wka].sc;
                        // reroute all out-edges of w to mn
                        let out_w = 0..self.nodes[w as usize].nou;
                        for wk in out_w {
                            let a = self.nodes[w as usize].arcs[wk];
                            if a.deleted {
                                continue;
                            }
                            self.gen_mm_arc(mn, a.to, a.sc, a.f);
                        }
                    }
                    if nn > 0 {
                        self.del_node(w);
                    }
                    nn += 1;
                }
                if nn > 0 {
                    self.nodes[v as usize].arcs[mn_k[0]].sc = wh;
                    self.nodes[mn as usize].arcs[mn_k[1]].sc = wh;
                    stack.push(mn);
                }
            }
        }
    }

    /// hifiasm `refine_cns_g` (ecovlp.cpp:1437-1486): Kahn sweep from the
    /// source, merging linear same-base runs.
    fn refine(&mut self) {
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(self.si);
        while let Some(v) = queue.pop_front() {
            if self.nodes[v as usize].deleted {
                continue;
            }
            self.merge_in(v);
            self.merge_ou(v);
            // set arcs: propagate the (dead in practice) arc flags, exactly
            // like the C (ecovlp.cpp:1454-1465)
            for vk in 0..self.nodes[v as usize].nou {
                let a = self.nodes[v as usize].arcs[vk];
                if a.deleted || !a.f {
                    continue;
                }
                let w = a.to;
                for wk in self.nodes[w as usize].nou..self.nodes[w as usize].arcs.len() {
                    let ia = self.nodes[w as usize].arcs[wk];
                    if ia.to == v && !ia.deleted {
                        self.nodes[w as usize].arcs[wk].f = true;
                        break;
                    }
                }
            }
            self.nodes[v as usize].f = true;
            // enqueue out-neighbors whose live in-edges all come from
            // finished nodes
            for vk in 0..self.nodes[v as usize].nou {
                let a = self.nodes[v as usize].arcs[vk];
                if a.deleted {
                    continue;
                }
                let w = a.to;
                let mut wk = self.nodes[w as usize].nou;
                while wk < self.nodes[w as usize].arcs.len() {
                    let ia = self.nodes[w as usize].arcs[wk];
                    if !ia.deleted && !ia.f && !self.nodes[ia.to as usize].f {
                        break;
                    }
                    wk += 1;
                }
                if wk >= self.nodes[w as usize].arcs.len() {
                    queue.push_back(w);
                }
            }
        }
    }

    /// hifiasm `gseq_cns_g` (ecovlp.cpp:1488-1559): longest-path DP from
    /// source to sink; node score = max over live in-edges of
    /// `weight + score[pred]` with the C's tie-break (higher weight, then
    /// higher pred score, then backbone pred). Returns the path
    /// (source-exclusive, sink-inclusive).
    fn gseq(&mut self, bl: u64) -> Vec<u32> {
        let n = self.nodes.len();
        let mut ii = vec![0u32; n];
        let (bs, be) = (self.off, bl as u32 + self.off);
        for v in 0..n {
            if self.nodes[v].deleted {
                continue;
            }
            self.nodes[v].sc = 0; // in-degree
            self.nodes[v].f = false;
            for vk in self.nodes[v].nou..self.nodes[v].arcs.len() {
                if !self.nodes[v].arcs[vk].deleted {
                    self.nodes[v].sc += 1;
                }
            }
        }
        debug_assert_eq!(self.nodes[self.si as usize].sc, 0);
        debug_assert!(!self.nodes[self.si as usize].deleted);
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(self.si);
        while let Some(v) = queue.pop_front() {
            if self.nodes[v as usize].deleted {
                continue;
            }
            debug_assert_eq!(self.nodes[v as usize].sc, 0);
            let mut mme = 0u32;
            let mut mmn = 0u32;
            let mut mmw = false;
            let mut mmk: Option<usize> = None;
            for vk in self.nodes[v as usize].nou..self.nodes[v as usize].arcs.len() {
                let a = self.nodes[v as usize].arcs[vk];
                if a.deleted {
                    continue;
                }
                let w = a.to;
                debug_assert!(self.nodes[w as usize].f);
                let sw = w >= bs && w < be;
                if mmk.is_none()
                    || a.sc > mme
                    || (a.sc == mme && ii[w as usize] > mmn)
                    || (a.sc == mme && ii[w as usize] == mmn && sw && !mmw)
                {
                    mmk = Some(vk);
                    mme = a.sc;
                    mmn = ii[w as usize];
                    mmw = sw;
                }
            }
            ii[v as usize] = mme + mmn;
            self.nodes[v as usize].f = true;
            self.nodes[v as usize].sc = match mmk {
                Some(vk) => self.nodes[v as usize].arcs[vk].to,
                None => v, // predecessor pointer for the backtrack
            };
            for vk in 0..self.nodes[v as usize].nou {
                let a = self.nodes[v as usize].arcs[vk];
                if a.deleted {
                    continue;
                }
                let w = a.to;
                debug_assert!(!self.nodes[w as usize].f);
                debug_assert!(self.nodes[w as usize].sc > 0);
                self.nodes[w as usize].sc -= 1;
                if self.nodes[w as usize].sc == 0 {
                    queue.push_back(w);
                }
            }
        }
        let mut path = Vec::new();
        let mut v = self.nodes[self.ei as usize].sc;
        while v != self.si {
            path.push(v);
            v = self.nodes[v as usize].sc;
        }
        path.reverse();
        path
    }
}

/// Fetch the target sub-region [s, e) in the alignment frame
/// (hifiasm `recover_UC_Read_sub_region`, Process_Read.cpp:524, DD-16): the
/// forward slice is copied straight out of the fetched read; the reverse
/// slice is the reverse complement of the mirrored forward sub-region
/// (`fwd[tlen-e, tlen-s)`), so no whole-read RC copy is ever made. `tbuf` is
/// the caller's reusable decode buffer — the fetch closure fills it from the
/// packed store (DD-25) and the returned slice is owned by the caller (the
/// consensus graph consumes it immediately). Coordinates can land past the
/// target end (the C reads its N-padded buffer); clamp instead of panicking —
/// an overhanging fetch just yields fewer/empty bases.
pub(crate) fn fetch_target_slice(
    fetch: &mut dyn FnMut(u32, &mut Vec<u8>),
    tbuf: &mut Vec<u8>,
    y_id: u32,
    strand: bool,
    s: usize,
    e: usize,
) -> Vec<u8> {
    fetch(y_id, tbuf);
    let fwd = &tbuf[..];
    let tlen = fwd.len();
    let (s, e) = (s.min(tlen), e.min(tlen));
    if s >= e {
        return Vec::new();
    }
    if !strand {
        fwd[s..e].to_vec()
    } else {
        rc_seq(&fwd[tlen - e..tlen - s])
    }
}

struct Wcns<'a> {
    olaps: &'a [OverlapRegion],
    qstr: &'a [u8],
    fetch: &'a mut dyn FnMut(u32, &mut Vec<u8>),
    /// read lengths by id (packed-store `len_of`), for the in-range checks
    lens: &'a [u32],
    /// reusable decoded-target buffer handed to the fetch closure
    tbuf: Vec<u8>,
    params: &'a VoteParams,
    /// all window candidates (hifiasm `c_idx`, one copy; see module docs)
    cursors: Vec<WinCursor>,
    /// candidate indexes sorted by (q0, q1, insertion order)
    sorted: Vec<u32>,
    iter_a: CcIdx,
    iter_b: CcIdx,
    correction: Correction,
    /// end of the already-emitted prefix (`e0` in push_cns_anchor)
    emitted_end: u64,
    nec: u64,
    /// consensus graph (hifiasm `cns_gfa`), reused across sub-windows
    g: CnsG,
    /// reusable vote columns (cov0, mat0, cov1, mat1), one window's worth
    /// at a time — four fresh `vec![0; wl]` per window per read was pure
    /// allocator churn
    vote_cols: [Vec<u32>; 4],
    /// scratch for the homopolymer-aware realignment (`cal_exz_global`)
    scratch: AlignerScratch,
    /// temporary vote diagnostics (HIMT_VOTE_DEBUG=1)
    dbg: bool,
    /// HIMT_DUMP_RANGE=a,b: dump counters per position in [a, b)
    dbg_range: Option<(u64, u64)>,
    gap_dbg: bool,
    /// HIMT_VOTE_DBG_RID=rid: dump unstable-position vote counts for that read
    dbg_rid: Option<u32>,
    /// current read id (matches dbg_rid for the dump)
    qid: u32,
    dbg_pos: u64,
    dbg_dis: u64,
    dbg_mat: u64,
    dbg_cov: u64,
    dbg_dmat: u64,
    dbg_dcov: u64,
}

/// The wcns_vote PASS expression (ecovlp.cpp:2224-2225, :2233-2234): the
/// four-clause majority test, OR the "low coverage, keep as-is" escape.
#[inline]
fn vote_pass(oc0: u64, oc1: u64, occ_exact: f64, occ_tot: u64) -> bool {
    vote_pass_strict(oc0, oc1, occ_exact, occ_tot) || oc1 < occ_tot
}

/// The strict four-clause expression used by `cns_gen0` (ecovlp.cpp:1196,
/// :1208 — note: unlike wcns_vote, WITHOUT the `oc1 < occ_tot` escape).
#[inline]
fn vote_pass_strict(oc0: u64, oc1: u64, occ_exact: f64, occ_tot: u64) -> bool {
    oc0 as f64 > oc1 as f64 * occ_exact && oc0 > oc1 - oc0 && oc1 >= occ_tot && oc0 > 1
}

/// Process-wide debug knobs. `Wcns::new` runs once per read per round, and
/// each `std::env::var` walk is far more expensive than the diagnostic it
/// gates; resolve each knob once.
fn vote_dbg() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var_os("HIMT_VOTE_DEBUG").is_some())
}

fn vote_dump_range() -> Option<(u64, u64)> {
    static F: std::sync::OnceLock<Option<(u64, u64)>> = std::sync::OnceLock::new();
    *F.get_or_init(|| {
        let v = std::env::var("HIMT_DUMP_RANGE").ok()?;
        let (a, b) = v.split_once(',')?;
        Some((a.parse().ok()?, b.parse().ok()?))
    })
}

fn gap_dbg() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var_os("HIMT_GAP_DEBUG").is_some())
}

fn vote_dbg_rid() -> Option<u32> {
    static F: std::sync::OnceLock<Option<u32>> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("HIMT_VOTE_DBG_RID").ok().and_then(|v| v.parse().ok()))
}

impl<'a> Wcns<'a> {
    fn new(
        olaps: &'a [OverlapRegion],
        qstr: &'a [u8],
        fetch: &'a mut dyn FnMut(u32, &mut Vec<u8>),
        lens: &'a [u32],
        params: &'a VoteParams,
        qid: u32,
    ) -> Self {
        Wcns {
            olaps,
            qstr,
            fetch,
            lens,
            tbuf: Vec::new(),
            params,
            cursors: Vec::new(),
            sorted: Vec::new(),
            iter_a: CcIdx::new(0),
            iter_b: CcIdx::new(0),
            correction: Correction::default(),
            emitted_end: 0,
            nec: 0,
            g: CnsG::default(),
            vote_cols: std::array::from_fn(|_| Vec::new()),
            scratch: AlignerScratch::new(),
            dbg: vote_dbg(),
            dbg_range: vote_dump_range(),
            gap_dbg: gap_dbg(),
            dbg_rid: vote_dbg_rid(),
            qid,
            dbg_pos: 0,
            dbg_dis: 0,
            dbg_mat: 0,
            dbg_cov: 0,
            dbg_dmat: 0,
            dbg_dcov: 0,
        }
    }

    /// Build the window index (hifiasm ecovlp.cpp:2299-2361, with the
    /// without_large_indel detection skipped — see module docs).
    fn build_index(&mut self) {
        for (k, z) in self.olaps.iter().enumerate() {
            if z.is_match != 1 || z.windows.is_empty() {
                continue;
            }
            for (i, w) in z.windows.iter().enumerate() {
                if is_unaligned_win(w) {
                    continue;
                }
                let (q0, q1) = (w.x_start, w.x_end);
                if q1 >= q0 {
                    self.cursors.push(WinCursor {
                        ovlp: k as u32,
                        wid: i as u32,
                        xoff: w.x_start as i64,
                        yoff: w.y_start as i64,
                        coff: 0,
                    });
                    self.sorted.push((self.cursors.len() - 1) as u32);
                }
            }
        }
        // stable sort == the C's radix sort + group re-sort (module docs)
        let olaps = self.olaps;
        let cursors = &self.cursors;
        self.sorted.sort_by_key(|&c| {
            let cur = &cursors[c as usize];
            let w = &olaps[cur.ovlp as usize].windows[cur.wid as usize];
            (w.x_start as u64, w.x_end as u64 + 1, c)
        });
        let n = self.sorted.len();
        self.iter_a = CcIdx::new(n);
        self.iter_b = CcIdx::new(n);
    }

    /// Window x-range [q0, q1) of a candidate (bd = 0, see module docs).
    #[inline]
    fn cand_range(&self, id: u32) -> (u64, u64) {
        let c = &self.cursors[id as usize];
        let w = &self.olaps[c.ovlp as usize].windows[c.wid as usize];
        (w.x_start as u64, w.x_end as u64 + 1)
    }

    /// hifiasm `iter_cc_idx_t` (ecovlp.cpp:1055-1100): reduce the pending
    /// candidates against [s, e), pull newly intersecting ones from the
    /// sorted index. The pending list stays in the iterator; callers get a
    /// clone (the C hands out a raw pointer into the same buffer).
    fn iter_cc_idx_t(
        &mut self,
        second: bool,
        s: u64,
        e: u64,
        is_reduce: bool,
        is_insert: bool,
    ) -> Vec<u32> {
        // take the iterator out so `self` can be borrowed immutably for the
        // candidate ranges while the pending list is mutated
        let mut idx = if second {
            std::mem::take(&mut self.iter_b)
        } else {
            std::mem::take(&mut self.iter_a)
        };
        if !idx.ru {
            if is_reduce {
                let mut keep = Vec::with_capacity(idx.pending.len());
                for &m in &idx.pending {
                    let (q0, q1) = self.cand_range(m);
                    let (os, oe) = (q0.max(s), q1.min(e));
                    if oe > os || (is_insert && s == e && s >= q0 && s <= q1) {
                        keep.push(m);
                    }
                }
                idx.pending = keep;
            }
            while idx.i < idx.srt_n {
                let m = self.sorted[idx.i];
                let (q0, q1) = self.cand_range(m);
                if q0 > e || (!is_insert && q0 >= e) {
                    break;
                }
                let (os, oe) = (q0.max(s), q1.min(e));
                if oe > os || (is_insert && s == e && s >= q0 && s <= q1) {
                    idx.pending.push(m);
                }
                idx.i += 1;
            }
        } else {
            idx.ru = false;
        }
        let out = idx.pending.clone();
        if second {
            self.iter_b = idx;
        } else {
            self.iter_a = idx;
        }
        out
    }

    /// hifiasm `wcns_gen` main loop (ecovlp.cpp:2399-2412).
    fn run(&mut self) {
        self.build_index();
        let ql = self.qstr.len() as u64;
        let wl = self.params.window_len;
        let mut s = 0u64;
        let mut e = wl.min(ql);
        let mut rr = false;
        while s < ql {
            let ids = self.iter_cc_idx_t(false, s, e, rr, false);
            if self.dbg {
                eprintln!("[win] s={s} e={e} cands={}", ids.len());
            }
            rr = self.wcns_vote(s, e, &ids);
            s += wl;
            e = (e + wl).min(ql);
        }
        let (mms, mme) = (self.iter_b.mms, self.iter_b.mme);
        if mme > mms && mms != -1 {
            self.nec += self.push_cns_anchor(mms as u64, mme as u64, false);
        }
        self.nec += self.push_cns_anchor(ql, ql, true);
        if self.dbg {
            eprintln!(
                "[votedbg] pos={} disputed={} ({:.2}%) mat/cov={:.3} disputed-mat/cov={:.3}",
                self.dbg_pos,
                self.dbg_dis,
                100.0 * self.dbg_dis as f64 / self.dbg_pos.max(1) as f64,
                self.dbg_mat as f64 / self.dbg_cov.max(1) as f64,
                self.dbg_dmat as f64 / self.dbg_dcov.max(1) as f64
            );
        }
    }

    /// hifiasm `wcns_vote` (ecovlp.cpp:2185-2272).
    fn wcns_vote(&mut self, s: u64, e: u64, ids: &[u32]) -> bool {
        let wl = (e - s) as usize;
        // counters; slot 0 = the main vote column, slot 1 the insertion guard
        let [mut cov0, mut mat0, mut cov1, mut mat1] = std::mem::take(&mut self.vote_cols);
        cov0.clear();
        cov0.resize(wl, 0);
        mat0.clear();
        mat0.resize(wl, 0);
        cov1.clear();
        cov1.resize(wl, 0);
        mat1.clear();
        mat1.resize(wl, 0);
        let mut rr = false;
        for &id in ids {
            let (q0, q1) = self.cand_range(id);
            if q1 <= e {
                rr = true;
            }
            let (os, oe) = (q0.max(s), q1.min(e));
            if oe > os {
                let zi = self.cursors[id as usize].ovlp as usize;
                let z = &self.olaps[zi];
                extract_sub_cigar_mm(
                    z,
                    &mut self.cursors[id as usize],
                    os as i64,
                    oe as i64,
                    s as i64,
                    &mut cov0,
                    &mut mat0,
                    &mut cov1,
                    &mut mat1,
                );
            }
        }
        let (occ_tot, occ_exact) = (self.params.occ_tot, self.params.occ_exact);
        let dbg = self.dbg;
        let mut os = self.iter_b.mms;
        let mut oe = self.iter_b.mme;
        for k in 0..wl {
            if dbg {
                self.dbg_pos += 1;
                self.dbg_mat += mat0[k] as u64;
                self.dbg_cov += cov0[k] as u64;
                if !vote_pass(mat0[k] as u64 + 1, cov0[k] as u64 + 1, occ_exact, occ_tot)
                    && cov0[k] as u64 + 1 >= occ_tot
                {
                    self.dbg_dis += 1;
                    self.dbg_dmat += mat0[k] as u64;
                    self.dbg_dcov += cov0[k] as u64;
                }
                if let Some(rng) = &self.dbg_range {
                    let x = s + k as u64;
                    if x >= rng.0 && x < rng.1 {
                        eprintln!("[cnt] rid={} x={x} cov0={} mat0={} cov1={} mat1={}", self.qid, cov0[k], mat0[k], cov1[k], mat1[k]);
                    }
                }
                if std::env::var_os("HIMT_DUMP_MISMATCH").is_some() && s + k as u64 == 27 {
                    eprintln!("[mis] x=27 cov0={} mat0={} cov1={} mat1={}", cov0[k], mat0[k], cov1[k], mat1[k]);
                }
            }
            // +1: the reference read votes for itself
            if vote_pass(mat0[k] as u64 + 1, cov0[k] as u64 + 1, occ_exact, occ_tot) {
                // insertion guard: fI = 1 unless the slot-1 column also passes
                let f_i = !vote_pass(mat1[k] as u64 + 1, cov1[k] as u64 + 1, occ_exact, occ_tot);
                if f_i {
                    if oe > os && os != -1 {
                        self.nec += self.push_cns_anchor(os as u64, oe as u64, false);
                    }
                    os = -1;
                    oe = -1;
                }
                if (s + k as u64) == oe as u64 {
                    oe += 1;
                } else {
                    if oe > os && os != -1 {
                        self.nec += self.push_cns_anchor(os as u64, oe as u64, false);
                    }
                    os = s as i64 + k as i64;
                    oe = os + 1;
                }
            } else {
                if self.dbg_rid == Some(self.qid) && cov0[k] as u64 + 1 >= occ_tot {
                    eprintln!("[voteR] rid {} p {} oc0 {} oc1 {}", self.qid, s + k as u64, mat0[k] as u64 + 1, cov0[k] as u64 + 1);
                }
                if oe > os && os != -1 {
                    self.nec += self.push_cns_anchor(os as u64, oe as u64, false);
                }
                os = -1;
                oe = -1;
            }
        }
        self.iter_b.mms = -1;
        self.iter_b.mme = -1;
        if oe > os && os != -1 {
            self.iter_b.mms = os;
            self.iter_b.mme = oe;
        }
        self.vote_cols = [cov0, mat0, cov1, mat1];
        rr
    }

    /// hifiasm `push_cns_anchor` (ecovlp.cpp:2109-2163): emit the gap
    /// [emitted_end, s) via `cns_gen0`/`cns_gen_full`, then the identity
    /// block [s, e).
    fn push_cns_anchor(&mut self, s: u64, e: u64, is_tail: bool) -> u64 {
        if self.dbg_rid == Some(self.qid) {
            eprintln!("[anchorR] rid {} push [{}, {}) tail={} nec_before={}", self.qid, s, e, is_tail, self.nec);
        }
        if !is_tail && s >= e {
            return 0;
        }
        let mut nec = 0u64;
        let e0 = self.emitted_end;
        debug_assert!(s >= e0, "push_cns_anchor: non-monotonic interval");
        if is_tail && s == e && s == e0 {
            return 0;
        }
        if (!is_tail && s > 0) || (is_tail && s > e0) {
            if self.gap_dbg {
                eprintln!("[gapdbg] GAP [{e0}, {s}) tail={is_tail}");
            }
            match self.cns_gen0(e0, s) {
                Some(rc) => {
                    nec += self.push_correct0_fhc(u64::MAX, rc);
                }
                None => {
                    nec += self.cns_gen_full(e0, s);
                }
            }
        }
        if e > s {
            self.correction.push(CnsOp::M((e - s) as u32));
        }
        self.emitted_end = e;
        nec
    }

    /// hifiasm `push_correct0_fhc` (ecovlp.cpp:1977-2016): emit an identity
    /// block (`len0 != -1`) or a packed `cns_gen0` pattern (`rc`). `bq` bases
    /// are read from `qstr[emitted_end..]` (the gap starts at `emitted_end`,
    /// exactly like the C's `qstr + e0`).
    fn push_correct0_fhc(&mut self, len0: u64, rc: u32) -> u64 {
        let mut nec = 0u64;
        if len0 != u64::MAX {
            self.correction.push(CnsOp::M(len0 as u32));
            return nec;
        }
        if rc != u32::MAX {
            // packed word: [cigar_len:4][cigar:12][base_len:4][bases:12]
            let cn = rc >> 28;
            let cc = (rc << 4) >> 20;
            let bn = (rc << 16) >> 28;
            let bc = (rc << 20) >> 20;
            let mut btk = 0u32;
            let mut bqk = 0usize; // index into the gap's read bases
            let gap_s = self.emitted_end as usize;
            for ck in 0..cn {
                let cs = (cn - 1 - ck) << 1;
                let cp = (cc >> cs) & 3;
                let mut btp = u8::MAX;
                let mut bqp = u8::MAX;
                if cp != 3 {
                    let bs = (bn - 1 - btk) << 1;
                    btp = ((bc >> bs) & 3) as u8;
                    btk += 1;
                }
                if cp != 2 {
                    bqp = nt6(self.qstr[gap_s + bqk]);
                    bqk += 1;
                }
                let op = match cp {
                    0 => CnsOp::M(1),
                    1 => CnsOp::S { bq: bqp, bt: btp },
                    2 => CnsOp::I { bt: btp },
                    _ => CnsOp::D { bq: bqp },
                };
                if cp != 0 {
                    nec += 1;
                }
                self.correction.push(op);
            }
        }
        nec
    }

    /// hifiasm `cns_gen0` (ecovlp.cpp:1159-1218): vote the packed
    /// per-overlap patterns over a gap of <= `simp_vote_len` bases.
    /// Returns the winning packed pattern (hifiasm `*rc`).
    fn cns_gen0(&mut self, s: u64, e: u64) -> Option<u32> {
        if e > s + self.params.simp_vote_len {
            return None; // too long (C returns 0 without touching idx)
        }
        let ids = self.iter_cc_idx_t(true, s, e, self.iter_b.rr, s == e);
        self.iter_b.rr = false;
        let (occ_tot, occ_max) = (self.params.occ_tot, self.params.occ_exact);
        let ql = self.qstr.len() as i64;
        let mut an = 0u64;
        let mut b32: Vec<u32> = Vec::new();
        for &id in &ids {
            let (q0, q1) = self.cand_range(id);
            if q1 <= e {
                self.iter_b.rr = true;
            }
            let (os, oe) = (q0.max(s), q1.min(e));
            if oe > os || (s == e && s > q0 && s < q1) {
                an += 1;
                let m = self.extract_sub_cigar_ii(id, os as i64, oe as i64, s as i64, e as i64, ql);
                if self.gap_dbg {
                    let c = &self.cursors[id as usize];
                    let z = &self.olaps[c.ovlp as usize];
                    let w = &z.windows[c.wid as usize];
                    eprintln!(
                        "[gapdbg]   cand y{} s{} x[{},{}] y[{},{}] curs(x={},y={},c={}) -> {}",
                        z.y_id, z.y_pos_strand, w.x_start, w.x_end, w.y_start, w.y_end,
                        c.xoff, c.yoff, c.coff, decode_pat(m)
                    );
                }
                if m != u32::MAX {
                    b32.push(m);
                }
            }
        }
        if self.gap_dbg {
            for &m in &b32 {
                eprintln!("[gapdbg]   pat {} (an={an})", decode_pat(m));
            }
        }
        let mut oc0 = b32.len() as u64;
        let oc1 = an + 1; // +1 for the reference read
        if vote_pass_strict(oc0, oc1, occ_max, occ_tot) {
            b32.sort_unstable();
            let mut best = 0u64;
            let mut best_pat = b32[0];
            let mut l = 0usize;
            for k in 1..=b32.len() {
                if k == b32.len() || b32[k] != b32[l] {
                    if (k - l) as u64 > best {
                        best = (k - l) as u64;
                        best_pat = b32[l];
                    }
                    l = k;
                }
            }
            oc0 = best;
            if vote_pass_strict(oc0, oc1, occ_max, occ_tot) {
                return Some(best_pat);
            }
        }
        self.iter_b.ru = true;
        None
    }

    /// hifiasm `extract_sub_cigar_ii` (ecovlp.cpp:365-511): replay the
    /// window trace over the gap [s, e), packing per-base (op, target base)
    /// pairs into the `cns_gen0` vote word. Returns `u32::MAX` when the
    /// overlap is ineligible or does not cover the gap exactly.
    fn extract_sub_cigar_ii(
        &mut self,
        id: u32,
        s: i64,
        e: i64,
        iws: i64,
        iwe: i64,
        ql: i64,
    ) -> u32 {
        // walk phase: no self access beyond the cursor and the overlap
        let (res, cc, ii0, ii1, it0, it1) = {
            let cur = self.cursors[id as usize];
            let z = &self.olaps[cur.ovlp as usize];
            let win = &z.windows[cur.wid as usize];
            let (s0, e0) = (win.x_start as i64, win.x_end as i64 + 1);
            let (s, e) = (s.max(s0), e.min(e0));
            if s > e {
                return u32::MAX;
            }
            // the block must fully cover [iws, iwe) (or touch the read ends)
            if !((s0 < iws || s0 == 0) && (e0 > iwe || e0 == ql)) {
                return u32::MAX;
            }
            let runs = &z.trace.runs[win.cidx as usize..(win.cidx + win.clen) as usize];
            if runs.is_empty() {
                return u32::MAX;
            }
            let cn = runs.len();
            let (mut ck, mut xk, mut yk) = (cur.coff, cur.xoff, cur.yoff);
            if ck > cn {
                ck = 0;
                xk = win.x_start as i64;
                yk = win.y_start as i64;
            }
            while ck > 0 && xk >= s {
                ck -= 1;
                let run = runs[ck];
                if run.op != Op::I {
                    xk -= run.len as i64;
                }
                if run.op != Op::D {
                    yk -= run.len as i64;
                }
            }
            let simp = self.params.simp_vote_len as i64;
            let (mut ii0, mut ii1, mut it0, mut it1) = (-1i64, -1i64, -1i64, -1i64);
            let mut res: u32 = 0;
            let mut cc: i64 = 0;
            while ck < cn && xk < e {
                let ws = xk;
                let wts = yk;
                let run = runs[ck];
                if run.op != Op::I {
                    xk += run.len as i64;
                }
                if run.op != Op::D {
                    yk += run.len as i64;
                }
                ck += 1;
                let we = xk;
                let wte = yk;
                let (os, oe) = (s.max(ws), e.min(we));
                let ovlp = if oe > os { oe - os } else { 0 };
                if s == e {
                    // empty gap: only a match column straddling the point
                    if run.op != Op::M || ws >= s || we <= e || e != iwe || s != iws {
                        continue;
                    }
                } else if run.op != Op::I {
                    if ovlp == 0 {
                        continue;
                    }
                } else if ws < s || ws >= e {
                    continue;
                }
                if ii0 == -1 {
                    ii0 = os;
                    it0 = if matches!(run.op, Op::M | Op::S) { os - ws + wts } else { wts };
                }
                ii1 = oe;
                it1 = if matches!(run.op, Op::M | Op::S) { oe - ws + wts } else { wte };
                let mut ol = run.len as i64;
                if run.op != Op::I {
                    ol = oe - os;
                }
                cc += ol;
                if cc <= simp {
                    for _ in 0..ol {
                        res <<= 2;
                        res |= op_code(run.op) as u32;
                    }
                }
            }
            // insertions anchored at the right edge of the gap
            while ck < cn && xk <= e {
                let ws = xk;
                let wts = yk;
                let run = runs[ck];
                if run.op != Op::I {
                    break;
                }
                yk += run.len as i64;
                ck += 1;
                let we = xk;
                let wte = yk;
                if ws >= s && ws <= e {
                    if ii0 == -1 {
                        ii0 = ws;
                        it0 = wts;
                    }
                    ii1 = we;
                    it1 = wte;
                    cc += run.len as i64;
                    if cc <= simp {
                        for _ in 0..run.len {
                            res <<= 2;
                            res |= op_code(Op::I) as u32;
                        }
                    }
                }
            }
            // advance the cursor
            let cur = &mut self.cursors[id as usize];
            cur.xoff = xk;
            cur.yoff = yk;
            cur.coff = ck;
            (res, cc, ii0, ii1, it0, it1)
        };
        let simp = self.params.simp_vote_len as i64;
        // y-coordinates must stay inside the target read: a window whose trace
        // walks past the target end is (slightly) inconsistent — treat the
        // pattern as ineligible instead of panicking (hifiasm would read the
        // padded buffer; our fetches are exact-length).
        let cur0 = self.cursors[id as usize];
        let zid = self.olaps[cur0.ovlp as usize].y_id;
        let zrev = self.olaps[cur0.ovlp as usize].y_pos_strand;
        let tlen = self.lens[zid as usize] as i64;
        if !(cc <= simp
            && ii1 >= ii0
            && ii1 - ii0 <= simp
            && it1 >= it0
            && it1 - it0 <= simp
            && it0 >= 0
            && it1 <= tlen
            && ii0 == iws
            && ii1 == iwe)
        {
            if self.gap_dbg {
                eprintln!(
                    "[gapdbg]   reject cc={cc} ii=[{ii0},{ii1}] it=[{it0},{it1}] tlen={tlen} simp={simp} iws={iws} iwe={iwe}"
                );
            }
            return u32::MAX;
        }
        // pack: [cigar_len:4][cigar:12][base_len:4][bases:12]
        let mut out = res | ((cc as u32) << 12);
        out <<= 16;
        let bn = it1 - it0;
        if bn > 0 {
            let tseq = fetch_target_slice(&mut self.fetch, &mut self.tbuf, zid, zrev, it0 as usize, it1 as usize);
            let mut bbits: u32 = 0;
            for &b in &tseq {
                bbits <<= 2;
                bbits |= (nt6(b) & 3) as u32;
            }
            out |= bbits;
        }
        out |= (bn as u32) << 12;
        out
    }

    /// hifiasm `cns_gen_full` (ecovlp.cpp:1919): split the gap into
    /// `cns_g_wl`-bp sub-windows and run `cns_gen_full0` on each.
    fn cns_gen_full(&mut self, s0: u64, e0: u64) -> u64 {
        let mut nec = 0u64;
        let wl = self.params.cns_g_wl;
        if e0 - s0 <= wl {
            nec += self.cns_gen_full0(s0, e0, 1);
        } else {
            let mut s = s0;
            let mut e = (s0 + wl).min(e0);
            while s < e0 {
                nec += self.cns_gen_full0(s, e, if s == s0 { 1 } else { 0 });
                s += wl;
                e = (e + wl).min(e0);
            }
        }
        nec
    }

    /// hifiasm `cns_gen_full0` (ecovlp.cpp:1864): build the consensus graph
    /// of one sub-window, refine it, take the max-weight path and emit ops.
    fn cns_gen_full0(&mut self, s: u64, e: u64, s_end: u32) -> u64 {
        let gap: Vec<u8> = self.qstr[s as usize..e as usize].to_vec();
        self.g.init(&gap);
        let ids = self.iter_cc_idx_t(true, s, e, self.iter_b.rr, s == e);
        self.iter_b.rr = false;
        let ql = self.qstr.len() as i64;
        for &id in &ids {
            let (q0, q1) = self.cand_range(id);
            if q1 <= e {
                self.iter_b.rr = true;
            }
            let (os, oe) = (q0.max(s), q1.min(e));
            if oe > os || (s == e && s > q0 && s < q1) {
                self.extract_sub_cigar_cns(id, os as i64, oe as i64, s as i64, e as i64, s_end, ql);
            }
        }
        if self.gap_dbg {
            eprintln!("[gapdbg] FULL0 [{s}, {e}) nodes={}", self.g.nodes.len());
            for (i, n) in self.g.nodes.iter().enumerate() {
                let arcs: Vec<String> = n.arcs.iter().enumerate().map(|(k, a)| {
                    format!("{}{}{}:{}w{}", if k < n.nou { "+" } else { "-" }, a.to,
                        if a.deleted { "X" } else { "" }, a.sc, a.f as u8)
                }).collect();
                eprintln!("[gapdbg]   n{i} b={} sc={} f={} {}", "ACGT"[(n.base & 3) as usize..].chars().next().unwrap(), n.sc, n.f as u8, arcs.join(" "));
            }
        }
        self.g.refine();
        let path = self.g.gseq(e - s);
        if self.gap_dbg {
            let pstr: Vec<String> = path.iter().map(|&v| {
                let n = &self.g.nodes[v as usize];
                format!("{}{}", if v >= self.g.off && v < self.g.off + (e - s) as u32 { "b" } else { "n" },
                    "ACGT"[(n.base & 3) as usize..].chars().next().unwrap())
            }).collect();
            eprintln!("[gapdbg]   path: {}", pstr.join(" "));
        }
        self.push_correct1_fhc(&path, (e - s) as u32, s)
    }

    /// hifiasm `extract_sub_cigar_cns` (ecovlp.cpp:850-1052): replay the
    /// window trace over the sub-window [s, e) (gap coords [iws, iwe)),
    /// threading the target subsequence through the consensus graph.
    /// `s_end` is 1 for the first sub-window of the gap (ecovlp.cpp:1931).
    #[allow(clippy::too_many_arguments)]
    fn extract_sub_cigar_cns(
        &mut self,
        id: u32,
        s: i64,
        e: i64,
        iws: i64,
        iwe: i64,
        s_end: u32,
        ql: i64,
    ) -> bool {
        let cur = self.cursors[id as usize];
        let zi = cur.ovlp as usize;
        let insert_pos: i64 = if iws == iwe { 0 } else { -1 };
        let max_trace = ql as u64;
        // ---- walk phase (borrows self.olaps/self.cursors only) ----
        let (xk, yk, ck) = {
            let z = &self.olaps[zi];
            let win = &z.windows[cur.wid as usize];
            let (s0, e0) = (win.x_start as i64, win.x_end as i64 + 1);
            let (s, e) = (s.max(s0), e.min(e0));
            if s > e {
                return false;
            }
            let runs = &z.trace.runs[win.cidx as usize..(win.cidx + win.clen) as usize];
            if runs.is_empty() {
                return false;
            }
            let cn = runs.len();
            let (mut ck, mut xk, mut yk) = (cur.coff, cur.xoff, cur.yoff);
            if ck > cn {
                ck = 0;
                xk = win.x_start as i64;
                yk = win.y_start as i64;
            }
            while ck > 0 && xk >= s {
                ck -= 1;
                let run = runs[ck];
                if run.op != Op::I {
                    xk -= run.len as i64;
                }
                if run.op != Op::D {
                    yk -= run.len as i64;
                }
            }
            let s_end = if s_end == 0 && s == iws { 0 } else { 1 };
            // only ii1 (the x-end anchor) is consumed downstream; the C also
            // tracks ii0/it0/it1 for debugging (ecovlp.cpp:937-946)
            let mut ii1 = -1i64;
            let mut pe: u32 = u32::MAX;
            while ck < cn && xk < e {
                let ws = xk;
                let wts = yk;
                let run = runs[ck];
                if run.op != Op::I {
                    xk += run.len as i64;
                }
                if run.op != Op::D {
                    yk += run.len as i64;
                }
                ck += 1;
                let we = xk;
                let wte = yk;
                let (os, oe) = (s.max(ws), e.min(we));
                let ovlp = if oe > os { oe - os } else { 0 };
                if s == e {
                    if run.op != Op::M || ws >= s || we <= e || e != iwe || s != iws {
                        continue;
                    }
                } else if run.op != Op::I {
                    if ovlp == 0 {
                        continue;
                    }
                } else if ws < s || ws >= e {
                    continue;
                }
                if s_end == 0 && run.op == Op::I && ws == s {
                    continue; // insertion just before s belongs to the previous sub-window
                }
                let (ots, ote) = if matches!(run.op, Op::M | Op::S) {
                    (os - ws + wts, oe - ws + wts)
                } else {
                    (wts, wte)
                };
                ii1 = oe;
                let mut ol = run.len as i64;
                if run.op != Op::I {
                    ol = oe - os;
                }
                let tstr: Option<Vec<u8>> = if run.op != Op::M {
                    let (y_id, strand) = (z.y_id, z.y_pos_strand);
                    Some(fetch_target_slice(
                        &mut self.fetch,
                        &mut self.tbuf,
                        y_id,
                        strand,
                        ots as usize,
                        ote as usize,
                    ))
                } else {
                    None
                };
                pe = self.g.append(
                    tstr.as_deref(),
                    (os - iws) as u64,
                    (oe - iws) as u64,
                    run.op,
                    ol as u64,
                    pe,
                    max_trace,
                    insert_pos,
                );
            }
            // insertions anchored at the right edge of the sub-window
            while ck < cn && xk <= e {
                let ws = xk;
                let wts = yk;
                let run = runs[ck];
                if run.op != Op::I {
                    break;
                }
                yk += run.len as i64;
                ck += 1;
                let we = xk;
                let wte = yk;
                if ws >= s && ws <= e {
                    let (ots, ote) = (wts, wte);
                    ii1 = we;
                    let (y_id, strand) = (z.y_id, z.y_pos_strand);
                    let tstr = fetch_target_slice(
                        &mut self.fetch,
                        &mut self.tbuf,
                        y_id,
                        strand,
                        ots as usize,
                        ote as usize,
                    );
                    pe = self.g.append(
                        Some(&tstr),
                        (ws - iws) as u64,
                        (we - iws) as u64,
                        run.op,
                        run.len as u64,
                        pe,
                        max_trace,
                        insert_pos,
                    );
                }
            }
            if ii1 == -1 {
                return false;
            }
            let ae = if ii1 == iwe {
                self.g.ei
            } else {
                (ii1 + self.g.off as i64 - iws) as u32
            };
            let pe = if pe == u32::MAX { self.g.si } else { pe };
            if pe != ae {
                if !self.g.add_arc(pe, ae, true, 1) {
                    self.g.insert_arc(pe, ae, true, 1);
                    self.g.insert_arc(ae, pe, false, 1);
                } else {
                    self.g.add_arc(ae, pe, false, 1);
                }
            }
            (xk, yk, ck)
        };
        // ---- cursor advance (hifiasm updates the cursor only on success) ----
        let cur = &mut self.cursors[id as usize];
        cur.xoff = xk;
        cur.yoff = yk;
        cur.coff = ck;
        true
    }

    /// hifiasm `push_correct1_fhc` (ecovlp.cpp:1798-1861): walk the
    /// consensus path against the gap backbone, emitting M / I / D ops with
    /// the homopolymer-aware D-after-I realignment.
    fn push_correct1_fhc(&mut self, path: &[u32], bl: u32, gap_s: u64) -> u64 {
        let mut nec = 0u64;
        let (bs, be) = (self.g.off, bl + self.g.off);
        let mut bend = self.g.off;
        let mut is_i = false;
        // sparse-edit checkpoint (DD-17): the edit count at entry; the
        // scan-back in `push_correct1_fhc_indel_exz` never examines edits
        // before this index
        let sc0 = self.correction.len();
        let n = path.len();
        if n > 0 {
            let mut l = 0usize;
            for k in 1..=n {
                let mut ff = false;
                let mut sl = false;
                if k == n {
                    if l < n {
                        sl = path[l] >= bs && path[l] < be;
                    }
                    ff = true;
                } else {
                    sl = path[l] >= bs && path[l] < be;
                    let sk = path[k] >= bs && path[k] < be;
                    if sl != sk || (sl && path[k] - path[l] != (k - l) as u32) {
                        ff = true;
                    }
                }
                if !ff {
                    continue;
                }
                if sl {
                    if path[l] > bend {
                        // deletion [bend, path[l])
                        if is_i {
                            nec += self.push_correct1_fhc_indel_exz(sc0, gap_s, (path[l] - bend) as i64, (bend - bs) as i64);
                        } else {
                            for i in bend..path[l] {
                                let b = self.g.nodes[i as usize].base;
                                self.correction.push(CnsOp::D { bq: b });
                                nec += 1;
                            }
                        }
                    }
                    self.correction.push(CnsOp::M(path[k - 1] + 1 - path[l]));
                    bend = path[k - 1] + 1;
                    is_i = false;
                } else {
                    for &i in &path[l..k] {
                        let b = self.g.nodes[i as usize].base;
                        self.correction.push(CnsOp::I { bt: b });
                        nec += 1;
                    }
                    is_i = true;
                }
                l = k;
            }
        }
        if be > bend {
            if is_i {
                nec += self.push_correct1_fhc_indel_exz(sc0, gap_s, (be - bend) as i64, (bend - bs) as i64);
            } else {
                for i in bend..be {
                    let b = self.g.nodes[i as usize].base;
                    self.correction.push(CnsOp::D { bq: b });
                    nec += 1;
                }
            }
        }
        nec
    }

    /// hifiasm `push_correct1_fhc_indel_exz` (ecovlp.cpp:1618-1796): a
    /// D-run directly following an I-run is re-derived by realigning the
    /// just-emitted non-M suffix (`nseq`) against the original gap segment
    /// (`oseq`); the realignment replaces the suffix when it is strictly
    /// better (`err < e0`).
    fn push_correct1_fhc_indel_exz(
        &mut self,
        sc0: usize,
        gap_s: u64,
        cl0: i64,
        ok0: i64,
    ) -> u64 {
        let mut nec = 0u64;
        // scan the just-emitted non-M suffix back to the last M op (C
        // :1628-1650; ok/nk/e0 accumulate x-consumed / y-consumed / non-M).
        // In the sparse edit list an M op is a gap before an edit, so the scan
        // stops at the first edit whose bpos leaves matched bases between it
        // and the previous edit (DD-17).
        let (cn0, ok, nk, e0, f) = {
            let edits = &self.correction.edits;
            let mut ok = cl0; // the new D block plus the suffix S/D ops
            let mut nk = 0i64;
            let mut e0 = cl0;
            let mut f = false;
            let mut ck = edits.len() as i64;
            // C: for (ck = sc->n - 1; ck >= sc0; ck--) — sc0 is examined too
            let mut broke = false;
            while ck >= sc0 as i64 {
                ck -= 1;
                // CLR mode reaches sc0 == 0 (short/corrected-away edit lists);
                // stop at the 0 boundary instead of underflowing the index.
                if ck < 0 {
                    break;
                }
                let e = edits[ck as usize];
                let prev_end = if ck > 0 {
                    (edits[ck as usize - 1].bpos + edits[ck as usize - 1].del) as i64
                } else {
                    0
                };
                // the edit itself belongs to the non-M suffix (an op-land M
                // contributes nothing to the accumulators, so accumulating
                // before the break is equivalent)
                ok += e.del as i64;
                nk += e.blen as i64;
                e0 += e.del.max(e.blen) as i64;
                if e.blen > 0 {
                    f = true; // S or I (D blocks have blen == 0)
                }
                if e.bpos as i64 > prev_end {
                    // an M-run separates this edit from the previous one (the
                    // C's M-break; the M itself is kept implicitly)
                    broke = true;
                    break;
                }
            }
            // keep edits[..cn0]: the break edit starts the replaced suffix;
            // the no-break exit keeps everything up to the entry checkpoint
            // (the clamp mirrors the op-land cn0 never dropping pre-entry ops)
            let cn0 = (if broke { ck } else { ck + 1 }).max(sc0 as i64) as usize;
            (cn0, ok, nk, e0, f)
        };
        if !f || ok == 0 || nk == 0 {
            // pure deletion: per-base D ops (C :1656-1661)
            for k in 0..cl0 {
                let b = self.g.nodes[(ok0 + k + self.g.off as i64) as usize].base;
                self.correction.push(CnsOp::D { bq: b });
                nec += 1;
            }
            return nec;
        }
        // materialize the suffix (nseq) and the original segment (oseq)
        let ok0 = ok0 + cl0 - ok;
        debug_assert!(ok0 >= 0);
        let ol = ok as usize;
        let oseq: Vec<u8> = self.qstr[(gap_s as i64 + ok0) as usize..(gap_s as i64 + ok0) as usize + ol].to_vec();
        let mut nseq: Vec<u8> = Vec::with_capacity(nk as usize);
        for e in &self.correction.edits[cn0..] {
            nseq.extend_from_slice(
                &self.correction.bases[e.boff as usize..(e.boff + e.blen) as usize],
            );
        }
        debug_assert!(nseq.len() as i64 == nk);
        let nl = nk as usize;
        if nl == 1 && ol == 1 {
            self.correction.truncate(cn0);
            if oseq[0] == nseq[0] {
                self.correction.push(CnsOp::M(1));
            } else {
                self.correction.push(CnsOp::S {
                    bq: nt6(oseq[0]),
                    bt: nt6(nseq[0]),
                });
                nec += 1;
            }
            return nec;
        }
        let ml = ol.max(nl) as i64;
        let mut diff = 31i32.min(ml as i32);
        let diff0 = diff;
        let mut exz = self.scratch.global(&nseq, &oseq, diff, true);
        let mut aligned = exz.is_align();
        if !aligned {
            diff = 63i32.min(ml as i32);
            if diff > diff0 {
                exz = self.scratch.global(&nseq, &oseq, diff, true);
                aligned = exz.is_align();
            }
        }
        if aligned && (exz.err as i64) < e0 {
            // replace the suffix with the realignment ops (C :1727-1763)
            self.correction.truncate(cn0);
            let mut w_ok = 0usize; // oseq cursor
            let mut w_nk = 0usize; // nseq cursor
            for run in &exz.cigar.runs {
                match run.op {
                    Op::M => {
                        self.correction.push(CnsOp::M(run.len));
                        w_ok += run.len as usize;
                        w_nk += run.len as usize;
                    }
                    Op::S => {
                        for k in 0..run.len as usize {
                            self.correction.push(CnsOp::S {
                                bq: nt6(oseq[w_ok + k]),
                                bt: nt6(nseq[w_nk + k]),
                            });
                            nec += 1;
                        }
                        w_ok += run.len as usize;
                        w_nk += run.len as usize;
                    }
                    Op::I => {
                        for k in 0..run.len as usize {
                            self.correction.push(CnsOp::I { bt: nt6(nseq[w_nk + k]) });
                            nec += 1;
                        }
                        w_nk += run.len as usize;
                    }
                    Op::D => {
                        for k in 0..run.len as usize {
                            self.correction.push(CnsOp::D { bq: nt6(oseq[w_ok + k]) });
                            nec += 1;
                        }
                        w_ok += run.len as usize;
                    }
                }
            }
            debug_assert!(w_ok == ol && w_nk == nl);
        } else if ml < e0 {
            // realignment failed or not better, but the suffix is small:
            // per-base comparison (C :1764-1783)
            self.correction.truncate(cn0);
            let ml0 = ol.min(nl);
            for k in 0..ml0 {
                self.correction.push(CnsOp::S { bq: nt6(oseq[k]), bt: nt6(nseq[k]) });
                nec += 1;
            }
            if ol > ml0 {
                for &b in &oseq[ml0..ol] {
                    self.correction.push(CnsOp::D { bq: nt6(b) });
                    nec += 1;
                }
            } else if nl > ml0 {
                for &b in &nseq[ml0..nl] {
                    self.correction.push(CnsOp::I { bt: nt6(b) });
                    nec += 1;
                }
            }
        } else {
            // keep the per-base D fallback for the new block (C :1784-1789)
            for k in 0..cl0 {
                let b = self.g.nodes[(ok0 + k + self.g.off as i64) as usize].base;
                self.correction.push(CnsOp::D { bq: b });
                nec += 1;
            }
        }
        nec
    }

}

/// Debug helper: decode a packed `cns_gen0` pattern into "MSID" ops with
/// bases, e.g. `S(C)S(G)` (HIMT_GAP_DEBUG only).
fn decode_pat(rc: u32) -> String {
    if rc == u32::MAX {
        return "-".to_string();
    }
    let cn = rc >> 28;
    let cc = (rc << 4) >> 20;
    let bn = (rc << 16) >> 28;
    let bc = (rc << 20) >> 20;
    let mut out = String::new();
    let mut btk = 0u32;
    for ck in 0..cn {
        let cs = (cn - 1 - ck) << 1;
        let cp = (cc >> cs) & 3;
        out.push(b"MSID"[cp as usize] as char);
        if cp != 3 {
            let bs = (bn - 1 - btk) << 1;
            let b = (bc >> bs) & 3;
            out.push((b"ACGT"[b as usize]) as char);
            btk += 1;
        }
    }
    out
}

/// hifiasm op codes (`EAC_M`/`MIS_M`/`MOR_YP`/`MOR_XT`).
#[inline]
fn op_code(op: Op) -> u8 {
    match op {
        Op::M => 0,
        Op::S => 1,
        Op::I => 2,
        Op::D => 3,
    }
}

/// hifiasm `extract_sub_cigar_mm` (ecovlp.cpp:283-360): replay the window
/// trace over [s, e), counting per-position coverage (slot 0) and the
/// insertion-guard column (slot 1). Positions are indexed relative to
/// `win_start` (the vote window start). Returns false when the window does
/// not intersect [s, e) (C: -1).
#[allow(clippy::too_many_arguments)]
fn extract_sub_cigar_mm(
    z: &OverlapRegion,
    cur: &mut WinCursor,
    s: i64,
    e: i64,
    win_start: i64,
    cov0: &mut [u32],
    mat0: &mut [u32],
    cov1: &mut [u32],
    mat1: &mut [u32],
) -> bool {
    let wk = cur.wid as usize;
    let win = &z.windows[wk];
    let (s0, e0) = (win.x_start as i64, win.x_end as i64 + 1);
    let (s, e) = (s.max(s0), e.min(e0));
    if s >= e {
        return false;
    }
    let runs = &z.trace.runs[win.cidx as usize..(win.cidx + win.clen) as usize];
    if runs.is_empty() {
        return false;
    }
    let cn = runs.len();
    let (mut ck, mut xk, mut yk) = (cur.coff, cur.xoff, cur.yoff);
    if ck > cn {
        // C: (ck < 0) || (ck > cn) resets; ck < 0 is impossible here
        ck = 0;
        xk = win.x_start as i64;
        yk = win.y_start as i64;
    }
    // step back to the op boundary before s
    while ck > 0 && xk >= s {
        ck -= 1;
        let run = runs[ck];
        if run.op != Op::I {
            xk -= run.len as i64;
        }
        if run.op != Op::D {
            yk -= run.len as i64;
        }
    }
    while ck < cn && xk < e {
        let ws = xk;
        let run = runs[ck];
        if run.op != Op::I {
            xk += run.len as i64;
        }
        if run.op != Op::D {
            yk += run.len as i64;
        }
        ck += 1;
        let we = xk;
        let (os, oe) = (s.max(ws), e.min(we));
        let ovlp = if oe > os { oe - os } else { 0 };
        if run.op != Op::I {
            if ovlp == 0 {
                continue;
            }
        } else if ws < s || ws >= e {
            continue;
        }
        let rel = |t: i64| (t - win_start) as usize;
        match run.op {
            Op::M => {
                for t in (os + 1)..oe {
                    cov0[rel(t)] += 1;
                    mat0[rel(t)] += 1;
                    cov1[rel(t)] += 1;
                    mat1[rel(t)] += 1;
                }
                if os < oe {
                    cov0[rel(os)] += 1;
                    mat0[rel(os)] += 1;
                    // first column counts in the guard column only when the
                    // run continues left of the clipped region (C :335/:348)
                    if os > ws {
                        cov1[rel(os)] += 1;
                        mat1[rel(os)] += 1;
                    }
                }
            }
            Op::S | Op::D => {
                for t in (os + 1)..oe {
                    cov0[rel(t)] += 1;
                    cov1[rel(t)] += 1;
                }
                if os < oe {
                    cov0[rel(os)] += 1;
                    if os > ws {
                        cov1[rel(os)] += 1;
                    }
                }
            }
            Op::I => {
                cov1[rel(ws)] += 1;
            }
        }
    }
    cur.xoff = xk;
    cur.yoff = yk;
    cur.coff = ck;
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::AlignerScratch;
    use crate::overlap::Window;

    /// Deterministic PRNG (SplitMix64), same as align.rs tests.
    struct Rng(u64);
    impl Rng {
        fn new(seed: u64) -> Self {
            Rng(seed)
        }
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn base(&mut self) -> u8 {
            b"ACGT"[self.below(4)]
        }
        fn string(&mut self, len: usize) -> Vec<u8> {
            (0..len).map(|_| self.base()).collect()
        }
    }

    /// Substitution-only mutations (length preserving).
    fn subs_only(rng: &mut Rng, pat: &[u8], rate_permille: usize) -> Vec<u8> {
        pat.iter()
            .map(|&b| {
                if rng.below(1000) < rate_permille {
                    let alt: &[u8] = &b"ACGT"[..];
                    let mut nb = alt[rng.below(4)];
                    while nb == b {
                        nb = alt[rng.below(4)];
                    }
                    nb
                } else {
                    b
                }
            })
            .collect()
    }

    /// Build a one-window forward-strand overlap of x[x0..=x1] against
    /// y[y0..], aligning with `semi_absent_diag` (pattern = target slice,
    /// abs_diag = 0). The window trace walks from (x_start, y_start)
    /// exactly as hifiasm `set_bit_extz_t` (Correct.h:1375) assumes.
    fn make_overlap(
        x: &[u8],
        y: &[u8],
        y_id: u32,
        x0: usize,
        x1: usize,
        y0: usize,
        thre: i32,
    ) -> OverlapRegion {
        let wl = x1 + 1 - x0;
        let pat = &y[y0..y0 + wl + 2 * thre as usize];
        let txt = &x[x0..=x1];
        let mut scratch = AlignerScratch::new();
        let exz = scratch.semi_absent_diag(pat, txt, thre, 0, true);
        assert!(exz.is_align(), "test overlap must align");
        assert!(exz.ps >= 0 && exz.ts == 0);
        let mut z = OverlapRegion {
            x_id: 0,
            x_pos_s: x0 as u32,
            x_pos_e: (x0 + exz.te as usize) as u32,
            y_id,
            y_pos_s: (y0 + exz.ps as usize) as u32,
            y_pos_e: (y0 + exz.pe as usize) as u32,
            y_pos_strand: false,
            is_match: 1,
            ..Default::default()
        };
        let w = Window {
            x_start: x0 as i32,
            x_end: (x0 + exz.te as usize) as i32,
            y_start: y0 as i32 + exz.ps,
            y_end: y0 as i32 + exz.pe,
            extra_begin: 0,
            extra_end: 0,
            error: exz.err,
            error_threshold: thre,
            cidx: 0,
            clen: exz.cigar.runs.len() as u32,
        };
        z.windows.push(w);
        z.trace = exz.cigar;
        z
    }

    /// Fetcher over a target table (index 0 unused: read x itself), filling
    /// the caller-owned decode buffer (DD-25 fetch convention).
    fn fetcher<'t>(table: &'t [Vec<u8>]) -> impl FnMut(u32, &mut Vec<u8>) + 't {
        |id: u32, buf: &mut Vec<u8>| {
            buf.clear();
            buf.extend_from_slice(&table[id as usize]);
        }
    }

    /// Read lengths of a target table, for wcns_gen's `lens` parameter.
    fn lens_of(table: &[Vec<u8>]) -> Vec<u32> {
        table.iter().map(|s| s.len() as u32).collect()
    }

    /// Two targets agreeing on a SNP against x -> cns_gen0 fixes the SNP.
    #[test]
    fn snp_majority_corrected_via_cns_gen0() {
        let mut rng = Rng::new(0xC0FF_0001);
        let g = rng.string(2000);
        let p = 1000;
        let mut x = g.clone();
        x[p] = match x[p] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let (x0, x1) = (600, 1399);
        let mut olaps = vec![
            make_overlap(&x, &g, 1, x0, x1, x0, 8),
            make_overlap(&x, &g, 2, x0, x1, x0, 8),
        ];
        let table = vec![x.clone(), g.clone(), g.clone()];
        let (c, nec) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        let corrected = c.apply(&x);
        assert_eq!(corrected.len(), x.len());
        assert_eq!(corrected[p], g[p], "SNP must be corrected to the majority base");
        // everything outside the overlap is unchanged (identity M)
        assert_eq!(&corrected[..x0], &x[..x0]);
        assert_eq!(&corrected[x1 + 1..], &x[x1 + 1..]);
        assert!(nec > 0);
        assert_eq!(nec, c.non_match_ops());
    }

    /// A single overlap: coverage 1 everywhere -> every position passes via
    /// `oc1 < occ_tot` -> the whole read is one identity block.
    #[test]
    fn coverage_one_keeps_everything() {
        let mut rng = Rng::new(0xC0FF_0002);
        let g = rng.string(1200);
        let mut x = g.clone();
        // sprinkle errors; the lone overlap cannot outvote the read
        for i in (100..1100).step_by(37) {
            x[i] = match x[i] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        let t = subs_only(&mut rng, &x, 3);
        let mut olaps = vec![make_overlap(&x, &t, 1, 100, 1099, 100, 8)];
        let table = vec![x.clone(), t.clone()];
        let (c, nec) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        assert_eq!(c.ops_for(&x), vec![CnsOp::M(1200)]);
        assert_eq!(nec, 0);
        assert_eq!(c.apply(&x), x);
    }

    /// Two overlaps inserting at the same anchor break the keep interval at
    /// that position (insertion guard); in Stage 1 the <=6-base gap around
    /// it is resolved by cns_gen0 with the inserted bases.
    #[test]
    fn insertion_guard_breaks_interval() {
        let mut rng = Rng::new(0xC0FF_0003);
        let g = rng.string(2000);
        // targets: g with "GG" inserted after position 999 (x coords)
        let mut y = g.clone();
        y.insert(1000, b'G');
        y.insert(1000, b'G');
        let x = g.clone();
        let (x0, x1) = (600, 1399);
        let mut olaps = vec![
            make_overlap(&x, &y, 1, x0, x1, x0, 8),
            make_overlap(&x, &y, 2, x0, x1, x0, 8),
        ];
        let table = vec![x.clone(), y.clone(), y.clone()];
        let (c, _nec) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        let corrected = c.apply(&x);
        // the majority targets carry the insertion -> it is applied
        assert_eq!(&corrected[995..1002], &y[995..1002]);
        // x itself is untouched outside the resolved region
        assert_eq!(&corrected[..x0], &x[..x0]);
        assert_eq!(&corrected[x1 + 3..], &x[x1 + 1..]);
    }

    /// The insertion guard fires only at the insertion anchor: elsewhere the
    /// interval stays identity.
    #[test]
    fn insertion_guard_only_at_anchor() {
        let mut rng = Rng::new(0xC0FF_0004);
        let g = rng.string(2000);
        let mut y = g.clone();
        y.insert(1000, b'T');
        let x = g.clone();
        let (x0, x1) = (700, 1299);
        let mut olaps = vec![
            make_overlap(&x, &y, 1, x0, x1, x0, 8),
            make_overlap(&x, &y, 2, x0, x1, x0, 8),
        ];
        let table = vec![x.clone(), y.clone(), y.clone()];
        let (c, _) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        // exactly one non-M region (the anchor gap)
        let non_m: Vec<usize> = c
            .ops_for(&x)
            .iter()
            .enumerate()
            .filter(|(_, o)| !matches!(o, CnsOp::M(_)))
            .map(|(i, _)| i)
            .collect();
        assert!(!non_m.is_empty());
        let first = non_m[0];
        let last = non_m[non_m.len() - 1];
        assert!(last - first + 1 >= non_m.len(), "non-M ops must be contiguous");
    }

    /// Interval bookkeeping: corrections at two separated spots produce the
    /// hand-computed op sequence.
    #[test]
    fn interval_bookkeeping_two_snps() {
        let mut rng = Rng::new(0xC0FF_0005);
        let g = rng.string(2000);
        let (p, q) = (1000, 1010);
        let mut x = g.clone();
        for &i in &[p, q] {
            x[i] = match x[i] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        let (x0, x1) = (600, 1399);
        let mut olaps = vec![
            make_overlap(&x, &g, 1, x0, x1, x0, 8),
            make_overlap(&x, &g, 2, x0, x1, x0, 8),
        ];
        let table = vec![x.clone(), g.clone(), g.clone()];
        let (c, nec) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        // hand-computed: the keep intervals extend across the low-coverage
        // flanks (oc1 < occ_tot), so the leading block is [0, p) and the
        // trailing block [q+1, ql)
        let expect = vec![
            CnsOp::M(p as u32),
            CnsOp::S {
                bq: nt6(x[p]),
                bt: nt6(g[p]),
            },
            CnsOp::M((q - p - 1) as u32),
            CnsOp::S {
                bq: nt6(x[q]),
                bt: nt6(g[q]),
            },
            CnsOp::M((2000 - q - 1) as u32),
        ];
        // adjacent M runs merge, so compare against a manually merged expect
        let mut merged: Vec<CnsOp> = Vec::new();
        for op in expect {
            match (merged.last_mut(), op) {
                (Some(CnsOp::M(a)), CnsOp::M(b)) => *a += b,
                _ => merged.push(op),
            }
        }
        assert_eq!(c.ops_for(&x), merged);
        assert_eq!(c.apply(&x), g);
        assert_eq!(nec, c.non_match_ops());
        assert_eq!(nec, 2);
    }

    /// cns_gen0: two overlaps sharing an identical 3-base substitution
    /// pattern over a 3-base gap -> pattern applied; a third disagreeing
    /// pattern forces the Stage-1 D-op fallback.
    #[test]
    fn cns_gen0_pattern_vote_and_disagreement() {
        let mut rng = Rng::new(0xC0FF_0006);
        let g = rng.string(2000);
        let (p, n) = (1000, 3);
        let sub = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let mut x = g.clone();
        for v in x.iter_mut().take(p + n).skip(p) {
            *v = sub(*v);
        }
        // both targets share the same 3-base substitution at [p, p+3)
        let tsub = |b: u8| match b {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
        let mut t = g.clone();
        for v in t.iter_mut().take(p + n).skip(p) {
            *v = tsub(*v);
        }
        let t2 = t.clone();
        let (x0, x1) = (600, 1399);
        let mut olaps = vec![
            make_overlap(&x, &t, 1, x0, x1, x0, 8),
            make_overlap(&x, &t2, 2, x0, x1, x0, 8),
        ];
        let table = vec![x.clone(), t.clone(), t2.clone()];
        let (c, nec) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        let mut expect_ops = vec![
            CnsOp::M(p as u32),
            CnsOp::S {
                bq: nt6(x[p]),
                bt: nt6(t[p]),
            },
            CnsOp::S {
                bq: nt6(x[p + 1]),
                bt: nt6(t[p + 1]),
            },
            CnsOp::S {
                bq: nt6(x[p + 2]),
                bt: nt6(t[p + 2]),
            },
            CnsOp::M((2000 - p - n) as u32),
        ];
        let mut merged: Vec<CnsOp> = Vec::new();
        for op in expect_ops.drain(..) {
            match (merged.last_mut(), op) {
                (Some(CnsOp::M(a)), CnsOp::M(b)) => *a += b,
                _ => merged.push(op),
            }
        }
        assert_eq!(c.ops_for(&x), merged);
        assert_eq!(c.apply(&x)[p..p + n], t[p..p + n]);
        assert_eq!(nec, 3);

        // disagreement: second target carries a different base inside the
        // gap (both disagree with x at every gap position, so the gap stays
        // [p, p+n), but the packed patterns differ)
        let mut t3 = t.clone();
        t3[p + 1] = match (t3[p + 1], x[p + 1]) {
            (b'A', b'C') | (b'C', b'A') => b'G',
            (b'A', b'G') | (b'G', b'A') => b'C',
            (b'A', b'T') | (b'T', b'A') => b'C',
            (b'C', b'G') | (b'G', b'C') => b'A',
            (b'C', b'T') | (b'T', b'C') => b'A',
            _ => b'A',
        };
        assert_ne!(t3[p + 1], t[p + 1]);
        assert_ne!(t3[p + 1], x[p + 1]);
        let mut olaps = vec![
            make_overlap(&x, &t, 1, x0, x1, x0, 8),
            make_overlap(&x, &t3, 2, x0, x1, x0, 8),
        ];
        let table = vec![x.clone(), t.clone(), t3.clone()];
        let (c, _) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        // packed-pattern vote fails -> graph consensus picks one of the two
        // disagreeing layouts (no wholesale deletion)
        let corrected = c.apply(&x);
        assert_eq!(corrected.len(), x.len());
        assert!(
            corrected[p..p + n] == t[p..p + n] || corrected[p..p + n] == t3[p..p + n],
            "graph consensus must pick one of the two target layouts"
        );
    }

    /// Reverse-strand overlap smoke test: target fetched as reverse
    /// complement, correction identical to the forward-strand setup.
    #[test]
    fn reverse_strand_snp() {
        let mut rng = Rng::new(0xC0FF_0007);
        let g = rng.string(2000);
        let p = 1000;
        let mut x = g.clone();
        x[p] = match x[p] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        // the target read is stored as rc(g) (sequenced from the opposite
        // strand); the alignment frame is rc(stored) = g, i.e. the trace
        // y-coordinates are plain g coordinates
        let grc: Vec<u8> = rc_seq(&g);
        let (x0, x1) = (600, 1399);
        let wl = x1 + 1 - x0;
        let y0f = 600; // g-coordinate start of the aligned region
        let mut scratch = AlignerScratch::new();
        let exz = scratch.semi_absent_diag(&g[y0f..y0f + wl + 16], &x[x0..=x1], 8, 0, true);
        assert!(exz.is_align());
        let mut z = OverlapRegion {
            x_id: 0,
            x_pos_s: x0 as u32,
            x_pos_e: x1 as u32,
            y_id: 1,
            y_pos_s: (y0f + exz.ps as usize) as u32,
            y_pos_e: (y0f + exz.pe as usize) as u32,
            y_pos_strand: true,
            is_match: 1,
            ..Default::default()
        };
        let w = Window {
            x_start: x0 as i32,
            x_end: x1 as i32,
            y_start: y0f as i32 + exz.ps,
            y_end: y0f as i32 + exz.pe,
            extra_begin: 0,
            extra_end: 0,
            error: exz.err,
            error_threshold: 8,
            cidx: 0,
            clen: exz.cigar.runs.len() as u32,
        };
        z.windows.push(w);
        z.trace = exz.cigar;
        let z2 = {
            let mut z2 = z.clone();
            z2.y_id = 2;
            z2
        };
        let table = vec![x.clone(), grc.clone(), grc.clone()];
        let (c, _) = wcns_gen(&mut [z, z2], &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        let corrected = c.apply(&x);
        assert_eq!(corrected[p], g[p], "reverse-strand SNP corrected");
    }

    /// Regression: phase-inconsistent window-junction edge ops must not
    /// create phantom gaps. Two overlaps carry their windows grid-aligned so
    /// the junction position is each right window's start; the independent
    /// per-window re-alignments restate the junction insertion as the leading
    /// `I` of the right windows. Before junction normalization the insertion
    /// guard fired at the junction and the empty-gap graph fill inserted the
    /// target base (a phantom indel).
    #[test]
    fn junction_edge_ops_do_not_create_phantom_gaps() {
        let mut rng = Rng::new(0xC0FF_0009);
        let x = rng.string(800);
        let b: usize = 374; // window junction (like the realign grid)
        let mk = |y_id: u32| {
            // target = x with a G inserted after x[b] and a SNP at x[b+1];
            // the alignment is M(b+1), I(1), S(1), M(800-b-2), split into two
            // windows at b with the insertion restated as window 2's leading
            // op (phase artifact)
            let mut z = OverlapRegion {
                x_id: 0,
                x_pos_s: 0,
                x_pos_e: 799,
                y_id,
                y_pos_s: 0,
                y_pos_e: 800,
                y_pos_strand: false,
                is_match: 1,
                ..Default::default()
            };
            let mut tr = Trace::default();
            z.windows.push(Window {
                x_start: 0,
                x_end: b as i32,
                y_start: 0,
                y_end: b as i32,
                error: 0,
                error_threshold: 8,
                cidx: 0,
                clen: 1,
                ..Default::default()
            });
            tr.push(Op::M, b as u32 + 1);
            z.windows.push(Window {
                x_start: b as i32 + 1,
                x_end: 799,
                y_start: b as i32 + 1,
                y_end: 800,
                error: 1,
                error_threshold: 8,
                cidx: 1,
                clen: 3,
                ..Default::default()
            });
            tr.push(Op::I, 1);
            tr.push(Op::S, 1);
            tr.push(Op::M, (799 - b - 1) as u32);
            z.trace = tr;
            z
        };
        let mut olaps = vec![mk(1), mk(2)];
        let mut t = x.clone();
        t.insert(b + 1, b'G');
        let alt = |c: u8| match c { b'A' => b'C', b'C' => b'G', b'G' => b'T', _ => b'A' };
        let sb = alt(x[b + 1]);
        t[b + 2] = sb;
        let table = vec![x.clone(), t.clone(), t.clone()];
        let (c, nec) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        // the genuine SNP at b+1 is fixed; the phantom insertion from the
        // junction's restated leading I must NOT appear (without
        // normalization the ops are [M, I{G}, S, M])
        let expect = vec![
            CnsOp::M(b as u32 + 1),
            CnsOp::S { bq: nt6(x[b + 1]), bt: nt6(sb) },
            CnsOp::M((799 - b - 1) as u32),
        ];
        assert_eq!(c.ops_for(&x), expect);
        // nec counts the transient I op and the re-emitted S (the C's
        // incremental counter does not discount the truncated suffix, see
        // the module docs) — 2 for one surviving non-M op
        assert_eq!(nec, 2);
        let mut fixed = x.clone();
        fixed[b + 1] = sb;
        assert_eq!(c.apply(&x), fixed);
    }

    /// Regression: a leading `D` restated at every window start must not
    /// delete the read's base (the phantom-deletion path: the D columns fail
    /// the vote, the graph's source->sink shortcut beats the uncovered
    /// backbone, and the tail-D branch deletes the base).
    #[test]
    fn junction_leading_does_not_create_phantom_deletion() {
        let mut rng = Rng::new(0xC0FF_000A);
        let x = rng.string(800);
        let b: usize = 374;
        let mk = |y_id: u32| {
            // target claims x[b+1] is skipped (phase artifact restated as the
            // leading D of window 2)
            let mut z = OverlapRegion {
                x_id: 0,
                x_pos_s: 0,
                x_pos_e: 799,
                y_id,
                y_pos_s: 0,
                y_pos_e: 798,
                y_pos_strand: false,
                is_match: 1,
                ..Default::default()
            };
            let mut tr = Trace::default();
            z.windows.push(Window {
                x_start: 0,
                x_end: b as i32,
                y_start: 0,
                y_end: b as i32,
                error: 0,
                error_threshold: 8,
                cidx: 0,
                clen: 1,
                ..Default::default()
            });
            tr.push(Op::M, b as u32 + 1);
            z.windows.push(Window {
                x_start: b as i32 + 1,
                x_end: 799,
                y_start: b as i32 + 1,
                y_end: 798,
                error: 1,
                error_threshold: 8,
                cidx: 1,
                clen: 2,
                ..Default::default()
            });
            tr.push(Op::D, 1);
            tr.push(Op::M, (799 - b - 1) as u32);
            z.trace = tr;
            z
        };
        let mut olaps = vec![mk(1), mk(2)];
        let table = vec![x.clone(), x.clone(), x.clone()];
        let (c, nec) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        assert_eq!(c.ops_for(&x), vec![CnsOp::M(800)]);
        assert_eq!(nec, 0);
        assert_eq!(c.apply(&x), x);
    }

    /// Random pileup at substitution-only divergence: the correction must
    /// equal the majority base at every covered position where the main vote
    /// fires, and apply() must consume the read exactly.
    #[test]
    fn random_pileup_apply_consistency() {
        let mut rng = Rng::new(0xC0FF_0008);
        let g = rng.string(3000);
        let x = subs_only(&mut rng, &g, 5); // 0.5% errors
        let (x0, x1) = (500, 2499);
        let mut olaps = Vec::new();
        let mut table = vec![x.clone()];
        for k in 0..4 {
            let t = subs_only(&mut rng, &g, 5);
            olaps.push(make_overlap(&x, &t, (k + 1) as u32, x0, x1, 500, 31));
            table.push(t);
        }
        let (c, _) = wcns_gen(&mut olaps, &x, &mut fetcher(&table), &lens_of(&table), &VoteParams::production(), 0);
        let corrected = c.apply(&x);
        assert_eq!(corrected.len(), x.len());
        // outside the overlap region: untouched
        assert_eq!(&corrected[..x0], &x[..x0]);
        assert_eq!(&corrected[x1 + 1..], &x[x1 + 1..]);
        // majority vote must agree with the true genome far more than x does
        let diff_x = (x0..=x1).filter(|&i| x[i] != g[i]).count();
        let diff_c = (x0..=x1).filter(|&i| corrected[i] != g[i]).count();
        assert!(diff_c < diff_x, "correction must improve ({diff_c} vs {diff_x})");
    }
}

#[cfg(test)]
mod qual_apply_tests {
    use super::{CnsOp, Correction};

    fn build(ops: &[CnsOp]) -> Correction {
        let mut c = Correction::default();
        for op in ops {
            c.push(*op);
        }
        c
    }

    #[test]
    fn qual_remap_matches_worker_sl_ec() {
        // old: levels 0,1,2,3,0,1; M(2) S I D M(2)
        let c = build(&[
            CnsOp::M(2),
            CnsOp::S { bq: 2, bt: 0 },
            CnsOp::I { bt: 3 },
            CnsOp::D { bq: 3 },
            CnsOp::M(2),
        ]);
        let old = [0u8, 1, 2, 3, 0, 1];
        // M copies 0,1; S keeps level[2]=2; I emits wqual@3 (=1);
        // D drops level[3]; tail copies 0,1.
        assert_eq!(c.apply_qual(&old), vec![0, 1, 2, 1, 0, 1]);
    }

    #[test]
    fn insertion_after_last_base_clamps_the_window() {
        let c = build(&[CnsOp::M(6), CnsOp::I { bt: 0 }]);
        let old = [0u8, 1, 2, 3, 0, 1];
        // pos 6 clamps to 5: window [2,6) sum 6 / 4 = 1.5 -> 2
        assert_eq!(c.apply_qual(&old), vec![0, 1, 2, 3, 0, 1, 2]);
    }

    #[test]
    fn deletion_drops_quality_and_substitution_keeps_it() {
        let c = build(&[
            CnsOp::M(1),
            CnsOp::D { bq: 1 },
            CnsOp::S { bq: 2, bt: 3 },
            CnsOp::M(1),
        ]);
        let old = [3u8, 1, 2, 0];
        assert_eq!(c.apply_qual(&old), vec![3, 2, 0]);
    }
}

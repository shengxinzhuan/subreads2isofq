//! Overlap region types, the diagonal prediction map, and minimap2 conversion.
//!
//! Ports of hifiasm 0.25.0's `window_list` (`Hash_Table.h:54-62`), `overlap_region`
//! (`Hash_Table.h:78-110`), and the `Fake_Cigar` + `y_start_offset` diagonal
//! prediction used to seed window alignments (`Hash_Table.h:165-185`).

use crate::trace::{Op, Trace};

/// One aligned window of an overlap (hifiasm: `window_list`, `Hash_Table.h:54-62`).
/// x = the read being corrected (the query), y = the target read.
///
/// PORTING (coordinate frame): as in hifiasm, y coordinates are kept in the
/// ALIGNMENT frame of the target — the frame of the sequence slice the window was
/// aligned against (`recover_UC_Read_sub_region`, Process_Read.cpp:524). For
/// reverse-strand overlaps (`y_pos_strand == true`) that slice is the
/// reverse complement of the stored target read, so y coordinates are then
/// reverse-complement coordinates of the stored read. This mirrors the C code,
/// where the same convention keeps all anchor arithmetic (`y_end + 1`,
/// `y_start - 1`, trace walking) strand-agnostic.
#[derive(Clone, Debug, Default)]
pub struct Window {
    /// INCLUSIVE window span on the self read x.
    pub x_start: i32,
    /// INCLUSIVE window span on the self read x.
    pub x_end: i32,
    /// INCLUSIVE span on the target y, in the alignment frame (see above).
    pub y_start: i32,
    /// INCLUSIVE span on the target y, in the alignment frame (see above).
    pub y_end: i32,
    /// Ambiguous ('N') pattern padding before the recovered target slice
    /// (hifiasm `extra_begin`; passed as `abs_diag` to the semi aligner).
    pub extra_begin: i16,
    /// Ambiguous ('N') pattern padding after the recovered target slice
    /// (hifiasm `extra_end`).
    pub extra_end: i16,
    /// Edit count of the window alignment; `i32::MAX` = unaligned placeholder
    /// (hifiasm uses `INT16_MAX`, see `is_ualn_win`, Correct.h:1362).
    pub error: i32,
    /// Band threshold used for the window alignment (hifiasm `error_threshold`).
    pub error_threshold: i32,
    /// Start of this window's trace slice in the parent [`OverlapRegion`]'s flat
    /// trace (`cidx`..`cidx + clen`, in runs).
    pub cidx: u32,
    /// Length of this window's trace slice (0 = no cigar materialized).
    pub clen: u32,
}

/// hifiasm: `is_ualn_win` (Correct.h:1362), widened to i32::MAX.
#[inline]
pub fn is_unaligned_win(w: &Window) -> bool {
    w.error == i32::MAX && w.clen == 0 && w.extra_end < 0
}

/// An overlap between the read being corrected (x) and a target read (y)
/// (hifiasm: `overlap_region`, `Hash_Table.h:78-110`). All coordinates INCLUSIVE.
#[derive(Clone, Debug, Default)]
pub struct OverlapRegion {
    /// Read id of x (the read being corrected).
    pub x_id: u32,
    /// INCLUSIVE overlap span on x.
    pub x_pos_s: u32,
    /// INCLUSIVE overlap span on x.
    pub x_pos_e: u32,
    /// Read id of y (the target).
    pub y_id: u32,
    /// INCLUSIVE overlap span on y, in the alignment frame (see [`Window`]).
    pub y_pos_s: u32,
    /// INCLUSIVE overlap span on y, in the alignment frame (see [`Window`]).
    pub y_pos_e: u32,
    /// true = the target is reverse-complemented relative to x.
    pub y_pos_strand: bool,
    /// Chain score; from the minimap2 mapping score in this port
    /// (hifiasm: chaining score / scratch index).
    pub shared_seed: i32,
    /// Total x-bases covered by aligned windows (hifiasm `align_length`).
    pub align_length: u32,
    /// 0 = dropped, 1 = realigned OK (hifiasm `is_match`).
    pub is_match: u8,
    /// hifiasm `without_large_indel`; cleared after realignment.
    pub without_large_indel: bool,
    /// Aligned windows of this overlap (hifiasm `w_list`).
    pub windows: Vec<Window>,
    /// Flat trace storage; windows slice into it via `cidx`/`clen`
    /// (hifiasm `w_list.c`).
    pub trace: Trace,
    /// Total error estimate over the whole overlap (hifiasm reuses
    /// `non_homopolymer_errors` for this; we use an explicit field).
    pub total_errors: u32,
    /// Diagonal prediction map x -> y (replacement for hifiasm's `f_cigar`;
    /// stored in the overlap just like the C `overlap_region.f_cigar`).
    pub diag: DiagonalMap,
}

// ---------------------------------------------------------------------------
// Diagonal map (replacement for hifiasm `Fake_Cigar` + `y_start_offset`,
// Hash_Table.h:165-185)
// ---------------------------------------------------------------------------

/// Piecewise-linear map from x position to predicted y position, built from an
/// alignment CIGAR. Replaces hifiasm's `f_cigar` (piecewise-constant shifts from
/// chain anchors); ours is derived from the (finer-grained) minimap2 CIGAR.
///
/// Knots are `(x_pos, y_pos)` in the same frame as the cigar that produced them,
/// sorted by x ascending. y coordinates follow the [`Window`] frame convention.
#[derive(Clone, Debug, Default)]
pub struct DiagonalMap {
    pub pts: Vec<(i32, i64)>,
}

impl DiagonalMap {
    /// Build the map by walking `cigar` from `(x0, y0)`.
    ///
    /// Op consumption follows the [`crate::trace::Op`] convention:
    /// M/S: `x += 1, y += 1`; I (more pattern): `y += 1`; D (more text): `x += 1`.
    /// A knot is recorded at the start of every run plus the final end point.
    ///
    /// `strand_rev` mirrors every y coordinate (`y_len - 1 - y`), converting a
    /// cigar walked in ascending target coordinates (minimap2 reverse strand) into
    /// the target's alignment frame; knot x order is unaffected.
    ///
    /// hifiasm equivalent: `gen_fake_cigar` (Hash_Table.cpp:86-110) builds knots
    /// of `(x_pos, y_shift)` from chain anchors; here knots are absolute `(x, y)`
    /// from a CIGAR, and `y_at` returns absolute y (hifiasm's `y_start_offset`
    /// returns the shift; callers there add `(x - x_pos_s) + y_pos_s`).
    pub fn from_cigar(x0: i32, y0: i32, cigar: &Trace, strand_rev: bool, y_len: i32) -> Self {
        let mirror = |y: i64| {
            if strand_rev {
                y_len as i64 - 1 - y
            } else {
                y
            }
        };
        let mut pts = Vec::with_capacity(cigar.runs.len() + 1);
        let (mut x, mut y) = (x0 as i64, y0 as i64);
        pts.push((x0, mirror(y)));
        for (op, len) in cigar.iter() {
            match op {
                Op::M | Op::S => {
                    x += len as i64;
                    y += len as i64;
                }
                Op::I => y += len as i64,
                Op::D => x += len as i64,
            }
            pts.push((x as i32, mirror(y)));
        }
        DiagonalMap { pts }
    }

    /// Predicted y position for x, linearly interpolated between knots and
    /// clamped to the end knots outside their span.
    ///
    /// hifiasm equivalent: `y_start_offset` (Hash_Table.h:165) — piecewise
    /// CONSTANT shift between anchor knots; this port interpolates linearly
    /// because the knots come from a base-level CIGAR (design decision for the
    /// minimap2-based pipeline).
    pub fn y_at(&self, x: i32) -> i64 {
        let pts = &self.pts;
        if pts.is_empty() {
            // PORTING: hifiasm would error out; an identity map is the only
            // sensible fallback when no prediction exists.
            return x as i64;
        }
        let x = x as i64;
        if x <= pts[0].0 as i64 {
            return pts[0].1;
        }
        let last = pts[pts.len() - 1];
        if x >= last.0 as i64 {
            return last.1;
        }
        // last index with pts[i].0 <= x (at least one exists: pts[0])
        let i = pts.partition_point(|p| (p.0 as i64) <= x) - 1;
        let (x0, y0) = (pts[i].0 as i64, pts[i].1);
        let (x1, y1) = (pts[i + 1].0 as i64, pts[i + 1].1);
        if x1 == x0 {
            // vertical segment (pure I/D run): step to the far end
            return y1;
        }
        y0 + (x - x0) * (y1 - y0) / (x1 - x0)
    }
}

// ---------------------------------------------------------------------------
// minimap2 conversion
// ---------------------------------------------------------------------------

/// Reverse complement (hifiasm: `RC_CHAR` complement table, Process_Read.cpp).
pub(crate) fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' | b'U' | b'u' => b'A',
        _ => b'N',
    }
}

/// Reverse complement of a sequence.
pub fn rc_seq(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| comp_base(b)).collect()
}

/// Convert a minimap2-rs `Mapping` (query = self read x, target = other read y)
/// into an [`OverlapRegion`] plus its [`DiagonalMap`].
///
/// CIGAR convention mapping (minimap2 SAM ops, query vs reference): `M`/`=`/`X`
/// consume both (`x += 1, y += 1`); `I` consumes query only (=> D op, more text);
/// `D`/`N` consume reference only (=> I op, more pattern). For reverse-strand
/// mappings the target coordinates are mirrored into the target's alignment frame
/// (`y = y_len - 1 - target_pos`), which equals hifiasm's RC-frame coordinates;
/// knot order stays x-ascending (y then decreases along the map).
///
/// Returns None if the mapping has no alignment/cigar or `target_id < 0`.
/// `shared_seed` = `alignment.alignment_score` falling back to `match_len`;
/// `align_length` = 0, `is_match` = 0 (filled by realignment).
pub fn from_minimap2(
    m: &minimap2::Mapping,
    x_id: u32,
    y_len: i32,
) -> Option<(OverlapRegion, DiagonalMap)> {
    let aln = m.alignment.as_ref()?;
    let cigar = aln.cigar.as_ref()?;
    if m.target_id < 0 || y_len <= 0 {
        return None;
    }
    let rev = m.strand == minimap2::Strand::Reverse;
    if m.query_start < 0 || m.query_end <= m.query_start || m.target_start < 0 || m.target_end <= m.target_start {
        return None;
    }

    // Translate the minimap2 cigar into our Op convention. minimap2-rs unpacks
    // the integer CIGAR as `(len, code)` with NUMERIC codes (minimap2's
    // integer cigar: 0=M, 1=I, 2=D, 3=N, 4=S, 5=H, 6=P, 7==, 8=X — see
    // minimap2-rs `Mapping::alignment.cigar`), NOT ASCII op letters.
    let mut trace = Trace::default();
    for &(len, code) in cigar {
        match code {
            0 | 7 => trace.push(Op::M, len),
            8 => trace.push(Op::S, len),
            // SAM I (query-only): consumes text (x) only => D
            1 => trace.push(Op::D, len),
            // SAM D/N (reference-only): consumes pattern (y) only => I
            2 | 3 => trace.push(Op::I, len),
            // 4=S / 5=H / 6=P clips consume nothing
            _ => {}
        }
    }
    let diag = DiagonalMap::from_cigar(m.query_start, m.target_start, &trace, rev, y_len);

    let (y_pos_s, y_pos_e) = if rev {
        (
            (y_len - m.target_end) as u32,
            (y_len - 1 - m.target_start) as u32,
        )
    } else {
        (m.target_start as u32, (m.target_end - 1) as u32)
    };
    let z = OverlapRegion {
        x_id,
        x_pos_s: m.query_start as u32,
        x_pos_e: (m.query_end - 1) as u32,
        y_id: m.target_id as u32,
        y_pos_s,
        y_pos_e,
        y_pos_strand: rev,
        shared_seed: aln.alignment_score.unwrap_or(m.match_len),
        align_length: 0,
        is_match: 0,
        // the converted CIGAR is the overlap's initial trace — realign
        // (`windows_from_cigar`) tiles it into windows, so it must be kept
        trace,
        diag: diag.clone(),
        ..Default::default()
    };
    Some((z, diag))
}

// ---------------------------------------------------------------------------
// Chain dedup (hifiasm: `dedup_chains`, ecovlp.cpp:2984)
// ---------------------------------------------------------------------------

/// Total window error over aligned windows (stand-in for hifiasm's
/// `non_homopolymer_errors` at dedup time).
fn total_window_errors(z: &OverlapRegion) -> i64 {
    z.windows
        .iter()
        .filter(|w| !is_unaligned_win(w))
        .map(|w| w.error as i64)
        .sum()
}

/// Dedup overlaps per `y_id`, keeping one representative (hifiasm: `dedup_chains`,
/// ecovlp.cpp:2984). Sorts by y_id and compacts in place, preserving the order
/// of the survivors.
///
/// Selection order (per the v1 spec): prefer `is_match == 1`, then the higher
/// score `sc = (x_pos_e + 1 - x_pos_s) - 12 * total_window_errors`, then the
/// larger x-span.
///
/// PORTING: the C code prefers the LOWER `is_match` (`z->is_match < mm_m`,
/// ecovlp.cpp:3003) — inverted vs. the spec — but at hifiasm's call site every
/// listed overlap already has `is_match == 1`, so the tiebreak is dead code
/// there. The spec's order is implemented as requested.
pub fn dedup_chains(overlaps: &mut Vec<OverlapRegion>) {
    if overlaps.len() <= 1 {
        return;
    }
    overlaps.sort_by_key(|z| z.y_id);
    let n = overlaps.len();
    let mut m = 0usize; // next write slot
    let mut l = 0usize; // current group start
    while l < n {
        let mut j = l;
        let mut best = l;
        while j < n && overlaps[j].y_id == overlaps[l].y_id {
            if chain_better(&overlaps[j], &overlaps[best]) {
                best = j;
            }
            j += 1;
        }
        if best != m {
            overlaps.swap(best, m);
        }
        m += 1;
        l = j;
    }
    overlaps.truncate(m);
}

fn chain_score(z: &OverlapRegion) -> i64 {
    z.x_pos_e as i64 + 1 - z.x_pos_s as i64 - 12 * total_window_errors(z)
}

fn chain_better(a: &OverlapRegion, b: &OverlapRegion) -> bool {
    if (a.is_match == 1) != (b.is_match == 1) {
        return a.is_match == 1;
    }
    let (sa, sb) = (chain_score(a), chain_score(b));
    if sa != sb {
        return sa > sb;
    }
    a.x_pos_e + 1 - a.x_pos_s > b.x_pos_e + 1 - b.x_pos_s
}

#[cfg(test)]
mod tests {
    use super::*;
    use minimap2::{Alignment, Mapping, Strand};

    fn m_run(len: u32) -> Trace {
        let mut t = Trace::default();
        t.push(Op::M, len);
        t
    }

    #[test]
    fn diagonal_map_linear_and_clamp() {
        let d = DiagonalMap::from_cigar(0, 5, &m_run(10), false, 100);
        assert_eq!(d.y_at(0), 5);
        assert_eq!(d.y_at(5), 10);
        assert_eq!(d.y_at(7), 12);
        assert_eq!(d.y_at(10), 15);
        assert_eq!(d.y_at(-3), 5); // clamp low
        assert_eq!(d.y_at(999), 15); // clamp high
    }

    #[test]
    fn diagonal_map_reverse_mirror() {
        // y_len 20, alignment walked y=5..15 ascending in target coords;
        // mirrored: y_at(0) = 14, y_at(10) = 4.
        let d = DiagonalMap::from_cigar(0, 5, &m_run(10), true, 20);
        assert_eq!(d.y_at(0), 14);
        assert_eq!(d.y_at(10), 4);
        assert_eq!(d.y_at(5), 9);
    }

    #[test]
    fn diagonal_map_interpolation_with_gap() {
        // M5 I2 M5 from (0,0): knots (0,0),(5,5),(5,7),(10,12)
        let mut t = Trace::default();
        t.push(Op::M, 5);
        t.push(Op::I, 2);
        t.push(Op::M, 5);
        let d = DiagonalMap::from_cigar(0, 0, &t, false, 100);
        assert_eq!(d.y_at(0), 0);
        assert_eq!(d.y_at(4), 4);
        assert_eq!(d.y_at(5), 7); // vertical segment steps to far end
        assert_eq!(d.y_at(7), 9);
        assert_eq!(d.y_at(10), 12);
    }

    fn make_mapping(strand: Strand, cigar: Vec<(u32, u8)>, score: Option<i32>) -> Mapping {
        Mapping {
            query_name: None,
            query_len: None,
            query_start: 10,
            query_end: 30,
            strand,
            target_name: None,
            target_len: 1000,
            target_start: 500,
            target_end: 520,
            target_id: 7,
            match_len: 20,
            block_len: 20,
            mapq: 60,
            is_primary: true,
            is_supplementary: false,
            is_spliced: false,
            trans_strand: None,
            alignment: Some(Alignment {
                nm: 0,
                cigar: Some(cigar),
                cigar_str: None,
                md: None,
                cs: None,
                alignment_score: score,
            }),
            segment_id: 0,
        }
    }

    #[test]
    fn from_minimap2_forward() {
        // minimap2-rs unpacks the integer CIGAR as NUMERIC codes:
        // 0=M, 1=I (query-only), 2=D (ref-only), 7==, 8=X.
        let m = make_mapping(Strand::Forward, vec![(10, 0), (5, 7), (5, 8)], Some(33));
        let (z, d) = from_minimap2(&m, 3, 1000).unwrap();
        assert_eq!((z.x_id, z.x_pos_s, z.x_pos_e), (3, 10, 29));
        assert_eq!((z.y_id, z.y_pos_s, z.y_pos_e), (7, 500, 519));
        assert!(!z.y_pos_strand);
        assert_eq!(z.shared_seed, 33);
        assert_eq!(z.align_length, 0);
        assert_eq!(z.is_match, 0);
        // M/= both advance diagonally; X advances diagonally too (as S op)
        assert_eq!(d.y_at(20), 510);
        // diag stored in the overlap too
        assert_eq!(z.diag.y_at(20), 510);
        // the converted CIGAR trace is stored (regression: it used to be lost);
        // adjacent M runs merge on push, so 10M+5= collapse into one 15M run
        let lens: Vec<u32> = z.trace.runs.iter().map(|r| r.len).collect();
        assert_eq!(lens, vec![15, 5]);
    }

    #[test]
    fn from_minimap2_reverse_mirrors_coords() {
        let m = make_mapping(Strand::Reverse, vec![(20, 0)], None);
        let (z, d) = from_minimap2(&m, 3, 1000).unwrap();
        assert!(z.y_pos_strand);
        // y_pos_s = y_len - target_end, y_pos_e = y_len - 1 - target_start
        assert_eq!((z.y_pos_s, z.y_pos_e), (480, 499));
        // falls back to match_len
        assert_eq!(z.shared_seed, 20);
        // knots: (10, 999-500=499) .. (30, 999-520=479)
        assert_eq!(d.y_at(10), 499);
        assert_eq!(d.y_at(30), 479);
        assert_eq!(d.y_at(20), 489);
    }

    #[test]
    fn from_minimap2_indel_cigar_knots() {
        // 5M 2I 15M forward from (10, 500). SAM 'I' (code 1) consumes the query
        // only (D op: x += 2); SAM 'D'/'N' (code 2/3) consume the reference
        // (I op). knots: (10,500), (15,505), (17,505), (32,520)
        let m = make_mapping(
            Strand::Forward,
            vec![(5, 0), (2, 1), (15, 0)],
            Some(1),
        );
        let (_, d) = from_minimap2(&m, 3, 1000).unwrap();
        assert_eq!(d.y_at(0), 500); // clamped to first knot
        assert_eq!(d.y_at(20), 508);
        // reference-consuming op maps to I: y advances
        let m = make_mapping(
            Strand::Forward,
            vec![(5, 0), (2, 2), (15, 0)],
            Some(1),
        );
        let (_, d) = from_minimap2(&m, 3, 1000).unwrap();
        // knots: (10,500),(15,505),(15,507),(30,522)
        assert_eq!(d.y_at(20), 512);
        assert_eq!(d.y_at(29), 521);
    }

    #[test]
    fn from_minimap2_skips_unaligned() {
        let mut m = make_mapping(Strand::Forward, vec![(20, 0)], None);
        m.alignment = None;
        assert!(from_minimap2(&m, 3, 1000).is_none());
        let mut m = make_mapping(Strand::Forward, vec![(20, b'M')], None);
        m.alignment = Some(Alignment {
            nm: 0,
            cigar: None,
            cigar_str: None,
            md: None,
            cs: None,
            alignment_score: None,
        });
        assert!(from_minimap2(&m, 3, 1000).is_none());
    }

    #[test]
    fn dedup_chains_keeps_best() {
        let mk = |y_id: u32, xs: u32, xe: u32, is_match: u8, errs: i32| {
            let mut z = OverlapRegion {
                y_id,
                x_pos_s: xs,
                x_pos_e: xe,
                is_match,
                ..Default::default()
            };
            if errs > 0 {
                z.windows.push(Window {
                    error: errs,
                    x_start: 0,
                    x_end: (xe - xs) as i32,
                    y_start: 0,
                    y_end: (xe - xs) as i32,
                    ..Default::default()
                });
            }
            z
        };
        let mut v = vec![
            mk(5, 0, 999, 1, 0),   // sc = 1000
            mk(5, 0, 1999, 1, 50), // sc = 2000 - 600 = 1400
            mk(9, 0, 499, 1, 0),   // different y_id, kept
        ];
        dedup_chains(&mut v);
        assert_eq!(v.len(), 2);
        assert_eq!(v[0].y_id, 5);
        assert_eq!(v[0].x_pos_e, 1999);
        assert_eq!(v[1].y_id, 9);
        // is_match preference
        let mut v = vec![mk(5, 0, 99, 1, 0), mk(5, 0, 4999, 0, 0)];
        dedup_chains(&mut v);
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].x_pos_e, 99);
    }

    #[test]
    fn is_unaligned_win_predicate() {
        let mut w = Window {
            error: i32::MAX,
            clen: 0,
            extra_end: -1,
            ..Default::default()
        };
        assert!(is_unaligned_win(&w));
        w.extra_end = 0;
        assert!(!is_unaligned_win(&w));
    }
}

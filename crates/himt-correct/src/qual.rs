//! hifiasm's 2-bit base-quality model, shared by the ONT correction path.
//!
//! The C quantizes every input quality to one of four levels at load
//! (`ha_compress_qual`, Process_Read.cpp:888-913, `sc_bn=2`) and never looks
//! at the ASCII string again:
//!
//! ```text
//! Q = ascii - 33;  level = first c with sc_tb[c] >= Q, clamped to 3
//! sc_tb = {10, 20, 30, 40, ...}
//! ```
//!
//! Levels feed `rphase_hc`'s quality gates (`gen_rphase_dp`, `push_info`) and
//! the per-op quality remap in `worker_sl_ec` (ecovlp.cpp:5965-6059).
//! Output decodes as `sc_tb[level] + 33 - 1`, i.e. only `*4>H`
//! (Assembly.cpp:922-923).

/// hifiasm `sc_tb` (Process_Read.h:262-264).
pub const SC_TB: [u8; 8] = [10, 20, 30, 40, 50, 60, 70, 80];
/// hifiasm `sc_bn` (Process_Read.h:266).
pub const SC_BN: u32 = 2;
/// hifiasm `sc_wn` (Process_Read.h:268): quality smoothing window.
pub const SC_WN: usize = 5;

/// Quantize one ASCII quality string to levels 0..=3 exactly like
/// `ha_compress_qual` with `bitn=2` and `sc_off=33`.
pub fn quantize(ascii: &[u8]) -> Vec<u8> {
    ascii
        .iter()
        .map(|&b| {
            let q = b.saturating_sub(33);
            // hifiasm keeps 4 levels (`bitu = 1<<sc_bn`); the first four
            // `sc_tb` entries are the only reachable ones.
            SC_TB
                .iter()
                .take((1usize << SC_BN) as usize)
                .position(|&t| t >= q)
                .unwrap_or((1usize << SC_BN) - 1) as u8
        })
        .collect()
}

/// One level to the byte hifiasm writes (`sc_tb[level] + 33 - 1`).
#[inline]
pub fn decode_level(level: u8) -> u8 {
    SC_TB[(level as usize).min(SC_TB.len() - 1)] + 32
}

/// Decode a whole level array for the corrected FASTQ.
pub fn decode_levels(levels: &[u8]) -> Vec<u8> {
    levels.iter().map(|&l| decode_level(l)).collect()
}

/// hifiasm `get_wqual` (Correct.cpp:9616-9645) on an in-memory level array.
///
/// `pos` is the read position (or, for the insertion quality in
/// `worker_sl_ec`, the old-read cursor at that insertion). Returns
/// `(tqual, wqual)`: the level at `pos` and the rounded minimum of the
/// 5-base sliding-window sums over `[pos+1-5, pos+5)` clamped to the read.
///
/// `pos == levels.len()` can occur for an insertion after the last base; the
/// C reads one past the end there (the buffer has spare capacity), so clamp
/// to the last base instead of panicking.
pub fn get_wqual(levels: &[u8], pos: usize) -> (u8, u8) {
    if levels.is_empty() {
        return (0, 0);
    }
    let l = levels.len();
    let s = (pos + 1).saturating_sub(SC_WN).min(l - 1);
    let e = (pos + SC_WN).min(l);

    // C indexes `va[pos]`; an insertion after the last base reads one past
    // the end, so clamp to the final base.
    let tqual = levels[pos.min(l - 1)];

    let mut k = s;
    let mut wk = 0usize;
    let mut wsc = 0u32;
    while k < e && wk < SC_WN {
        wsc += levels[k] as u32;
        wk += 1;
        k += 1;
    }
    let mut msc = wsc;
    while k < e {
        wsc -= levels[k - SC_WN] as u32;
        wsc += levels[k] as u32;
        if wsc < msc {
            msc = wsc;
        }
        k += 1;
    }
    let wqual = if wk == 0 {
        0
    } else {
        (msc as f64 / wk as f64).round() as u8
    };
    (tqual, wqual)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quantize_bins_match_the_c() {
        // Q10 -> 0, Q11..20 -> 1, Q21..30 -> 2, Q31+ -> 3
        let ascii = |q: u8| q + 33;
        let qs: Vec<u8> = [0, 10, 11, 20, 21, 30, 31, 40, 80]
            .iter()
            .map(|&q| ascii(q))
            .collect();
        assert_eq!(quantize(&qs), vec![0, 0, 1, 1, 2, 2, 3, 3, 3]);
    }

    #[test]
    fn decode_is_hifiasm_alphabet() {
        assert_eq!(decode_level(0), b'*');
        assert_eq!(decode_level(1), b'4');
        assert_eq!(decode_level(2), b'>');
        assert_eq!(decode_level(3), b'H');
        assert_eq!(decode_levels(&[3, 0, 2, 1]), b"H*>4".to_vec());
    }

    #[test]
    fn wqual_min_window_and_rounding() {
        // all-high read: wqual = 3
        assert_eq!(get_wqual(&[3; 20], 10), (3, 3));
        // a low base pulls only the windows that contain it
        let mut v = [3u8; 20];
        v[9] = 0;
        let (t, w) = get_wqual(&v, 9);
        assert_eq!(t, 0);
        // windows: [5,10) sum 12 /5 = 2.4 -> 2
        assert_eq!(w, 2);
        // far from the low base: min window sum 15 -> 3
        assert_eq!(get_wqual(&v, 18).1, 3);
    }

    #[test]
    fn wqual_short_read_uses_available_window() {
        // 3 bases, pos 0: s=0 e=3, wk=3, sum=6 -> 6/3=2
        assert_eq!(get_wqual(&[2, 2, 2], 0), (2, 2));
        // pos at the end: clamped to the last base, window [0,3)
        assert_eq!(get_wqual(&[3, 0, 3], 3), (3, 2));
    }

    #[test]
    fn wqual_rounds_half_up() {
        // 2-element window, sum 5 -> 2.5 -> C round() = 3
        let v = [3u8, 2];
        assert_eq!(get_wqual(&v, 1).1, 3);
    }
}

//! Protein-level primitives: six-frame translation, BLOSUM62 scoring and a
//! banded Smith-Waterman verifier. These back the tblastn-equivalent depth
//! estimation in `himt-extract`.

use std::path::Path;

use crate::fastx::{self, Record};

/// Standard genetic code, codons indexed by (base1 << 4) | (base2 << 2) | base3
/// with the 2-bit encoding A=0 C=1 G=2 T=3. `X` marks ambiguous input,
/// `*` marks stop codons.
const GENETIC_CODE: [u8; 64] = build_genetic_code();

const fn build_genetic_code() -> [u8; 64] {
    // Filled below via the standard code table; positions computed at compile
    // time. Stop = b'*', unknown = b'X'.
    let mut table = [b'X'; 64];
    // Stop codon indices: TAA=0x30, TAG=0x32, TGA=0x38 (first base most significant).
    let stops = [0x30usize, 0x32, 0x38];
    // Manual assignment per codon (index = b1*16 + b2*4 + b3 with A=0,C=1,G=2,T=3).
    table[0x00] = b'K'; // AAA
    table[0x01] = b'N'; // AAC
    table[0x02] = b'K'; // AAG
    table[0x03] = b'N'; // AAT
    table[0x04] = b'T'; // ACA
    table[0x05] = b'T'; // ACC
    table[0x06] = b'T'; // ACG
    table[0x07] = b'T'; // ACT
    table[0x08] = b'R'; // AGA
    table[0x09] = b'S'; // AGC
    table[0x0A] = b'R'; // AGG
    table[0x0B] = b'S'; // AGT
    table[0x0C] = b'I'; // ATA
    table[0x0D] = b'I'; // ATC
    table[0x0E] = b'M'; // ATG
    table[0x0F] = b'I'; // ATT
    table[0x10] = b'Q'; // CAA
    table[0x11] = b'H'; // CAC
    table[0x12] = b'Q'; // CAG
    table[0x13] = b'H'; // CAT
    table[0x14] = b'P'; // CCA
    table[0x15] = b'P'; // CCC
    table[0x16] = b'P'; // CCG
    table[0x17] = b'P'; // CCT
    table[0x18] = b'R'; // CGA
    table[0x19] = b'R'; // CGC
    table[0x1A] = b'R'; // CGG
    table[0x1B] = b'R'; // CGT
    table[0x1C] = b'L'; // CTA
    table[0x1D] = b'L'; // CTC
    table[0x1E] = b'L'; // CTG
    table[0x1F] = b'L'; // CTT
    table[0x20] = b'E'; // GAA
    table[0x21] = b'D'; // GAC
    table[0x22] = b'E'; // GAG
    table[0x23] = b'D'; // GAT
    table[0x24] = b'A'; // GCA
    table[0x25] = b'A'; // GCC
    table[0x26] = b'A'; // GCG
    table[0x27] = b'A'; // GCT
    table[0x28] = b'G'; // GGA
    table[0x29] = b'G'; // GGC
    table[0x2A] = b'G'; // GGG
    table[0x2B] = b'G'; // GGT
    table[0x2C] = b'V'; // GTA
    table[0x2D] = b'V'; // GTC
    table[0x2E] = b'V'; // GTG
    table[0x2F] = b'V'; // GTT
    table[0x30] = b'*'; // TAA (stop)
    table[0x31] = b'Y'; // TAC
    table[0x32] = b'*'; // TAG (stop)
    table[0x33] = b'Y'; // TAT
    table[0x34] = b'S'; // TCA
    table[0x35] = b'S'; // TCC
    table[0x36] = b'S'; // TCG
    table[0x37] = b'S'; // TCT
    table[0x38] = b'*'; // TGA (stop)
    table[0x39] = b'C'; // TGC
    table[0x3A] = b'W'; // TGG
    table[0x3B] = b'C'; // TGT
    table[0x3C] = b'L'; // TTA
    table[0x3D] = b'F'; // TTC
    table[0x3E] = b'L'; // TTG
    table[0x3F] = b'F'; // TTT
    let mut s = 0;
    while s < stops.len() {
        table[stops[s]] = b'*';
        s += 1;
    }
    table
}

/// Translates one reading frame (0, 1 or 2) of a DNA sequence into amino acid
/// letters. Incomplete trailing codons are dropped; ambiguous bases yield `X`.
pub fn translate_frame(seq: &[u8], frame: usize) -> Vec<u8> {
    debug_assert!(frame < 3);
    let mut out = Vec::with_capacity(seq.len() / 3);
    let mut i = frame;
    while i + 3 <= seq.len() {
        match (
            crate::kmer::base2bits(seq[i]),
            crate::kmer::base2bits(seq[i + 1]),
            crate::kmer::base2bits(seq[i + 2]),
        ) {
            (Some(a), Some(b), Some(c)) => {
                out.push(GENETIC_CODE[((a as usize) << 4) | ((b as usize) << 2) | c as usize]);
            }
            _ => out.push(b'X'),
        }
        i += 3;
    }
    out
}

/// Translates all six frames (0..2 forward, 3..5 reverse complement).
pub fn six_frame_translate(seq: &[u8]) -> Vec<Vec<u8>> {
    let rc = crate::util::dna_revcomp(seq);
    (0..3).map(|f| translate_frame(seq, f)).chain((0..3).map(|f| translate_frame(&rc, f))).collect()
}

/// Maps an amino acid letter to its BLOSUM62 row/column index (A=0..V=19,
/// alphabetically over the 20 standard acids). Returns `None` otherwise.
pub fn aa_index(aa: u8) -> Option<usize> {
    Some(match aa.to_ascii_uppercase() {
        b'A' => 0,
        b'R' => 1,
        b'N' => 2,
        b'D' => 3,
        b'C' => 4,
        b'Q' => 5,
        b'E' => 6,
        b'G' => 7,
        b'H' => 8,
        b'I' => 9,
        b'L' => 10,
        b'K' => 11,
        b'M' => 12,
        b'F' => 13,
        b'P' => 14,
        b'S' => 15,
        b'T' => 16,
        b'W' => 17,
        b'Y' => 18,
        b'V' => 19,
        _ => return None,
    })
}

/// BLOSUM62 substitution matrix over the 20 standard amino acids (order as in
/// [`aa_index`]). Scores are identical to NCBI BLAST's `BLOSUM62`.
pub const BLOSUM62: [[i32; 20]; 20] = [
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
    [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
    [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
    [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
    [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
    [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
    [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
    [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
    [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
    [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
];

const GAP_OPEN: i32 = 11;
const GAP_EXTEND: i32 = 1;

#[inline]
fn subst(a: u8, b: u8) -> i32 {
    match (aa_index(a), aa_index(b)) {
        (Some(i), Some(j)) => BLOSUM62[i][j],
        // X/* treated as strongly mismatching against everything real.
        _ => -4,
    }
}

/// Banded Smith-Waterman (local alignment) with BLOSUM62 and affine gaps
/// (open -11, extend -1, as in NCBI BLAST defaults).
///
/// Returns `(score, (a_start, a_end, b_start, b_end))` where `a` is the protein
/// query and `b` the translated subject; coordinates are half-open. If the
/// band does not contain the optimum the band is widened once.
pub fn banded_smith_waterman(
    a: &[u8],
    b: &[u8],
    bandwidth: usize,
) -> (i32, (usize, usize, usize, usize)) {
    let n = a.len();
    let m = b.len();
    if n == 0 || m == 0 {
        return (0, (0, 0, 0, 0));
    }
    let mut band = bandwidth.max(8);
    loop {
        let (score, coords) = sw_in_band(a, b, band);
        let (ai, _, bi, _) = coords;
        // If the argmax sits at the band edge, the true optimum may lie outside.
        let edge = (bi as i64 - ai as i64).unsigned_abs() >= (band.saturating_sub(1) as u64);
        if !edge || band >= m + n {
            return (score, coords);
        }
        band *= 2;
    }
}

fn sw_in_band(a: &[u8], b: &[u8], band: usize) -> (i32, (usize, usize, usize, usize)) {
    let n = a.len();
    let m = b.len();
    let width = 2 * band + 1;
    let offset = band as i64; // column j maps to index (j as i64 - i as i64 + offset)
    let idx = |i: usize, j: usize| -> Option<usize> {
        let d = j as i64 - i as i64 + offset;
        if d < 0 || d >= width as i64 {
            None
        } else {
            Some(i * width + d as usize)
        }
    };
    // H: best score; E: gap in a (insertion in b); F: gap in b.
    let mut h = vec![0i32; (n + 1) * width];
    let mut e = vec![i32::MIN / 2; (n + 1) * width];
    let mut f = vec![i32::MIN / 2; (n + 1) * width];
    let mut best = (0i32, 0usize, 0usize); // (score, i, j) of cell optimum

    for i in 1..=n {
        let lo = i.saturating_sub(band).max(1); // j >= 1: cell (i, 0) stays zero in local SW
        let hi = (m).min(i + band);
        for j in lo..=hi {
            let cur = match idx(i, j) {
                Some(c) => c,
                None => continue,
            };
            let s = subst(a[i - 1], b[j - 1]);
            // E (deletion in a / extension of gap in a)
            let e_val = if let Some(pc) = idx(i - 1, j) {
                (e[pc].saturating_sub(GAP_EXTEND)).max(h[pc].saturating_sub(GAP_OPEN))
            } else {
                i32::MIN / 2
            };
            // F
            let f_val = if let Some(lc) = idx(i, j - 1) {
                (f[lc].saturating_sub(GAP_EXTEND)).max(h[lc].saturating_sub(GAP_OPEN))
            } else {
                i32::MIN / 2
            };
            let diag = idx(i - 1, j - 1).map(|d| h[d]).unwrap_or(0);
            let mut cell = 0i32.max(diag + s).max(e_val).max(f_val);
            e[cur] = e_val;
            f[cur] = f_val;
            if cell < 0 {
                cell = 0;
            }
            h[cur] = cell;
            if cell > best.0 {
                best = (cell, i, j);
            }
        }
    }

    // Traceback from (best_i, best_j) to the first zero cell, preferring the
    // diagonal move, then a gap in `b`, then a gap in `a`.
    let (mut i, mut j) = (best.1, best.2);
    let (end_i, end_j) = (i, j);
    let mut cur = idx(i, j).map(|c| h[c]).unwrap_or(0);
    while cur > 0 && i > 0 && j > 0 {
        let s = subst(a[i - 1], b[j - 1]);
        let diag = idx(i - 1, j - 1).map(|d| h[d]);
        if diag.is_some_and(|d| d + s == cur) {
            i -= 1;
            j -= 1;
        } else if idx(i, j - 1).map(|d| f[d]) == Some(cur) {
            j -= 1;
        } else if idx(i - 1, j).map(|d| e[d]) == Some(cur) {
            i -= 1;
        } else {
            break;
        }
        cur = idx(i, j).map(|c| h[c]).unwrap_or(0);
    }
    (best.0, (i, end_i, j, end_j))
}

/// Loads a protein FASTA (gzip ok) into records.
pub fn read_proteins(path: &Path) -> anyhow::Result<Vec<Record>> {
    fastx::read_all(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translates_frames() {
        // ATG AAA TAA -> M K *
        assert_eq!(translate_frame(b"ATGAAATAA", 0), b"MK*");
        // shift by one: TGA AAT -> * N
        assert_eq!(translate_frame(b"ATGAAATAA", 1), b"*N");
        // ambiguous base -> X
        assert_eq!(translate_frame(b"ATN", 0), b"X");
    }

    #[test]
    fn six_frames_length() {
        let frames = six_frame_translate(b"ATGAAATAACCC");
        assert_eq!(frames.len(), 6);
        // 12 nt: frame 0 -> 4 codons, frames 1/2 -> 3 codons (same on revcomp)
        let lens: Vec<usize> = frames.iter().map(|f| f.len()).collect();
        assert_eq!(lens, vec![4, 3, 3, 4, 3, 3]);
    }

    #[test]
    fn blosum_self_scores() {
        // Diagonal self-scores characteristic of BLOSUM62.
        assert_eq!(subst(b'A', b'A'), 4);
        assert_eq!(subst(b'W', b'W'), 11);
        assert_eq!(subst(b'A', b'R'), -1);
    }

    #[test]
    fn sw_finds_local_match() {
        let a = b"MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPRVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSD";
        let b = b"xxxxMEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPRVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERCSDSDGLAPPQHLIRVEGNLRVEYLDDRNTFRHSVVVPYEPPEVGSDCTTIHYNYMCNSSCMGGMNRRPILTIITLEDSSGNLLGRNSFEVRVCACPGRDRRTEEENLRKKGEPHHELPPGSTKRALPNNTSSSPQPKKKPLDGEYFTLQIRGRERFEMFRELNEALELKDAQAGKEPGGSRAHSSHLKSKKGQSTSRHKKLMFKTEGPDSDyyyy";
        let (score, (as_, ae, bs, be)) = banded_smith_waterman(a, b, 40);
        assert!(score > 1000, "score {score}");
        assert_eq!((as_, ae), (0, a.len()));
        assert!((bs >= 4) && (be <= b.len() - 4), "b coords {bs}..{be}");
    }

    #[test]
    fn sw_rejects_unrelated() {
        let a = b"ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY";
        let b = b"PPPPPPPPPPPPPPPPPPPPWWWWWWWWWWWWWWWWWWWW";
        let (score, _) = banded_smith_waterman(a, b, 16);
        assert!(score < 60, "score {score}");
    }
}

//! 2-bit encoded k-mer primitives.
//!
//! K-mers are packed into `u64` with two bits per base; the most recently added
//! base occupies the low bits. Supports k <= 32.

/// Maps an ASCII base (upper or lower case) to its 2-bit code: A=0, C=1, G=2, T=3.
/// Returns `None` for any other byte (including `N`).
#[inline]
pub fn base2bits(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Reverse complement of a packed k-mer.
#[inline]
pub fn reverse_complement_bits(kmer: u64, k: usize) -> u64 {
    debug_assert!(k <= 32);
    let mut rc = 0u64;
    let mut x = kmer;
    for _ in 0..k {
        rc = (rc << 2) | (3 - (x & 3));
        x >>= 2;
    }
    rc
}

/// Canonical form of a packed k-mer: the smaller of the k-mer and its reverse
/// complement.
#[inline]
pub fn canonical(kmer: u64, k: usize) -> u64 {
    let rc = reverse_complement_bits(kmer, k);
    kmer.min(rc)
}

/// Sliding-window iterator over 2-bit encoded k-mers.
///
/// Windows containing non-ACGT bytes are skipped (the window is reset, mirroring
/// the behaviour of k-mer based counters that must not count across ambiguous
/// bases). Yields `(kmer, position)` with `position` the 0-based start of the
/// k-mer on the forward strand.
pub struct KmerIter<'a> {
    seq: &'a [u8],
    k: usize,
    pos: usize,
    fwd: u64,
    rev: u64,
    valid: usize,
}

pub fn kmers(seq: &[u8], k: usize) -> KmerIter<'_> {
    debug_assert!((1..=32).contains(&k));
    KmerIter { seq, k, pos: 0, fwd: 0, rev: 0, valid: 0 }
}

impl Iterator for KmerIter<'_> {
    type Item = (u64, usize);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        while self.pos < self.seq.len() {
            let b = self.seq[self.pos];
            self.pos += 1;
            match base2bits(b) {
                Some(bits) => {
                    self.fwd = ((self.fwd << 2) | bits as u64) & ((1u64 << (2 * self.k)) - 1);
                    self.rev = (self.rev >> 2) | (((3 - bits) as u64) << (2 * (self.k - 1)));
                    self.valid = (self.valid + 1).min(self.k);
                    if self.valid >= self.k {
                        return Some((self.fwd, self.pos - self.k));
                    }
                }
                None => {
                    self.fwd = 0;
                    self.rev = 0;
                    self.valid = 0;
                }
            }
        }
        None
    }
}

/// Packs the first `base_number` bases of a k-mer into a small prefix code.
/// Used to test whether a k-mer starts with one of a sampled set of prefixes.
#[inline]
pub fn prefix_bits(kmer: u64, k: usize, base_number: usize) -> u64 {
    kmer >> (2 * (k - base_number))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn encodes_bases() {
        assert_eq!(base2bits(b'A'), Some(0));
        assert_eq!(base2bits(b'c'), Some(1));
        assert_eq!(base2bits(b'G'), Some(2));
        assert_eq!(base2bits(b't'), Some(3));
        assert_eq!(base2bits(b'N'), None);
    }

    #[test]
    fn iterates_kmers() {
        // ACGT, k=2: AC=0b0001, CG=0b0110, GT=0b1011
        let got: Vec<(u64, usize)> = kmers(b"ACGT", 2).collect();
        assert_eq!(got, vec![(0b0001, 0), (0b0110, 1), (0b1011, 2)]);
    }

    #[test]
    fn skips_windows_with_n() {
        let got: Vec<(u64, usize)> = kmers(b"ACNTA", 2).collect();
        // AC at 0 is clean; CN/NT contain N; TA at 3 is clean
        assert_eq!(got, vec![(0b0001, 0), (0b1100, 3)]);
    }

    #[test]
    fn reverse_complement() {
        // ACGT (k=4): A=00 C=01 G=10 T=11 -> 00011011 = 0x1B
        // revcomp = ACGT (palindrome)
        assert_eq!(reverse_complement_bits(0x1B, 4), 0x1B);
        // AA (00 00) -> TT (11 11)
        assert_eq!(reverse_complement_bits(0, 2), 0b1111);
    }

    #[test]
    fn canonical_takes_min() {
        // AA=0, TT=15 -> canonical 0
        assert_eq!(canonical(0, 2), 0);
        assert_eq!(canonical(15, 2), 0);
    }

    #[test]
    fn prefix_bits_works() {
        // kmer ACGT = 0x1B, k=4, prefix of 2 bases = AC = 0b0001
        assert_eq!(prefix_bits(0x1B, 4, 2), 0b0001);
    }
}

//! Small filesystem and sequence utilities.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use flate2::read::MultiGzDecoder;

/// Opens a text file for reading, transparently decoding gzip by magic bytes.
pub fn open_maybe_gzip(path: &Path) -> anyhow::Result<Box<dyn BufRead>> {
    let file = File::open(path)?;
    let mut peek = BufReader::new(file);
    // sniff gzip magic 0x1f 0x8b without discarding buffered bytes
    let is_gzip = {
        let buf = peek.fill_buf()?;
        buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b
    };
    if is_gzip {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(peek))))
    } else {
        Ok(Box::new(peek))
    }
}

/// File size in bytes.
pub fn file_size(path: &Path) -> u64 {
    std::fs::metadata(path).map(|m| m.len()).unwrap_or(0)
}

/// Reverse complement of a DNA sequence (IUPAC ambiguity codes map to
/// themselves except ACGT).
pub fn dna_revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn revcomp_basic() {
        assert_eq!(dna_revcomp(b"ACGT"), b"ACGT");
        assert_eq!(dna_revcomp(b"AAAACCCG"), b"CGGGTTTT");
    }

    #[test]
    fn gzip_sniffing() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("x.txt.gz");
        {
            let mut f = File::create(&p).unwrap();
            let mut gz = flate2::write::GzEncoder::new(&mut f, flate2::Compression::fast());
            gz.write_all(b"hello").unwrap();
            gz.finish().unwrap();
        }
        let mut r = open_maybe_gzip(&p).unwrap();
        let mut s = String::new();
        use std::io::Read;
        r.read_to_string(&mut s).unwrap();
        assert_eq!(s, "hello");
    }
}

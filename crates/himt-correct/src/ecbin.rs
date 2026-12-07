//! hifiasm `ec.bin` dump of corrected reads (`write_All_reads`,
//! Process_Read.cpp:69-125, via `write_all_data_to_disk` Overlaps.cpp:23567).
//!
//! The C writes `<prefix>.ec.bin` from the corrected `R_INF` right before the
//! string-graph stage: sequences re-packed 2-bit (`ha_compress_base`,
//! Process_Read.cpp:792), original read names concatenated without
//! separators, N positions per read (`seq_nt6_table` >= 4), `trio_flag`
//! zeros (`AMBIGU`, Process_Read.h:103), and the round-0 k-mer depth peaks
//! `hom_cov`/`het_cov` (`int`, set by `ha_ec`'s `ha_pt_gen`). The whole dump
//! is native-endian `fwrite`s — little-endian on every platform hifiasm
//! ships for; the ONT mode (`is_sc`) appends the 2-bit quantized quality
//! stream (`ha_compress_qual_bit`, Process_Read.cpp:864) behind a `1` marker.
//!
//! Field quirks kept for loader compatibility (`load_All_reads`,
//! Process_Read.cpp:127): `index_size`/`name_index_size` are capacities (only
//! the `total_reads`/`total_reads+1` prefixes are meaningful), sequence
//! blocks are always `len/4 + 1` bytes (the trailing byte is dead padding
//! when `len % 4 == 0`), ONT quality blocks are `ceil(len/2)` bytes (only
//! `ceil(len/4)` carry data), and `total_reads_bases` stays the load-time
//! input sum — the C never re-aggregates it after correction changes read
//! lengths.

use std::io::Write;
use std::path::Path;

use anyhow::Context;

use crate::driver::CorrectedRead;

/// `seq_nt6_table` (Process_Read.cpp:12): A/a=0, C/c=1, G/g=2, T/t=3, else 5.
#[inline]
fn nt6(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 5,
    }
}

/// Pack one read 2-bit, first base in the high bits (`ha_compress_base`).
/// Ambiguous bases code as 0 and their positions are appended to `n_sites`.
fn pack_seq(seq: &[u8], out: &mut Vec<u8>, n_sites: &mut Vec<u64>) {
    out.clear();
    n_sites.clear();
    out.resize(seq.len() / 4 + 1, 0);
    for (i, &b) in seq.iter().enumerate() {
        let c = nt6(b);
        let c = if c >= 4 {
            n_sites.push(i as u64);
            0
        } else {
            c
        };
        out[i / 4] |= c << (6 - 2 * (i % 4));
    }
}

/// Decode a 2-bit packed read (`ha_compress_base`'s inverse).
fn unpack_seq(packed: &[u8], len: usize, n_sites: &[u64]) -> Vec<u8> {
    const S_H: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut seq = Vec::with_capacity(len);
    for i in 0..len {
        seq.push(S_H[((packed[i / 4] >> (6 - 2 * (i % 4))) & 3) as usize]);
    }
    for &p in n_sites {
        if (p as usize) < len {
            seq[p as usize] = b'N';
        }
    }
    seq
}

/// hifiasm's quantized quality alphabet (`*4>H`, driver `qual::decode`):
/// level 0-3 packed 2 bits per base, first base in the high bits
/// (`ha_compress_qual_bit` with `sc_bn = 2`).
fn pack_qual(qual: &[u8], len: usize, out: &mut Vec<u8>) {
    out.clear();
    out.resize(len.div_ceil(2), 0);
    for i in 0..len {
        let lvl = match qual.get(i).copied().unwrap_or(b'*') {
            b'H' => 3,
            b'>' => 2,
            b'4' => 1,
            _ => 0,
        };
        out[i / 4] |= lvl << (6 - 2 * (i % 4));
    }
}

fn unpack_qual(rsc: &[u8], len: usize) -> Vec<u8> {
    const Q: [u8; 4] = [b'*', b'4', b'>', b'H'];
    (0..len)
        .map(|i| Q[((rsc[i / 4] >> (6 - 2 * (i % 4))) & 3) as usize])
        .collect()
}

/// Write corrected reads as hifiasm `<prefix>.ec.bin`. `is_sc` selects the
/// ONT layout (the quality stream section); `total_reads_bases` is the
/// load-time input base count (hifiasm never re-aggregates it; pass
/// [`crate::driver::CorrectStats::bases_in`]).
pub fn write_ec_bin(
    reads: &[CorrectedRead],
    is_sc: bool,
    hom_cov: i32,
    het_cov: i32,
    total_reads_bases: u64,
    path: &Path,
) -> anyhow::Result<()> {
    let n = reads.len() as u64;
    let total_name_length: u64 = reads.iter().map(|r| r.name.len() as u64).sum();
    let file = std::fs::File::create(path)
        .with_context(|| format!("create {}", path.display()))?;
    let mut w = std::io::BufWriter::with_capacity(1 << 20, file);
    let le = |w: &mut std::io::BufWriter<std::fs::File>, bytes: &[u8]| -> anyhow::Result<()> {
        w.write_all(bytes)?;
        Ok(())
    };

    // header (write_All_reads:75-80); adapterLen is the -z knob, 0 here
    le(&mut w, &0i32.to_le_bytes())?;
    le(&mut w, &n.to_le_bytes())?; // index_size (capacity of read_length)
    le(&mut w, &(n + 1).to_le_bytes())?; // name_index_size
    le(&mut w, &n.to_le_bytes())?; // total_reads
    le(&mut w, &total_reads_bases.to_le_bytes())?;
    le(&mut w, &total_name_length.to_le_bytes())?;

    // N sites (write_All_reads:84-99): count, then 0-based positions
    let mut packed: Vec<u8> = Vec::new();
    let mut n_sites: Vec<u64> = Vec::new();
    for r in reads {
        pack_seq(&r.seq, &mut packed, &mut n_sites);
        le(&mut w, &(n_sites.len() as u64).to_le_bytes())?;
        for &p in &n_sites {
            le(&mut w, &p.to_le_bytes())?;
        }
    }

    // read lengths (write_All_reads:101)
    for r in reads {
        le(&mut w, &(r.seq.len() as u64).to_le_bytes())?;
    }

    // packed sequences (write_All_reads:102-105): len/4 + 1 bytes each
    for r in reads {
        pack_seq(&r.seq, &mut packed, &mut n_sites);
        le(&mut w, &packed)?;
    }

    // names, concatenated with no separators (write_All_reads:107)
    for r in reads {
        le(&mut w, r.name.as_bytes())?;
    }
    // name offsets (write_All_reads:108): running sum, n + 1 entries
    let mut off = 0u64;
    le(&mut w, &off.to_le_bytes())?;
    for r in reads {
        off += r.name.len() as u64;
        le(&mut w, &off.to_le_bytes())?;
    }

    // trio flags (write_All_reads:109): AMBIGU = 0 for every read
    le(&mut w, &vec![0u8; reads.len()])?;

    // depth peaks (write_All_reads:110-111): int hom_cov, int het_cov
    le(&mut w, &hom_cov.to_le_bytes())?;
    le(&mut w, &het_cov.to_le_bytes())?;

    // ONT quality stream (write_All_reads:113-119): the `1` marker, then
    // ceil(len/2) bytes per read (ceil(len/4) carry the 2-bit levels)
    if is_sc {
        le(&mut w, &1u64.to_le_bytes())?;
        let mut rsc: Vec<u8> = Vec::new();
        for r in reads {
            let qual = r.qual.as_deref().unwrap_or(&[]);
            pack_qual(qual, r.seq.len(), &mut rsc);
            le(&mut w, &rsc)?;
        }
    }

    w.flush()?;
    Ok(())
}

/// Streaming variant of [`write_ec_bin`] that reads straight from the
/// packed stores: every per-read byte stream is produced with the same
/// `pack_seq`/`pack_qual` on the same decoded bytes, so the file is
/// identical — it just never materializes the whole corrected read set.
/// N-site sections are all zero: the 2-bit sequence store cannot hold
/// ambiguous bases, so there is nothing to record.
pub fn write_ec_bin_packed(
    store: &crate::packed::PackedStore,
    qstore: Option<&crate::qstore::QualStore>,
    names: &[String],
    hom_cov: i32,
    het_cov: i32,
    total_reads_bases: u64,
    path: &Path,
) -> anyhow::Result<()> {
    let n = store.n_reads();
    let total_name_length: u64 = names.iter().map(|s| s.len() as u64).sum();
    let file = std::fs::File::create(path)
        .with_context(|| format!("create {}", path.display()))?;
    let mut w = std::io::BufWriter::with_capacity(1 << 20, file);

    w.write_all(&0i32.to_le_bytes())?;
    w.write_all(&(n as u64).to_le_bytes())?; // index_size
    w.write_all(&(n as u64 + 1).to_le_bytes())?; // name_index_size
    w.write_all(&(n as u64).to_le_bytes())?; // total_reads
    w.write_all(&total_reads_bases.to_le_bytes())?;
    w.write_all(&total_name_length.to_le_bytes())?;

    // N sites: none (packed reads are ACGT-only)
    for _ in 0..n {
        w.write_all(&0u64.to_le_bytes())?;
    }
    // read lengths
    for &l in store.lens() {
        w.write_all(&(l as u64).to_le_bytes())?;
    }
    // packed sequences: decode -> pack_seq, one read at a time
    let mut buf: Vec<u8> = Vec::with_capacity(64 * 1024);
    let mut packed: Vec<u8> = Vec::new();
    let mut n_sites: Vec<u64> = Vec::new();
    for i in 0..n {
        store.decode_into(i, &mut buf);
        pack_seq(&buf, &mut packed, &mut n_sites);
        debug_assert!(n_sites.is_empty());
        w.write_all(&packed)?;
    }
    // names + running offsets
    for name in names {
        w.write_all(name.as_bytes())?;
    }
    let mut off = 0u64;
    w.write_all(&off.to_le_bytes())?;
    for name in names {
        off += name.len() as u64;
        w.write_all(&off.to_le_bytes())?;
    }
    // trio flags: AMBIGU = 0 for every read
    w.write_all(&vec![0u8; n])?;
    // depth peaks
    w.write_all(&hom_cov.to_le_bytes())?;
    w.write_all(&het_cov.to_le_bytes())?;
    // ONT quality stream
    if let Some(qs) = qstore {
        w.write_all(&1u64.to_le_bytes())?;
        let mut rsc: Vec<u8> = Vec::new();
        for i in 0..n {
            qs.decode_into(i, &mut buf);
            let ascii = crate::qual::decode_levels(&buf);
            pack_qual(&ascii, store.len_of(i), &mut rsc);
            w.write_all(&rsc)?;
        }
    }
    w.flush()?;
    Ok(())
}

/// One parsed ec.bin record (test oracle mirroring `load_All_reads`).
pub struct EcBinRead {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

/// Parse an ec.bin back into records plus the depth peaks. Only used by the
/// tests and by external verification; the loader is deliberately literal
/// (it reads exactly the byte counts the C `fwrite`s, padding included).
pub fn parse_ec_bin(bytes: &[u8]) -> anyhow::Result<(Vec<EcBinRead>, i32, i32)> {
    struct Rd<'a> {
        b: &'a [u8],
        p: usize,
    }
    impl<'a> Rd<'a> {
        fn take(&mut self, n: usize) -> anyhow::Result<&'a [u8]> {
            let s = self
                .b
                .get(self.p..self.p + n)
                .ok_or_else(|| anyhow::anyhow!("ec.bin truncated at {}", self.p))?;
            self.p += n;
            Ok(s)
        }
        fn u64(&mut self) -> anyhow::Result<u64> {
            Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
        }
        fn i32(&mut self) -> anyhow::Result<i32> {
            Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
        }
        fn u8s(&mut self, n: usize) -> anyhow::Result<&'a [u8]> {
            self.take(n)
        }
    }
    let mut r = Rd { b: bytes, p: 0 };
    let _adapter_len = r.i32()?;
    let _index_size = r.u64()?;
    let name_index_size = r.u64()? as usize;
    let total_reads = r.u64()? as usize;
    let _total_reads_bases = r.u64()?;
    let total_name_length = r.u64()? as usize;

    let mut n_sites: Vec<Vec<u64>> = Vec::with_capacity(total_reads);
    for _ in 0..total_reads {
        let c = r.u64()? as usize;
        let mut v = Vec::with_capacity(c);
        for _ in 0..c {
            v.push(r.u64()?);
        }
        n_sites.push(v);
    }
    let lens: Vec<usize> = (0..total_reads)
        .map(|_| r.u64().map(|l| l as usize))
        .collect::<Result<_, _>>()?;
    let mut packed: Vec<&[u8]> = Vec::with_capacity(total_reads);
    for &l in &lens {
        packed.push(r.u8s(l / 4 + 1)?);
    }
    let name_bytes = r.u8s(total_name_length)?.to_vec();
    let mut offsets = Vec::with_capacity(name_index_size);
    for _ in 0..name_index_size {
        offsets.push(r.u64()? as usize);
    }
    let _trio = r.u8s(total_reads)?.to_vec();
    let hom_cov = r.i32()?;
    let het_cov = r.i32()?;

    let mut quals: Vec<Option<Vec<u8>>> = vec![None; total_reads];
    if r.p < bytes.len() {
        let marker = r.u64()?;
        if marker == 1 {
            for (i, &l) in lens.iter().enumerate() {
                let q = r.u8s(l.div_ceil(2))?;
                quals[i] = Some(unpack_qual(q, l));
            }
        }
    }

    let reads: Vec<EcBinRead> = (0..total_reads)
        .map(|i| {
            let s = offsets[i];
            let e = offsets.get(i + 1).copied().unwrap_or(name_bytes.len());
            EcBinRead {
                name: String::from_utf8_lossy(&name_bytes[s..e]).into_owned(),
                seq: unpack_seq(packed[i], lens[i], &n_sites[i]),
                qual: quals[i].clone(),
            }
        })
        .collect();
    Ok((reads, hom_cov, het_cov))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(name: &str, seq: &[u8], qual: Option<&[u8]>) -> CorrectedRead {
        CorrectedRead {
            name: name.to_string(),
            seq: seq.to_vec(),
            qual: qual.map(|q| q.to_vec()),
        }
    }

    #[test]
    fn pack_seq_layout_matches_c() {
        // ACGTN -> A=0,C=1,G=2,T=3,N->0+site; first base in the high bits
        let mut packed = Vec::new();
        let mut sites = Vec::new();
        pack_seq(b"ACGTN", &mut packed, &mut sites);
        assert_eq!(packed, vec![0b00_01_10_11, 0b00_00_00_00]);
        assert_eq!(sites, vec![4]);
        assert_eq!(unpack_seq(&packed, 5, &sites), b"ACGTN".to_vec());
        // always len/4 + 1 bytes, even when len % 4 == 0
        pack_seq(b"ACGT", &mut packed, &mut sites);
        assert_eq!(packed.len(), 2);
        assert_eq!(packed[0], 0b00_01_10_11);
        assert_eq!(packed[1], 0);
        // lowercase counts as a valid base (seq_nt6_table rows 6-7)
        pack_seq(b"acgt", &mut packed, &mut sites);
        assert_eq!(packed[0], 0b00_01_10_11);
        assert!(sites.is_empty());
    }

    #[test]
    fn pack_qual_layout_matches_c() {
        // levels 0,1,2,3 -> one byte, first base high: 0b00_01_10_11
        let mut out = Vec::new();
        pack_qual(b"*4>H", 4, &mut out);
        assert_eq!(out[0], 0b00_01_10_11);
        assert_eq!(unpack_qual(&out, 4), b"*4>H".to_vec());
        // ceil(len/2) bytes total, rest zero padding
        pack_qual(b"*4>H**", 6, &mut out);
        assert_eq!(out.len(), 3);
        assert_eq!(&out[1..], &[0, 0]);
        assert_eq!(unpack_qual(&out, 6), b"*4>H**".to_vec());
    }

    #[test]
    fn hifi_roundtrip_without_qual_section() {
        let reads = vec![
            rec("read1", b"ACGTACGTNN", None),
            rec("r2", b"NNNNAC", None),
        ];
        let dir = std::env::temp_dir().join("himt_ecbin_test_hifi");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.ec.bin");
        write_ec_bin(&reads, false, 37, -1, 26, &path).unwrap();
        let bytes = std::fs::read(&path).unwrap();
        // no quality marker: the peaks are the last bytes
        assert_eq!(&bytes[bytes.len() - 8..], &[37, 0, 0, 0, 0xff, 0xff, 0xff, 0xff]);
        let (parsed, hom, het) = parse_ec_bin(&bytes).unwrap();
        assert_eq!((hom, het), (37, -1));
        assert_eq!(parsed.len(), 2);
        assert_eq!(parsed[0].name, "read1");
        assert_eq!(parsed[0].seq, b"ACGTACGTNN".to_vec());
        assert!(parsed[0].qual.is_none());
        assert_eq!(parsed[1].name, "r2");
        assert_eq!(parsed[1].seq, b"NNNNAC".to_vec());
    }

    #[test]
    fn ont_roundtrip_with_qual_section() {
        let reads = vec![rec("ont_read", b"ACGTTT", Some(b"*4>HHH"))];
        let dir = std::env::temp_dir().join("himt_ecbin_test_ont");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.ec.bin");
        write_ec_bin(&reads, true, 50, 25, 6, &path).unwrap();
        let (parsed, hom, het) = parse_ec_bin(&std::fs::read(&path).unwrap()).unwrap();
        assert_eq!((hom, het), (50, 25));
        assert_eq!(parsed.len(), 1);
        assert_eq!(parsed[0].seq, b"ACGTTT".to_vec());
        assert_eq!(parsed[0].qual.as_deref(), Some(&b"*4>HHH"[..]));
    }

    #[test]
    fn header_field_order_matches_loader() {
        let reads = vec![rec("a", b"ACGT", None)];
        let dir = std::env::temp_dir().join("himt_ecbin_test_hdr");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.ec.bin");
        write_ec_bin(&reads, false, 1, 2, 4, &path).unwrap();
        let b = std::fs::read(&path).unwrap();
        assert_eq!(&b[0..4], &0i32.to_le_bytes()); // adapterLen
        assert_eq!(&b[4..12], &1u64.to_le_bytes()); // index_size
        assert_eq!(&b[12..20], &2u64.to_le_bytes()); // name_index_size
        assert_eq!(&b[20..28], &1u64.to_le_bytes()); // total_reads
        assert_eq!(&b[28..36], &4u64.to_le_bytes()); // total_reads_bases
        assert_eq!(&b[36..44], &1u64.to_le_bytes()); // total_name_length
        assert_eq!(&b[44..52], &0u64.to_le_bytes()); // N sites of read 0
        assert_eq!(&b[52..60], &4u64.to_le_bytes()); // read_length[0]
        // names: "a" then offsets [0, 1]
        let name_off = 60 + 2; // seq block (4/4+1 = 2 bytes)
        assert_eq!(&b[name_off..name_off + 1], b"a");
    }
}

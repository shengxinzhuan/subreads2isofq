//! Streaming FASTA/FASTQ IO.
//!
//! Reading goes through [`needletail`], which transparently handles gzip
//! compression and both formats. Writers emit single-line-sequence FASTA and
//! four-line FASTQ (the normalised layout HiMT's downstream steps assume).

use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::path::Path;
use std::process::{Child, Command, Stdio};

use needletail::{parse_fastx_file, parse_fastx_reader};

use crate::util::open_maybe_gzip;

/// A normalised sequence record. `name` is the first whitespace-delimited
/// token of the header without the leading `>`/`@`, matching Python's
/// `line.split()[0][1:]` behaviour in HiMT.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Record {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

impl Record {
    pub fn new(name: impl Into<String>, seq: Vec<u8>, qual: Option<Vec<u8>>) -> Self {
        Record { name: name.into(), seq, qual }
    }
}

/// Streaming reader over a FASTA or FASTQ file (gzip detected by magic bytes).
pub struct Reader {
    inner: Box<dyn needletail::FastxReader>,
    keep_qual: bool,
    /// External decompressor feeding `inner` through a pipe, when the
    /// parallel-decompression path is active. Kept so the child is reaped.
    child: Option<Child>,
}

impl Reader {
    pub fn from_path(path: &Path) -> anyhow::Result<Self> {
        let inner = parse_fastx_file(path)?;
        Ok(Reader { inner, keep_qual: true, child: None })
    }

    /// Reader that skips copying FASTQ qualities into [`Record`]s. The
    /// qualities are still parsed (they are part of the stream) but not
    /// retained; use this when only sequences are consumed.
    pub fn from_path_seq_only(path: &Path) -> anyhow::Result<Self> {
        let inner = parse_fastx_file(path)?;
        Ok(Reader { inner, keep_qual: false, child: None })
    }

    /// Streaming reader that decompresses gzip input through an external
    /// parallel decompressor (rapidgzip, falling back to pigz/gzip, then to
    /// needletail's built-in inflater when none is installed). Single-stream
    /// gzip inflate is the load-phase bottleneck on multi-GB inputs; rapidgzip
    /// runs it on many cores. The decompressed byte stream is identical, so
    /// downstream parsing — and the tool's output — is unchanged.
    ///
    /// `READS_EC_DECOMP` overrides the choice: `internal` disables the pipe,
    /// or name a binary (`rapidgzip`/`pigz`/`gzip`) to force it (used by the
    /// tests to exercise the pipe on small files).
    pub fn from_path_fast(path: &Path, threads: usize) -> anyhow::Result<Self> {
        if let Some((inner, child)) = try_external_decompressor(path, threads)? {
            return Ok(Reader { inner, keep_qual: true, child: Some(child) });
        }
        Self::from_path(path)
    }
}

impl Drop for Reader {
    fn drop(&mut self) {
        // SIGKILL works even while the child blocks on a pipe write; the read
        // end (`inner`) closes right after, when the struct fields drop.
        if let Some(mut c) = self.child.take() {
            let _ = c.kill();
            let _ = c.wait();
        }
    }
}

/// Smallest gzip input worth an external decompressor (below this the spawn
/// costs more than the inflation it saves).
const EXTERNAL_DECOMP_MIN_BYTES: u64 = 256 << 20;

/// Try to open `path` as gzip through an external decompressor pipe. Returns
/// `Ok(None)` when the input is not gzip, is small, no decompressor is
/// available, or `READS_EC_DECOMP=internal`; `Err` only when a forced
/// (`READS_EC_DECOMP=<tool>`) spawn fails.
#[allow(clippy::type_complexity)]
fn try_external_decompressor(
    path: &Path,
    threads: usize,
) -> anyhow::Result<Option<(Box<dyn needletail::FastxReader>, Child)>> {
    let mode = std::env::var("READS_EC_DECOMP").unwrap_or_else(|_| "auto".into());
    if mode == "internal" {
        return Ok(None);
    }
    let is_gzip = {
        let mut f = File::open(path)?;
        let mut magic = [0u8; 2];
        matches!(f.read_exact(&mut magic), Ok(())) && magic == [0x1f, 0x8b]
    };
    if !is_gzip {
        return Ok(None);
    }
    let forced = mode != "auto";
    if !forced && crate::util::file_size(path) < EXTERNAL_DECOMP_MIN_BYTES {
        return Ok(None);
    }
    // Decompression threads: the parse/quantize side already scales with
    // `threads`; give the inflater a share, capped — rapidgzip gains little
    // past ~48 cores.
    let dt = (threads / 2).clamp(4, 48).to_string();
    let candidates: Vec<(&str, Vec<String>)> = if forced {
        vec![(mode.as_str(), decomp_args(&mode, &dt))]
    } else {
        vec![
            ("rapidgzip", decomp_args("rapidgzip", &dt)),
            ("pigz", decomp_args("pigz", &dt)),
            ("gzip", decomp_args("gzip", &dt)),
        ]
    };
    for (prog, args) in candidates {
        let spawned = Command::new(prog)
            .args(&args)
            .arg(path)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn();
        let mut child = match spawned {
            Ok(c) => c,
            Err(e) if e.kind() == io::ErrorKind::NotFound && !forced => continue,
            Err(e) => return Err(anyhow::anyhow!("spawn {prog}: {e}")),
        };
        let stdout = child.stdout.take().expect("piped stdout");
        let buf = io::BufReader::with_capacity(8 << 20, stdout);
        log::info!("[io] decompressing {} via {prog} (pipe)", path.display());
        let inner = parse_fastx_reader(buf)
            .map_err(|e| anyhow::anyhow!("parse_fastx_reader on {prog} pipe: {e}"))?;
        return Ok(Some((inner, child)));
    }
    Ok(None)
}

fn decomp_args(prog: &str, threads: &str) -> Vec<String> {
    match prog {
        "rapidgzip" => vec!["-d".into(), "-c".into(), "-P".into(), threads.into()],
        // pigz/gzip decompress single-threaded; the flags are identical.
        _ => vec!["-dc".into()],
    }
}

impl Iterator for Reader {
    type Item = anyhow::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        let rec = self.inner.next()?;
        let keep_qual = self.keep_qual;
        Some(rec.map_err(anyhow::Error::from).map(|r| {
            let id_bytes = r.id();
            // needletail keeps the full header; HiMT semantics take the first
            // whitespace-delimited token.
            let end = id_bytes.iter().position(|b| b.is_ascii_whitespace()).unwrap_or(id_bytes.len());
            let name = String::from_utf8_lossy(&id_bytes[..end]).into_owned();
            let seq = normalize_seq(&r.seq());
            let qual = if keep_qual { r.qual().map(|q| q.to_vec()) } else { None };
            Record { name, seq, qual }
        }))
    }
}

/// Uppercases a sequence buffer in place and returns it.
fn normalize_seq(seq: &[u8]) -> Vec<u8> {
    seq.iter().map(|b| b.to_ascii_uppercase()).collect()
}

/// Single-line-sequence FASTA writer.
pub struct FastaWriter<W: Write> {
    w: BufWriter<W>,
}

const WRITER_BUFFER: usize = 1 << 20;

impl<W: Write> FastaWriter<W> {
    pub fn new(inner: W) -> Self {
        FastaWriter { w: BufWriter::with_capacity(WRITER_BUFFER, inner) }
    }

    pub fn write_record(&mut self, r: &Record) -> io::Result<()> {
        self.write_seq(&r.name, &r.seq)
    }

    /// Writes a name/sequence pair without building a [`Record`].
    pub fn write_seq(&mut self, name: &str, seq: &[u8]) -> io::Result<()> {
        self.w.write_all(b">")?;
        self.w.write_all(name.as_bytes())?;
        self.w.write_all(b"\n")?;
        self.w.write_all(seq)?;
        self.w.write_all(b"\n")
    }

    pub fn flush(&mut self) -> io::Result<()> {
        self.w.flush()
    }
}

/// Four-line FASTQ writer. Missing qualities are padded with 'I' (Q40), which
/// mirrors the common convention for FASTA-to-FASTQ conversion.
pub struct FastqWriter<W: Write> {
    w: BufWriter<W>,
}

impl<W: Write> FastqWriter<W> {
    pub fn new(inner: W) -> Self {
        FastqWriter { w: BufWriter::with_capacity(WRITER_BUFFER, inner) }
    }

    pub fn write_record(&mut self, r: &Record) -> io::Result<()> {
        self.w.write_all(b"@")?;
        self.w.write_all(r.name.as_bytes())?;
        self.w.write_all(b"\n")?;
        self.w.write_all(&r.seq)?;
        self.w.write_all(b"\n+\n")?;
        match &r.qual {
            Some(q) => self.w.write_all(q)?,
            None => {
                const PAD: [u8; 4096] = [b'I'; 4096];
                let mut left = r.seq.len();
                while left > 0 {
                    let n = left.min(PAD.len());
                    self.w.write_all(&PAD[..n])?;
                    left -= n;
                }
            }
        }
        self.w.write_all(b"\n")
    }

    pub fn flush(&mut self) -> io::Result<()> {
        self.w.flush()
    }
}

/// Convenience: open a writer to a path, choosing FASTA vs FASTQ by extension.
pub fn writer_for_path(path: &Path) -> anyhow::Result<Box<dyn RecordWriter>> {
    let file = File::create(path)?;
    let is_fq = path.extension().is_some_and(|e| e == "fq" || e == "fastq");
    let inner = if is_fq {
        Inner::Fq(FastqWriter::new(file))
    } else {
        Inner::Fa(FastaWriter::new(file))
    };
    Ok(Box::new(PathWriter { inner }))
}

/// Object-safe writer trait so callers can hold "a writer for this path".
pub trait RecordWriter {
    fn write_record(&mut self, r: &Record) -> io::Result<()>;
    fn flush(&mut self) -> io::Result<()>;
}

enum Inner {
    Fa(FastaWriter<File>),
    Fq(FastqWriter<File>),
}

struct PathWriter {
    inner: Inner,
}

impl RecordWriter for PathWriter {
    fn write_record(&mut self, r: &Record) -> io::Result<()> {
        match &mut self.inner {
            Inner::Fa(w) => w.write_record(r),
            Inner::Fq(w) => w.write_record(r),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match &mut self.inner {
            Inner::Fa(w) => w.flush(),
            Inner::Fq(w) => w.flush(),
        }
    }
}

/// Reads all records from a (possibly gzipped) FASTA/FASTQ file.
pub fn read_all(path: &Path) -> anyhow::Result<Vec<Record>> {
    if path.extension().is_some_and(|e| e == "gz") {
        // needletail handles gzip by content sniffing already; keep this as the
        // single entry point so callers never branch on compression.
        return Reader::from_path(path)?.collect::<anyhow::Result<Vec<_>>>();
    }
    // Plain-text path: stream through a BufReader-backed needletail parser is
    // still handled by parse_fastx_file; open_maybe_gzip kept for util parity.
    let _ = open_maybe_gzip(path)?; // validates readability early
    Reader::from_path(path)?.collect::<anyhow::Result<Vec<_>>>()
}

/// Streams the file and keeps only the records whose 0-based position is in
/// `indices`, returning them in the order the indices are given (the order
/// used by the sampling routines). Memory is proportional to the selection,
/// not to the whole file; unselected records are never materialised.
pub fn read_selected(path: &Path, indices: &[usize]) -> anyhow::Result<Vec<Record>> {
    use rustc_hash::FxHashMap;

    let mut slots: Vec<Option<Record>> = Vec::new();
    slots.resize_with(indices.len(), || None);
    let mut slot_of: FxHashMap<usize, usize> = FxHashMap::default();
    for (slot, &idx) in indices.iter().enumerate() {
        slot_of.insert(idx, slot);
    }
    if slot_of.len() != indices.len() {
        anyhow::bail!("read_selected: duplicate record indices");
    }
    let mut reader = parse_fastx_file(path)?;
    let mut seen = 0usize;
    while let Some(rec) = reader.next() {
        let rec = rec.map_err(anyhow::Error::from)?;
        if let Some(&slot) = slot_of.get(&seen) {
            let id_bytes = rec.id();
            let end = id_bytes
                .iter()
                .position(|b| b.is_ascii_whitespace())
                .unwrap_or(id_bytes.len());
            let name = String::from_utf8_lossy(&id_bytes[..end]).into_owned();
            let seq = normalize_seq(&rec.seq());
            let qual = rec.qual().map(|q| q.to_vec());
            slots[slot] = Some(Record { name, seq, qual });
        }
        seen += 1;
    }
    let mut out = Vec::with_capacity(indices.len());
    for (slot, &idx) in indices.iter().enumerate() {
        match slots[slot].take() {
            Some(rec) => out.push(rec),
            None => anyhow::bail!(
                "read_selected: index {idx} out of range (file has {seen} records)"
            ),
        }
    }
    Ok(out)
}

/// Parallel variant of [`read_selected`] for plain FASTA: each worker scans a
/// record-aligned byte range, so the whole file is read (and parsed) by
/// several threads instead of one. A first pass counts headers per range
/// (cheap: sequence bytes never contain `>`), which turns a byte offset into
/// the record's global index; the second pass keeps the requested records.
/// Gzip, FASTQ and small inputs fall back to the streaming reader.
pub fn read_selected_parallel(
    path: &Path,
    indices: &[usize],
    threads: usize,
) -> anyhow::Result<Vec<Record>> {
    use rustc_hash::FxHashMap;
    use std::io::Read;

    let len = std::fs::metadata(path)?.len();
    let threads = threads.max(1);
    if threads == 1
        || len < PARALLEL_FASTA_MIN_BYTES
        || path.extension().is_some_and(|e| e == "gz")
    {
        return read_selected(path, indices);
    }
    {
        let mut probe = File::open(path)?;
        let mut first = [0u8; 1];
        probe.read_exact(&mut first)?;
        if first[0] != b'>' {
            return read_selected(path, indices);
        }
    }
    if indices.is_empty() {
        return Ok(Vec::new());
    }
    let mut slot_of: FxHashMap<usize, usize> = FxHashMap::default();
    for (slot, &idx) in indices.iter().enumerate() {
        slot_of.insert(idx, slot);
    }
    if slot_of.len() != indices.len() {
        anyhow::bail!("read_selected: duplicate record indices");
    }

    let n_ranges = threads.min((len / PARALLEL_FASTA_MIN_BYTES) as usize).max(1);
    let bounds: Vec<(u64, u64)> = (0..n_ranges)
        .map(|i| {
            (len * i as u64 / n_ranges as u64, len * (i + 1) as u64 / n_ranges as u64)
        })
        .collect();

    let counts: Vec<usize> = std::thread::scope(|s| -> anyhow::Result<Vec<usize>> {
        let handles: Vec<_> = bounds
            .iter()
            .map(|&(start, end)| s.spawn(move || count_gt(path, start, end)))
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().map_err(|_| anyhow::anyhow!("fasta range counter panicked"))?)
            .collect()
    })?;

    let mut bases = Vec::with_capacity(n_ranges);
    let mut acc = 0usize;
    for &c in &counts {
        bases.push(acc);
        acc += c;
    }

    let parts: Vec<Vec<(usize, Record)>> =
        std::thread::scope(|s| -> anyhow::Result<Vec<Vec<(usize, Record)>>> {
            let handles: Vec<_> = bounds
                .iter()
                .enumerate()
                .map(|(i, &(start, end))| {
                    let slot_of = &slot_of;
                    let base = bases[i];
                    s.spawn(move || {
                        let mut out: Vec<(usize, Record)> = Vec::new();
                        parse_fasta_range_with(path, start, end, i == 0, base, |gidx, rec| {
                            if let Some(&slot) = slot_of.get(&gidx) {
                                out.push((slot, rec));
                            }
                        })?;
                        Ok(out)
                    })
                })
                .collect();
            handles
                .into_iter()
                .map(|h| h.join().map_err(|_| anyhow::anyhow!("fasta selection worker panicked"))?)
                .collect()
        })?;

    let mut slots: Vec<Option<Record>> = Vec::new();
    slots.resize_with(indices.len(), || None);
    for part in parts {
        for (slot, rec) in part {
            slots[slot] = Some(rec);
        }
    }
    let mut out = Vec::with_capacity(indices.len());
    for (slot, &idx) in indices.iter().enumerate() {
        match slots[slot].take() {
            Some(rec) => out.push(rec),
            None => anyhow::bail!(
                "read_selected: index {idx} out of range (file has {acc} records)"
            ),
        }
    }
    Ok(out)
}

/// Counts `>` bytes in `[start, end)`; for FASTA every one starts a header.
fn count_gt(path: &Path, start: u64, end: u64) -> anyhow::Result<usize> {
    use std::io::{BufReader, Read, Seek, SeekFrom};
    let mut f = File::open(path)?;
    f.seek(SeekFrom::Start(start))?;
    let mut r = BufReader::with_capacity(1 << 20, f);
    let mut buf = vec![0u8; 1 << 20];
    let mut left = end - start;
    let mut n = 0usize;
    while left > 0 {
        let want = (buf.len() as u64).min(left) as usize;
        let got = r.read(&mut buf[..want])?;
        if got == 0 {
            break;
        }
        n += buf[..got].iter().filter(|&&b| b == b'>').count();
        left -= got as u64;
    }
    Ok(n)
}

/// Minimum plain-FASTA size worth splitting across workers.
const PARALLEL_FASTA_MIN_BYTES: u64 = 1 << 20;

/// Parallel plain-FASTA reader. The file is split into record-aligned byte
/// ranges (one per worker) and each worker parses its range with the same
/// normalization as [`Reader`]: sequence uppercased and concatenated across
/// lines, header name cut at the first whitespace. Gzip, FASTQ and small
/// inputs fall back to the streaming parser.
pub fn read_all_parallel(path: &Path, threads: usize) -> anyhow::Result<Vec<Record>> {
    let len = std::fs::metadata(path)?.len();
    let threads = threads.max(1);
    if threads == 1 || len < PARALLEL_FASTA_MIN_BYTES || path.extension().is_some_and(|e| e == "gz")
    {
        return Reader::from_path(path)?.collect();
    }
    {
        use std::io::Read;
        let mut probe = File::open(path)?;
        let mut first = [0u8; 1];
        probe.read_exact(&mut first)?;
        if first[0] != b'>' {
            return Reader::from_path(path)?.collect();
        }
    }
    let n_ranges = threads.min((len / PARALLEL_FASTA_MIN_BYTES) as usize).max(1);
    let mut parts = Vec::with_capacity(n_ranges);
    std::thread::scope(|s| -> anyhow::Result<()> {
        let mut handles = Vec::with_capacity(n_ranges);
        for i in 0..n_ranges {
            let start = len * i as u64 / n_ranges as u64;
            let end = len * (i + 1) as u64 / n_ranges as u64;
            handles.push(s.spawn(move || parse_fasta_range(path, start, end, i == 0)));
        }
        for h in handles {
            let part = h
                .join()
                .map_err(|_| anyhow::anyhow!("parallel FASTA worker panicked"))??;
            parts.push(part);
        }
        Ok(())
    })?;
    let total: usize = parts.iter().map(Vec::len).sum();
    let mut out = Vec::with_capacity(total);
    for part in parts {
        out.extend(part);
    }
    Ok(out)
}

/// Parse the records whose header starts in `[nominal_start, nominal_end)`,
/// calling `emit(global_index, record)` for each. `base` is the number of
/// records before this range. Returns the number of headers started here.
/// Headers are line-anchored `>` bytes; a range that begins mid-record skips
/// the partial first line and the owning range reads that record's tail.
fn parse_fasta_range_with<F: FnMut(usize, Record)>(
    path: &Path,
    nominal_start: u64,
    nominal_end: u64,
    is_first: bool,
    base: usize,
    mut emit: F,
) -> anyhow::Result<usize> {
    use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};

    let seek_to = if is_first { 0 } else { nominal_start.saturating_sub(1) };
    let mut file = File::open(path)?;
    file.seek(SeekFrom::Start(seek_to))?;
    let at_boundary = if seek_to == 0 {
        true
    } else {
        let mut b = [0u8; 1];
        file.read_exact(&mut b)?;
        b[0] == b'\n'
    };
    file.seek(SeekFrom::Start(seek_to))?;
    let mut r = BufReader::with_capacity(1 << 20, file);

    let mut cur: Option<(usize, String, Vec<u8>)> = None;
    let mut started = 0usize;
    let mut line = Vec::new();
    let mut pos = seek_to;
    let mut first_line = true;
    loop {
        line.clear();
        let n = r.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        let line_start = pos;
        pos += n as u64;
        let on_boundary = if first_line { at_boundary } else { true };
        first_line = false;
        if !on_boundary {
            continue;
        }
        if line.first() == Some(&b'>') {
            if let Some((idx, name, seq)) = cur.take() {
                emit(idx, Record::new(name, seq, None));
            }
            // Headers at/after nominal_end open the next worker's range; the
            // record before it is already finished above.
            if line_start >= nominal_end {
                break;
            }
            let mut end = 1;
            while end < line.len() && !line[end].is_ascii_whitespace() {
                end += 1;
            }
            cur = Some((
                base + started,
                String::from_utf8_lossy(&line[1..end]).into_owned(),
                Vec::new(),
            ));
            started += 1;
        } else if let Some((_, _, seq)) = cur.as_mut() {
            // Single-line FASTA is the common case: reserve the first
            // sequence line exactly instead of growing by doubling (the
            // doubling tail costs ~2.2GB of capacity on the full set).
            if seq.is_empty() {
                seq.reserve(line.len());
            }
            seq.extend(
                line.iter()
                    .filter(|b| !b.is_ascii_whitespace())
                    .map(|b| b.to_ascii_uppercase()),
            );
        }
    }
    if let Some((idx, name, seq)) = cur.take() {
        emit(idx, Record::new(name, seq, None));
    }
    Ok(started)
}

fn parse_fasta_range(
    path: &Path,
    nominal_start: u64,
    nominal_end: u64,
    is_first: bool,
) -> anyhow::Result<Vec<Record>> {
    let mut out: Vec<Record> = Vec::new();
    parse_fasta_range_with(path, nominal_start, nominal_end, is_first, 0, |_, rec| {
        out.push(rec)
    })?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fasta_roundtrip() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("t.fa");
        {
            let mut w = FastaWriter::new(File::create(&p).unwrap());
            w.write_record(&Record::new("r1", b"ACGTN".to_vec(), None)).unwrap();
            w.flush().unwrap();
        }
        let recs = read_all(&p).unwrap();
        assert_eq!(recs.len(), 1);
        assert_eq!(recs[0].name, "r1");
        assert_eq!(recs[0].seq, b"ACGTN");
        assert!(recs[0].qual.is_none());
    }

    #[test]
    fn parallel_fasta_matches_streaming() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("multi.fa");
        let mut text = String::new();
        for i in 0..500 {
            text.push_str(&format!(">r{i} comment {i}\n"));
            let block = format!("acgtACGTN{}", i % 10);
            for _ in 0..300 {
                text.push_str(&block);
                text.push('\n');
            }
        }
        std::fs::write(&p, text).unwrap();
        assert!(std::fs::metadata(&p).unwrap().len() > PARALLEL_FASTA_MIN_BYTES);
        let streaming = read_all(&p).unwrap();
        let parallel = read_all_parallel(&p, 8).unwrap();
        assert_eq!(streaming, parallel);
        assert_eq!(parallel.len(), 500);
        assert_eq!(parallel[7].name, "r7");
    }

    #[test]
    fn parallel_selection_matches_streaming() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("multi.fa");
        let mut text = String::new();
        for i in 0..500 {
            text.push_str(&format!(">r{i} comment {i}\n"));
            let block = format!("acgtACGTN{}", i % 10);
            for _ in 0..300 {
                text.push_str(&block);
                text.push('\n');
            }
        }
        std::fs::write(&p, text).unwrap();
        // Deliberately unsorted, including the last record and its neighbour.
        let indices: Vec<usize> = vec![0, 3, 17, 250, 499, 498, 42];
        let streaming = read_selected(&p, &indices).unwrap();
        let parallel = read_selected_parallel(&p, &indices, 8).unwrap();
        assert_eq!(streaming, parallel);
        assert_eq!(parallel.len(), indices.len());
        assert_eq!(parallel[4].name, "r499");
        assert_eq!(parallel[5].name, "r498");
    }

    #[test]
    fn fastq_roundtrip_with_qual() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("t.fq");
        {
            let mut w = FastqWriter::new(File::create(&p).unwrap());
            w.write_record(&Record::new("q 1", b"ACGT".to_vec(), Some(b"IIII".to_vec()))).unwrap();
            w.flush().unwrap();
        }
        let recs = read_all(&p).unwrap();
        assert_eq!(recs[0].name, "q"); // whitespace token only
        assert_eq!(recs[0].qual.as_deref(), Some(b"IIII".as_slice()));
    }

    #[test]
    fn gzip_fastq_roundtrip() {
        use flate2::Compression;
        use flate2::write::GzEncoder;

        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("t.fastq.gz");
        {
            let mut w = FastqWriter::new(File::create(&p).unwrap());
            w.write_record(&Record::new("gz1", b"ACGTACGT".to_vec(), Some(b"IIIIIIII".to_vec())))
                .unwrap();
            w.write_record(&Record::new("gz2", b"TTTTGGGG".to_vec(), Some(b"########".to_vec())))
                .unwrap();
            w.flush().unwrap();
        }
        // recompress with gzip so the file on disk really is .gz
        let plain = std::fs::read(&p).unwrap();
        let mut gz = File::create(&p).unwrap();
        {
            let mut enc = GzEncoder::new(&mut gz, Compression::default());
            enc.write_all(&plain).unwrap();
            enc.finish().unwrap();
        }
        let recs = read_all(&p).unwrap();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].name, "gz1");
        assert_eq!(recs[0].seq, b"ACGTACGT");
        assert_eq!(recs[1].name, "gz2");
        assert_eq!(recs[1].seq, b"TTTTGGGG");
    }
}

//! Parallel gzip output: independent multi-member streams written in order.
//!
//! The corrected-reads output (`<prefix>.ec.fq.gz`, ~154GB plain on WFS-3)
//! used to go through a single-threaded `flate2` L6 encoder, which capped the
//! write phase at ~50MB/s (+50-85min on a full run, slower than writing
//! plain). RFC 1952 allows a gzip file to be a concatenation of independent
//! members — the same layout pigz produces — and every standard decoder
//! (gzip/zcat, pigz, Python gzip, niffler/needletail/rapidgzip) reads them.
//!
//! This writer slices the byte stream into 16MiB members, compresses them on
//! a small dedicated thread pool (never rayon: the emission callback runs on
//! the pipeline's control thread and blocking there is safe, while blocking
//! inside a rayon worker could deadlock the shared pool), and appends the
//! finished members to the file in submission order. In-flight work is
//! bounded by the job channel (workers + 2 members), so memory overhead is
//! ~300MB at 8 threads regardless of output size. The decompressed byte
//! stream is identical to the single-stream encoder's; the container bytes
//! are not (member boundaries).

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::sync::mpsc::{channel, sync_channel, Receiver, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;

use flate2::write::GzEncoder;

const MEMBER: usize = 16 << 20;

pub struct ParGz {
    file: BufWriter<File>,
    buf: Vec<u8>,
    seq: u64,
    next: u64,
    results: BTreeMap<u64, Result<Vec<u8>, io::Error>>,
    res_rx: Receiver<(u64, Result<Vec<u8>, io::Error>)>,
    job_tx: Option<SyncSender<(u64, Vec<u8>)>>,
    workers: Vec<JoinHandle<()>>,
    done: bool,
    threads: usize,
}

impl ParGz {
    pub fn new(file: File, level: flate2::Compression) -> Self {
        let threads = std::env::var("READS_EC_GZ_THREADS")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .map(|v| v.clamp(1, 64))
            .unwrap_or(8);
        let (job_tx, job_rx) = sync_channel::<(u64, Vec<u8>)>(threads + 2);
        let (res_tx, res_rx) = channel();
        let job_rx = Arc::new(Mutex::new(job_rx));
        let workers = (0..threads)
            .map(|_| {
                let job_rx = Arc::clone(&job_rx);
                let res_tx = res_tx.clone();
                std::thread::spawn(move || loop {
                    // Take the job under the lock, compress outside it.
                    let job = { job_rx.lock().unwrap().recv() };
                    match job {
                        Ok((seq, data)) => {
                            let out = (|| {
                                let mut enc = GzEncoder::new(
                                    Vec::with_capacity(data.len() / 3),
                                    level,
                                );
                                enc.write_all(&data)?;
                                enc.finish()
                            })();
                            if res_tx.send((seq, out)).is_err() {
                                break;
                            }
                        }
                        Err(_) => break,
                    }
                })
            })
            .collect();
        ParGz {
            file: BufWriter::with_capacity(1 << 20, file),
            buf: Vec::with_capacity(MEMBER + (1 << 20)),
            seq: 0,
            next: 0,
            results: BTreeMap::new(),
            res_rx,
            job_tx: Some(job_tx),
            workers,
            done: false,
            threads,
        }
    }

    pub fn threads(&self) -> usize {
        self.threads
    }

    fn drain_ready(&mut self) -> io::Result<()> {
        while let Ok(r) = self.res_rx.try_recv() {
            self.results.insert(r.0, r.1);
        }
        while let Some(res) = self.results.remove(&self.next) {
            self.next += 1;
            res.and_then(|bytes| self.file.write_all(&bytes))?;
        }
        Ok(())
    }

    /// Blocking backstop: if the workers ever fall far enough behind that
    /// more than workers+2 members are outstanding, wait for the head member
    /// instead of queueing unboundedly. The job channel already bounds most
    /// of this; this guards the result side.
    fn wait_head(&mut self) -> io::Result<()> {
        while self.seq - self.next > self.workers.len() as u64 + 2 {
            match self.res_rx.recv() {
                Ok((seq, res)) => {
                    self.results.insert(seq, res);
                }
                Err(_) => {
                    // All result senders are gone only after every worker
                    // exited; if members are still missing that is a hang,
                    // not a state to spin on.
                    if self.results.contains_key(&self.next) {
                        break;
                    }
                    return Err(io::Error::other("gz worker died mid-stream"));
                }
            }
            self.drain_ready()?;
        }
        Ok(())
    }

    fn submit(&mut self, data: Vec<u8>) -> io::Result<()> {
        let tx = self
            .job_tx
            .as_ref()
            .ok_or_else(|| io::Error::other("gz worker pool closed"))?;
        tx.send((self.seq, data))
            .map_err(|_| io::Error::other("gz worker pool closed"))?;
        self.seq += 1;
        self.drain_ready()?;
        self.wait_head()
    }

    fn finish(&mut self) -> io::Result<()> {
        if self.done {
            return self.file.flush();
        }
        let rest = std::mem::replace(&mut self.buf, Vec::new());
        if !rest.is_empty() {
            self.submit(rest)?;
        }
        while self.next < self.seq {
            match self.res_rx.recv() {
                Ok((seq, res)) => {
                    self.results.insert(seq, res);
                }
                Err(_) => return Err(io::Error::other("gz worker died mid-stream")),
            }
            self.drain_ready()?;
        }
        self.file.flush()?;
        self.done = true;
        Ok(())
    }
}

impl Write for ParGz {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        if self.done {
            return Err(io::Error::other("write after flush on ParGz"));
        }
        self.buf.extend_from_slice(data);
        if self.buf.len() >= MEMBER {
            let member = std::mem::replace(&mut self.buf, Vec::with_capacity(MEMBER + (1 << 20)));
            self.submit(member)?;
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        // Only ever called at end of stream (the caller flushes once after
        // the last read); completing the members here gives the explicit
        // error path, and Drop re-runs this as a no-op safety net.
        self.finish()
    }
}

impl Drop for ParGz {
    fn drop(&mut self) {
        if let Err(e) = self.finish() {
            eprintln!("[pec] WARNING: parallel gz finish failed: {e}");
        }
        // Close the job channel first: the workers block on recv and only
        // exit once every sender is gone, so joining before the drop would
        // hang forever.
        self.job_tx = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    fn pattern(n: usize, seed: u64) -> Vec<u8> {
        // FASTQ-ish deterministic pseudo-data: lines of ACGT from xorshift.
        let mut s = seed;
        let mut b = seed;
        let mut out = Vec::with_capacity(n + 128);
        while out.len() < n {
            out.extend_from_slice(b"@read_");
            for ch in b.to_string().as_bytes() {
                out.push(*ch);
            }
            out.extend_from_slice(b"\n");
            for _ in 0..64 {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                out.push(b"ACGT"[(s & 3) as usize]);
            }
            out.extend_from_slice(b"\n+\n");
            for _ in 0..64 {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                out.push(b"!#$&*+@%"[(s & 7) as usize]);
            }
            out.extend_from_slice(b"\n");
            b += 1;
        }
        out.truncate(n);
        out
    }

    fn tmpfile(tag: &str) -> File {
        let p = std::env::temp_dir().join(format!("pargz_test_{tag}_{}", std::process::id()));
        File::create(p).unwrap()
    }

    #[test]
    fn roundtrip_multi_member() {
        // Member boundary is 16MiB; 35MB spans three members.
        let data = pattern(35 * 1024 * 1024 + 7, 0x1234_5678);
        let mut gz = ParGz::new(tmpfile("rt"), flate2::Compression::default());
        for chunk in data.chunks(1 << 20) {
            gz.write_all(chunk).unwrap();
        }
        gz.flush().unwrap();
        let path = std::env::temp_dir().join(format!("pargz_test_rt_{}", std::process::id()));
        let mut dec = MultiGzDecoder::new(File::open(&path).unwrap());
        let mut back = Vec::new();
        dec.read_to_end(&mut back).unwrap();
        assert_eq!(back, data);
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn empty_and_small() {
        let mut gz = ParGz::new(tmpfile("es"), flate2::Compression::default());
        gz.write_all(b"").unwrap();
        gz.flush().unwrap();
        let mut gz = ParGz::new(tmpfile("es2"), flate2::Compression::default());
        gz.write_all(b"hello fastq line\n").unwrap();
        gz.flush().unwrap();
        let path = std::env::temp_dir().join(format!("pargz_test_es2_{}", std::process::id()));
        let mut dec = MultiGzDecoder::new(File::open(&path).unwrap());
        let mut back = String::new();
        dec.read_to_string(&mut back).unwrap();
        assert_eq!(back, "hello fastq line\n");
        std::fs::remove_file(path).ok();
    }

    #[test]
    fn interleaved_small_writes_and_idempotent_flush() {
        let data = pattern(3 * 1024 * 1024, 99);
        let mut gz = ParGz::new(tmpfile("iw"), flate2::Compression::default());
        // One-byte-ish writes exercise the accumulator path.
        for chunk in data.chunks(97) {
            gz.write_all(chunk).unwrap();
        }
        gz.flush().unwrap();
        gz.flush().unwrap(); // idempotent
        let path = std::env::temp_dir().join(format!("pargz_test_iw_{}", std::process::id()));
        let mut dec = MultiGzDecoder::new(File::open(&path).unwrap());
        let mut back = Vec::new();
        dec.read_to_end(&mut back).unwrap();
        assert_eq!(back, data);
        std::fs::remove_file(path).ok();
    }
}

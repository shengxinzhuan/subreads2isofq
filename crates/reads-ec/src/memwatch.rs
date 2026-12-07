//! Process memory peak tracking.
//!
//! The per-phase `log_mem` lines in `himt-correct::driver` sample
//! `/proc/self/status` at a handful of phase boundaries, and nothing runs
//! after the last round — but the peak routinely lands *between* phases or
//! during output (the decoded `Vec<CorrectedRead>` in main). A background
//! thread sampling VmRSS at a fine interval catches the peak wherever it
//! happens, and the kernel's VmHWM (the exact high-water mark) is folded in
//! on every read, so the reported peak is exact even if the spike fell
//! between two ticks.
//!
//! The report also prints the cgroup peak when available
//! (v2 `memory.peak`, v1 `memory.max_usage_in_bytes`): that is what external
//! monitors (SLURM, systemd, container runtimes) report, and it includes the
//! page cache charged for file I/O — reading a large FASTQ once charges its
//! whole size, so the cgroup number can sit tens of GB above RSS without
//! either being wrong.

use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::time::Duration;

fn status_field_kb(key: &str) -> Option<u64> {
    let s = std::fs::read_to_string("/proc/self/status").ok()?;
    s.lines()
        .find(|l| l.starts_with(key))
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|v| v.parse::<u64>().ok())
}

fn read_u64_file(path: &str) -> Option<u64> {
    std::fs::read_to_string(path)
        .ok()?
        .trim()
        .parse::<u64>()
        .ok()
}

/// cgroup memory peak in KiB: v2 `memory.peak` (bytes), then v1
/// `memory.max_usage_in_bytes` (bytes). `None` when not confined / mounted.
pub fn cgroup_peak_kb() -> Option<u64> {
    read_u64_file("/sys/fs/cgroup/memory.peak")
        .or_else(|| read_u64_file("/sys/fs/cgroup/memory/memory.max_usage_in_bytes"))
        .map(|b| b / 1024)
}

pub struct MemWatch {
    stop: Arc<AtomicBool>,
    peak_kb: Arc<AtomicU64>,
    handle: Option<std::thread::JoinHandle<()>>,
}

impl MemWatch {
    /// Start sampling VmRSS every `interval`, folding in VmHWM each tick.
    pub fn start(interval: Duration) -> Self {
        let stop = Arc::new(AtomicBool::new(false));
        let peak_kb = Arc::new(AtomicU64::new(0));
        let t = {
            let stop = stop.clone();
            let peak_kb = peak_kb.clone();
            std::thread::Builder::new()
                .name("memwatch".into())
                .spawn(move || {
                    while !stop.load(Ordering::Relaxed) {
                        let rss = status_field_kb("VmRSS:").unwrap_or(0);
                        let hwm = status_field_kb("VmHWM:").unwrap_or(0);
                        peak_kb.fetch_max(rss.max(hwm), Ordering::Relaxed);
                        std::thread::sleep(interval);
                    }
                })
                .expect("spawn memwatch thread")
        };
        MemWatch {
            stop,
            peak_kb,
            handle: Some(t),
        }
    }

    fn sample_once(&self) {
        let rss = status_field_kb("VmRSS:").unwrap_or(0);
        let hwm = status_field_kb("VmHWM:").unwrap_or(0);
        self.peak_kb.fetch_max(rss.max(hwm), Ordering::Relaxed);
    }

    /// Stop the sampler and log the run's true peak RSS plus, when visible,
    /// the cgroup peak (the number external monitors report).
    pub fn report(mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
        // Final sample after join: output writing is done by now and the
        // kernel HWM reflects every fault the process ever took.
        self.sample_once();
        let peak = self.peak_kb.load(Ordering::Relaxed) as f64 / 1_048_576.0;
        match cgroup_peak_kb() {
            Some(cg) => log::info!(
                "[mem] peak rss {peak:.2}GB (sampled + VmHWM); cgroup peak {:.2}GB (includes page cache)",
                cg as f64 / 1_048_576.0
            ),
            None => log::info!("[mem] peak rss {peak:.2}GB (sampled + VmHWM)"),
        }
    }
}

impl Drop for MemWatch {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

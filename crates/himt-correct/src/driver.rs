//! Correction driver: hifiasm `cal_ec_r` (ecovlp.cpp:6268) equivalent.
//!
//! Each round = (all-vs-all overlap via the hifiasm chaining engine,
//! [`crate::chain`]) → (per-read realignment, `gen_hc_r_alin`) → (per-read
//! windowed consensus, `wcns_gen`) → (apply corrections, hifiasm
//! `worker_sl_ec`). Default: 3 rounds (`asm_opt.number_of_round`,
//! CommandLines.cpp:280).
//!
//! himt runs the C with `number_of_pround = 0` (CommandLines.cpp:282 — the
//! upstream 3 is commented out), so all three rounds are FULL passes
//! (`cal_ec_multiple`), and `worker_hap_post_rev` reverse-complements the
//! whole read set after every round except an odd-numbered last one. This
//! driver reproduces that structure; the hifiasm sec-round machinery
//! (`cal_sec_ec_multiple`: coverage gate, exact installs, restricted
//! chaining — Stage B, DD-23) is config-gated behind
//! [`CorrectConfig::sec_rounds`] and off by default, matching the C binary's
//! actual behavior.
//!
//! Overlap source: the ported hifiasm k=51 HPC minimizer chaining engine
//! (`ha_get_new_candidates` + `chain_DP`), which replaces the former
//! minimap2 `ava` source (DD-7 update). The k=51 HPC seeds give the
//! specificity hifiasm has on this sparse mt-rich data; spurious
//! ~40%-identity pairs never form chains, so no post-hoc edit-rate gate is
//! needed.

use std::path::Path;
use std::sync::Arc;

use anyhow::Context;
use rustc_hash::FxHashMap;

use crate::chain::{ChainIndex, ChainParams, build_flt, overlaps_for_query, overlaps_for_query_in};
use crate::consensus::{Correction, VoteParams, wcns_gen};
use crate::packed::PackedStore;
use crate::realign::RealignParams;

/// Reads whose quality-string length differed from the sequence length
/// (malformed input records). Their level arrays are padded/truncated at
/// load to restore the `levels.len() == seq.len()` invariant the packed
/// stores and the phase-2 remap rely on. Counted for the load summary.
static QUAL_LEN_FIXED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// hifiasm `asm_opt.number_of_round` (3) and friends.
#[derive(Clone, Debug)]
pub struct CorrectConfig {
    pub params: RealignParams,
    pub rounds: usize,
    pub threads: usize,
    /// Run the hifiasm sec-round machinery (coverage gate + exact installs +
    /// restricted chaining, DD-23) for rounds >= 1. himt's C binary has
    /// `number_of_pround = 0`, so its rounds are all full passes — this
    /// matches that by default.
    pub sec_rounds: bool,
    /// ONT/CLR input: drop short/low-quality reads and keep the quality
    /// stream in sync with base edits. Independent of `params.chem_drop`
    /// (which only toggles the `ff_tend` chemistry drop).
    pub is_ont: bool,
    /// Override the chaining bandwidth fraction; `None` keeps the preset
    /// (0.05 ONT, 0.02 HiFi).
    pub bw_thres: Option<f64>,
    /// Cap on chaining candidates per read; `None` keeps the coverage-derived
    /// `max_n_chain`.
    pub max_n_chain: Option<u32>,
}

impl CorrectConfig {
    pub fn ont(threads: usize) -> Self {
        CorrectConfig {
            params: RealignParams::ont(),
            rounds: 3,
            threads,
            sec_rounds: false,
            is_ont: true,
            bw_thres: None,
            max_n_chain: None,
        }
    }
    pub fn hifi(threads: usize) -> Self {
        CorrectConfig {
            params: RealignParams::hifi(),
            rounds: 3,
            threads,
            sec_rounds: false,
            is_ont: false,
            bw_thres: None,
            max_n_chain: None,
        }
    }
    /// ONT R10.4.1 calibration (DD-35): the R9 `e_rate` (0.07/0.08) accepts
    /// too many divergent overlaps at R10's ~0.5% raw error, and the
    /// coverage-derived chaining cap (635 on WFS-3, ~500 overlaps/read) is
    /// far above what the consensus needs. 0.05 + cap 100 keeps the residual
    /// error at 0.014% (raw 0.50%) while cutting correction wall time 2.4x
    /// versus the R9 preset on the same data.
    pub fn ont_r10(threads: usize) -> Self {
        let mut cfg = Self::ont(threads);
        cfg.params.e_rate = 0.05;
        cfg.max_n_chain = Some(100);
        cfg
    }
}

/// hifiasm's `[M::pec]` log line: total bases and corrected (non-match) bases.
#[derive(Clone, Copy, Debug, Default)]
pub struct CorrectStats {
    pub bases_in: u64,
    pub bases_corrected: u64,
    pub reads_in: u64,
    pub reads_corrected: u64,
    /// Round-0 k-mer depth peaks (ha_pt_gen's ha_analyze_count, hist.cpp:74)
    /// in the same shape hifiasm dumps to `<prefix>.ec.bin`
    /// (`write_All_reads`, Process_Read.cpp:69): the homozygous peak and the
    /// heterozygous peak (-1 when the histogram has none).
    pub hom_cov: i32,
    pub het_cov: i32,
}

/// One read in, one read out. ONT quality is quantized to hifiasm's four
/// levels at load and remapped op-by-op on apply (`worker_sl_ec`'s `is_sc`
/// path): matches/substitutions keep the old level, insertions get the
/// 5-base window minimum, deletions drop it. Output uses hifiasm's quantized
/// alphabet (`*4>H`). HiFi has no quality output path.
pub struct CorrectedRead {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

/// Run the full correction pipeline. Consumes the input records (himt-seq
/// `Record`) from any iterator — the CLI streams gz/FASTQ straight from the
/// reader so the raw text records are never all resident. The read set lives
/// exactly once during the rounds — packed 2-bit in a [`PackedStore`]
/// (DD-25), the CLI keeps no second copy of the input beside the corrected
/// output; returns corrected reads plus stats.
pub fn correct<I>(
    records: I,
    cfg: &CorrectConfig,
    work_dir: &Path,
) -> anyhow::Result<(Vec<CorrectedRead>, CorrectStats)>
where
    I: IntoIterator<Item = anyhow::Result<himt_seq::fastx::Record>>,
{
    let mut out = Vec::new();
    let stats = correct_streaming(records, cfg, work_dir, None, &mut |name, seq, qual| {
        out.push(CorrectedRead {
            name: name.to_string(),
            seq: seq.to_vec(),
            qual: qual.map(|q| q.to_vec()),
        });
    })?;
    Ok((out, stats))
}

/// Streaming variant of [`correct`]: each corrected read is handed to `sink`
/// in input order (borrowed buffers, valid for the call only) instead of
/// collecting the whole set — at full scale the collected form is ~2 bytes
/// per base of ASCII (seq + decoded qualities), which would dominate the
/// process high-water mark. When `ec_bin` is `Some`, hifiasm's
/// `<prefix>.ec.bin` is written straight from the packed stores
/// ([`crate::ecbin::write_ec_bin_packed`]) before the streaming pass.
pub fn correct_streaming<I>(
    records: I,
    cfg: &CorrectConfig,
    work_dir: &Path,
    ec_bin: Option<&Path>,
    sink: &mut dyn FnMut(&str, &[u8], Option<&[u8]>),
) -> anyhow::Result<CorrectStats>
where
    I: IntoIterator<Item = anyhow::Result<himt_seq::fastx::Record>>,
{
    std::fs::create_dir_all(work_dir)
        .with_context(|| format!("create work dir {}", work_dir.display()))?;
    log_mem(0, "load start");

    // hifiasm's ONT input filter (`htab.cpp:762-764`): `rl_cut = 1000` and
    // `sc_cut = 10` under `--ont`, i.e. drop reads shorter than 1 kb or with
    // cumulative Phred below 10*len (mean Q < 10). The C applies it while
    // loading, so those reads never appear in the corrected output.
    //
    // Streaming load: records are filtered, packed and quantized in batches,
    // so the peak holds one batch of raw text instead of the whole input
    // (the raw Vec<Record> was the single largest transient at full scale).
    const LOAD_BATCH: usize = 8192;
    let ont = cfg.is_ont;
    let t_load = std::time::Instant::now();
    let mut names: Vec<String> = Vec::new();
    // ONT qualities live in a 2-bit packed CSR store (DD-25's quality twin);
    // HiFi has no quality path in the rounds, so its raw strings are just
    // carried through for the output.
    let mut qstore = crate::qstore::QualStore::new();
    let mut quals_hifi: Vec<Option<Vec<u8>>> = Vec::new();
    let mut store = PackedStore::new();
    let mut n_in = 0u64;
    // One pool for the whole load: quantize runs inside it per batch (the
    // serial quantize pass was the second load-phase bottleneck after gzip
    // inflation).
    let load_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads.max(1))
        .build()
        .context("build load pool")?;
    let mut batch: Vec<himt_seq::fastx::Record> = Vec::with_capacity(LOAD_BATCH);
    let drain = |batch: &mut Vec<himt_seq::fastx::Record>,
                     store: &mut PackedStore,
                     qstore: &mut crate::qstore::QualStore,
                     names: &mut Vec<String>,
                     quals_hifi: &mut Vec<Option<Vec<u8>>>|
     -> anyhow::Result<()> {
        // DD-25: encode at load — plain Vec<u8> sequence becomes ~1/16 the
        // bytes in 2-bit words for the whole run.
        let seqs: Vec<&[u8]> = batch.iter().map(|r| r.seq.as_slice()).collect();
        store.push_all_parallel(&seqs, cfg.threads);
        drop(seqs);
        // hifiasm quantizes at load (`ha_compress_qual`); ONT requires FASTQ
        // so the quality gates in `rphase_hc` have data. Order-preserving
        // parallel map: names/quals stay in input order.
        let pairs: Vec<(String, Option<Vec<u8>>)> = load_pool.install(|| {
            use rayon::prelude::*;
            std::mem::take(batch)
                .into_par_iter()
                .map(|r| {
                    let slen = r.seq.len();
                    let mut q = r.qual;
                    if ont {
                        let Some(ascii) = q.as_ref() else {
                            return Err(anyhow::anyhow!(
                                "ONT correction requires FASTQ input: read '{}' has no quality string",
                                r.name
                            ));
                        };
                        let mut lev = crate::qual::quantize(ascii);
                        if lev.len() != slen {
                            // Malformed record (qual shorter/longer than the
                            // seq): the C would read past its compressed qual
                            // buffer downstream. Pad with the last base's
                            // level (get_wqual's past-the-end clamp semantics)
                            // or truncate, restoring levels == bases.
                            QUAL_LEN_FIXED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let fill = lev.last().copied().unwrap_or(0);
                            lev.resize(slen, fill);
                        }
                        q = Some(lev);
                    }
                    Ok((r.name, q))
                })
                .collect::<anyhow::Result<Vec<_>>>()
        })?;
        names.reserve(pairs.len());
        if ont {
            // pack the batch's levels into the 2-bit store, then drop the
            // per-read vectors (they were the load phase's fragmentation
            // source — millions of small heap blocks)
            let qv: Vec<&[u8]> = pairs
                .iter()
                .map(|(_, q)| q.as_deref().unwrap_or(&[]))
                .collect();
            qstore.push_all_parallel(&qv, cfg.threads);
            names.extend(pairs.into_iter().map(|(n, _)| n));
        } else {
            quals_hifi.reserve(pairs.len());
            for (n, q) in pairs {
                names.push(n);
                quals_hifi.push(q);
            }
        }
        Ok(())
    };
    for rec in records {
        let r = rec?;
        n_in += 1;
        if ont {
            let len = r.seq.len();
            let min_q = crate::tunables::read_min_q();
            let keep = len >= crate::tunables::read_min_len()
                && match r.qual.as_ref() {
                    Some(q) => {
                        let n = len.min(q.len());
                        let tot: u64 =
                            q[..n].iter().map(|&b| b.saturating_sub(33) as u64).sum();
                        tot >= len as u64 * min_q
                    }
                    None => true,
                };
            if !keep {
                continue;
            }
        }
        batch.push(r);
        if batch.len() == LOAD_BATCH {
            drain(&mut batch, &mut store, &mut qstore, &mut names, &mut quals_hifi)?;
        }
    }
    if !batch.is_empty() {
        drain(&mut batch, &mut store, &mut qstore, &mut names, &mut quals_hifi)?;
    }
    drop(batch);
    if ont {
        log::info!(
            "[pec] ONT read filter: kept {} / {} (len >= {}, mean Q >= {})",
            store.n_reads(),
            n_in,
            crate::tunables::read_min_len(),
            crate::tunables::read_min_q()
        );
        let fixed = QUAL_LEN_FIXED.load(std::sync::atomic::Ordering::Relaxed);
        if fixed > 0 {
            log::warn!(
                "[pec] {fixed} reads had qual length != seq length; levels padded/truncated to match"
            );
        }
    }
    // The last batch's raw buffers are dead once packed, but mimalloc keeps
    // freed pages resident until a forced collect; return them before the
    // round-0 count table allocates.
    let t_release = std::time::Instant::now();
    crate::packed::alloc_release();
    log::info!(
        "[pec] loaded+packed {} reads in {:.1?} (release {:.1?})",
        store.n_reads(),
        t_load.elapsed(),
        t_release.elapsed()
    );
    log_mem(0, "after pack");
    let mut stats = CorrectStats {
        bases_in: store.total_bases(),
        reads_in: store.n_reads() as u64,
        ..CorrectStats::default()
    };
    // Round-0-once static high-frequency filter (ha_ft_gen, htab.cpp:1156):
    // full k-mer count -> hom peak -> flt; shared by every round and never
    // rebuilt. The full count table is dropped inside build_flt. The second
    // return is the initial dynamic max_n_chain (ha_opt_update_cov,
    // CommandLines.cpp:412-419).
    let t_flt = std::time::Instant::now();
    let (flt, mut max_n_chain, hom_cov, het_cov) = build_flt(&store, cfg.threads);
    stats.hom_cov = hom_cov;
    stats.het_cov = het_cov;
    log::info!("[pec] flt (high-freq filter) built in {:.1?}", t_flt.elapsed());
    log_mem(0, "after flt");

    // Cross-round PAF state (Stage B, hifiasm cal_sec_ec_multiple): round 0
    // records; rounds >= 1 verify exact blocks, skip finished reads, install
    // verified-exact overlaps without realignment, and restrict chaining to
    // the previous round's target pairs. Only active with
    // `cfg.sec_rounds` — the C binary runs full passes (see module docs).
    let mut paf = crate::paf::PafState::new(store.n_reads());
    // opt-in per-read tracing (HIMT_DEBUG_READS="name,name") — resolved to
    // read ids once; run_round logs the chained/deduped/realigned overlap
    // lists for those reads
    let dbg_reads: Option<rustc_hash::FxHashSet<u32>> = std::env::var("HIMT_DEBUG_READS")
        .ok()
        .map(|v| {
            v.split(',')
                .filter_map(|n| names.iter().position(|x| x == n).map(|i| i as u32))
                .collect()
        });
    for round in 0..cfg.rounds {
        let t0 = std::time::Instant::now();
        let (mnc, round_hom, round_het) = run_round(
            &mut store,
            cfg,
            &flt,
            max_n_chain,
            work_dir,
            round,
            &mut stats,
            &mut paf,
            &mut qstore,
            dbg_reads.as_ref(),
        )?;
        max_n_chain = mnc;
        // The C re-runs ha_pt_gen every round and overwrites
        // asm_opt.hom_cov/het_cov; what lands in `<prefix>.ec.bin` is the
        // LAST round's peaks, not round 0's.
        stats.hom_cov = round_hom;
        stats.het_cov = round_het;
        // C `worker_hap_post_rev` (ecovlp.cpp:3866, cal_ec_r's closing step):
        // reverse-complement the whole read set between rounds — round 1 runs
        // on RC'd reads, round 2 runs on the re-RC'd set. The flip happens
        // after every round except an odd-numbered last one (`is_sv`/`is_cr`
        // in cal_ec_r), so the default 3 rounds net out to the original
        // orientation. Skipped in sec-rounds mode (the C never combines the
        // two: sec rounds live inside one cal_ec_r call).
        if !cfg.sec_rounds && (round + 1 < cfg.rounds || (cfg.rounds - 1) % 2 == 1) {
            let t = std::time::Instant::now();
            flip_read_set(&mut store, &mut qstore, &mut quals_hifi, ont, &mut paf, cfg.threads)?;
            log::info!("[pec::round {round}] read set reverse-complemented in {:.1?}", t.elapsed());
        }
        log::info!(
            "[pec::round {round}] done in {:.1?}; cumulative corrected bases: {}",
            t0.elapsed(),
            stats.bases_corrected
        );
    }

    // final decode: stream corrected reads out in blocks (parallel decode,
    // in-order sink) instead of materializing the whole set; hifiasm's
    // `<prefix>.ec.bin` is written from the packed stores first, so neither
    // output ever holds more than one block of ASCII. Drop the round-only
    // structures and purge mimalloc's freed pages first.
    drop(paf);
    drop(flt);
    crate::packed::alloc_release();
    if let Some(path) = ec_bin {
        crate::ecbin::write_ec_bin_packed(
            &store,
            if ont { Some(&qstore) } else { None },
            &names,
            stats.hom_cov,
            stats.het_cov,
            stats.bases_in,
            path,
        )?;
    }
    {
        let store_ref = &store;
        let qstore_ref = &qstore;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(cfg.threads.max(1))
            .build()
            .context("build rayon pool")?;
        const OUT_BLOCK: usize = 2048;
        let n = store_ref.n_reads();
        for b in 0..n.div_ceil(OUT_BLOCK) {
            let c0 = b * OUT_BLOCK;
            let c1 = (c0 + OUT_BLOCK).min(n);
            let block: Vec<(Vec<u8>, Option<Vec<u8>>)> = pool.install(|| {
                use rayon::prelude::*;
                (c0..c1)
                    .into_par_iter()
                    .map_init(
                        || {
                            (
                                Vec::<u8>::with_capacity(48 * 1024),
                                Vec::<u8>::with_capacity(48 * 1024),
                            )
                        },
                        |(sbuf, qbuf), i| {
                            store_ref.decode_into(i, sbuf);
                            // ONT levels are emitted in hifiasm's quantized
                            // alphabet; HiFi passes its input strings through.
                            let qual = if ont {
                                qstore_ref.decode_into(i, qbuf);
                                Some(crate::qual::decode_levels(qbuf))
                            } else {
                                quals_hifi[i].clone()
                            };
                            (sbuf.clone(), qual)
                        },
                    )
                    .collect()
            });
            for (j, (seq, qual)) in block.iter().enumerate() {
                sink(&names[c0 + j], seq, qual.as_deref());
            }
        }
        drop(pool);
    }
    drop(store);
    drop(qstore);
    crate::packed::alloc_release();
    Ok(stats)
}

/// Per-read PAF bookkeeping action returned by the phase-1 closure.
enum PafAction {
    /// Keep the recorded entries unchanged (finished read, or round 0's
    /// initial empty state).
    Freeze,
    /// Replace the read's entries with a fresh recording.
    Replace(Vec<crate::paf::PafEntry>),
}

/// Post-merge dedup per y_id with the C's scoring (ecovlp.cpp:2994-3011):
/// is_match first, then x_span - 12*total_errors; ties keep the earlier
/// entry (chained survivors before exact installs, matching the olist
/// order the C dedups).
fn dedup_merged(regions: &mut Vec<crate::overlap::OverlapRegion>) {
    // score: is_match first, then x_span - 12*total_errors; ties keep the
    // earlier entry (chained survivors before exact installs, matching the
    // olist order the C dedups)
    let mut best: rustc_hash::FxHashMap<u32, (i64, usize)> = rustc_hash::FxHashMap::default();
    let mut keep = vec![false; regions.len()];
    for (i, z) in regions.iter().enumerate() {
        let score = (z.is_match as i64) << 40
            | (((z.x_pos_e + 1 - z.x_pos_s) as i64).saturating_sub(12 * z.total_errors as i64)).max(0).min((1 << 40) - 1);
        match best.get(&z.y_id) {
            Some(&(bs, _)) if bs >= score => {}
            _ => {
                if let Some(&(_, old)) = best.get(&z.y_id) {
                    keep[old] = false;
                }
                best.insert(z.y_id, (score, i));
                keep[i] = true;
            }
        }
    }
    let mut out = Vec::with_capacity(regions.len());
    for (i, z) in regions.drain(..).enumerate() {
        if keep[i] {
            out.push(z);
        }
    }
    *regions = out;
}

/// Log the process RSS/high-water mark at a phase boundary (v6: localizing
/// the memory jumps the rss timeline showed between rounds).
fn log_mem(round: usize, phase: &str) {
    let field = |k: &str| -> u64 {
        std::fs::read_to_string("/proc/self/status")
            .ok()
            .and_then(|s| {
                s.lines()
                    .find(|l| l.starts_with(k))
                    .and_then(|l| l.split_whitespace().nth(1).and_then(|v| v.parse::<u64>().ok()))
            })
            .unwrap_or(0)
    };
    log::info!(
        "[pec::round {round}] mem {phase}: rss {:.2}GB, hwm {:.2}GB",
        field("VmRSS:") as f64 / 1_048_576.0,
        field("VmHWM:") as f64 / 1_048_576.0
    );
}

fn reverse_complement(seq: &mut [u8]) {
    seq.reverse();
    for b in seq.iter_mut() {
        *b = match *b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        };
    }
}

/// Reverse-complement every read (C `worker_hap_post_rev`'s sequence pass,
/// ecovlp.cpp:3890-3902): rebuild the packed store with each read RC'd,
/// reverse the packed quality levels in lockstep, and mirror the recorded
/// PAF entries (`flip_paf_rc`). Read order, names and lengths are unchanged.
/// `quals_hifi` carries the HiFi passthrough strings (raw input qualities;
/// ONT's live in `qstore`).
fn flip_read_set(
    store: &mut PackedStore,
    qstore: &mut crate::qstore::QualStore,
    quals_hifi: &mut [Option<Vec<u8>>],
    ont: bool,
    paf: &mut crate::paf::PafState,
    threads: usize,
) -> anyhow::Result<()> {
    use rayon::prelude::*;
    let n = store.n_reads();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("build rayon pool")?;
    const FLIP_BLOCK: usize = 2048;
    let store_ref = &*store;
    let qstore_ref = &*qstore;
    let blocks: Vec<(Vec<u64>, Vec<u64>, Vec<u32>)> = pool.install(|| {
        (0..n.div_ceil(FLIP_BLOCK))
            .into_par_iter()
            .map_init(
                || (Vec::<u8>::with_capacity(48 * 1024), Vec::<u8>::with_capacity(48 * 1024)),
                |(buf, qlv), bi| {
                    let c0 = bi * FLIP_BLOCK;
                    let c1 = (c0 + FLIP_BLOCK).min(n);
                    let mut words: Vec<u64> = Vec::new();
                    let mut qwords: Vec<u64> = Vec::new();
                    let mut lens = Vec::with_capacity(c1 - c0);
                    for i in c0..c1 {
                        store_ref.decode_into(i, buf);
                        reverse_complement(buf);
                        lens.push(buf.len() as u32);
                        crate::packed::append_encoded(&mut words, buf);
                        if ont {
                            qstore_ref.decode_into(i, qlv);
                            qlv.reverse();
                            crate::qstore::append_encoded(&mut qwords, qlv);
                        }
                    }
                    (words, qwords, lens)
                },
            )
            .collect()
    });
    let total_words: usize = blocks.iter().map(|b| b.0.len()).sum();
    let total_qwords: usize = blocks.iter().map(|b| b.1.len()).sum();
    let mut words = Vec::with_capacity(total_words);
    let mut qwords = Vec::with_capacity(total_qwords);
    let mut lens = Vec::with_capacity(n);
    for (w, q, l) in blocks {
        words.extend_from_slice(&w);
        qwords.extend_from_slice(&q);
        lens.extend_from_slice(&l);
    }
    paf.flip(&lens);
    *store = PackedStore::from_parts(words, lens.clone());
    if ont {
        *qstore = crate::qstore::QualStore::from_parts(qwords, lens);
    } else {
        for q in quals_hifi.iter_mut().flatten() {
            q.reverse();
        }
    }
    Ok(())
}

/// One correction round over the current read set, in place.
///
/// Two phases, mirroring the C's `cal_ec_r` -> `sl_ec` split (ecovlp.cpp):
/// phase 1 computes every read's [`Correction`] in parallel (chain -> dedup
/// -> realign -> consensus) WITHOUT applying it — the corrections are
/// collected into a per-read vector while the packed store is still
/// exclusively read-borrowed (each worker decodes its query read once into a
/// per-thread buffer, and the realign/consensus fetch closures decode
/// targets on demand, DD-25). Phase 2, after the parallel readers have
/// joined, applies each correction (decode -> DD-21 scratch apply ->
/// re-encode) into a freshly built store that replaces the old one — reads
/// change word offsets when their length changes, so slots are not edited
/// in place; uncorrected reads are copied still-packed (hifiasm
/// `worker_sl_ec` writing the new bases back into R_INF).
fn run_round(
    store: &mut PackedStore,
    cfg: &CorrectConfig,
    flt: &Arc<FxHashMap<u64, u32>>,
    max_n_chain: u32,
    _work_dir: &Path,
    round: usize,
    stats: &mut CorrectStats,
    paf: &mut crate::paf::PafState,
    qstore: &mut crate::qstore::QualStore,
    dbg_reads: Option<&rustc_hash::FxHashSet<u32>>,
) -> anyhow::Result<(u32, i32, i32)> {
    // 1. Build the hifiasm chaining index over the current read set
    //    (minimizer counting -> per-round hom peak -> position index,
    //    ha_pt_gen htab.cpp:1252, against the static flt). Also folds this
    //    round's hom_cov into the running dynamic max_n_chain.
    let t_idx = std::time::Instant::now();
    let index = ChainIndex::build(&*store, flt, cfg.threads, max_n_chain);
    log::info!(
        "[pec::round {round}] chain index built in {:.1?} (max_n_chain {})",
        t_idx.elapsed(),
        index.max_n_chain
    );
    log_mem(round, "after index build");

    // 2.-4. Per read: chain against the index -> dedup -> realign ->
    //      consensus, fused into one pass. Chaining, realignment and
    //      consensus are independent per query read, so fusing changes
    //      nothing but the footprint: the overlap lists of ALL reads are
    //      never resident at once (several GB at full scale).
    let t_ch = std::time::Instant::now();
    let mut params = if cfg.is_ont { ChainParams::ont() } else { ChainParams::hifi() };
    if let Some(bw) = cfg.bw_thres {
        params.bw_thres = bw;
    }
    params.max_n_chain =
        cfg.max_n_chain.map(|n| n as usize).unwrap_or(index.max_n_chain);
    let vote = VoteParams::production();
    // Stage B (sec rounds only): the reverse pair adjacency is derived once
    // per round from the recorded entries (C reverse_paf) and stays immutable
    // through phase 1.
    let use_sec = round > 0 && cfg.sec_rounds;
    let rev_pairs: Vec<Vec<(u32, bool)>> = if use_sec { paf.reverse_pairs() } else { Vec::new() };
    let n_finished = AtomicU64::new(0);
    let n_exact_inst = AtomicU64::new(0);
    let n_prog = AtomicU64::new(0);
    let n_oob_corr = AtomicU64::new(0);
    let p = &cfg.params;
    use rayon::prelude::*;
    use std::sync::atomic::{AtomicU64, Ordering};
    let t_chain = AtomicU64::new(0);
    let t_csplit: [AtomicU64; 10] = std::array::from_fn(|_| AtomicU64::new(0));
    let t_realn = AtomicU64::new(0);
    let t_wcns = AtomicU64::new(0);
    let t_fetch = AtomicU64::new(0);
    let t_seed = AtomicU64::new(0);
    let t_gate = AtomicU64::new(0);
    let t_seg = AtomicU64::new(0);
    let t_install = AtomicU64::new(0);
    let n_rcbytes = AtomicU64::new(0);
    let t_est = AtomicU64::new(0);
    let t_exz = AtomicU64::new(0);
    let n_exz = AtomicU64::new(0);
    let bt_calls: [AtomicU64; 7] = std::array::from_fn(|_| AtomicU64::new(0));
    let bt_ns: [AtomicU64; 7] = std::array::from_fn(|_| AtomicU64::new(0));
    let seed_drop = AtomicU64::new(0);
    let seed_keep = AtomicU64::new(0);
    let ext_gate: [AtomicU64; 3] = std::array::from_fn(|_| AtomicU64::new(0));
    let feat_hist: [AtomicU64; 363] = std::array::from_fn(|_| AtomicU64::new(0));
    let n_prefilter = AtomicU64::new(0);
    let n_prefilter_fb = AtomicU64::new(0);
    let rescue = AtomicU64::new(0);
    let smer_reject = AtomicU64::new(0);
    let dp_calls = AtomicU64::new(0);
    let dp_cols = AtomicU64::new(0);
    // regions that reach the consensus vote after rphase + per-y dedup, and
    // how many of them are still vote-eligible (is_match == 1). The C's
    // per-round "# exact o / # non-exact o" prints the same quantities.
    let n_region_final = AtomicU64::new(0);
    let n_region_m1 = AtomicU64::new(0);
    let n_region_prealn = AtomicU64::new(0);
    let n_region_prephase = AtomicU64::new(0);
    let n_region_phase_m1 = AtomicU64::new(0);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads)
        .build()
        .context("build rayon pool")?;
    // Phase 1 (hifiasm `cal_ec_r`): compute each read's Correction without
    // applying it. The packed store is only read here (the fetch closures
    // decode from it); all parallel work joins into `cors` before phase 2
    // mutates anything. Each worker decodes its query read once into the
    // per-thread `qbuf` (DD-25); `tbuf` serves the PAF target decodes.
    // The fourth element is the round's PAF bookkeeping action: freeze
    // (finished read or empty pair set) or replace with freshly recorded
    // entries.
    let (cors, extras): (Vec<Option<Correction>>, Vec<(usize, usize, PafAction)>) = {
        let paf_reads = &paf.reads;
        let prev_corr = &paf.prev_corr;
        let store_ref = &*store;
        let qstore_ref = &*qstore;
        let lens = store_ref.lens();
        let n = store_ref.n_reads();
        let ont = cfg.is_ont;
        pool.install(|| {
            (0..n)
                .into_par_iter()
                .map_init(
                    || {
                        (
                            Vec::<u8>::with_capacity(48 * 1024),
                            Vec::<u8>::with_capacity(48 * 1024),
                            Vec::<u8>::with_capacity(48 * 1024),
                            crate::align::AlignerScratch::new(),
                            rustc_hash::FxHashMap::<u32, Vec<u8>>::default(),
                        )
                    },
                    |(qbuf, tbuf, qlv, scratch, tcache), qid| {
                    let t0 = std::time::Instant::now();
                    store_ref.decode_into(qid, qbuf);
                    if ont {
                        // the query's levels feed gen_rphase_dp's quality
                        // gates; decoded once per read like the sequence
                        qstore_ref.decode_into(qid, qlv);
                    }
                    let seq: &[u8] = qbuf;
                    // Per-read decoded-target cache. Realign, rphase and the
                    // consensus gap fill all fetch the same targets — the gap
                    // fill once per non-M trace run of every candidate, which
                    // dominates phase-1 on high-error ONT data. Decoding from
                    // the packed store is deterministic, so serving repeats
                    // from this map changes nothing but time. Cleared per
                    // read: targets are query-specific and phase-1 sequences
                    // are frozen for the whole round.
                    tcache.clear();
                    let mut fetch = |id: u32, buf: &mut Vec<u8>| {
                        if let Some(c) = tcache.get(&id) {
                            buf.clone_from(c);
                        } else {
                            store_ref.decode_into(id as usize, buf);
                            tcache.insert(id, buf.clone());
                        }
                    };
                    let done = n_prog.fetch_add(1, Ordering::Relaxed) + 1;
                    if done % 100_000 == 0 {
                        log::info!(
                            "[pec::round {round}] phase1 progress: {done}/{n} reads in {:.1?}",
                            t_ch.elapsed()
                        );
                    }
                    // Stage B (sec rounds): verify recorded entries, skip
                    // finished reads, install verified-exact overlaps, and
                    // restrict chaining to previous target pairs (hifiasm
                    // worker_hap_dc_ec / _ec0 + h_ec_lchain_re2). With
                    // sec_rounds off, every round is a full pass.
                    let (restrict, exact, action0): (
                        Option<rustc_hash::FxHashSet<(u32, bool)>>,
                        Vec<crate::overlap::OverlapRegion>,
                        Option<PafAction>,
                    ) = if !use_sec {
                        (None, Vec::new(), None)
                    } else {
                        let entries = &paf_reads[qid];
                        if entries.is_empty() {
                            // no recorded pairs to re-find (C: empty paf ->
                            // restricted chaining finds nothing)
                            t_chain.fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
                            return (None, 0usize, 0usize, PafAction::Freeze);
                        }
                        let ve: Vec<crate::paf::PafEntry> = entries
                            .iter()
                            .map(|e| {
                                fetch(e.y_id, tbuf);
                                crate::paf::verify_entry(
                                    e,
                                    seq,
                                    tbuf,
                                    prev_corr[e.y_id as usize].as_ref(),
                                )
                                .entry
                            })
                            .collect();
                        if crate::paf::read_finished(&ve, seq.len() as u32) {
                            n_finished.fetch_add(1, Ordering::Relaxed);
                            t_chain.fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
                            return (None, 0usize, 0usize, PafAction::Freeze);
                        }
                        let exact: Vec<crate::overlap::OverlapRegion> = ve
                            .iter()
                            .filter(|e| e.el)
                            .map(|e| {
                                let mut z = crate::paf::install_exact(e);
                                z.x_id = qid as u32;
                                z
                            })
                            .collect();
                        n_exact_inst.fetch_add(exact.len() as u64, Ordering::Relaxed);
                        let pair_set: rustc_hash::FxHashSet<(u32, bool)> = ve
                            .iter()
                            .filter(|e| !e.el)
                            .map(|e| (e.y_id, e.rev))
                            .chain(rev_pairs[qid].iter().copied())
                            .collect();
                        (Some(pair_set), exact, None)
                    };
                    let mut olaps = match &restrict {
                        Some(rs) => overlaps_for_query_in(qid as u32, seq, &index, &lens, &params, Some(rs)),
                        None => overlaps_for_query(qid as u32, seq, &index, &lens, &params),
                    };
                    let cs = crate::chain::ctt::drain();
                    for i in 0..10 {
                        t_csplit[i].fetch_add(cs[i], Ordering::Relaxed);
                    }
                    let dbg_this = dbg_reads.is_some_and(|s| s.contains(&(qid as u32)));
                    if dbg_this {
                        let ys: Vec<(u32, bool, i64)> = olaps
                            .iter()
                            .map(|z| (z.region.y_id, z.region.y_pos_strand, z.region.shared_seed as i64))
                            .collect();
                        log::info!("[dbg qid {qid}] chained {} overlaps: {:?}", olaps.len(), ys);
                    }
                    let n_ol = olaps.len();
                    if olaps.is_empty() && exact.is_empty() {
                        t_chain.fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
                        // nothing survived this round: the read's entries are
                        // re-recorded as empty (C push_ne_ovlp on an empty
                        // olist), except round 0 where the vec starts empty
                        let act = if round == 0 {
                            PafAction::Freeze
                        } else {
                            PafAction::Replace(Vec::new())
                        };
                        return (None, 0usize, n_ol, act);
                    }
                    // NO pre-realign dedup: the C realigns every chained
                    // overlap, runs the phase filter on the full set
                    // (ecovlp.cpp:3382) and only then dedups per y_id
                    // (dedup_chains, ecovlp.cpp:3387). A pre-dedup here was a
                    // perf optimization that changed the phase evidence
                    // counts (fewer overlaps -> fewer SNP candidates cross
                    // the occ floors) and hence the vote pool.
                    if dbg_this {
                        let ys: Vec<u32> = olaps.iter().map(|z| z.region.y_id).collect();
                        log::info!("[dbg qid {qid}] post-dedup {} overlaps: {:?}", olaps.len(), ys);
                    }
                    t_chain.fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    let t1 = std::time::Instant::now();
                    crate::realign::gen_hc_r_alin_with(
                        scratch,
                        tbuf,
                        &mut olaps,
                        seq,
                        seq.len(),
                        &mut fetch,
                        p.e_rate,
                        p.window_len,
                        crate::realign::E_KHIT,
                        p.chem_drop,
                        p.align_gap_rate,
                        p.align_gap_max,
                    );
                    t_realn.fetch_add(t1.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    if dbg_this {
                        let ys: Vec<(u32, u8, u32)> = olaps
                            .iter()
                            .map(|z| (z.region.y_id, z.region.is_match, z.region.total_errors))
                            .collect();
                        log::info!("[dbg qid {qid}] post-realign {} overlaps (y, is_match, errs): {:?}", olaps.len(), ys);
                    }
                    let (f, sd, gt, sg) = crate::realign::rlt::drain();
                    t_fetch.fetch_add(f, Ordering::Relaxed);
                    t_seed.fetch_add(sd, Ordering::Relaxed);
                    t_gate.fetch_add(gt, Ordering::Relaxed);
                    t_seg.fetch_add(sg, Ordering::Relaxed);
                    let sinst = crate::realign::rlt::drain_install();
                    t_install.fetch_add(sinst, Ordering::Relaxed);
                    let rcbytes = crate::realign::rlt::drain_rc();
                    n_rcbytes.fetch_add(rcbytes, Ordering::Relaxed);
                    let (eg, rc, sj) = crate::realign::rlt::drain_gate();
                    for i in 0..3 {
                        ext_gate[i].fetch_add(eg[i], Ordering::Relaxed);
                    }
                    rescue.fetch_add(rc[0] + rc[1], Ordering::Relaxed);
                    smer_reject.fetch_add(sj, Ordering::Relaxed);
                    let (est, exz, ncall) = crate::realign::rlt::drain_exz();
                    t_est.fetch_add(est, Ordering::Relaxed);
                    t_exz.fetch_add(exz, Ordering::Relaxed);
                    n_exz.fetch_add(ncall, Ordering::Relaxed);
                    let bt = crate::realign::rlt::drain_bt();
                    for (b, v) in bt.iter().enumerate() {
                        bt_calls[b].fetch_add(v[0], Ordering::Relaxed);
                        bt_ns[b].fetch_add(v[1], Ordering::Relaxed);
                    }
                    let g = crate::realign::rlt::SEED_GATE.with(|c| c.replace([0; 2]));
                    seed_drop.fetch_add(g[0], Ordering::Relaxed);
                    seed_keep.fetch_add(g[1], Ordering::Relaxed);
                    n_prefilter.fetch_add(crate::realign::rlt::drain_prefilter(), Ordering::Relaxed);
                    n_prefilter_fb.fetch_add(crate::realign::rlt::drain_prefilter_fallback(), Ordering::Relaxed);
                    if crate::realign::dbgflag::feat() {
                        let h = crate::realign::rlt::drain_feat();
                        for (b, o) in h.iter().enumerate() {
                            for (k, v) in o.iter().enumerate() {
                                feat_hist[b * 3 + k].fetch_add(*v, Ordering::Relaxed);
                            }
                        }
                    }
                    let (dc, dco) = crate::align::astats::drain();
                    dp_calls.fetch_add(dc, Ordering::Relaxed);
                    dp_cols.fetch_add(dco, Ordering::Relaxed);
                    let t2 = std::time::Instant::now();
                    let mut regions: Vec<crate::overlap::OverlapRegion> =
                        olaps.into_iter().map(|z| z.region).collect();
                    // exact installs join AFTER the realigned survivors (the
                    // C appends el entries after the rechain loop,
                    // ecovlp.cpp:4794-4813), then the merged list is
                    // deduped per y_id with the C's scoring (is_match first,
                    // then span - 12*errors, ecovlp.cpp:2994-3011)
                    if !exact.is_empty() {
                        regions.extend(exact);
                        dedup_merged(&mut regions);
                    }
                    // hifiasm `rphase_hc` (ecovlp.cpp:3382): demote overlaps
                    // carrying heterozygous-allele evidence out of the vote
                    // (is_match 1 -> 2) BEFORE the per-y dedup and the
                    // consensus; wcns_gen then only votes is_match==1
                    // windows (ecovlp.cpp:2352-equivalent in consensus).
                    n_region_prealn.fetch_add(regions.len() as u64, Ordering::Relaxed);
                    {
                        let pp = crate::phase::PhaseParams {
                            ont,
                            qlev: if ont { Some(qlv.as_slice()) } else { None },
                            qlevels: if ont { Some(qstore_ref) } else { None },
                            lens: Some(lens),
                        };
                        crate::phase::rphase_hc(&mut regions, seq, qid as u32, &mut fetch, tbuf, &pp);
                    }
                    n_region_prephase.fetch_add(regions.len() as u64, Ordering::Relaxed);
                    n_region_phase_m1.fetch_add(
                        regions.iter().filter(|z| z.is_match == 1).count() as u64,
                        Ordering::Relaxed,
                    );
                    if dbg_this {
                        let m1 = regions.iter().filter(|z| z.is_match == 1).count();
                        log::info!(
                            "[dbg qid {qid}] post-rphase {} regions, is_match1 {m1}: {:?}",
                            regions.len(),
                            regions.iter().map(|z| (z.y_id, z.is_match)).collect::<Vec<_>>()
                        );
                    }
                    dedup_merged(&mut regions);
                    n_region_final.fetch_add(regions.len() as u64, Ordering::Relaxed);
                    n_region_m1.fetch_add(
                        regions.iter().filter(|z| z.is_match == 1).count() as u64,
                        Ordering::Relaxed,
                    );
                    let (corr, nec) = wcns_gen(&mut regions, seq, &mut fetch, lens, &vote, qid as u32);
                    if dbg_this {
                        log::info!("[dbg qid {qid}] post-wcns: {} regions, corrected bases {}", regions.len(), nec);
                    }
                    t_wcns.fetch_add(t2.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    // Invariant: edits address the OLD read, so each needs
                    // bpos <= len (and bpos+del <= len when it consumes old
                    // bases). A rare consensus path breaks this; the C reads
                    // past its buffers there (UB but no crash), so log the
                    // read and let the phase-2 apply clamp deterministically
                    // instead of panicking.
                    if nec > 0 {
                        let slen = seq.len() as u32;
                        if corr
                            .edit_runs()
                            .any(|(bpos, del, _)| bpos > slen || bpos + del > slen)
                        {
                            n_oob_corr.fetch_add(1, Ordering::Relaxed);
                            log::warn!(
                                "[pec::round {round}] qid {qid} (len {slen}): out-of-range correction edits {:?}",
                                corr.edit_runs().collect::<Vec<_>>()
                            );
                        }
                    }
                    // Record this round's PAF entries (push_ne_ovlp +
                    // extract_max_exact); round 0 only records.
                    let action = match action0 {
                        Some(a) => a,
                        None => PafAction::Replace(crate::paf::record_read(&regions, Some(&corr))),
                    };
                    // The Correction is collected, NOT applied — the apply
                    // is phase 2, after the parallel readers of the store
                    // join.
                    if nec > 0 {
                        (Some(corr), nec, n_ol, action)
                    } else {
                        (None, 0, n_ol, action)
                    }
                })
                .map(|(a, b, c, d)| (a, (b, c, d)))
                .unzip()
        })
    };
    // Phase 2 (hifiasm `sl_ec` / `worker_sl_ec`): apply each collected
    // correction and rebuild the packed store. Parallel-safe: blocks of
    // reads are disjoint, and every Correction was already materialized
    // against this round's phase-1-frozen sequences.
    log_mem(round, "after phase 1 (corrections collected)");
    let n_oob = n_oob_corr.load(Ordering::Relaxed);
    if n_oob > 0 {
        log::warn!(
            "[pec::round {round}] {n_oob} reads had out-of-range correction edits (clamped on apply)"
        );
    }
    // the index and the reverse-pair adjacency are phase-1-only; free them
    // (and their pages) before the rebuild allocates the replacement store
    let round_max_n_chain = index.max_n_chain;
    let round_hom_cov = index.hom_cov;
    let round_het_cov = index.het_cov;
    drop(index);
    drop(rev_pairs);
    crate::packed::alloc_release();
    // install this round's recordings (sequential: disjoint slots)
    let mut necs: Vec<usize> = Vec::with_capacity(extras.len());
    let mut n_olap: usize = 0;
    {
        let mut acts: Vec<PafAction> = Vec::with_capacity(extras.len());
        for (nec, n_ol, act) in extras {
            necs.push(nec);
            n_olap += n_ol;
            acts.push(act);
        }
        let (mut n_ent, mut n_el) = (0u64, 0u64);
        for (qid, act) in acts.into_iter().enumerate() {
            if let PafAction::Replace(e) = act {
                n_ent += e.len() as u64;
                n_el += e.iter().filter(|x| x.el).count() as u64;
                paf.reads[qid] = e;
            }
        }
        log::info!(
            "[pec::round {round}] paf: {} finished; recorded {} entries ({} el); installed {} exact overlaps",
            n_finished.load(Ordering::Relaxed),
            n_ent,
            n_el,
            n_exact_inst.load(Ordering::Relaxed)
        );
    }
    // Phase-1 statistics are logged BEFORE the phase-2 apply: a crash in the
    // apply must not take the stage breakdown with it, and t_ch then measures
    // phase 1 (+ the seconds-scale paf install) rather than phase 1 + 2.
    log::info!(
        "[pec::round {round}] chain+realign+consensus done in {:.1?}: {} overlaps over {} reads; regions after realign {} -> after rphase {} (is_match1 {}) -> after dedup {} (is_match1 {})",
        t_ch.elapsed(),
        n_olap,
        store.n_reads(),
        n_region_prealn.load(Ordering::Relaxed),
        n_region_prephase.load(Ordering::Relaxed),
        n_region_phase_m1.load(Ordering::Relaxed),
        n_region_final.load(Ordering::Relaxed),
        n_region_m1.load(Ordering::Relaxed),
    );
    let secs = |a: &AtomicU64| a.load(Ordering::Relaxed) as f64 / 1e9;
    log::info!(
        "[pec::round {round}] chain split (cpu-aggregate): sketch {:.0}s, candidates {:.0}s ({} entries), sort {:.0}s, weight {:.0}s, dp {:.0}s ({} groups, sum_n2 {}), filter {:.0}s, diag {:.0}s",
        secs(&t_csplit[0]),
        secs(&t_csplit[1]),
        t_csplit[8].load(Ordering::Relaxed),
        secs(&t_csplit[2]),
        secs(&t_csplit[3]),
        secs(&t_csplit[4]),
        t_csplit[7].load(Ordering::Relaxed),
        t_csplit[9].load(Ordering::Relaxed),
        secs(&t_csplit[5]),
        secs(&t_csplit[6]),
    );
    log::info!(
        "[pec::round {round}] stage split (cpu-aggregate): chain {:.0}s, realign {:.0}s (fetch {:.0}s, seed {:.0}s, err-gate {:.0}s, seg {:.0}s [install {:.0}s, rc {}MB] = est {:.0}s + exz {:.0}s over {} calls, other {:.0}s), wcns {:.0}s",
        secs(&t_chain),
        secs(&t_realn),
        secs(&t_fetch),
        secs(&t_seed),
        secs(&t_gate),
        secs(&t_seg),
        secs(&t_install),
        n_rcbytes.load(Ordering::Relaxed) / (1 << 20),
        secs(&t_est),
        secs(&t_exz),
        n_exz.load(Ordering::Relaxed),
        secs(&t_realn) - secs(&t_fetch) - secs(&t_seed) - secs(&t_gate) - secs(&t_seg),
        secs(&t_wcns),
    );
    log::info!(
        "[pec::round {round}] seed gate: {} kept, {} dropped; err gate: {} kept, {} dropped ({} abandoned); rescue fills: {}; s-mer rejects: {}; prefilter drops: {} ({} fallback reads); dp engine: {} calls, {} cols",
        seed_keep.load(Ordering::Relaxed),
        seed_drop.load(Ordering::Relaxed),
        ext_gate[0].load(Ordering::Relaxed),
        ext_gate[1].load(Ordering::Relaxed),
        ext_gate[2].load(Ordering::Relaxed),
        rescue.load(Ordering::Relaxed),
        smer_reject.load(Ordering::Relaxed),
        n_prefilter.load(Ordering::Relaxed),
        n_prefilter_fb.load(Ordering::Relaxed),
        dp_calls.load(Ordering::Relaxed),
        dp_cols.load(Ordering::Relaxed),
    );
    if crate::realign::dbgflag::feat() {
        let mut s = String::new();
        for b in 0..121 {
            let d = feat_hist[b * 3].load(Ordering::Relaxed);
            let k = feat_hist[b * 3 + 1].load(Ordering::Relaxed);
            let o = feat_hist[b * 3 + 2].load(Ordering::Relaxed);
            if d + k + o > 0 {
                s += &format!(
                    "[c{}d{}: drop {} keep {} other {}] ",
                    (b / 11) * 10,
                    b % 11,
                    d,
                    k,
                    o
                );
            }
        }
        log::info!("[pec::round {round}] feat hist (cov%/10 x dens per-kb): {s}");
    }
    let bt_label = ["0-31", "32-63", "64-127", "128-255", "256-511", "512-1023", "1024+"];
    let bt_str = bt_label
        .iter()
        .enumerate()
        .map(|(b, l)| format!("{}: {} calls {:.0}s", l, bt_calls[b].load(Ordering::Relaxed), bt_ns[b].load(Ordering::Relaxed) as f64 / 1e9))
        .collect::<Vec<_>>()
        .join(", ");
    log::info!("[pec::round {round}] exz thre buckets: {bt_str}");
    {
        // decode -> apply (DD-21 scratch) -> re-encode; uncorrected reads
        // are copied still-packed. Order-preserving collect keeps read
        // order; transient peak is old+new store (~2.2GB at full scale).
        // For ONT the quality levels are remapped alongside the sequence
        // (`worker_sl_ec`'s is_sc path) and repacked into the new qual
        // store in the same pass.
        const P2_BLOCK: usize = 2048;
        let store_ref = &*store;
        let qstore_ref = &*qstore;
        let ont = cfg.is_ont;
        let n = store_ref.n_reads();
        let blocks: Vec<(Vec<u64>, Vec<u64>, Vec<u32>)> = pool.install(|| {
            use rayon::prelude::*;
            (0..n.div_ceil(P2_BLOCK))
                .into_par_iter()
                .map_init(
                    || {
                        (
                            Vec::<u8>::with_capacity(48 * 1024),
                            Vec::<u8>::new(),
                            Vec::<u8>::with_capacity(48 * 1024),
                        )
                    },
                    |(buf, scratch, qlv), bi| {
                        let c0 = bi * P2_BLOCK;
                        let c1 = (c0 + P2_BLOCK).min(n);
                        let mut words: Vec<u64> = Vec::new();
                        let mut qwords: Vec<u64> = Vec::new();
                        let mut lens: Vec<u32> = Vec::with_capacity(c1 - c0);
                        for i in c0..c1 {
                            match cors[i].as_ref() {
                                Some(c) => {
                                    if ont {
                                        qstore_ref.decode_into(i, qlv);
                                        let remapped = c.apply_qual(qlv);
                                        crate::qstore::append_encoded(&mut qwords, &remapped);
                                    }
                                    store_ref.decode_into(i, buf);
                                    c.apply_with_scratch(buf, scratch);
                                    lens.push(buf.len() as u32);
                                    crate::packed::append_encoded(&mut words, buf);
                                }
                                None => {
                                    lens.push(store_ref.lens()[i]);
                                    words.extend_from_slice(store_ref.packed_words(i));
                                    if ont {
                                        qwords.extend_from_slice(qstore_ref.packed_words(i));
                                    }
                                }
                            }
                        }
                        (words, qwords, lens)
                    },
                )
                .collect()
        });
        let total_words: usize = blocks.iter().map(|b| b.0.len()).sum();
        let total_qwords: usize = blocks.iter().map(|b| b.1.len()).sum();
        let mut words = Vec::with_capacity(total_words);
        let mut qwords = Vec::with_capacity(total_qwords);
        let mut lens = Vec::with_capacity(n);
        for (w, q, l) in blocks {
            words.extend_from_slice(&w);
            qwords.extend_from_slice(&q);
            lens.extend_from_slice(&l);
        }
        *store = PackedStore::from_parts(words, lens.clone());
        if ont {
            *qstore = crate::qstore::QualStore::from_parts(qwords, lens);
        }
    }
    crate::packed::alloc_release();
    // the applied corrections are the next round's target-frame adjusters
    paf.prev_corr = cors;
    log_mem(round, "after phase 2 (applied)");
    log::info!(
        "[pec::round {round}] chain+realign+consensus done in {:.1?}: {} overlaps over {} reads; regions after realign {} -> after rphase {} (is_match1 {}) -> after dedup {} (is_match1 {})",
        t_ch.elapsed(),
        n_olap,
        store.n_reads(),
        n_region_prealn.load(Ordering::Relaxed),
        n_region_prephase.load(Ordering::Relaxed),
        n_region_phase_m1.load(Ordering::Relaxed),
        n_region_final.load(Ordering::Relaxed),
        n_region_m1.load(Ordering::Relaxed),
    );
    let secs = |a: &AtomicU64| a.load(Ordering::Relaxed) as f64 / 1e9;
    log::info!(
        "[pec::round {round}] chain split (cpu-aggregate): sketch {:.0}s, candidates {:.0}s ({} entries), sort {:.0}s, weight {:.0}s, dp {:.0}s ({} groups, sum_n2 {}), filter {:.0}s, diag {:.0}s",
        secs(&t_csplit[0]),
        secs(&t_csplit[1]),
        t_csplit[8].load(Ordering::Relaxed),
        secs(&t_csplit[2]),
        secs(&t_csplit[3]),
        secs(&t_csplit[4]),
        t_csplit[7].load(Ordering::Relaxed),
        t_csplit[9].load(Ordering::Relaxed),
        secs(&t_csplit[5]),
        secs(&t_csplit[6]),
    );
    log::info!(
        "[pec::round {round}] stage split (cpu-aggregate): chain {:.0}s, realign {:.0}s (fetch {:.0}s, seed {:.0}s, err-gate {:.0}s, seg {:.0}s [install {:.0}s, rc {}MB] = est {:.0}s + exz {:.0}s over {} calls, other {:.0}s), wcns {:.0}s",
        secs(&t_chain),
        secs(&t_realn),
        secs(&t_fetch),
        secs(&t_seed),
        secs(&t_gate),
        secs(&t_seg),
        secs(&t_install),
        n_rcbytes.load(Ordering::Relaxed) / (1 << 20),
        secs(&t_est),
        secs(&t_exz),
        n_exz.load(Ordering::Relaxed),
        secs(&t_realn) - secs(&t_fetch) - secs(&t_seed) - secs(&t_gate) - secs(&t_seg),
        secs(&t_wcns),
    );
    log::info!(
        "[pec::round {round}] seed gate: {} kept, {} dropped; err gate: {} kept, {} dropped ({} abandoned); rescue fills: {}; s-mer rejects: {}; prefilter drops: {} ({} fallback reads); dp engine: {} calls, {} cols",
        seed_keep.load(Ordering::Relaxed),
        seed_drop.load(Ordering::Relaxed),
        ext_gate[0].load(Ordering::Relaxed),
        ext_gate[1].load(Ordering::Relaxed),
        ext_gate[2].load(Ordering::Relaxed),
        rescue.load(Ordering::Relaxed),
        smer_reject.load(Ordering::Relaxed),
        n_prefilter.load(Ordering::Relaxed),
        n_prefilter_fb.load(Ordering::Relaxed),
        dp_calls.load(Ordering::Relaxed),
        dp_cols.load(Ordering::Relaxed),
    );
    if crate::realign::dbgflag::feat() {
        let mut s = String::new();
        for b in 0..121 {
            let d = feat_hist[b * 3].load(Ordering::Relaxed);
            let k = feat_hist[b * 3 + 1].load(Ordering::Relaxed);
            let o = feat_hist[b * 3 + 2].load(Ordering::Relaxed);
            if d + k + o > 0 {
                s += &format!(
                    "[c{}d{}: drop {} keep {} other {}] ",
                    (b / 11) * 10,
                    b % 11,
                    d,
                    k,
                    o
                );
            }
        }
        log::info!("[pec::round {round}] feat hist (cov%/10 x dens per-kb): {s}");
    }
    let bt_label = ["0-31", "32-63", "64-127", "128-255", "256-511", "512-1023", "1024+"];
    let bt_str = bt_label
        .iter()
        .enumerate()
        .map(|(b, l)| format!("{}: {} calls {:.0}s", l, bt_calls[b].load(Ordering::Relaxed), bt_ns[b].load(Ordering::Relaxed) as f64 / 1e9))
        .collect::<Vec<_>>()
        .join(", ");
    log::info!("[pec::round {round}] exz thre buckets: {bt_str}");
    let corrected_reads = necs.iter().filter(|&&n| n > 0).count() as u64;
    stats.bases_corrected += necs.iter().map(|&n| n as u64).sum::<u64>();
    // "reads corrected" = reads still being corrected in the FINAL round;
    // earlier rounds' counts would double-count the same read.
    if round + 1 == cfg.rounds {
        stats.reads_corrected = corrected_reads;
    }
    Ok((round_max_n_chain as u32, round_hom_cov, round_het_cov))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// DD-35: the R10 preset only changes `e_rate` and the chaining cap; the
    /// rest of the ONT realign knobs must stay untouched.
    #[test]
    fn ont_r10_preset() {
        let cfg = CorrectConfig::ont_r10(8);
        assert!(cfg.is_ont);
        assert_eq!(cfg.rounds, 3);
        assert_eq!(cfg.params.e_rate, 0.05);
        assert_eq!(cfg.max_n_chain, Some(100));
        assert_eq!(cfg.params.window_len, crate::realign::WINDOW_OHC);
        assert!(cfg.params.chem_drop);
        assert_eq!(cfg.params.align_gap_rate, 0.006);
        assert_eq!(cfg.params.align_gap_max, 64);
    }
}

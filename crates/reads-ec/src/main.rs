//! reads-ec: the himt-rs error-correction module as a standalone program.
//!
//! Runs the hifiasm-EC port (`himt-correct`) in isolation: parse reads ->
//! all-vs-all overlap (k=51 HPC chaining) -> per-read realignment -> windowed
//! consensus, repeated for `--rounds` rounds, then write the corrected reads.
//! Everything except the correction stage of `himt-rs correct` is stripped.
//!
//! Input may be gzipped (detected by magic bytes, any extension); the output
//! is gzip-compressed by default (`-o out` writes `out.ec.fq.gz` /
//! `out.ec.fa.gz`; `--no_gz` writes them plain). Every run also writes
//! hifiasm's `<prefix>.ec.bin` — the `write_All_reads` dump of the corrected
//! reads.
//!
//! Parameter sets: the default is the HiFi preset (e_rate 0.04, window 775,
//! no chemistry/gap handling). `--py_ont` selects the larger ONT/CLR set that
//! the Python HiMT passed to hifiasm as `--ont` (e_rate 0.08, window 375,
//! chemistry-end drop, large-gap realignment 0.006/64, chaining bw 0.05) and
//! switches the output to FASTQ with (quantized) qualities. `--py_asm` runs
//! the identical ONT correction but marks the intent to feed biggenome
//! hifiasm's `--asm-only` pure-assembly mode (the `.ec.bin` dump is loaded
//! with correction skipped); the two flags are mutually exclusive.

use std::path::PathBuf;

use clap::Parser;

mod memwatch;
mod par_gz;

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[derive(Parser)]
#[command(
    name = "reads-ec",
    version,
    about = "Standalone read error correction (hifiasm EC port from himt-rs)",
    long_about = "reads-ec: read error correction extracted from himt-rs.\n\n\
        Corrects reads via all-vs-all overlap, realignment and windowed consensus\n\
        (the hifiasm EC port in crates/himt-correct). Default parameters: HiFi\n\
        preset. `--py_ont` selects the larger ONT/CLR parameter set (the Python\n\
        HiMT's `--ont` mode: e_rate 0.08, window 375, chemistry-end drop,\n\
        large-gap realignment, chaining bw 0.05) and writes FASTQ with qualities\n\
        instead of FASTA. `--py_asm` runs the identical ONT correction but marks\n\
        the intent to feed biggenome hifiasm's `--asm-only` pure-assembly mode.\n\n\
        Input may be gzipped; the corrected-reads output is gzip-compressed\n\
        by default (`-o out` -> `out.ec.fq.gz` / `out.ec.fa.gz`; `--no_gz`\n\
        writes it plain).\n\
        Every run also writes hifiasm's `<prefix>.ec.bin` (the write_All_reads\n\
        dump of the corrected reads, with the hom/het k-mer depth peaks)."
)]
struct Cli {
    /// Input reads (fasta/fastq, gzip ok); --py_ont/--py_asm need fastq with qualities
    #[arg(short = 'i', long)]
    input_file: PathBuf,
    /// Output prefix; writes `<prefix>.ec.fq.gz` (--py_ont) or
    /// `<prefix>.ec.fa.gz` plus hifiasm's `<prefix>.ec.bin` corrected-reads
    /// dump; the fastx output is gzip-compressed by default (`--no_gz` makes
    /// it plain `.ec.fq`/`.ec.fa`; a `.gz` suffix on the prefix is stripped,
    /// `out.gz` and `out` name the same files; `out.ec.bin` stays plain)
    #[arg(short = 'o', long)]
    output_prefix: PathBuf,
    /// Write the corrected reads uncompressed (`.ec.fq` / `.ec.fa`) instead
    /// of the default gzip; the `.ec.bin` dump is always plain either way
    #[arg(long = "no_gz")]
    no_gz: bool,
    /// Use the larger ONT/CLR parameter set (e_rate 0.08, window 375,
    /// chemistry-end drop, large-gap realignment, chaining bw 0.05);
    /// keeps FASTQ qualities and applies the ONT read filter (>= 1 kb,
    /// mean Q >= 10)
    #[arg(long = "py_ont")]
    py_ont: bool,
    /// Pre-correct for pure assembly (feeds biggenome hifiasm `--asm-only`):
    /// identical correction to --py_ont; the `.ec.bin` dump is meant to be
    /// loaded by hifiasm with correction skipped
    #[arg(long = "py_asm", conflicts_with = "py_ont")]
    py_asm: bool,
    /// Threads
    #[arg(short = 't', long, default_value = "8")]
    thread: usize,
    /// Correction rounds (hifiasm `-r`)
    #[arg(short = 'r', long, default_value = "3")]
    rounds: usize,
    /// Scratch directory for per-round overlap indexes
    #[arg(long)]
    work_dir: Option<PathBuf>,
    /// Override the realignment error rate (0.08 with --py_ont, else 0.04)
    #[arg(long)]
    e_rate: Option<f64>,
    /// Override the realignment window length (375 with --py_ont, else 775)
    #[arg(long)]
    window_len: Option<i32>,
    /// Disable the ONT chemistry-end drop (`ff_tend`; --py_ont only)
    #[arg(long)]
    no_chem_drop: bool,
    /// Disable the ONT large-gap realignment (`ff_lunalign`; --py_ont only)
    #[arg(long)]
    no_gap_align: bool,
    /// Override the chaining bandwidth fraction (0.05 with --py_ont, else 0.02)
    #[arg(long)]
    bw_thres: Option<f64>,
    /// Cap chaining candidates per read (default: coverage-derived)
    #[arg(long)]
    max_n_chain: Option<u32>,
    /// ONT R10 preset on top of --py_ont: e_rate 0.05 and a 100-overlap
    /// chaining cap (calibrated on WFS-3 R10; DD-35). Overridden by explicit flags.
    #[arg(long)]
    ont_r10: bool,
    /// CLR preset on top of --py_ont (reads-ec-clr fork): e_rate 0.30,
    /// seed-window DP cap 128, overlap span gate 0.6, and no ONT read
    /// filter (len/Q) — for PacBio CLR full-length transcriptome
    /// self-correction. Explicit flags below override the preset values.
    #[arg(long)]
    clr: bool,
    /// Override the seed-window DP threshold cap (upstream 31)
    #[arg(long)]
    thre_max: Option<i32>,
    /// Override the overlap span keep fraction (upstream 0.9)
    #[arg(long)]
    ovl_frac: Option<f64>,
    /// Override the ONT read filter minimum length (upstream 1000)
    #[arg(long)]
    min_len: Option<i32>,
    /// Override the ONT read filter minimum mean Q (upstream 10)
    #[arg(long)]
    min_q: Option<i32>,
}

fn main() -> anyhow::Result<()> {
    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info")).init();
    let cli = Cli::parse();
    let memwatch = memwatch::MemWatch::start(std::time::Duration::from_millis(100));

    // Plain FASTA keeps the parallel range-split parser (it is much faster
    // and FASTQ qualities — the memory bulk — are absent). Everything else
    // (gz, FASTQ, small files) streams straight into the packed store via
    // the batched loader in `driver::correct`, so the raw text records are
    // never all resident (the old read_all held ~140GB at WFS-3 scale).
    let use_parallel_fasta = {
        let len = std::fs::metadata(&cli.input_file)?.len();
        let not_gz = !cli.input_file.extension().is_some_and(|e| e == "gz");
        let is_fasta = std::fs::File::open(&cli.input_file)
            .and_then(|mut f| {
                let mut b = [0u8; 1];
                std::io::Read::read_exact(&mut f, &mut b).map(|_| b[0] == b'>')
            })
            .unwrap_or(false);
        cli.thread > 1 && len >= 1 << 20 && not_gz && is_fasta
    };
    let records: Box<dyn Iterator<Item = anyhow::Result<himt_seq::fastx::Record>>> =
        if use_parallel_fasta {
            let t_parse = std::time::Instant::now();
            let v = himt_seq::fastx::read_all_parallel(&cli.input_file, cli.thread)?;
            log::info!(
                "[cli] parsed {} reads in {:.1?} (parallel fasta)",
                v.len(),
                t_parse.elapsed()
            );
            Box::new(v.into_iter().map(Ok))
        } else {
            // Large gzip streams through an external parallel decompressor
            // (rapidgzip/pigz) when one is installed; see Reader::from_path_fast.
            Box::new(himt_seq::fastx::Reader::from_path_fast(
                &cli.input_file,
                cli.thread,
            )?)
        };

    let ont_mode = cli.py_ont || cli.py_asm;
    let mut cfg = if ont_mode {
        if cli.ont_r10 {
            himt_correct::driver::CorrectConfig::ont_r10(cli.thread)
        } else {
            himt_correct::driver::CorrectConfig::ont(cli.thread)
        }
    } else {
        if cli.ont_r10 {
            log::warn!("--ont-r10 is ignored without --py_ont/--py_asm (HiFi preset)");
        }
        himt_correct::driver::CorrectConfig::hifi(cli.thread)
    };
    if let Some(r) = cli.e_rate {
        cfg.params.e_rate = r;
    }
    if let Some(w) = cli.window_len {
        cfg.params.window_len = w;
    }
    if cli.no_chem_drop {
        cfg.params.chem_drop = false;
    }
    if cli.no_gap_align {
        cfg.params.align_gap_rate = -1.0;
        cfg.params.align_gap_max = -1;
    }
    if cli.clr {
        if !ont_mode {
            anyhow::bail!("--clr requires --py_ont (or --py_asm)");
        }
        if cli.e_rate.is_none() {
            cfg.params.e_rate = 0.30;
        }
        himt_correct::tunables::set_thre_max(cli.thre_max.unwrap_or(128));
        himt_correct::tunables::set_ovl_frac(cli.ovl_frac.unwrap_or(0.6));
        himt_correct::tunables::set_read_min_len(cli.min_len.unwrap_or(0));
        himt_correct::tunables::set_read_min_q(cli.min_q.unwrap_or(0));
        log::info!(
            "[clr] preset: e_rate {}, thre_max {}, ovl_frac {}, read filter len>={} Q>={}",
            cfg.params.e_rate,
            himt_correct::tunables::thre_max(),
            himt_correct::tunables::ovl_frac(),
            himt_correct::tunables::read_min_len(),
            himt_correct::tunables::read_min_q()
        );
    } else {
        if let Some(v) = cli.thre_max {
            himt_correct::tunables::set_thre_max(v);
        }
        if let Some(v) = cli.ovl_frac {
            himt_correct::tunables::set_ovl_frac(v);
        }
        if let Some(v) = cli.min_len {
            himt_correct::tunables::set_read_min_len(v);
        }
        if let Some(v) = cli.min_q {
            himt_correct::tunables::set_read_min_q(v);
        }
    }
    // An explicit --max-n-chain overrides the preset's cap.
    let max_n_chain = cli.max_n_chain.or(cfg.max_n_chain);
    let cfg = himt_correct::driver::CorrectConfig {
        rounds: cli.rounds,
        bw_thres: cli.bw_thres,
        max_n_chain,
        ..cfg
    };

    // The corrected-reads output is gzip-compressed by default; `--no_gz`
    // opts out. A `.gz` suffix on the prefix (the old opt-in) is accepted and
    // stripped either way, so `-o out` and `-o out.gz` name the same
    // `out.ec.fq.gz` (--py_ont) / `out.ec.fa.gz`.
    let gz_out = !cli.no_gz;
    let base_prefix = if cli
        .output_prefix
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"))
    {
        cli.output_prefix.with_extension("")
    } else {
        cli.output_prefix.clone()
    };

    let work = cli.work_dir.unwrap_or_else(|| {
        let mut p = base_prefix.clone().into_os_string();
        p.push(".workdir");
        PathBuf::from(p)
    });

    // Corrected reads stream straight from the packed stores into the writer
    // (one 2048-read block of ASCII at a time); hifiasm's `<prefix>.ec.bin`
    // is written by the driver from the same packed stores, so the whole
    // corrected read set is never resident as ASCII (~2 bytes/base).
    let ec_ext = if ont_mode { "ec.fq" } else { "ec.fa" };
    let out_path = if gz_out {
        base_prefix.with_extension(format!("{ec_ext}.gz"))
    } else {
        base_prefix.with_extension(ec_ext)
    };
    let file = std::fs::File::create(&out_path)?;
    let mut w: Box<dyn std::io::Write> = if gz_out {
        let gz = par_gz::ParGz::new(file, flate2::Compression::default());
        println!("[pec] gz output: {} parallel member threads", gz.threads());
        Box::new(std::io::BufWriter::with_capacity(1 << 20, gz))
    } else {
        Box::new(std::io::BufWriter::new(file))
    };
    let ecbin_path = base_prefix.with_extension("ec.bin");
    let ont_out = ont_mode;
    let stats = himt_correct::driver::correct_streaming(
        records,
        &cfg,
        &work,
        Some(&ecbin_path),
        &mut |name, seq, qual| {
            use std::io::Write;
            let wr = |w: &mut Box<dyn std::io::Write>| -> std::io::Result<()> {
                if ont_out {
                    // the driver already quantized, remapped and decoded the
                    // quality to hifiasm's `*4>H` alphabet
                    let qual = qual.expect("ONT correction always returns qualities");
                    debug_assert_eq!(qual.len(), seq.len());
                    writeln!(w, "@{name}")?;
                    writeln!(w, "{}", String::from_utf8_lossy(seq))?;
                    writeln!(w, "+")?;
                    writeln!(w, "{}", String::from_utf8_lossy(qual))?;
                } else {
                    writeln!(w, ">{name}")?;
                    writeln!(w, "{}", String::from_utf8_lossy(seq))?;
                }
                Ok(())
            };
            wr(&mut w).expect("write corrected read");
        },
    )?;
    {
        use std::io::Write;
        w.flush()?;
    }
    println!(
        "[pec] # bases: {}; # corrected bases: {}; # corrected reads: {}/{}",
        stats.bases_in, stats.bases_corrected, stats.reads_corrected, stats.reads_in
    );
    println!("written: {}", out_path.display());
    println!("written: {}", ecbin_path.display());
    memwatch.report();
    Ok(())
}

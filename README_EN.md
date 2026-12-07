# subreads2isofq

[中文](README.md) | **English**

Recover high-quality Iso-Seq reads from SRA fastq files that lost the original
PacBio `subreads.bam`.

## The problem

Many public Iso-Seq datasets were submitted to NCBI/ENA/DDBJ as plain fastq.
When the submission is **multi-pass subreads** (the polymerase read chopped
into per-pass pieces, header like `movie/zmw/start_end`), the information
needed by the official CCS pipeline (`pbccs`) — chemistry metadata in the
BAM — is gone for good, and `pbccs` refuses fastq-converted inputs. What
remains is a pile of redundant, ~85–90% accurate passes of each molecule.

`subreads2isofq` turns that pile back into **one high-accuracy read per
molecule**, without any PacBio proprietary tooling:

```
raw.fq.gz ──[zmw_cap]──> reads-ec --py_ont --clr ──[dedup_zmw]──>
    one high-quality read per ZMW molecule
    ──(optional)──> splice alignment ──> high-confidence filter
    ──(optional)──> short-read-guided polish
```

1. **zmw_cap** *(optional)* — keep at most N passes per ZMW. Multi-pass runs
   can average dozens of passes per molecule; capping bounds correction
   runtime without losing evidence.
2. **reads-ec `--py_ont --clr`** — all-vs-all overlap error correction ported
   from hifiasm's corrector, with a CLR-tolerant preset: seed-chaining DP
   threshold raised (31→128), overlap error rate up to 30%, and the ONT read
   filter (which would discard pessimistic-quality PacBio CLR reads) disabled.
3. **dedup_zmw** — after correction, collapse each ZMW back to a single
   molecule, keeping the longest corrected read. reads-ec renames records to
   sequential ids but preserves input order, so the join is by record index.
4. **filter_isoseq** *(optional, needs `--genome`/`--gff`)* — splice-align
   (`minimap2 -ax splice -u b`) and drop gDNA-like reads, reads with
   non-canonical/stray junctions, and unsupported novel junctions. Better a
   smaller clean set than a larger noisy one.
5. **iso-polish** *(optional, needs `--sr-bam`)* — consensus-guided polishing
   of the *filtered* reads with short-read evidence. Only safe on the clean
   filtered set; do not run it on raw alignments.

## Install

```bash
cargo build --release          # builds target/release/{reads-ec,iso-polish}
```

- Python 3 (stdlib only) for the helper tools.
- `minimap2` + `samtools` on PATH only if you use the optional stages 4–6.

## Usage

Multi-pass SRA fastq (e.g. UMI-Iso-Seq / Kinnex-style, header `movie/zmw/...`):

```bash
./subreads2isofq.sh --sample SRR29312121 --raw SRR29312121.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32
# core product: out/ec/SRR29312121.ec.dedup.fq.gz
```

Plain CLR data (one read = one molecule, no cap needed):

```bash
./subreads2isofq.sh --sample myrun --raw clr.fastq.gz --outdir out/
# core product: out/ec/myrun.ec.fq.gz
```

Multiple runs of the same sample can be concatenated and corrected jointly —
cross-run overlap evidence rescues low-coverage transcripts:

```bash
cat run1.fq.gz run2.fq.gz run3.fq.gz > merged.fq.gz
./subreads2isofq.sh --sample merged --raw merged.fq.gz --outdir out/
```

Add evidence-grade filtering (and polishing) by passing the reference:

```bash
./subreads2isofq.sh --sample SRR29312121 --raw SRR29312121.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32 \
    --genome genome.fa --gff annotation.gff3 --sr-bam rnaseq.sorted.bam
```

All stages are idempotent: re-running skips steps whose outputs already exist.

## Real-data results

- *Arabidopsis thaliana* UMI-Iso-Seq (SRP512289, leaf; ~32 passes/ZMW before
  capping): 74.4% of 1.12M capped subreads corrected (3 rounds), deduplicated
  to 297,349 molecules; median identity to the reference genome **0.9989**
  after filtering.
- *Oryza sativa* CLR Iso-Seq (PRJDB8306, 9 runs merged): median identity
  0.88–0.96 per single run → **0.97–0.998** after joint correction.

## In the genome browser

**Joint correction rescues low-coverage transcripts** (rice, PRJDB8306).
Same locus, top to bottom: raw CLR reads → single-run correction → 9-run
joint correction → joint + `splice:hq`. Reads get progressively cleaner and
more complete as cross-run overlap evidence accumulates.

![raw vs single-run vs joint correction](docs/img/osa_raw_single_merged_ec.png)

**The high-confidence filter removes junk, keeps real isoforms** (rice chr11,
30 kb multi-gene region). Filtered joint-corrected evidence over BRAKER and
reference annotations: tidy canonical junctions, no gDNA drifts, no stray
splice arcs.

![filtered evidence set](docs/img/osa_filtered_evidence.png)

**Stray junctions removed, real genes untouched** (Arabidopsis chr1). Top:
corrected, deduplicated reads *before* filtering — the locus is crisscrossed
by long stray splice arcs (mostly minimap2 `-u b` strand-inconsistent
alignments) and scattered junk. Bottom: after filtering — only clean read
stacks over the two annotated genes remain, junction bundles matching the
reference structure (bottom tracks: ANNEVO / Helixer / Tiberius / reference).

![stray junctions removed](docs/img/ath_stray_junctions_removed.jpg)

**Before vs after filtering, second locus** (Arabidopsis chr1). Same
comparison at a denser locus: pre-filter pileups with off-scale coverage and
spurious arcs (top) collapse into tidy isoform stacks after filtering
(middle), consistent across all four annotation tracks (bottom).

![ath pre-filter vs filtered](docs/img/ath_prefilter_vs_filtered.jpg)

## Notes

- ZMW identity is parsed from SRA PacBio headers (`movie/zmw/start_end`,
  token 2). For fastq without such headers every read is treated as its own
  molecule — `--zmw-cap`/`dedup_zmw` then degrade to no-ops, so plain CLR/ONT
  data passes through unharmed.
- The correction engine is a standalone extraction of hifiasm's overlap-based
  error corrector (via himt-rs), tuned here for high-error long reads.

## License

MIT (see `LICENSE`). The correction engine derives from
[hifiasm](https://github.com/chhylp123/hifiasm) (MIT).

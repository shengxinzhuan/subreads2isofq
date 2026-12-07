# subreads2isofq

[中文](README.md) | **English**

Got PacBio Iso-Seq fastq from SRA that the official pipeline can't touch?
This tool rescues one high-quality full-length read per molecule.

## When you need it

- You downloaded Iso-Seq data from SRA and want HiFi reads via `pbccs` — but
  it demands the original `subreads.bam`, and SRA only kept the fastq.
  **Dead end.**
- You open the fastq and the headers look like `m64033_230607_190857/4/0_3708`:
  each molecule was chopped into dozens of passes, each pass 10–15% wrong.
  Too dirty to use, too precious to throw away.
- Or you have plain CLR data whose error rate makes downstream alignment and
  annotation painful.

What this tool does: **pool all passes of the same molecule, correct them
against each other, and hand you back one clean, complete read per molecule.**

## Quick start

```bash
git clone https://github.com/shengxinzhuan/subreads2isofq.git
cd subreads2isofq
cargo build --release

./subreads2isofq.sh --sample mysample --raw SRRxxxx.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32
```

When it finishes, take this file:

```
out/ec/mysample.ec.dedup.fq.gz     # one high-quality read per molecule
```

- Plain CLR data (one read = one molecule)? Just drop `--zmw-cap 4`.
- Want an even cleaner set? Add `--genome`/`--gff` for evidence-grade
  filtering — see "Advanced" below.
- Everything is idempotent: re-running skips finished steps.

## Results

**Arabidopsis UMI-Iso-Seq** (SRP512289, leaf, ~32 passes/molecule): of 1.12M
capped subreads, 74.4% corrected; deduplicated to 297,349 molecules; median
identity to the reference genome after filtering **0.9989**.

**Rice CLR Iso-Seq** (PRJDB8306, 9 runs corrected jointly): per-run identity
0.88–0.96 → **0.97–0.998** after joint correction. Low-coverage transcripts
are rescued by cross-run evidence.

Better seen in a genome browser.

Same locus, top to bottom: raw → single-run correction → 9-run joint
correction → joint + stringent alignment. Reads get visibly cleaner and more
complete at each step:

![raw vs single-run vs joint correction](docs/img/osa_raw_single_merged_ec.png)

Before vs after filtering (Arabidopsis chr1): on top, corrected and
deduplicated reads *before* filtering — the locus is crisscrossed by stray
splice arcs and junk; below, after filtering only tidy read stacks over the
two real genes remain, junction bundles matching the reference:

![stray junctions removed](docs/img/ath_stray_junctions_removed.jpg)

The final filtered evidence set (rice chr11, 30 kb multi-gene region) over
BRAKER and reference annotations:

![filtered evidence set](docs/img/osa_filtered_evidence.png)

Another Arabidopsis locus, before/after filtering, with all four annotation
tracks (ANNEVO / Helixer / Tiberius / reference) at the bottom:

![ath pre-filter vs filtered](docs/img/ath_prefilter_vs_filtered.jpg)

## How it works

```
raw.fq.gz → ① ZMW cap → ② overlap correction → ③ molecular dedup → reads
                                                                    ↓ (optional)
                              ④ splice alignment → ⑤ filter → ⑥ short-read polish
```

1. **ZMW cap** (`--zmw-cap N`): multi-pass data can carry dozens of passes per
   molecule; N is plenty for correction and bounds runtime.
2. **Overlap correction**: engine ported from
   [hifiasm](https://github.com/chhylp123/hifiasm)'s corrector, retuned for
   high-error long reads (looser seed threshold, up to 30% overlap error, and
   the ONT read filter that would wrongly discard CLR reads disabled).
3. **Molecular dedup**: keep the longest corrected read per ZMW — that's the
   "one read per molecule".
4. **Splice alignment**: `minimap2 -ax splice -u b`, needs a reference genome.
5. **High-confidence filter**: drops gDNA-like reads (no junctions, pasted
   onto the genome), reads with stray/non-canonical junctions, and novel
   junctions supported by nothing else genome-wide. Principle: **better
   smaller and clean than larger and dirty.**
6. **Short-read polish**: with RNA-seq at hand, one more consensus round
   guided by short reads (only safe on the filtered, clean set).

## Advanced

Joint correction of multiple runs of the same sample — **strongly recommended
for CLR**: per-run error is high and low-coverage transcripts stand alone;
pooling runs lets cross-run overlap evidence rescue them (rice: identity
0.88–0.96 → 0.97–0.998). **For HiFi-grade data, don't bother** — single-run
correction is already enough, and merging only adds compute.

```bash
cat run1.fq.gz run2.fq.gz run3.fq.gz > merged.fq.gz
./subreads2isofq.sh --sample merged --raw merged.fq.gz --outdir out/
```

Add a reference genome for filtering and polishing:

```bash
./subreads2isofq.sh --sample mysample --raw SRRxxxx.fastq.gz \
    --outdir out/ --zmw-cap 4 --threads 32 \
    --genome genome.fa --gff annotation.gff3 --sr-bam rnaseq.sorted.bam
```

Dependencies: the core three stages need only `cargo build --release` and
Python 3 (stdlib); stages ④–⑥ need `minimap2` and `samtools` on PATH.

## FAQ

**My fastq headers don't look like `movie/zmw/...` — what happens?**
Nothing bad. Every read is treated as its own molecule; `--zmw-cap` and dedup
degrade to no-ops, and plain CLR/ONT data passes through unharmed.

**Will correction mix up paralogs (duplicated genes)?**
Overlap correction only joins highly similar reads; on rice (with its
whole-genome duplication background) measured cross-paralog contamination was
0.03%. The filter and polish stages add further guards.

**How does this relate to pbccs?**
pbccs needs chemistry metadata from the original `subreads.bam`, which SRA
fastq doesn't carry — it can never run on such data. This tool needs nothing
PacBio-proprietary; it works purely at the sequence level.

## License

MIT (see `LICENSE`). The correction engine derives from
[hifiasm](https://github.com/chhylp123/hifiasm) (MIT).

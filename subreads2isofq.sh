#!/bin/bash
# ============================================================================
# subreads2isofq — recover high-quality Iso-Seq reads from SRA fastq that lost
# the original PacBio subreads.bam (and thus cannot go through pbccs).
#
#   raw.fq.gz ──[zmw_cap]──> reads-ec --py_ont --clr ──[dedup_zmw]──>
#       high-quality molecular reads (one per ZMW)
#       ──(optional, with --genome/--gff)──> minimap2 splice ──>
#       high-confidence filter ──(optional, with --sr-bam)──> iso-polish
#
# Stages are idempotent: existing non-empty outputs are skipped, so re-running
# after a failure resumes where it stopped.
#
# Usage:
#   subreads2isofq.sh --sample NAME --raw RAW.fq.gz --outdir DIR \
#       [--zmw-cap 4] [--threads 32] \
#       [--genome genome.fa --gff ref.gff3 [--mmi genome.splice.mmi]] \
#       [--sr-bam short_read.bam]...
#
# Without --genome/--gff the pipeline stops after molecular dedup (stage 3),
# which is the core product: high-quality Iso-Seq reads.
#
# Dependencies: python3 (stdlib only); minimap2 + samtools on PATH for the
# optional alignment/filter stages. Build the Rust engine first:
#   cargo build --release
# ============================================================================
set -uo pipefail

SELF=$(dirname "$(readlink -f "$0")")
READS_EC=${SUBREADS2ISOFQ_READS_EC:-$SELF/target/release/reads-ec}
ISO_POLISH=${SUBREADS2ISOFQ_ISO_POLISH:-$SELF/target/release/iso-polish}
DEDUP=$SELF/tools/dedup_zmw.py
CAP=$SELF/tools/zmw_cap.py
FILTER=$SELF/tools/filter_isoseq.py

SAMPLE="" RAW="" OUTDIR="" GENOME="" GFF="" MMI="" ZMW_CAP=0 THREADS=32
SR_BAMS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --sample) SAMPLE=$2; shift 2;;
    --raw) RAW=$2; shift 2;;
    --outdir) OUTDIR=$2; shift 2;;
    --genome) GENOME=$2; shift 2;;
    --gff) GFF=$2; shift 2;;
    --mmi) MMI=$2; shift 2;;
    --zmw-cap) ZMW_CAP=$2; shift 2;;
    --sr-bam) SR_BAMS+=("$2"); shift 2;;
    --threads) THREADS=$2; shift 2;;
    -h|--help) sed -n '2,28p' "$0"; exit 0;;
    *) echo "unknown arg: $1" >&2; exit 2;;
  esac
done
[ -n "$SAMPLE" ] && [ -n "$RAW" ] && [ -n "$OUTDIR" ] || {
  echo "need --sample --raw --outdir (see --help)" >&2; exit 2; }
[ -s "$RAW" ] || { echo "raw fastq missing: $RAW" >&2; exit 2; }
[ -x "$READS_EC" ] || { echo "reads-ec binary not found/executable: $READS_EC
build it first: cargo build --release" >&2; exit 2; }
command -v python3 >/dev/null || { echo "python3 not on PATH" >&2; exit 2; }

DO_ALIGN=0
if [ -n "$GENOME" ] || [ -n "$GFF" ]; then
  [ -n "$GENOME" ] && [ -n "$GFF" ] || { echo "--genome and --gff go together" >&2; exit 2; }
  command -v minimap2 >/dev/null && command -v samtools >/dev/null || {
    echo "minimap2 + samtools needed for --genome/--gff stages" >&2; exit 2; }
  [ -z "$MMI" ] && MMI=$(dirname "$GENOME")/genome.splice.mmi
  [ -s "$MMI" ] || { echo "mmi missing: $MMI (build: minimap2 -d genome.splice.mmi -k19 -w5 -I8g genome.fa)" >&2; exit 2; }
  DO_ALIGN=1
fi

ECDIR=$OUTDIR/ec
mkdir -p "$ECDIR" "$OUTDIR/logs"
LOG=$OUTDIR/logs/subreads2isofq_${SAMPLE}.log
exec > >(tee -a "$LOG") 2>&1
step() { echo "[$(date '+%F %T')] == $* =="; }

# ---- 1. ZMW cap (multi-pass data only; --zmw-cap 0 skips) ----
INPUT=$RAW
if [ "$ZMW_CAP" -gt 0 ]; then
  CAPPED=$ECDIR/${SAMPLE}.cap${ZMW_CAP}.fq.gz
  if [ -s "$CAPPED" ]; then step "1 zmw_cap SKIP (exists)"; else
    step "1 zmw_cap cap=$ZMW_CAP"
    python3 "$CAP" --in "$RAW" --out "$CAPPED" --cap "$ZMW_CAP" || exit 1
  fi
  INPUT=$CAPPED
fi

# ---- 2. overlap-based error correction (reads-ec, CLR/HiFi-tolerant preset) ----
EC=$ECDIR/${SAMPLE}.ec.fq.gz
if [ -s "$EC" ]; then step "2 reads-ec SKIP (exists)"; else
  step "2 reads-ec --py_ont --clr -t $THREADS"
  RUST_LOG=info nice -n 19 "$READS_EC" --py_ont --clr -i "$INPUT" -o "$ECDIR/$SAMPLE" \
    -t "$THREADS" --work-dir "$ECDIR/wd_$SAMPLE" || exit 1
fi
[ -s "$EC" ] || { echo "reads-ec produced no output" >&2; exit 1; }

# ---- 3. molecular dedup (one read per ZMW; multi-pass mode only) ----
if [ "$ZMW_CAP" -gt 0 ]; then
  DEDUPED=$ECDIR/${SAMPLE}.ec.dedup.fq.gz
  if [ -s "$DEDUPED" ]; then step "3 dedup_zmw SKIP (exists)"; else
    step "3 dedup_zmw"
    python3 "$DEDUP" --raw "$INPUT" --ec "$EC" --out "$DEDUPED" || exit 1
  fi
  READS=$DEDUPED
else
  READS=$EC
fi
step "CORE DONE -> $READS"

[ "$DO_ALIGN" -eq 1 ] || { step "DONE $SAMPLE (reads only; pass --genome/--gff for evidence stages)"; exit 0; }

# ---- 4. splice alignment ----
BAMDIR=$OUTDIR/bam
mkdir -p "$BAMDIR"
TAG=$( [ "$ZMW_CAP" -gt 0 ] && echo ec.dedup || echo ec )
BAM=$BAMDIR/${SAMPLE}.${TAG}.splice.bam
if [ -s "$BAM" ]; then step "4 minimap2 SKIP (exists)"; else
  step "4 minimap2 -ax splice -u b"
  minimap2 -ax splice -u b --secondary=no -t "$THREADS" "$MMI" "$READS" 2> "$BAMDIR/${SAMPLE}.mm2.log" | \
    samtools sort -@ 8 -o "$BAM" - || exit 1
  samtools index "$BAM"
fi

# ---- 5. high-confidence filter (drop gDNA / stray-junction / singleton-novel) ----
FBAM=$BAMDIR/${SAMPLE}.${TAG}.splice.FILTERED.bam
FFQ=$BAMDIR/${SAMPLE}.${TAG}.splice.FILTERED.fq
if [ -s "$FBAM" ]; then step "5 filter SKIP (exists)"; else
  step "5 filter_isoseq"
  python3 "$FILTER" --bam "$BAM" --genome "$GENOME" --gff "$GFF" \
    --out-bam "$FBAM" --out-fq "$FFQ" || exit 1
fi

# ---- 6. iso-polish (only with --sr-bam; requires the clean filtered input) ----
if [ ${#SR_BAMS[@]} -gt 0 ]; then
  POLISHED=$BAMDIR/${SAMPLE}.filtered.polished.fq
  if [ -s "$POLISHED" ]; then step "6 iso-polish SKIP (exists)"; else
    step "6 iso-polish (${#SR_BAMS[@]} sr-bam)"
    SR_ARGS=(); for b in "${SR_BAMS[@]}"; do SR_ARGS+=(--sr-bam "$b"); done
    RUST_LOG=info nice -n 19 "$ISO_POLISH" polish --bam "$FBAM" "${SR_ARGS[@]}" \
      --out "$POLISHED" || exit 1
  fi
fi

step "DONE $SAMPLE"

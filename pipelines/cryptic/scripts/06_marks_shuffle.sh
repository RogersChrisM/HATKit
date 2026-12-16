#!/bin/bash
# Revised 2026-11-10: HATKit v1.0 — MARKDIR default from HATKIT_HEMTOOLS_ROOT
# GC + length matched shuffle null for peak/mark overlap enrichment, with
# observed counts, fold enrichment, two-sided empirical p, and BH-FDR.
#
# Self-contained: computes OBSERVED (real query vs marks) and the NULL
# (GC+length matched shuffles) with identical code paths, so they always align.
#
# Per query peak: length is exact (shuffle preserves width); GC is matched by
# oversampling placements, scoring GC with `bedtools nuc`, and keeping the
# placement nearest each peak's real GC. NITER matched sets build the null
# distribution per (mark x extension) cell.
#
# OUTPUTS
#   <out.tsv> long table: mark ext observed expected_mean fold p fdr
#     p   = two-sided empirical p = min(1, 2*min(p_up, p_dn)), where
#           p_up=(#null>=obs+1)/(NITER+1), p_dn=(#null<=obs+1)/(NITER+1)
#     fdr = Benjamini-Hochberg across marks WITHIN each extension column
#   <INTDIR>/ext<E>/<mark>.bed : the OBSERVED intersection (query peaks that
#     overlap each mark at extension E), reusable for downstream set ops.
#     Default INTDIR = "<out without ext>_intersections" (override via env).
#
# MODES
#   default : observed + GC-matched null (p/fdr)
#   --nosig : skip randomization/GC-matching; only slop-intersect + save beds.
#             Output is a 3-column table (mark ext observed). Fast.
#
# Usage:
#   ./shuffle_null.sh <query.bed> [out.tsv] [n_iter] [oversample] [--nosig]
# Default mark target = one stringent file per mark
#   (*.rmdup.uq.rmchrM_peaks.rmblck.narrowPeak); override via PATTERN env.
#
set -euo pipefail
command -v module >/dev/null 2>&1 && { module purge; module load bedtools/2.31.0; } || true

# --- parse flags, then positional args ---
NOSIG=0; args=()
for a in "$@"; do
  case "$a" in
    --nosig) NOSIG=1 ;;
    *) args+=("$a") ;;
  esac
done
set -- "${args[@]:-}"
QUERY=${1:?usage: shuffle_null.sh <query.bed> [out.tsv] [n_iter] [oversample] [--nosig]}
OUT=${2:-shuffle_enrichment.tsv}
NITER=${3:-1000}
OVERSAMPLE=${4:-30}

# --- config (override via env) ---
MARKDIR=${MARKDIR:-${HATKIT_HEMTOOLS_ROOT:?set MARKDIR or HATKIT_HEMTOOLS_ROOT}/Hudep2/Day0/chip_seq_single_yli11_2020-06-12/peak_files}
GENOME=${GENOME:-$HOME/hg19.chrom.sizes}
FASTA=${FASTA:-$HOME/hg19.fa}
BLACKLIST=${BLACKLIST:-$HOME/hg19.blacklist.bed}
PATTERN=${PATTERN:-*.rmdup.uq.rmchrM_peaks.rmblck.narrowPeak}   # one stringent narrowPeak per mark
INTDIR=${INTDIR:-${OUT%.*}_intersections}                       # per-run by default; set INTDIR= to override
INCL=${INCL:-}                                                  # optional candidate-pool BED: restrict shuffle to placements overlapping these intervals. Empty = genome-wide null (identical to v2 / cryptic-paper run).
EXTS=(0 250 500 1000 2000 5000)
TAB=$(printf '\t')

TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT

# --- query with stable IDs ---
awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"q"NR}' "$QUERY" | sort -k1,1 -k2,2n > "$TMP/query.bed"
N=$(wc -l < "$TMP/query.bed")

# --- mark files: one file per mark (override PATTERN to change target set) ---
shopt -s nullglob
markfiles=( "$MARKDIR"/$PATTERN )
[ ${#markfiles[@]} -gt 0 ] || { echo "No mark files match (MARKDIR=$MARKDIR PATTERN=$PATTERN)" >&2; exit 1; }
echo "Marks: ${#markfiles[@]} files; query n=$N; mode=$([ $NOSIG -eq 1 ] && echo nosig || echo full)" >&2

# --- pre-slop each mark at each extension once ---
declare -A SLOPPED
for f in "${markfiles[@]}"; do b=$(basename "$f")
  for ext in "${EXTS[@]}"; do sp="$TMP/slop.$b.$ext.bed"
    bedtools slop -b "$ext" -g "$GENOME" -i "$f" 2>/dev/null | sort -k1,1 -k2,2n > "$sp"
    SLOPPED["$b,$ext"]="$sp"; done; done

# $1 = query-like bed (sorted); $2 = optional savedir (write per-mark intersect bed)
count_overlaps() {
  local q=$1 savedir=${2:-} f b ext
  for f in "${markfiles[@]}"; do b=$(basename "$f")
    for ext in "${EXTS[@]}"; do
      if [ -n "$savedir" ]; then
        mkdir -p "$savedir/ext$ext"
        bedtools intersect -u -a "$q" -b "${SLOPPED[$b,$ext]}" > "$savedir/ext$ext/$b.bed"
        c=$(wc -l < "$savedir/ext$ext/$b.bed")
      else
        c=$(bedtools intersect -u -a "$q" -b "${SLOPPED[$b,$ext]}" | wc -l)
      fi
      printf "%s,%s\t%s\n" "$b" "$ext" "$c"
    done; done
}

# --- OBSERVED (+ save intersections) ---
mkdir -p "$INTDIR"
declare -A OBS
while IFS=$'\t' read -r key c; do OBS["$key"]=$c; done < <(count_overlaps "$TMP/query.bed" "$INTDIR")
echo "Intersections saved under $INTDIR/ext*/<mark>.bed" >&2

# --- --nosig: write observed-only table and stop ---
if [ "$NOSIG" -eq 1 ]; then
  {
    printf "# query=%s n=%s mode=nosig (slop-intersect only; no null)\n" "$QUERY" "$N"
    printf "mark\text\tobserved\n"
    for f in "${markfiles[@]}"; do b=$(basename "$f")
      for ext in "${EXTS[@]}"; do printf "%s\t%s\t%s\n" "$b" "$ext" "${OBS["$b,$ext"]:-0}"; done
    done
  } > "$OUT"
  echo "Done (nosig) -> $OUT" >&2
  exit 0
fi

# ===================== full mode: GC-matched null =====================
: > "$TMP/dgc.txt"
bedtools nuc -fi "$FASTA" -bed "$TMP/query.bed" 2>/dev/null \
  | grep -v '^#' | awk 'BEGIN{OFS="\t"}{print $4,$6}' > "$TMP/query_gc.txt"
awk -v k="$OVERSAMPLE" 'BEGIN{OFS="\t"}{for(i=1;i<=k;i++) print $0}' "$TMP/query.bed" > "$TMP/query_rep.bed"

make_matched_set() {
  local iter=$1
  if [ -n "$INCL" ]; then
    bedtools shuffle -i "$TMP/query_rep.bed" -g "$GENOME" -excl "$BLACKLIST" \
      -incl "$INCL" -chrom -seed "$iter" 2>/dev/null > "$TMP/pool.bed"
  else
    bedtools shuffle -i "$TMP/query_rep.bed" -g "$GENOME" -excl "$BLACKLIST" \
      -chrom -seed "$iter" 2>/dev/null > "$TMP/pool.bed"
  fi
  bedtools nuc -fi "$FASTA" -bed "$TMP/pool.bed" 2>/dev/null \
    | grep -v '^#' | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$6}' > "$TMP/pool_gc.bed"
  awk -v DGC="$TMP/dgc.txt" 'BEGIN{OFS="\t"}
       NR==FNR{ tg[$1]=$2; next }
       { id=$4; d=$5-tg[id]; if(d<0)d=-d
         if(!(id in bd) || d<bd[id]){ best[id]=$1"\t"$2"\t"$3"\t"$4; bg[id]=$5; bd[id]=d } }
       END{ n=0; sd=0
            for(i in best){ print best[i]; dd=bg[i]-tg[i]; if(dd<0)dd=-dd; sd+=dd; n++ }
            printf("%.6f\n",(n?sd/n:0)) >> DGC }
      ' "$TMP/query_gc.txt" "$TMP/pool_gc.bed" | sort -k1,1 -k2,2n
}

declare -A SUM GE LE
for iter in $(seq 1 "$NITER"); do
  make_matched_set "$iter" > "$TMP/matched.bed"
  while IFS=$'\t' read -r key c; do
    SUM["$key"]=$(( ${SUM["$key"]:-0} + c ))
    obs=${OBS["$key"]:-0}
    [ "$c" -ge "$obs" ] && GE["$key"]=$(( ${GE["$key"]:-0} + 1 ))
    [ "$c" -le "$obs" ] && LE["$key"]=$(( ${LE["$key"]:-0} + 1 ))
  done < <(count_overlaps "$TMP/matched.bed")
  [ $((iter % 100)) -eq 0 ] && echo "  ...$iter/$NITER" >&2
done

MEANDGC=$(awk '{s+=$1;n++} END{printf (n?"%.4f":"NA"), (n?s/n:0)}' "$TMP/dgc.txt")

ROWS="$TMP/rows.tsv"; : > "$ROWS"
for f in "${markfiles[@]}"; do b=$(basename "$f")
  for ext in "${EXTS[@]}"; do
    key="$b,$ext"; obs=${OBS["$key"]:-0}; s=${SUM["$key"]:-0}; ge=${GE["$key"]:-0}; le=${LE["$key"]:-0}
    awk -v b="$b" -v e="$ext" -v obs="$obs" -v s="$s" -v ge="$ge" -v le="$le" -v n="$NITER" 'BEGIN{
        mean=s/n
        if(mean>0) fold=sprintf("%.3f",obs/mean); else if(obs>0) fold="Inf"; else fold="NA"
        p_up=(ge+1)/(n+1); p_dn=(le+1)/(n+1)
        pmin=(p_up<p_dn)?p_up:p_dn
        p=2*pmin; if(p>1)p=1
        printf "%s\t%s\t%d\t%.4f\t%s\t%.3e\n", b, e, obs, mean, fold, p }' >> "$ROWS"
  done; done

awk -F'\t' '{c[$2]++} END{for(e in c) print e"\t"c[e]}' "$ROWS" > "$TMP/m.txt"
sort -t"$TAB" -k2,2n -k6,6gr "$ROWS" | awk -F'\t' -v OFS='\t' '
    NR==FNR{ m[$1]=$2; next }
    { e=$2 ""; if(e != cur){cur=e; rank=m[e]+0; prevq=2}   # force string cmp: "0" != "" (numeric-string trap)
      q=$6*m[e]/rank; if(q>prevq)q=prevq; if(q>1)q=1; prevq=q
      print $0,q; rank-- }
  ' "$TMP/m.txt" - | sort -t"$TAB" -k1,1 -k2,2n > "$TMP/rows_fdr.tsv"

if [ -n "$INCL" ]; then BG="within_$(basename "$INCL")"; else BG="genome_wide"; fi
{
  printf "# query=%s n=%s null=GC+length_matched_shuffle background=%s iters=%s oversample=%s mean_abs_dGC=%s\n" \
         "$QUERY" "$N" "$BG" "$NITER" "$OVERSAMPLE" "$MEANDGC"
  printf "# p=two-sided empirical p (floor=%.3e, doubled smaller tail); fdr=BH within extension column\n" \
         "$(awk -v n="$NITER" 'BEGIN{printf 2/(n+1)}')"
  printf "mark\text\tobserved\texpected_mean\tfold\tp\tfdr\n"
  cat "$TMP/rows_fdr.tsv"
} > "$OUT"
echo "Done -> $OUT  (mean|dGC|=$MEANDGC)" >&2

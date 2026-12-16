#!/usr/bin/env bash
# 07_atac_annotation.sh — Annotate ATAC differential peaks with HOMER
# Inputs: pre-computed DESeq2+HOMER diff files + sig peak TSVs
# Outputs: annotated TSVs for Fig 3 plotting; also extracts sig-peak BEDs
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"


DATA_DIR=""; DIFF_6F8=""; DIFF_7C4=""
UP_6F8=""; DOWN_6F8=""; UP_7C4=""; DOWN_7C4=""
GENOME="hg19"; HOMER_SIZE=200; PVAL_MODE="nominal"
LFC_THRESH=1.0; PVAL_THRESH=0.05; OUTDIR=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --data-dir)    DATA_DIR="$2";    shift 2 ;;
        --diff-6f8)    DIFF_6F8="$2";    shift 2 ;;
        --diff-7c4)    DIFF_7C4="$2";    shift 2 ;;
        --up-6f8)      UP_6F8="$2";      shift 2 ;;
        --down-6f8)    DOWN_6F8="$2";    shift 2 ;;
        --up-7c4)      UP_7C4="$2";      shift 2 ;;
        --down-7c4)    DOWN_7C4="$2";    shift 2 ;;
        --genome)      GENOME="$2";      shift 2 ;;
        --homer-size)  HOMER_SIZE="$2";  shift 2 ;;
        --pval-mode)   PVAL_MODE="$2";   shift 2 ;;
        --lfc-thresh)  LFC_THRESH="$2";  shift 2 ;;
        --pval-thresh) PVAL_THRESH="$2"; shift 2 ;;
        --outdir)      OUTDIR="$2";      shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

load_dependency "homer" "annotatePeaks.pl" || exit 1
# (bedtools intentionally not loaded — this step uses awk + coreutils sort +
#  annotatePeaks.pl only, no bedtools.)
load_python    || exit 1

mkdir -p "${OUTDIR}"

# Helper: extract significant peaks from full DESeq2 HOMER file as BED
extract_sig_bed() {
    local infile="$1"
    local outbed="$2"
    local direction="$3"   # "up" | "down" | "all"
    # HOMER DESeq2 output: col1=PeakID, col2=chr, col3=start, col4=end,
    #   col5=strand, col8=log2FC, col12=pvalue (or similar — check header)
    # IMPORTANT: FS/OFS must be tab. HOMER DESeq2 headers contain spaces
    # (e.g. "bg vs. target Log2 Fold Change", "bg vs. target p-value"); with the
    # default whitespace FS those headers shatter across fields and column
    # detection fails, yielding empty BEDs. Case-insensitive matching uses
    # tolower() — awk has no portable /regex/i inline flag.
    awk -v lfc="${LFC_THRESH}" -v pval="${PVAL_THRESH}" -v dir="${direction}" -v pmode="${PVAL_MODE}" \
        'BEGIN{ FS=OFS="\t" }
        NR==1{
            for(i=1;i<=NF;i++){
                h=tolower($i)
                # first match wins (avoid a later "-log2 fold" / adjusted col overwriting)
                if((h ~ /fold change/ || h ~ /log2foldchange/ || h ~ /log2fc/ || h ~ /logfc/ || h ~ /lfc/) && h !~ /cmd=/ && lfc_col=="") lfc_col=i
                # take the RAW p-value, never an adjusted/FDR column
                if(pmode=="fdr"){
                    if((h ~ /adj.*p-?value/ || h ~ /padj/ || h ~ /q-?val/ || h ~ /fdr/) && h !~ /cmd=/ && pval_col=="") pval_col=i
                } else {
                    if((h ~ /p-?value/ || h ~ /pval/) && h !~ /adj/ && h !~ /fdr/ && h !~ /q-?val/ && h !~ /cmd=/ && pval_col=="") pval_col=i
                }
                if(h ~ /chr/   && i<=3 && chr_col=="")   chr_col=i
                if(h ~ /start/ && i<=5 && start_col=="") start_col=i
                if(h ~ /end/   && i<=6 && end_col=="")   end_col=i
            }
            if(chr_col=="" || start_col=="" || end_col=="" || lfc_col=="" || pval_col==""){
                print "[ERROR] extract_sig_bed: could not detect all columns " \
                      "(chr="chr_col" start="start_col" end="end_col" lfc="lfc_col" pval="pval_col")" \
                      > "/dev/stderr"
                exit 2
            }
            next
        }
        {
            if($pval_col+0 > pval+0) next
            if(dir=="up"   && $lfc_col+0 <   lfc+0)  next
            if(dir=="down" && $lfc_col+0 > -(lfc+0)) next
            if(dir=="all"  && ($lfc_col+0 > -(lfc+0)) && ($lfc_col+0 < lfc+0)) next
            print $chr_col, $start_col-1, $end_col, $1, 0, "."
        }' "${infile}" | sort -k1,1 -k2,2n > "${outbed}"
    local n; n=$(wc -l < "${outbed}")
    log_info "  ${outbed}: ${n} peaks (${direction})"
}

for CLONE in 6f8 7c4; do
    if [[ "${CLONE}" == "6f8" ]]; then
        DIFF="${DIFF_6F8}"; UP="${UP_6F8}"; DOWN="${DOWN_6F8}"
    else
        DIFF="${DIFF_7C4}"; UP="${UP_7C4}"; DOWN="${DOWN_7C4}"
    fi

    log_info "Annotating ATAC DA peaks: ${CLONE}"

    # ── Extract sig BEDs ──────────────────────────────────────
    UP_BED="${OUTDIR}/${CLONE}_atac_up.bed"
    DN_BED="${OUTDIR}/${CLONE}_atac_down.bed"
    ALL_SIG_BED="${OUTDIR}/${CLONE}_atac_all_sig.bed"
    extract_sig_bed "${DIFF}" "${UP_BED}"     "up"
    extract_sig_bed "${DIFF}" "${DN_BED}"     "down"
    extract_sig_bed "${DIFF}" "${ALL_SIG_BED}" "all"

    # ── HOMER annotate the full diff file (already has HOMER annot; re-run
    #    with annotatePeaks for fresh Distance-to-TSS + gene name columns) ──
    ANNOT_OUT="${OUTDIR}/${CLONE}_da_peaks_annotated.tsv"
    if [[ ! -f "${ANNOT_OUT}" ]]; then
        annotatePeaks.pl "${ALL_SIG_BED}" "${GENOME}" \
            -size "${HOMER_SIZE}" \
            > "${ANNOT_OUT}"
        log_info "  HOMER annotation: ${ANNOT_OUT}"
    fi

    # ── Add LFC/pvalue from diff file to annotated output ────
    ANNOT_WITH_STATS="${OUTDIR}/${CLONE}_da_peaks_annotated_with_stats.tsv"
    python3 - <<PYEOF
import pandas as pd, sys
annot = pd.read_csv("${ANNOT_OUT}", sep="\t")
diff  = pd.read_csv("${DIFF}", sep="\t")
# Peak ID is col 0 in both; standardise
annot.rename(columns={annot.columns[0]: "PeakID"}, inplace=True)
diff.rename( columns={diff.columns[0]:  "PeakID"}, inplace=True)
lfc_col  = next((c for c in diff.columns if "cmd=" not in c.lower() and ("fold change" in c.lower() or "log2foldchange" in c.lower() or "log2fc" in c.lower() or "logfc" in c.lower() or c.lower() == "lfc")), None)
_pmode = "${PVAL_MODE}"
if _pmode == "fdr":
    pval_col = next((c for c in diff.columns if any(_q in c.lower() for _q in ("adj. p-value", "adj p-value", "padj", "qval", "q-value", "fdr")) and "cmd=" not in c.lower()), None)
else:
    pval_col = next((c for c in diff.columns if ("pvalue" in c.lower() or "p.value" in c.lower() or "p-value" in c.lower()) and "adj" not in c.lower() and "fdr" not in c.lower() and "qval" not in c.lower() and "cmd=" not in c.lower()), None)
if lfc_col and pval_col:
    stats_df = diff[["PeakID", lfc_col, pval_col]].rename(
        columns={lfc_col: "log2FC", pval_col: "pvalue"})
    merged = annot.merge(stats_df, on="PeakID", how="left")
    merged.to_csv("${ANNOT_WITH_STATS}", sep="\t", index=False)
    print(f"[INFO] Merged annotation+stats: {len(merged)} rows")
else:
    annot.to_csv("${ANNOT_WITH_STATS}", sep="\t", index=False)
    print("[WARN] Could not find LFC/pvalue columns in diff file", file=sys.stderr)
PYEOF

done

log_info "07_atac_annotation: done"

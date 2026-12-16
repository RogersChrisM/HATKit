#!/usr/bin/env bash
# 13_nfya_annotation.sh — Annotate NF-YA ChIP-seq differential peaks
#   1. Extract sig peaks as BED
#   2. HOMER annotatePeaks (genomic context + distance to TSS)
#   3. Intersect with WT subclasses to assign subclass labels
#   4. Merge LFC/pvalue stats onto output
#   Feeds into 11_nfya_figures.py
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"


DATA_DIR=""; DIFF_6F8=""; DIFF_7C4=""
UP_6F8=""; DOWN_6F8=""; UP_7C4=""; DOWN_7C4=""
SUBCLASS_DIR=""
GENOME="hg19"; HOMER_SIZE=200; PVAL_MODE="fdr"        # FDR-only: nominal retired (wrapper still passes it explicitly)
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
        --subclass-dir) SUBCLASS_DIR="$2"; shift 2 ;;
        --genome)      GENOME="$2";      shift 2 ;;
        --homer-size)  HOMER_SIZE="$2";  shift 2 ;;
        --pval-mode)   PVAL_MODE="$2";   shift 2 ;;
        --lfc-thresh)  LFC_THRESH="$2";  shift 2 ;;
        --pval-thresh) PVAL_THRESH="$2"; shift 2 ;;
        --outdir)      OUTDIR="$2";      shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

load_dependency "homer"    "annotatePeaks.pl" || exit 1
# load_bedtools (conda-shadow-aware) rather than generic load_dependency.
load_bedtools  || exit 1
load_python    || exit 1

mkdir -p "${OUTDIR}"

# Build labeled subclass BED (used for both BCL11A and NF-YA intersections)
SUBCLASS_LABELED_BED="${OUTDIR}/wt_subclasses_labeled.bed"
if [[ ! -f "${SUBCLASS_LABELED_BED}" ]]; then
    > "${SUBCLASS_LABELED_BED}"
    # col5 = priority rank encoding the LOCKED project hierarchy (most-specific
    # wins): lower rank wins when a peak spans >1 (MECE) subclass region.
    declare -A SC_RANK=(
        [bcl11a_gata1_nfya]=0 [bcl11a_gata1]=1 [bcl11a_nfya]=2 [gata1_nfya]=3
        [bcl11a_only]=4       [gata1_only]=5   [nfya_only]=6   [atac_only]=7
    )
    for sc in gata1_only bcl11a_gata1 bcl11a_gata1_nfya gata1_nfya \
               bcl11a_only bcl11a_nfya nfya_only atac_only; do
        sc_bed="${SUBCLASS_DIR}/${sc}.bed"
        [[ -f "${sc_bed}" ]] || continue
        awk -v label="${sc}" -v rank="${SC_RANK[$sc]}" \
            '{print $1"\t"$2"\t"$3"\t"label"\t"rank}' "${sc_bed}" \
            >> "${SUBCLASS_LABELED_BED}"
    done
    log_info "Built subclass BED: ${SUBCLASS_LABELED_BED##*/}"
fi

extract_sig_bed() {
    local infile="$1"; local outbed="$2"; local direction="$3"
    # Tab FS is required (HOMER headers/annotation contain spaces); tolower()
    # replaces the non-portable /regex/i flag. Fail loud if columns can't be found.
    awk -v lfc="${LFC_THRESH}" -v pval="${PVAL_THRESH}" -v dir="${direction}" -v pmode="${PVAL_MODE}" \
        'BEGIN{ FS=OFS="\t" }
        NR==1{
            for(i=1;i<=NF;i++){
                h=tolower($i)
                if((h ~ /fold change/ || h ~ /log2foldchange/ || h ~ /log2fc/ || h ~ /logfc/ || h ~ /lfc/) && h !~ /cmd=/ && lfc_col=="") lfc_col=i
                if(pmode=="fdr"){
                    if((h ~ /adj.*p-?value/ || h ~ /padj/ || h ~ /q-?val/ || h ~ /fdr/) && h !~ /cmd=/ && pval_col=="") pval_col=i
                } else {
                    if((h ~ /p-?value/ || h ~ /pval/) && h !~ /adj/ && h !~ /fdr/ && h !~ /q-?val/ && h !~ /cmd=/ && pval_col=="") pval_col=i
                }
                if(h ~ /chr/   && i<=4 && chr_col=="")   chr_col=i
                if(h ~ /start/ && i<=6 && start_col=="") start_col=i
                if(h ~ /end/   && i<=7 && end_col=="")   end_col=i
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
            if(dir=="all"  && ($lfc_col+0 <   lfc+0) && ($lfc_col+0 > -(lfc+0))) next
            print $chr_col, $start_col-1, $end_col, $1, 0, "."
        }' "${infile}" | sort -k1,1 -k2,2n > "${outbed}"
    log_info "  ${outbed##*/}: $(wc -l < "${outbed}") (${direction})"
}

for CLONE in 6f8 7c4; do
    [[ "${CLONE}" == "6f8" ]] && DIFF="${DIFF_6F8}" || DIFF="${DIFF_7C4}"
    log_info "NF-YA annotation: ${CLONE}"

    # ── Extract BEDs ─────────────────────────────────────────
    ALL_SIG="${OUTDIR}/${CLONE}_nfya_all_sig.bed"
    ALL_PEAKS="${OUTDIR}/${CLONE}_nfya_all_peaks.bed"
    extract_sig_bed "${DIFF}" "${ALL_SIG}" "all"
    extract_sig_bed "${DIFF}" "${OUTDIR}/${CLONE}_nfya_up.bed"   "up"
    extract_sig_bed "${DIFF}" "${OUTDIR}/${CLONE}_nfya_down.bed" "down"

    # All tested peaks (no threshold)
    awk 'BEGIN{FS="\t"} NR>1 && $2~/^chr/ {print $2"\t"($3-1)"\t"$4"\t"$1"\t0\t."}' "${DIFF}" \
        | sort -k1,1 -k2,2n > "${ALL_PEAKS}"

    # ── HOMER annotatePeaks on sig NF-YA peaks ────────────────
    ANNOT_SIG="${OUTDIR}/${CLONE}_nfya_sig_annotated.tsv"
    if [[ ! -f "${ANNOT_SIG}" ]]; then
        annotatePeaks.pl "${ALL_SIG}" "${GENOME}" \
            -size "${HOMER_SIZE}" \
            > "${ANNOT_SIG}"
        log_info "  HOMER annotation (sig): ${ANNOT_SIG##*/}"
    fi

    # ── Intersect all NF-YA peaks with WT subclasses ─────────
    SUBCLASS_ANNOT="${OUTDIR}/${CLONE}_nfya_subclass_annotated.tsv"
    if [[ ! -f "${SUBCLASS_ANNOT}" ]]; then
        LABELED="${OUTDIR}/${CLONE}_nfya_subclass_labeled.bed"
        # Peaks in a subclass
        # -wa -wb: A (ALL_PEAKS, 6 cols) then B (labeled, 4 cols); the label is
        # field $10, not $8 ($8 is B's start coordinate).
        bedtools intersect \
            -a "${ALL_PEAKS}" \
            -b "${SUBCLASS_LABELED_BED}" \
            -wa -wb \
            | awk 'BEGIN{FS=OFS="\t"} {print $1, $2, $3, $4, $10, $11}' \
            | sort -k4,4 -k6,6n \
            | awk 'BEGIN{FS=OFS="\t"} !seen[$4]++ {print $1,$2,$3,$4,$5}' \
            > "${LABELED}"
        # Peaks not in any subclass
        bedtools intersect \
            -a "${ALL_PEAKS}" \
            -b "${SUBCLASS_LABELED_BED}" \
            -v \
            | awk '{print $1"\t"$2"\t"$3"\t"$4"\tnone"}' \
            >> "${LABELED}"

        # Attach LFC/pvalue
        python3 - <<PYEOF
import pandas as pd, sys
diff = pd.read_csv("${DIFF}", sep="\t", low_memory=False)
diff.rename(columns={diff.columns[0]: "PeakID"}, inplace=True)
lfc_col  = next((c for c in diff.columns if "cmd=" not in c.lower() and ("fold change" in c.lower() or "log2foldchange" in c.lower() or "log2fc" in c.lower() or "logfc" in c.lower() or c.lower() == "lfc")), None)
_pmode = "${PVAL_MODE}"
if _pmode == "fdr":
    pval_col = next((c for c in diff.columns if any(_q in c.lower() for _q in ("adj. p-value", "adj p-value", "padj", "qval", "q-value", "fdr")) and "cmd=" not in c.lower()), None)
else:
    pval_col = next((c for c in diff.columns if ("pvalue" in c.lower() or "p.value" in c.lower() or "p-value" in c.lower()) and "adj" not in c.lower() and "fdr" not in c.lower() and "qval" not in c.lower() and "cmd=" not in c.lower()), None)
diff_stats = diff[["PeakID", lfc_col, pval_col]].rename(
    columns={lfc_col: "log2FC", pval_col: "pvalue"})
bed = pd.read_csv("${LABELED}", sep="\t", header=None,
                  names=["chr","start","end","PeakID","subclass"])
merged = bed.merge(diff_stats, on="PeakID", how="left")
merged["significant"] = (
    (merged["pvalue"] <= ${PVAL_THRESH}) &
    (merged["log2FC"].abs() >= ${LFC_THRESH})
)
merged.to_csv("${SUBCLASS_ANNOT}", sep="\t", index=False)
print(f"[INFO] {len(merged)} NF-YA peaks annotated with subclass + stats")
PYEOF
        log_info "  Subclass annotation: ${SUBCLASS_ANNOT##*/}"
    fi

done

log_info "13_nfya_annotation: done"

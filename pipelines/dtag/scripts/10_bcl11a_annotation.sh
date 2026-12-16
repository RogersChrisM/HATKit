#!/usr/bin/env bash
# 10_bcl11a_annotation.sh — Annotate BCL11A CUT&RUN differential peaks
#   1. HOMER annotatePeaks on sig BCL11A peaks
#   2. Intersect with WT GATA1 subclasses to assign subclass labels
#   3. Merge LFC/pvalue from diff file onto annotated output
#   Outputs feed into 09_bcl11a_figures.py
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/utils.sh"


DATA_DIR=""; DIFF_6F8=""; DIFF_7C4=""
UP_6F8=""; DOWN_6F8=""; UP_7C4=""; DOWN_7C4=""
WT_GATA1_PEAKS=""; SUBCLASS_DIR=""
GENOME="hg19"; HOMER_SIZE=200; PVAL_MODE="fdr"        # FDR-only: nominal retired (wrapper still passes it explicitly)
LFC_THRESH=1.0; PVAL_THRESH=0.05; OUTDIR=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --data-dir)       DATA_DIR="$2";       shift 2 ;;
        --diff-6f8)       DIFF_6F8="$2";       shift 2 ;;
        --diff-7c4)       DIFF_7C4="$2";       shift 2 ;;
        --up-6f8)         UP_6F8="$2";         shift 2 ;;
        --down-6f8)       DOWN_6F8="$2";       shift 2 ;;
        --up-7c4)         UP_7C4="$2";         shift 2 ;;
        --down-7c4)       DOWN_7C4="$2";       shift 2 ;;
        --wt-gata1-peaks) WT_GATA1_PEAKS="$2"; shift 2 ;;
        --subclass-dir)   SUBCLASS_DIR="$2";   shift 2 ;;
        --genome)         GENOME="$2";         shift 2 ;;
        --homer-size)     HOMER_SIZE="$2";     shift 2 ;;
        --pval-mode)      PVAL_MODE="$2";      shift 2 ;;
        --lfc-thresh)     LFC_THRESH="$2";     shift 2 ;;
        --pval-thresh)    PVAL_THRESH="$2";    shift 2 ;;
        --outdir)         OUTDIR="$2";         shift 2 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

load_dependency "homer"    "annotatePeaks.pl" || exit 1
# Use load_bedtools (walks PATH, skips conda, tests execution) rather than the
# generic load_dependency, which can bind a GLIBCXX-broken conda bedtools. This
# also fixes the inline `bedtools` subprocess calls below, which inherit PATH.
load_bedtools  || exit 1
load_python    || exit 1

mkdir -p "${OUTDIR}"

# Helper: extract sig BCL11A peaks as BED from full diff file
extract_bcl11a_sig_bed() {
    local infile="$1"
    local outbed="$2"
    local direction="$3"  # up | down | all
    # FS/OFS must be tab: HOMER DESeq2 headers/annotation columns contain spaces
    # ("bg vs. target Log2 Fold Change", "bg vs. target p-value", plus annotation
    # text in data rows), which shatter under the default whitespace FS and make
    # lfc_col/pval_col undetectable -> empty BEDs (the 7C4 zero-peak symptom).
    # tolower() replaces the non-portable /regex/i inline flag.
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
                print "[ERROR] extract_bcl11a_sig_bed: could not detect all columns " \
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
    log_info "  ${outbed##*/}: $(wc -l < "${outbed}") peaks (${direction})"
}

# BCL11A subclasses to test against (GATA1-centric, from WT chapter)
# Peaks at GATA1-only and BCL11A-GATA1 co-occupied sites are most relevant
GATA1_SUBCLASSES=(
    gata1_only
    bcl11a_gata1
    bcl11a_gata1_nfya
    gata1_nfya
    bcl11a_only
    bcl11a_nfya
    nfya_only
    atac_only
)

for CLONE in 6f8 7c4; do
    [[ "${CLONE}" == "6f8" ]] && DIFF="${DIFF_6F8}" || DIFF="${DIFF_7C4}"
    log_info "BCL11A annotation: ${CLONE}"

    # ── Extract BEDs ─────────────────────────────────────────
    ALL_SIG="${OUTDIR}/${CLONE}_bcl11a_all_sig.bed"
    UP_BED="${OUTDIR}/${CLONE}_bcl11a_up.bed"
    DN_BED="${OUTDIR}/${CLONE}_bcl11a_down.bed"
    # Use all peaks (not just sig) for subclass LFC analysis — full diff file as BED
    ALL_PEAKS="${OUTDIR}/${CLONE}_bcl11a_all_peaks.bed"

    extract_bcl11a_sig_bed "${DIFF}" "${ALL_SIG}" "all"
    extract_bcl11a_sig_bed "${DIFF}" "${UP_BED}"  "up"
    extract_bcl11a_sig_bed "${DIFF}" "${DN_BED}"  "down"

    # All tested peaks (no threshold) for LFC distribution plots
    awk 'BEGIN{FS="\t"} NR>1 && $2~/^chr/ {print $2"\t"($3-1)"\t"$4"\t"$1"\t0\t."}' "${DIFF}" \
        | sort -k1,1 -k2,2n > "${ALL_PEAKS}"
    log_info "  All tested peaks: $(wc -l < "${ALL_PEAKS}")"

    # ── HOMER annotatePeaks on sig peaks ─────────────────────
    ANNOT_SIG="${OUTDIR}/${CLONE}_bcl11a_sig_annotated.tsv"
    if [[ ! -f "${ANNOT_SIG}" ]]; then
        annotatePeaks.pl "${ALL_SIG}" "${GENOME}" \
            -size "${HOMER_SIZE}" \
            > "${ANNOT_SIG}"
        log_info "  HOMER annotation (sig peaks): ${ANNOT_SIG##*/}"
    fi

    # ── Intersect all tested peaks with WT GATA1 subclasses ──
    # For each subclass, label peaks; output: peak_bed + subclass_label + LFC + pvalue
    SUBCLASS_ANNOT="${OUTDIR}/${CLONE}_bcl11a_wt_gata1_annotated.tsv"
    if [[ ! -f "${SUBCLASS_ANNOT}" ]]; then
        log_info "  Intersecting ${CLONE} BCL11A peaks with WT subclasses..."

        # Start with all peaks; add subclass column via successive intersects
        # Strategy: for each subclass BED, intersect and tag hits
        TMP_PEAKS="${OUTDIR}/${CLONE}_bcl11a_tmp_peaks.bed"
        cp "${ALL_PEAKS}" "${TMP_PEAKS}"

        SUBCLASS_LABELED="${OUTDIR}/${CLONE}_bcl11a_subclass_labeled.bed"
        # Build a merged subclass BED with col4 = subclass label, col5 = priority
        # rank. Rank encodes the LOCKED project hierarchy (most-specific wins):
        # bcl11a_gata1_nfya < bcl11a_gata1 < bcl11a_nfya < gata1_nfya <
        # bcl11a_only < gata1_only < nfya_only < atac_only. Lower rank wins when a
        # peak spans >1 (MECE) subclass region. (The old `sort -k4,4 -u` kept the
        # ALPHABETICALLY-first label — i.e. atac_only — defeating the hierarchy.)
        declare -A SC_RANK=(
            [bcl11a_gata1_nfya]=0 [bcl11a_gata1]=1 [bcl11a_nfya]=2 [gata1_nfya]=3
            [bcl11a_only]=4       [gata1_only]=5   [nfya_only]=6   [atac_only]=7
        )
        > "${OUTDIR}/wt_subclasses_labeled.bed"
        for sc in "${GATA1_SUBCLASSES[@]}"; do
            sc_bed="${SUBCLASS_DIR}/${sc}.bed"
            [[ -f "${sc_bed}" ]] || continue
            awk -v label="${sc}" -v rank="${SC_RANK[$sc]}" \
                '{print $1"\t"$2"\t"$3"\t"label"\t"rank}' "${sc_bed}" \
                >> "${OUTDIR}/wt_subclasses_labeled.bed"
        done

        # bedtools intersect: -wa -wb emits all of A then all of B. A (ALL_PEAKS)
        # has 6 cols and B (wt_subclasses_labeled) now has 5 cols, so label=$10,
        # rank=$11. Keep the highest-priority (lowest-rank) subclass per PeakID:
        # sort by PeakID then rank, then take the first row per PeakID.
        bedtools intersect \
            -a "${ALL_PEAKS}" \
            -b "${OUTDIR}/wt_subclasses_labeled.bed" \
            -wa -wb \
            | awk 'BEGIN{FS=OFS="\t"} {print $1, $2, $3, $4, $10, $11}' \
            | sort -k4,4 -k6,6n \
            | awk 'BEGIN{FS=OFS="\t"} !seen[$4]++ {print $1,$2,$3,$4,$5}' \
            > "${SUBCLASS_LABELED}"

        # Peaks not in any subclass → label "none"
        bedtools intersect \
            -a "${ALL_PEAKS}" \
            -b "${OUTDIR}/wt_subclasses_labeled.bed" \
            -v \
            | awk '{print $1"\t"$2"\t"$3"\t"$4"\tnone"}' \
            >> "${SUBCLASS_LABELED}"

        # Merge LFC and pvalue from diff file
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
if not lfc_col or not pval_col:
    print("[ERROR] Cannot find LFC/pvalue columns", file=sys.stderr)
    sys.exit(1)
diff_stats = diff[["PeakID", lfc_col, pval_col]].rename(
    columns={lfc_col: "log2FC", pval_col: "pvalue"})

bed = pd.read_csv("${SUBCLASS_LABELED}", sep="\t", header=None,
                  names=["chr","start","end","PeakID","subclass"])
merged = bed.merge(diff_stats, on="PeakID", how="left")
# Add sig flag
merged["significant"] = (
    (merged["pvalue"] <= ${PVAL_THRESH}) & (merged["log2FC"].abs() >= ${LFC_THRESH})
)
merged.to_csv("${SUBCLASS_ANNOT}", sep="\t", index=False)
print(f"[INFO] Subclass-annotated output: {len(merged)} peaks")
PYEOF
        rm -f "${TMP_PEAKS}"
        log_info "  Subclass annotation: ${SUBCLASS_ANNOT##*/}"
    fi

    # ── Also annotate WT GATA1 peaks with BCL11A LFC ─────────
    # This gives LFC at every WT GATA1 peak → violin plots in Fig 4A
    WT_GATA1_LFC="${OUTDIR}/${CLONE}_bcl11a_lfc_at_wt_gata1_peaks.tsv"
    if [[ ! -f "${WT_GATA1_LFC}" ]]; then
        log_info "  Mapping BCL11A LFC onto WT GATA1 peaks..."
        python3 - <<PYEOF
import pandas as pd, subprocess, sys, io, os, tempfile

# intersect WT GATA1 peaks with BCL11A all-peaks → get nearest BCL11A peak LFC
# Use bedtools closest to assign each GATA1 peak the nearest BCL11A peak
wt_gata1 = "${WT_GATA1_PEAKS}"
bcl11a_all = "${ALL_PEAKS}"   # always a 6-column BED (chr,start,end,PeakID,0,.)
out = "${WT_GATA1_LFC}"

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

# bedtools closest REQUIRES coordinate-sorted inputs. ALL_PEAKS is already
# sorted; sort WT GATA1 to a temp file to be safe.
with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
    wt_gata1_sorted = tf.name
subprocess.run(f"sort -k1,1 -k2,2n {wt_gata1} > {wt_gata1_sorted}",
               shell=True, check=True)

result = subprocess.run(
    ["bedtools", "closest", "-a", wt_gata1_sorted, "-b", bcl11a_all, "-d"],
    capture_output=True, text=True
)
os.unlink(wt_gata1_sorted)
if result.returncode != 0:
    print(f"[ERROR] bedtools closest failed: {result.stderr}", file=sys.stderr)
    sys.exit(1)

df = pd.read_csv(io.StringIO(result.stdout), sep="\t", header=None)
# Column layout is width-robust: output = [A cols] + [6 B cols] + [distance].
# WT GATA1 (A) may have >3 columns, so locate B/distance from the right edge.
B_WIDTH = 6
ncol = df.shape[1]
a_width = ncol - B_WIDTH - 1
if a_width < 3:
    print(f"[ERROR] unexpected closest output width: {ncol} cols", file=sys.stderr)
    sys.exit(1)
df = df.rename(columns={
    0: "gata1_chr", 1: "gata1_start", 2: "gata1_end",
    a_width:     "bcl11a_chr",    # B block is chr,start,end,PeakID,score,strand;
    a_width + 1: "bcl11a_start",  # expose the BCL11A peak coords so the reframed
    a_width + 2: "bcl11a_end",    # up/down lists can be coordinate-joined in step 12
    a_width + 3: "bcl11a_peak",   # 4th column of the 6-col B block = PeakID
    ncol - 1: "distance",
})
df = df.merge(diff_stats, left_on="bcl11a_peak", right_on="PeakID", how="left")

# Assign a subclass to each WT GATA1 peak by SPATIAL overlap (bedtools
# intersect), not exact (chr,start,end) matching: peak coordinates differ across
# assays, so an exact tuple match would collapse everything to "none". Each GATA1
# peak takes the highest-priority overlapping subclass (subclass_order below).
subclass_dir = "${SUBCLASS_DIR}"
subclass_order = ["bcl11a_gata1_nfya","bcl11a_gata1","bcl11a_nfya","gata1_nfya",
                  "bcl11a_only","gata1_only","nfya_only","atac_only"]
sc_priority = {sc: i for i, sc in enumerate(subclass_order)}

# labeled subclass BED (chr,start,end,label), in priority order
with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as lf:
    labeled_path = lf.name
    for sc in subclass_order:
        sc_bed = os.path.join(subclass_dir, f"{sc}.bed")
        if not os.path.exists(sc_bed):
            continue
        with open(sc_bed) as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                lf.write(f"{f[0]}\t{f[1]}\t{f[2]}\t{sc}\n")

# BED of the unique WT GATA1 peaks present in df
with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as gf:
    gata1_bed_path = gf.name
    for row in df[["gata1_chr","gata1_start","gata1_end"]].drop_duplicates().itertuples(index=False):
        gf.write(f"{row.gata1_chr}\t{int(row.gata1_start)}\t{int(row.gata1_end)}\n")

labeled_sorted = labeled_path + ".sorted"
gata1_sorted   = gata1_bed_path + ".sorted"
subprocess.run(f"sort -k1,1 -k2,2n {labeled_path} > {labeled_sorted}", shell=True, check=True)
subprocess.run(f"sort -k1,1 -k2,2n {gata1_bed_path} > {gata1_sorted}", shell=True, check=True)

sc_res = subprocess.run(
    ["bedtools","intersect","-a",gata1_sorted,"-b",labeled_sorted,"-wa","-wb"],
    capture_output=True, text=True
)

# keep the highest-priority overlapping subclass per GATA1 peak
best = {}
for line in sc_res.stdout.splitlines():
    if not line.strip():
        continue
    fld = line.split("\t")
    key = (fld[0], int(fld[1]), int(fld[2]))
    label = fld[-1]
    if key not in best or sc_priority.get(label, 99) < sc_priority.get(best[key], 99):
        best[key] = label

df["subclass"] = [
    best.get((row.gata1_chr, int(row.gata1_start), int(row.gata1_end)), "none")
    for row in df[["gata1_chr","gata1_start","gata1_end"]].itertuples(index=False)
]

for _p in (labeled_path, gata1_bed_path, labeled_sorted, gata1_sorted):
    try:
        os.unlink(_p)
    except OSError:
        pass

df.to_csv(out, sep="\t", index=False)
print(f"[INFO] WT GATA1 peak BCL11A LFC table: {len(df)} peaks")
PYEOF
    fi

done

log_info "10_bcl11a_annotation: done"

#!/usr/bin/env bash
# Revised 2026-11-10: HATKit v1.0 — figure steps run from the private plots repo or are skipped
# =============================================================================
# run_cryptic.sh — Cryptic BCL11A pipeline driver.
#
# Layout (under the dir you invoke from):
#   cache/                       persistent across runs: databases + FIMO subset
#   runs/cryptic_<timestamp>/     per-run: data/ figures/ logs/ tracks/ .state/
#   runs/latest -> <newest run>   symlink
#
# Steps 00..14. ChromBPNet (09-12) runs last; 13 verifies; 14 collects tracks.
#
# Usage: ./run_cryptic.sh [--from N] [--to N] [--only N]
#                         [--rerun-dir latest|DIR] [--local] [--dry-run] [-h]
# =============================================================================
set -euo pipefail

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS="${PIPELINE_DIR}/scripts"
CONFIG_FILE="${PIPELINE_DIR}/config/pipeline.config"
INVOKE_DIR="$(pwd)"

[[ -f "${CONFIG_FILE}" ]] || { echo "ERROR: config not found: ${CONFIG_FILE}" >&2; exit 1; }
source "${CONFIG_FILE}"
source "${SCRIPTS}/utils.sh"

# --- arg parsing (before path setup: --rerun-dir decides the run dir) ---------
usage() {
  cat >&2 <<EOF
Usage: run_cryptic.sh [options]
  --from N          start at step N (default 00)
  --to N            stop after step N (default 14)
  --only N          run only step N
  --rerun-dir D     resume into an existing run dir; D may be 'latest'
                    (completed steps are skipped via runs/<dir>/.state markers)
  --local           run in the foreground (default; accepted for consistency)
  --dry-run         print the resolved command for each step without running it
  -h, --help        show this help
Outputs: cache/ (persistent DBs + FIMO) and runs/cryptic_<timestamp>/ (per-run).
Steps: 00 setup · 01 databases · 02-04 overlap · 05 metaplot/atac/placement ·
       06-07 marks/chromhmm · 08 chromhmm · 09-12 chrombpnet/ism ·
       13 funnel_recompute · anchors · homer_enrich · motif_sx · motif_sy ·
       14 tracks
EOF
}
FROM=0; TO=99; ONLY=""; DRY=0; RERUN=""
while [[ $# -gt 0 ]]; do case "$1" in
  --from) FROM="$2"; shift 2;; --to) TO="$2"; shift 2;;
  --only) ONLY="$2"; shift 2;; --dry-run) DRY=1; shift;;
  --rerun-dir) RERUN="$2"; shift 2;;
  --local) shift;;
  -h|--help) usage; exit 0;;
  *) echo "unknown arg: $1" >&2; usage; exit 1;; esac; done

# --- run dir: fresh timestamped, or resume an existing one -------------------
RUN_DIR="${INVOKE_DIR}"                 # exported root (holds cache/ + runs/)
CACHE="${INVOKE_DIR}/cache"             # persistent across runs
RUNS="${INVOKE_DIR}/runs"
mkdir -p "${CACHE}/databases" "${RUNS}"

if [[ -n "${RERUN}" ]]; then
  if [[ "${RERUN}" == "latest" ]]; then
    OUT="$(readlink -f "${RUNS}/latest" 2>/dev/null || true)"
    [[ -n "${OUT}" && -d "${OUT}" ]] || { log_error "no 'latest' run to resume in ${RUNS}"; exit 1; }
  else
    OUT="$(readlink -f "${RERUN}" 2>/dev/null || echo "${RERUN}")"
    [[ -d "${OUT}" ]] || { log_error "rerun dir not found: ${RERUN}"; exit 1; }
  fi
  RESUME=1; log_info "Resuming run: ${OUT}"
elif [[ "${DRY}" -eq 1 ]]; then
  OUT="${RUNS}/_dryrun"; mkdir -p "${OUT}"; RESUME=0
else
  OUT="${RUNS}/cryptic_$(date +%Y-%m-%d_%H%M%S)"
  mkdir -p "${OUT}"; ln -sfn "${OUT}" "${RUNS}/latest"
  RESUME=0; log_info "New run: ${OUT}  (runs/latest -> $(basename "${OUT}"))"
fi

DATA="${OUT}/data"; FIG="${OUT}/figures"; LOGS="${OUT}/logs"; STATE="${OUT}/.state"
mkdir -p "${DATA}"/{overlap,marks,chromhmm,ism} "${FIG}" "${LOGS}" "${STATE}"
export PIPELINE_LOG_FILE="${LOGS}/run.log"

# persistent (cache) — built once, reused across runs
export DESCARTES_OUT="${CACHE}/databases/descartes"
export ENTEX_OUT="${CACHE}/databases/entex/hg19"
export LUDWIG_OUT="${CACHE}/databases/ludwig"
export CORCES_OUT="${CACHE}/databases/corces"
export CRYPTIC_FIMO_BED="${CACHE}/cryptic_fimo.bed"
# per-run (under OUT)
export TREATED_JSON_89="${DATA}/ism/$(basename "${TREATED_JSON_FULL}")"
export UNTREATED_JSON_89="${DATA}/ism/$(basename "${UNTREATED_JSON_FULL}")"
export TRACKS="${OUT}/tracks"

# config vars the Python/R steps read via os.environ
export HG19_FASTA HG19_CHROM_SIZES HG19_BLACKLIST CHAIN_HG38_TO_HG19
export CRYPTIC_BED GAINED_165_BED WT_CUTRUN_UNION WT_CUTRUN_CONSENSUS BCL11A_MEME_MOTIF
export TREATED_JSON_FULL UNTREATED_JSON_FULL ISM_MOTIF ISM_WINDOW_BP
export WT_ATAC_BW WT_ATAC_UNION UNTREATED_ATAC_BW TREATED_ATAC_BW UNTREATED_ATAC_CONSENSUS
export WT_BCL11A_CUTRUN_BW MARKS_DIR MARKS_PATTERN
export CHROMHMM_SEGMENTS_10 CHROMHMM_ANNOTATION_10
export EXAMPLE_LOCUS_KEY EXAMPLE_LOCUS_RAW PYTHON3
export RUN_DIR CACHE OUT DATA FIG LOGS STATE
export N_GAINED N_STRIPPED N_CRYPTIC
export MOD_BEDTOOLS MOD_HOMER MOD_UCSC MOD_MEME DEEPTOOLS_MODULE DEEPTOOLS_BIN R_MODULE RSCRIPT

# --- run() with resume markers -----------------------------------------------
run() {  # run <num> <label> -- <cmd...>
  local n="$1" label="$2"; shift 3
  local ni=$((10#${n})) tag="${n}_${label}"
  local marker="${STATE}/${tag}.done"
  [[ -n "${ONLY}" && "${ONLY}" != "${n}" ]] && return 0
  [[ -z "${ONLY}" && ( "${ni}" -lt "$((10#${FROM}))" || "${ni}" -gt "$((10#${TO}))" ) ]] && return 0
  if [[ "${RESUME}" -eq 1 && -f "${marker}" ]]; then
    log_step_end "${n} ${label}" SKIPPED; return 0
  fi
  if [[ "${DRY}" -eq 1 ]]; then
    log_step_start "${n} ${label}"; printf '    %q ' "$@" >&2; echo >&2; return 0
  fi
  log_step_start "${n} ${label}"
  local t0 rc; t0=$(date +%s)
  set +e
  "$@" 2>&1 | tee "${LOGS}/${tag}.log"
  rc=${PIPESTATUS[0]}
  set -e
  local dur=$(( $(date +%s) - t0 ))
  if [[ "${rc}" -eq 0 ]]; then
    touch "${marker}"; log_step_end "${n} ${label}" SUCCESS "${dur}"
  else
    log_step_end "${n} ${label}" FAILED "${dur}"; exit "${rc}"
  fi
}

# HATKit v1.0: figure scripts live in the private plots repo (HATKIT_PLOTS_DIR).
run_plot() {  # run_plot <num> <label> <script.py> [args...]
  local n="$1" label="$2" s="$3"; shift 3
  local p="${SCRIPTS}/${s}"
  if [[ ! -f "${p}" ]]; then
    if hatkit_resolve_plot "${SCRIPTS}" "${s}"; then p="${HATKIT_RESOLVED}"
    else log_warn "skip ${n} ${label}: ${s} is in the private plots repo (set HATKIT_PLOTS_DIR)"; return 0; fi
  fi
  run "${n}" "${label}" -- "${PYTHON3}" "${p}" "$@"
}

# --- pre-load tools (module-first) so Python steps inherit PATH --------------
# NOTE: meme is NOT loaded here — it pulls gcc/4.8.5, whose old libstdc++/libgomp
# shadow the ones R/4.4.0 needs (GOMP_4.0 / CXXABI_1.3.8), breaking step 01. The
# FIMO helper loads meme in its own subprocess. deeptools loads before step 05.
if [[ "${DRY}" -eq 0 ]]; then
  log_info "Loading HPC tool modules..."
  load_module "${MOD_BEDTOOLS}" bedtools         || log_warn "bedtools not loaded (step will error if needed)"
  load_module "${MOD_HOMER}"    annotatePeaks.pl || log_warn "homer not loaded"
  load_module "${MOD_UCSC}"     liftOver         || log_warn "ucsc/liftOver not loaded"
  load_dependency Rscript                        || log_warn "Rscript not on PATH (step 01 will error)"
fi

# 00 — setup: download inputs + preflight + FIMO subset
run 00 setup          -- bash "${SCRIPTS}/00_setup.sh"
# 01 — 4 hg19 database dirs (Descartes lift, Corces merge)
run 01 databases      -- bash "${SCRIPTS}/01_prep_databases.sh"

# 02–04 — cross-database overlap (FIG3D + S3)
export OVERLAP_MATRIX_DIR="${DATA}/overlap/matrices"
export DB_DIRS="${DESCARTES_OUT} ${ENTEX_OUT} ${LUDWIG_OUT} ${CORCES_OUT}"
run 02 overlap_matrix -- "${PYTHON3}" "${SCRIPTS}/02_build_matrices.py"
run 03 overlap_report -- "${PYTHON3}" "${SCRIPTS}/03_overlap_report.py" \
      --matrix "${OVERLAP_MATRIX_DIR}/master_matrix.tsv" --outdir "${DATA}/overlap/report" \
      --plot --annotate --genome hg19
run_plot 04 fig3d 04_fig3d_celltype.py \
      --matrix "${OVERLAP_MATRIX_DIR}/master_matrix.tsv" --out "${FIG}/fig3d" --heatmap
# 03b — comparative null: cryptic vs matched-shuffled background vs canonical,
# so ">=X% in >=1 database" is reported against a background with a permutation p.
run 03 overlap_null   -- "${PYTHON3}" "${SCRIPTS}/03_overlap_null.py" \
      --outdir "${DATA}/overlap/null" --nperm 1000

# 05 — CUT&RUN metaplot (FIG3B) — needs deeptools (computeMatrix); load its conda
# env now, not up front, so it isn't active during the ENTEx step.
if [[ "${DRY}" -eq 0 ]]; then load_deeptools || log_warn "deeptools not loaded (step 05 will error)"; fi
run 05 metaplot       -- "${PYTHON3}" "${SCRIPTS}/05_metaplot.py" \
      --cryptic-bed "${CRYPTIC_BED}" --canonical-peaks "${WT_CUTRUN_CONSENSUS}" \
      --atac-consensus "${UNTREATED_ATAC_CONSENSUS}" --bcl11a-bw "${WT_BCL11A_CUTRUN_BW}" \
      --deeptools-module "${DEEPTOOLS_MODULE}" --outdir "${FIG}/fig3b_metaplot"
# 05b — ATAC dose-response matrix (3 conditions x 4 region sets). Reuses step 05's
# fig5B_bg_random.bed + fig5B_empty_floor.bed. Fold-over-flank only; WT = parental.
run 05 atac_matrix    -- "${PYTHON3}" "${SCRIPTS}/05b_atac_matrix.py" \
      --bg-random "${FIG}/fig3b_metaplot/fig5B_bg_random.bed" \
      --empty-floor "${FIG}/fig3b_metaplot/fig5B_empty_floor.bed" \
      --deeptools-module "${DEEPTOOLS_MODULE}" --outdir "${FIG}/fig6_atac_matrix"
# 05c/05d — Fig 6.2-A: WT ATAC placement of cryptic loci (compute -> ETD render).
# Compute needs deeptools (loaded above) + bedtools; render is matplotlib-only.
run 05 placement      -- "${PYTHON3}" "${SCRIPTS}/cryptic_accessibility_placement.py" \
      --called "${WT_ATAC_UNION}" --outdir "${DATA}/placement"
run_plot 05 placement_plot 06_placement_plot.py \
      --indir "${DATA}/placement" --outdir "${FIG}"

# 06–07 — chromatin marks (FIG3C): accessible-chromatin -incl null
run 06 marks_enrich   -- env MARKDIR="${MARKS_DIR}" PATTERN="${MARKS_PATTERN}" \
      GENOME="${HG19_CHROM_SIZES}" FASTA="${HG19_FASTA}" BLACKLIST="${HG19_BLACKLIST}" \
      INCL="${UNTREATED_ATAC_CONSENSUS}" \
      bash "${SCRIPTS}/06_marks_shuffle.sh" "${CRYPTIC_BED}" "${DATA}/marks/cryptic_marks.tsv" 1000 30
run_plot 07 fig3c 07_fig3c_marks.py \
      --table "${DATA}/marks/cryptic_marks.tsv" --out "${FIG}/fig3c"

# 08 — chromHMM (S4)
run 08 chromhmm       -- "${PYTHON3}" "${SCRIPTS}/08_chromhmm_annotate.py" \
      --query "${CRYPTIC_BED}" --model "state10:${CHROMHMM_SEGMENTS_10}" \
      --annotation "state10:${CHROMHMM_ANNOTATION_10}" --permute 1000 \
      --genome "${HG19_CHROM_SIZES}" --exclude "${HG19_BLACKLIST}" \
      --relabel 8:Low-Signal --outdir "${DATA}/chromhmm"

# ======================= ChromBPNet (last) ==================================
run 09 ism_subset     -- "${PYTHON3}" "${SCRIPTS}/09_subset_json.py" \
      --json "${TREATED_JSON_FULL}" "${UNTREATED_JSON_FULL}" \
      --bed "${CRYPTIC_BED}" --outdir "${DATA}/ism" --keep-names
run 10 ism_bw_t       -- "${PYTHON3}" "${SCRIPTS}/10_ism_to_bw.py" \
      --input "${TREATED_JSON_89}" --chrom-sizes "${HG19_CHROM_SIZES}" \
      --out-prefix "${DATA}/ism/bw/treated_89" --flip-sign
run 10 ism_bw_u       -- "${PYTHON3}" "${SCRIPTS}/10_ism_to_bw.py" \
      --input "${UNTREATED_JSON_89}" --chrom-sizes "${HG19_CHROM_SIZES}" \
      --out-prefix "${DATA}/ism/bw/untreated_89" --flip-sign
run 11 ism_perloc     -- "${PYTHON3}" "${SCRIPTS}/11_annotate_ism.py" \
      --json "${TREATED_JSON_89}" --outdir "${DATA}/ism/perlocus" \
      --motif "${ISM_MOTIF}" --both-strands
run_plot 12 ism_figure 12_ism_figure.py \
      --treated "${TREATED_JSON_89}" --untreated "${UNTREATED_JSON_89}" \
      --motif "${ISM_MOTIF}" --both-strands --example "${EXAMPLE_LOCUS_KEY}" \
      --peak-bed "${CRYPTIC_BED}" \
      --atac-untreated "${UNTREATED_ATAC_BW}" --atac-treated "${TREATED_ATAC_BW}" \
      --outfile "${FIG}/fig5_ism.pdf"
# 12b — Panel-D gallery (optional): add --all-loci --gallery-dir "${FIG}/fig5d_gallery"

# 13 — recompute the funnel from frozen inputs (certifies the strip count) then verify anchors
run 13 funnel_recompute -- "${PYTHON3}" "${SCRIPTS}/funnel_recompute.py" \
      --union "${WT_CUTRUN_UNION}" --consensus "${WT_CUTRUN_CONSENSUS}" \
      --outdir "${DATA}/funnel"
run 13 anchors        -- "${PYTHON3}" "${SCRIPTS}/13_anchor_registry.py"

# 13b — HOMER motif enrichment on the CERTIFIED funnel foregrounds (104 unocc / 61 occ),
#       then render Fig 6.5 A+B (06_sy) and S6.x (06_sx) straight off the fresh SUMMARY.
export FG_UNOCC="${DATA}/funnel/survivors_vs_union.bed"    # 104 (funnel-derived)
export FG_OCC="${DATA}/funnel/occupied_vs_union.bed"       # 61  (funnel-derived)
export BG_OPEN="${WT_ATAC_UNION}"                          # open-chromatin background (ATAC union)
export GENOME="${HG19_FASTA}"
export HOMER_OUTDIR="${DATA}/homer"
export SUMMARY_OUT="${DATA}/homer/SUMMARY_bcl11a_gata.tsv"
run 13 homer_enrich   -- bash "${SCRIPTS}/homer_enrich.sh"
run_plot 13 motif_sx 06_sx_motif_specificity.py \
      --summary "${SUMMARY_OUT}" --outdir "${FIG}"
run_plot 13 motif_sy 06_sy_motif_content.py \
      --summary "${SUMMARY_OUT}" --outdir "${FIG}"

# 14 — collect plot-ready bigWigs + beds into one dir (genome tracks are manual)
run 14 tracks         -- bash "${SCRIPTS}/14_collect_tracks.sh"

log_info "pipeline complete — run dir: ${OUT}"

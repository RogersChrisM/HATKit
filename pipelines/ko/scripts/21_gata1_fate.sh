# 21_gata1_fate.sh
# Revised 2026-11-10: HATKit v1.0 — shared utils from <repo>/lib
# Fate of WT BCL11A-bound sites after chronic BCL11A loss — a 2x2 of ATAC
# direction x GATA1 direction.
#
# THE QUESTION (generalised from the original gained-only competition test)
#   Universe = WT BCL11A-bound sites (bcl11a_gata1 u bcl11a_only, 4-class scheme).
#   Each site gets an ATAC label from the step-17 sets:
#       opened  overlaps the GAINED set (ATAC up in KO)
#       lost    overlaps the LOST set   (ATAC down in KO)
#       stable  neither  <- the matched null for BOTH
#   and a GATA1 signal contrast, measured SIGNED and BOTH tails.
#
#   That yields a 2x2 of coherent and control cells:
#       opened x GATA1-gained  COMPETITION   BCL11A leaves -> opens -> GATA1 in
#       lost   x GATA1-lost    CO-EVICTION   BCL11A site closes -> GATA1 leaves
#       opened x GATA1-lost    control       opened but GATA1 left (anti-coop)
#       lost   x GATA1-gained  control       closed but GATA1 arrived (off-model)
#   The diagonal cells are the cohabitation/cooperation stories; the off-diagonal
#   cells SHOULD sit near the alpha floor if GATA1 tracks accessibility, and if
#   they do not, that is a real finding about GATA1 moving independently of it.
#
#   A single assess(atac_subset, gata1_tail) runs 4x against ONE shared null, so
#   the four cells differ only in foreground subset and tail, never in what they
#   are measured against.
#
# WHY SIGNAL, NOT PEAK CALLS
#   GATA1 peak counts are badly asymmetric between clones (KO51 96,531 vs KO56
#   24,883) and KO56 rep2 has a weak IP. Presence/absence would inherit all of
#   that. bigWig signal over fixed regions is immune to the peak-calling
#   threshold, and "no peak called" is missing evidence, not evidence of absence.
#
# THE STATISTIC (unchanged from the gained-only version, now two-tailed)
#   A CONTRAST against WT-signal-matched STABLE sites, per clone:
#   - matched empirical null: stable sites (neither opened nor lost), binned by
#     WT GATA1 signal decile. log2FC is signal-dependent and the foreground
#     subsets carry different WT signal than the background, so the null must be
#     matched on it. Matching removes that trend.
#   - TWO-SIDED empirical percentile per foreground site vs stable sites IN ITS
#     OWN DECILE. p_hi = P(stable >= observed) is the GATA1-gained tail; p_lo =
#     P(stable <= observed) is the GATA1-lost tail. alpha IS the exact per-tail
#     false-positive rate, so each cell's readout is observed / (alpha*n).
#   - PER CLONE. No mean, ever. Each clone carries a clone-specific IP-efficiency
#     offset (KO51 ~-0.24, KO56 ~-0.98 at stable sites); the matched contrast
#     removes it, which is why baseline-corrected the two clones agree.
#
#   WHY the stable null must exclude BOTH opened and lost. A site that lost
#   accessibility is not "unchanged" and cannot sit in the null the foreground is
#   compared against. The original gained-only version defined the null as
#   "not opened", which silently included lost sites. With lost now a named
#   foreground that is a correctness bug, fixed here: null = not opened AND not
#   lost.
#
#   WHY NOT FDR. With ~1,200 stable sites per decile the empirical p FLOORS at
#   ~8e-4, while BH over the foreground needs ~1e-4 -- an order of magnitude
#   below what the null can resolve, so FDR discards a real effect. The
#   percentile is already exactly calibrated; alpha is the false-positive rate.
#
#   Robustness: the contrast does not assume stable sites are a true null. If
#   GATA1 also moved at stable sites it only makes the contrast conservative.
#
# KO-only: WT is the reference. Nothing here touches miniAID.
#
# Inputs (env via pipeline.config + prior steps):
#   GAINED_SET            ${RUN_DIR}/17_gained_set/gained_set.bed   (opened flag)
#   LOST_SET              ${RUN_DIR}/17_lost_set/lost_set.bed       (lost flag;
#                         if unset/absent the lost arm is SKIPPED and this reduces
#                         to the original opened-only test, null still = stable)
#   WT_SUBCLASS_BG_DIR    OPTIONAL override for the 4-class subclass BEDs; step 17
#                         builds them in-run into <17_gained_set>/_collapsed_subclasses/
#   GATA1_{KO51,KO56}_BW_{1,2}, WT_GATA1_BW_{1,2}
#   FATE_CRITERION        alpha (fix per-tail FPR; comparable across clones) |
#                         adj_log2fc (fix effect size). Default alpha.
#   FATE_GATA1_ALPHA      per-tail matched-null percentile (default 0.10)
#   FATE_GATA1_ADJ_LFC    adj_log2fc magnitude cutoff (default 0.5), used iff
#                         FATE_CRITERION=adj_log2fc (applied |.| for both tails)
#   FATE_SIGNAL_BINS      WT-signal bins for matching (default 10)
#
# Outputs (to STEP_OUT_DIR):
#   bcl11a_sites_fate.tsv     per-site signal, per-clone log2FC/adj/p_hi/p_lo,
#                             atac_class, and per-clone gata1 call
#   clone_baseline.tsv        per-clone, per-decile stable-site offset -- READ THIS
#   fate_2x2.tsv              the 2x2: {opened,lost} x {gained,lost} obs/exp per clone
#   fate_threshold_sweep.tsv  both criteria x both tails x both subsets, measured FPR
#   bcl11a_sites.bed          the universe actually used
# =============================================================================

set -euo pipefail

source "${HATKIT_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)}/lib/shell_utils.sh"

: "${STEP_OUT_DIR:?STEP_OUT_DIR must be set (exported by the wrapper)}"
OUT="${STEP_OUT_DIR}"
mkdir -p "${OUT}"

RUN_DIR="${RUN_DIR:-.}"
GAINED_SET="${GAINED_SET:-${RUN_DIR}/17_gained_set/gained_set.bed}"
# Lost set is optional. If it is absent the lost arm is skipped and this reduces
# to the opened-only test (null still = stable = not-opened, since there is then
# no lost set to exclude). Default path mirrors the gained set's layout.
LOST_SET="${LOST_SET:-${RUN_DIR}/17_lost_set/lost_set.bed}"
ALPHA="${FATE_GATA1_ALPHA:-0.10}"
ADJ_LFC="${FATE_GATA1_ADJ_LFC:-0.5}"
CRITERION="${FATE_CRITERION:-alpha}"
if [[ "${CRITERION}" != "alpha" && "${CRITERION}" != "adj_log2fc" ]]; then
    echo "ERROR: FATE_CRITERION must be 'alpha' or 'adj_log2fc', got '${CRITERION}'" >&2
    exit 1
fi
N_BINS="${FATE_SIGNAL_BINS:-10}"
CORES="${LSF_CORES_DEFAULT:-4}"

# The NF-YA-free 4-class subclass BEDs. Only the 8-class set exists on disk;
# step 17 derives the 4-class union from it INSIDE the run, so a run is
# self-contained and cannot pick up an external artifact of a different vintage
# than the 8-class set it must agree with. WT_SUBCLASS_BG_DIR overrides.
if [[ -n "${WT_SUBCLASS_BG_DIR:-}" ]]; then
    SUB_DIR="${WT_SUBCLASS_BG_DIR}"
    SUB_SRC="WT_SUBCLASS_BG_DIR override"
else
    SUB_DIR="$(dirname "${GAINED_SET}")/_collapsed_subclasses"
    SUB_SRC="built by step 17"
fi

require_subclass_bg() {
    local why=""
    if [[ ! -e "${SUB_DIR}" ]]; then
        why="path does not exist"
    elif [[ ! -d "${SUB_DIR}" ]]; then
        why="exists but is not a directory"
    else
        local missing=() c
        for c in bcl11a_gata1 bcl11a_only gata1_only atac_only; do
            [[ -s "${SUB_DIR}/${c}.bed" ]] || missing+=("${c}.bed")
        done
        [[ "${#missing[@]}" -eq 0 ]] && return 0
        why="missing expected 4-class BED(s): ${missing[*]}"
    fi

    echo "ERROR: collapsed 4-class subclass BEDs unusable (${SUB_SRC}): ${why}" >&2
    echo "         ${SUB_DIR}" >&2
    local parent; parent="$(dirname "${SUB_DIR}")"
    if [[ -d "${SUB_DIR}" ]]; then
        echo "       contains: $(ls -1 "${SUB_DIR}" 2>/dev/null | tr '\n' ' ')" >&2
    elif [[ -d "${parent}" ]]; then
        echo "       ${parent} contains: $(ls -1 "${parent}" 2>/dev/null | tr '\n' ' ')" >&2
    fi
    echo "" >&2
    if [[ -n "${WT_SUBCLASS_BG_DIR:-}" ]]; then
        echo "       WT_SUBCLASS_BG_DIR is set in pipeline.config and is overriding the" >&2
        echo "       in-pipeline build. Either point it at a valid 4-class directory or" >&2
        echo "       UNSET it, in which case step 17 builds the collapse from" >&2
        echo "       WT_SUBCLASS_DIR into <17_gained_set>/_collapsed_subclasses." >&2
    else
        echo "       Step 17 builds these by unioning the 8-class BEDs in WT_SUBCLASS_DIR" >&2
        echo "       (bcl11a_gata1 u bcl11a_gata1_nfya, etc). Run step 17 first." >&2
        echo "       If step 17 already succeeded, it predates the collapse builder --" >&2
        echo "       reset gained_set to PENDING in pipeline_state.json and re-run it." >&2
    fi
    exit 1
}
require_subclass_bg
echo "subclass BEDs (4-class, ${SUB_SRC}): ${SUB_DIR}"

if [[ ! -s "${GAINED_SET}" ]]; then
    echo "ERROR: gained_set.bed not found or empty: ${GAINED_SET} (run step 17 first)" >&2
    exit 1
fi

# ── 1. Build the universe: WT BCL11A-bound sites ─────────────────────────────
# bedtools first, BEFORE the deeptools conda env can shadow it.
if ! command -v bedtools &>/dev/null; then
    echo "ERROR: bedtools not on PATH" >&2
    exit 1
fi
echo "bedtools: $(command -v bedtools)"

SITES="${OUT}/bcl11a_sites.bed"
if [[ -s "${SITES}" ]]; then
    echo "  CHECKPOINT: bcl11a_sites.bed exists — skipping build"
else
    TMPD="$(mktemp -d)"
    trap 'rm -rf "${TMPD}"' EXIT
    : > "${TMPD}/cat.bed"
    for cls in bcl11a_gata1 bcl11a_only; do
        f="${SUB_DIR}/${cls}.bed"
        if [[ ! -f "${f}" ]]; then
            echo "ERROR: missing ${f}" >&2
            exit 1
        fi
        n=$(wc -l < "${f}")
        echo "    ${cls}: ${n} regions"
        awk -v c="${cls}" 'BEGIN{OFS="\t"} $1!=""{print $1,$2,$3,c}' "${f}" >> "${TMPD}/cat.bed"
    done
    sort -k1,1 -k2,2n "${TMPD}/cat.bed" > "${TMPD}/sorted.bed"
    bedtools merge -i "${TMPD}/sorted.bed" -c 4 -o distinct \
        | awk 'BEGIN{OFS="\t"}{print $1,$2,$3,"bcl11a_site_"sprintf("%06d",NR),$4}' \
        > "${SITES}"
    echo "  WT BCL11A-bound universe: $(wc -l < "${SITES}") sites -> ${SITES}"
fi

# ── 2. Which sites opened / lost? (overlap with the step-17 sets) ────────────
GAINED_FLAG="${OUT}/_site_gained.txt"
sort -k1,1 -k2,2n "${GAINED_SET}" > "${OUT}/_gained.sorted.bed"
bedtools intersect -u -a "${SITES}" -b "${OUT}/_gained.sorted.bed" \
    | cut -f4 | sort -u > "${GAINED_FLAG}"
echo "  sites overlapping a KO-gained ATAC peak: $(wc -l < "${GAINED_FLAG}")"

LOST_FLAG="${OUT}/_site_lost.txt"
: > "${LOST_FLAG}"                                   # empty by default
if [[ -s "${LOST_SET}" ]]; then
    sort -k1,1 -k2,2n "${LOST_SET}" > "${OUT}/_lost.sorted.bed"
    bedtools intersect -u -a "${SITES}" -b "${OUT}/_lost.sorted.bed" \
        | cut -f4 | sort -u > "${LOST_FLAG}"
    echo "  sites overlapping a KO-lost ATAC peak:  $(wc -l < "${LOST_FLAG}")"
    # A site can in principle overlap both a gained and a lost peak (adjacent
    # peaks, opposite direction). Report the collision; the python step assigns
    # such sites to neither foreground (they are ambiguous) and logs the count.
    _both=$(comm -12 <(sort "${GAINED_FLAG}") <(sort "${LOST_FLAG}") | wc -l)
    echo "  sites overlapping BOTH gained and lost:  ${_both} (assigned to neither foreground)"
else
    echo "  LOST_SET absent (${LOST_SET}) — lost arm SKIPPED, opened-only test"
fi

# ── 3. GATA1 signal at those sites ───────────────────────────────────────────
# Resolve a WORKING python3 BEFORE deeptools loads. `module load deeptools`
# pulls in conda3 and activates the deeptools env, and the explicit
# DEEPTOOLS_BIN prepend below does the same thing on its own: that directory
# carries its own python3 -- one with numpy (deeptools needs it) and WITHOUT
# pandas. Every bare `python3` after this point resolves to it. That is exactly
# how this step died: heredoc line 2 `import numpy` passed, line 3
# `import pandas` raised ModuleNotFoundError.
PY="${PYTHON_BIN:-$(command -v python3 || true)}"
if [[ -z "${PY}" ]] || ! "${PY}" -c 'import numpy, pandas' > /dev/null 2>&1; then
    echo "ERROR: no python3 with pandas+numpy available (resolved: ${PY:-none})." >&2
    echo "       The wrapper exports PYTHON_BIN; for a standalone run do" >&2
    echo "       'module load python/3.9.9' before invoking this script." >&2
    exit 1
fi
echo "python3: ${PY}"

module load deeptools/3.5.6 2>&1 || true
export PATH="${DEEPTOOLS_BIN:?DEEPTOOLS_BIN must be set (pipeline.config)}:${PATH}"
if ! command -v multiBigwigSummary &>/dev/null; then
    echo "ERROR: multiBigwigSummary not found at ${DEEPTOOLS_BIN}" >&2
    exit 1
fi

SIG="${OUT}/gata1_signal_at_bcl11a_sites.tab"
if [[ -s "${SIG}" ]]; then
    echo "  CHECKPOINT: GATA1 signal matrix exists — skipping"
else
    echo "[$(date '+%H:%M:%S')] GATA1 signal at $(wc -l < "${SITES}") BCL11A sites..."
    multiBigwigSummary BED-file \
        --BED          "${SITES}" \
        --bwfiles      "${GATA1_KO51_BW_1}" "${GATA1_KO51_BW_2}" \
                       "${GATA1_KO56_BW_1}" "${GATA1_KO56_BW_2}" \
                       "${WT_GATA1_BW_1}"   "${WT_GATA1_BW_2}" \
        --outFileName  "${OUT}/gata1_signal_at_bcl11a_sites.npz" \
        --outRawCounts "${SIG}.tmp" \
        --numberOfProcessors "${CORES}" \
        --verbose
    [[ -s "${SIG}.tmp" ]] || { echo "ERROR: multiBigwigSummary wrote no rows" >&2; exit 1; }
    mv -f "${SIG}.tmp" "${SIG}"      # atomic: a killed job must not checkpoint
fi

# ── 4. Classify fate: per clone, against a WT-signal-matched empirical null ──
export SITES SIG GAINED_FLAG LOST_FLAG OUT ALPHA ADJ_LFC CRITERION N_BINS
"${PY}" << 'PYEOF'
import os
import numpy as np
import pandas as pd

sites_p = os.environ["SITES"]
sig_p   = os.environ["SIG"]
gain_p  = os.environ["GAINED_FLAG"]
out     = os.environ["OUT"]
alpha     = float(os.environ["ALPHA"])
adj_lfc   = float(os.environ["ADJ_LFC"])
criterion = os.environ["CRITERION"]
n_bins  = int(os.environ["N_BINS"])
CLONES  = ["ko51", "ko56"]

sites = pd.read_csv(sites_p, sep="\t", header=None,
                    names=["chrom", "start", "end", "siteID", "wt_subclass"])

# deepTools header starts with '#' and quotes each name -- do NOT use comment='#'
sig = pd.read_csv(sig_p, sep="\t")
sig.columns = [c.strip().lstrip("#").strip().strip("'") for c in sig.columns]
vals = sig.iloc[:, 3:].copy()
vals.columns = ["ko51_1", "ko51_2", "ko56_1", "ko56_2", "wt_1", "wt_2"]
coords = sig.iloc[:, :3].copy()
coords.columns = ["chrom", "start", "end"]
sig = pd.concat([coords, vals], axis=1)

# multiBigwigSummary does NOT preserve BED row order -- join on coordinates.
sites["start"] = sites["start"].astype(int); sites["end"] = sites["end"].astype(int)
sig["start"] = sig["start"].astype(int);     sig["end"] = sig["end"].astype(int)
df = sites.merge(sig, on=["chrom", "start", "end"], how="left")
n_miss = df["wt_1"].isna().sum()
if n_miss:
    print(f"  WARNING: {n_miss} sites had no signal returned; dropping")
    df = df.dropna(subset=["wt_1"])

gained = set(open(gain_p).read().split())
lost_p = os.environ["LOST_FLAG"]
lost = set(open(lost_p).read().split()) if os.path.getsize(lost_p) else set()
have_lost = len(lost) > 0

# atac_class per site: opened / lost / stable, with ambiguous (both) removed from
# either foreground. stable is the matched null and MUST exclude both foregrounds.
both_ids = gained & lost
if both_ids:
    print(f"  {len(both_ids)} site(s) overlap BOTH gained and lost peaks — "
          f"assigned atac_class='ambiguous', excluded from foreground and null")
df["atac_gained"] = df["siteID"].isin(gained - lost).astype(int)
df["atac_lost"]   = df["siteID"].isin(lost - gained).astype(int)
df["atac_ambiguous"] = df["siteID"].isin(both_ids).astype(int)
df["atac_class"] = np.select(
    [df["atac_gained"] == 1, df["atac_lost"] == 1, df["atac_ambiguous"] == 1],
    ["opened", "lost", "ambiguous"], default="stable")

df["gata1_wt"]   = df[["wt_1", "wt_2"]].mean(axis=1)
df["gata1_ko51"] = df[["ko51_1", "ko51_2"]].mean(axis=1)
df["gata1_ko56"] = df[["ko56_1", "ko56_2"]].mean(axis=1)

# ── No pseudocount (see header). Drop zero-signal sites, loudly.
n_all = len(df)
ok = (df["gata1_wt"] > 0) & (df["gata1_ko51"] > 0) & (df["gata1_ko56"] > 0)
n_drop = int((~ok).sum())
if n_drop:
    pct = n_drop / n_all * 100
    print(f"  {n_drop} site(s) ({pct:.1f}%) have zero signal in >=1 condition — dropped "
          f"(log2FC undefined; no pseudocount is applied)")
    if pct > 5:
        print(f"  WARNING: {pct:.1f}% of the universe dropped for zero signal.")
df = df[ok].copy()

for c in CLONES:
    df[f"gata1_log2fc_{c}"] = np.log2(df[f"gata1_{c}"]) - np.log2(df["gata1_wt"])

# ── WT-signal matching ───────────────────────────────────────────────────────
df["wt_bin"] = pd.qcut(df["gata1_wt"], n_bins, labels=False, duplicates="drop")
n_eff = df["wt_bin"].nunique()
if n_eff < n_bins:
    print(f"  NOTE: {n_eff} signal bins after dropping duplicate edges (asked for {n_bins})")

# ── The three groups. STABLE is the null for BOTH foregrounds. ────────────────
is_stable = df["atac_class"] == "stable"
is_opened = df["atac_class"] == "opened"
is_lost   = df["atac_class"] == "lost"
n_stable = int(is_stable.sum())

print(f"\nWT BCL11A-bound sites: {len(df)}")
print(f"  opened (ATAC gained): {int(is_opened.sum())} ({is_opened.mean()*100:.1f}%)")
if have_lost:
    print(f"  lost   (ATAC down)  : {int(is_lost.sum())} ({is_lost.mean()*100:.1f}%)")
print(f"  stable (the null)   : {n_stable} ({is_stable.mean()*100:.1f}%)")
if int(df['atac_ambiguous'].sum()):
    print(f"  ambiguous (both)    : {int(df['atac_ambiguous'].sum())} (excluded)")

thin = df.loc[is_stable].groupby("wt_bin").size()
if (thin < 50).any():
    for b in thin[thin < 50].index:
        print(f"  WARNING: signal bin {b} has only {thin[b]} STABLE sites — empirical p "
              f"is coarse there (min attainable p = {1/(thin[b]+1):.3f})")

# ── Per clone: adj log2FC + TWO-SIDED empirical p vs the matched STABLE null ──
# p_hi = P(stable >= observed)  -> GATA1-gained tail (upper)
# p_lo = P(stable <= observed)  -> GATA1-lost   tail (lower)
# Both computed for EVERY site so any foreground can be tested against either tail.
baseline_rows = []
for c in CLONES:
    col = f"gata1_log2fc_{c}"
    adj  = np.full(len(df), np.nan)
    p_hi = np.full(len(df), np.nan)
    p_lo = np.full(len(df), np.nan)

    for b, g in df.groupby("wt_bin"):
        st_vals = np.sort(g.loc[g["atac_class"] == "stable", col].values)
        if len(st_vals) == 0:
            continue
        base = float(np.median(st_vals))
        idx = df.index.get_indexer(g.index)
        adj[idx] = g[col].values - base
        n = len(st_vals)
        # upper tail: how many stable >= observed
        pos_hi = np.searchsorted(st_vals, g[col].values, side="left")
        p_hi[idx] = (1 + (n - pos_hi)) / (1 + n)
        # lower tail: how many stable <= observed
        pos_lo = np.searchsorted(st_vals, g[col].values, side="right")
        p_lo[idx] = (1 + pos_lo) / (1 + n)
        baseline_rows.append({
            "clone": c, "wt_bin": int(b), "n_stable": n,
            "n_opened": int((g["atac_class"] == "opened").sum()),
            "n_lost":   int((g["atac_class"] == "lost").sum()),
            "wt_signal_median": round(float(g["gata1_wt"].median()), 3),
            "stable_median_log2fc": round(base, 4),
            "opened_median_log2fc": round(float(g.loc[g["atac_class"] == "opened", col].median()), 4)
                if (g["atac_class"] == "opened").any() else np.nan,
            "lost_median_log2fc": round(float(g.loc[g["atac_class"] == "lost", col].median()), 4)
                if (g["atac_class"] == "lost").any() else np.nan,
        })

    df[f"gata1_log2fc_adj_{c}"] = adj
    df[f"gata1_p_hi_{c}"] = p_hi
    df[f"gata1_p_lo_{c}"] = p_lo

    # Per-clone GATA1 call: signed, by whichever tail the criterion selects.
    if criterion == "alpha":
        up = df[f"gata1_p_hi_{c}"] <= alpha
        dn = df[f"gata1_p_lo_{c}"] <= alpha
    else:
        up = df[f"gata1_log2fc_adj_{c}"] >  adj_lfc
        dn = df[f"gata1_log2fc_adj_{c}"] < -adj_lfc
    df[f"gata1_call_{c}"] = np.select([up, dn], ["gained", "lost"], default="unchanged")

base_df = pd.DataFrame(baseline_rows)
base_df.to_csv(os.path.join(out, "clone_baseline.tsv"), sep="\t", index=False)

# The clone-specific offset, made explicit at stable sites.
print("\nPer-clone baseline offset (median log2FC at STABLE sites):")
for c in CLONES:
    st = df.loc[is_stable, f"gata1_log2fc_{c}"].median()
    op = df.loc[is_opened, f"gata1_log2fc_{c}"].median()
    line = f"  {c.upper()}: stable {st:+.3f} | opened {op:+.3f} ({op-st:+.3f})"
    if have_lost:
        lo = df.loc[is_lost, f"gata1_log2fc_{c}"].median()
        line += f" | lost {lo:+.3f} ({lo-st:+.3f})"
    print(line)

# ── The 2x2: {opened, lost} foreground x {gained, lost} GATA1 tail ───────────
# alpha is the exact per-tail FPR, so every cell's readout is obs / (alpha*n_fg).
# Measured FPR per tail is recomputed from the stable sites so the table cannot
# silently disagree with its own null.
def tail_pass(c, tail, cut, crit):
    if crit == "alpha":
        return (df[f"gata1_p_hi_{c}"] <= cut) if tail == "gained" \
            else (df[f"gata1_p_lo_{c}"] <= cut)
    else:
        return (df[f"gata1_log2fc_adj_{c}"] > cut) if tail == "gained" \
            else (df[f"gata1_log2fc_adj_{c}"] < -cut)

subsets = [("opened", is_opened)] + ([("lost", is_lost)] if have_lost else [])
cell_rows = []
for fg_name, fg_mask in subsets:
    n_fg = int(fg_mask.sum())
    for tail in ("gained", "lost"):
        cut = alpha if criterion == "alpha" else adj_lfc
        row = {"atac": fg_name, "gata1_tail": tail, "n_foreground": n_fg}
        passes = {}
        for c in CLONES:
            pas = tail_pass(c, tail, cut, criterion)
            passes[c] = pas
            fpr = float((pas & is_stable).sum()) / n_stable if n_stable else np.nan
            obs = int((pas & fg_mask).sum())
            exp = fpr * n_fg
            row[f"{c}_n"] = obs
            row[f"{c}_fpr"] = round(fpr, 4)
            row[f"{c}_ratio"] = round(obs / exp, 2) if exp > 0 else np.nan
        both = int((passes["ko51"] & passes["ko56"] & fg_mask).sum())
        e_both = row["ko51_fpr"] * row["ko56_fpr"] * n_fg
        row["both_n"] = both
        row["both_ratio"] = round(both / e_both, 1) if e_both > 0 else np.nan
        # tag the coherent diagonal
        row["cell"] = ("COMPETITION" if (fg_name, tail) == ("opened", "gained")
                       else "CO-EVICTION" if (fg_name, tail) == ("lost", "lost")
                       else "control")
        cell_rows.append(row)
cell_df = pd.DataFrame(cell_rows)
cell_df.to_csv(os.path.join(out, "fate_2x2.tsv"), sep="\t", index=False)

# per-site table
df["gata1_concordant"] = (df["gata1_call_ko51"] == df["gata1_call_ko56"]).astype(int)
cols = (["chrom", "start", "end", "siteID", "wt_subclass", "atac_class",
         "wt_bin", "gata1_wt", "gata1_ko51", "gata1_ko56"]
        + [f"gata1_log2fc_{c}" for c in CLONES]
        + [f"gata1_log2fc_adj_{c}" for c in CLONES]
        + [f"gata1_p_hi_{c}" for c in CLONES]
        + [f"gata1_p_lo_{c}" for c in CLONES]
        + [f"gata1_call_{c}" for c in CLONES] + ["gata1_concordant"])
df[cols].to_csv(os.path.join(out, "bcl11a_sites_fate.tsv"), sep="\t", index=False)

# ── Threshold sweep: both criteria x both tails x both subsets, measured FPR ──
sweep_rows = []
for crit, cuts in [("alpha", [0.01, 0.02, 0.05, 0.10, 0.20, 0.25, 0.50]),
                   ("adj_log2fc", [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0])]:
    for fg_name, fg_mask in subsets:
        n_fg = int(fg_mask.sum())
        for tail in ("gained", "lost"):
            for cut in cuts:
                r = {"criterion": crit, "atac": fg_name, "gata1_tail": tail,
                     "cutoff": cut, "n_foreground": n_fg}
                passes = {}
                for c in CLONES:
                    pas = tail_pass(c, tail, cut, crit)
                    passes[c] = pas
                    fpr = float((pas & is_stable).sum()) / n_stable if n_stable else np.nan
                    obs = int((pas & fg_mask).sum())
                    exp = fpr * n_fg
                    r[f"{c}_n"] = obs
                    r[f"{c}_fpr"] = round(fpr, 4)
                    r[f"{c}_ratio"] = round(obs / exp, 2) if exp > 0 else np.nan
                both = int((passes["ko51"] & passes["ko56"] & fg_mask).sum())
                e_both = r["ko51_fpr"] * r["ko56_fpr"] * n_fg
                r["both_n"] = both
                r["both_ratio"] = round(both / e_both, 1) if e_both > 0 else np.nan
                sweep_rows.append(r)
pd.DataFrame(sweep_rows).to_csv(
    os.path.join(out, "fate_threshold_sweep.tsv"), sep="\t", index=False)

# ── Report ───────────────────────────────────────────────────────────────────
print("\nPOPULATION CONTRAST (matched-adjusted median log2FC vs stable):")
for fg_name, fg_mask in subsets:
    for c in CLONES:
        a = f"gata1_log2fc_adj_{c}"
        med = df.loc[fg_mask, a].median()
        pos = (df.loc[fg_mask, a] > 0).mean() * 100
        print(f"  {fg_name:<7} {c.upper()}: matched median {med:+.3f} | {pos:.1f}% above stable median")
for fg_name, fg_mask in subsets:
    a51 = df.loc[fg_mask, "gata1_log2fc_adj_ko51"]
    a56 = df.loc[fg_mask, "gata1_log2fc_adj_ko56"]
    print(f"  {fg_name:<7} per-site clone r = {a51.corr(a56):+.3f}")

hl = f"alpha<={alpha} per tail" if criterion == "alpha" \
     else f"|adj_log2fc|>{adj_lfc}"
print(f"\nThe 2x2 by FATE_CRITERION={criterion} ({hl}) — read *_ratio (obs / fpr*n):")
_disp = cell_df[["cell", "atac", "gata1_tail", "n_foreground",
                 "ko51_n", "ko51_ratio", "ko56_n", "ko56_ratio",
                 "both_n", "both_ratio"]]
print(_disp.to_string(index=False))
print("\n  Diagonal (COMPETITION, CO-EVICTION) = the coherent stories.")
print("  Off-diagonal controls should sit near ratio 1 if GATA1 tracks accessibility.")
for f in ["bcl11a_sites_fate.tsv", "clone_baseline.tsv", "fate_2x2.tsv",
          "fate_threshold_sweep.tsv"]:
    print(f"Saved: {out}/{f}")
PYEOF

rm -f "${OUT}/_gained.sorted.bed" "${OUT}/_lost.sorted.bed" "${GAINED_FLAG}" "${LOST_FLAG}"
echo ""
echo "21_gata1_fate complete. Outputs in ${OUT}"
echo "  fate_2x2.tsv is the headline: {opened,lost} x {GATA1 gained,lost}, obs/exp per clone."
echo "  Diagonal cells (COMPETITION, CO-EVICTION) are the coherent biology; off-diagonal"
echo "  cells are specificity controls that should sit near ratio 1 if GATA1 follows ATAC."
echo "  clone_baseline.tsv shows the per-clone IP-efficiency offset the contrast removes."

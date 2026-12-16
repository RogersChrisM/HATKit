#!/usr/bin/env python3
"""
03_replicate_qc.py
Replicate correlation heatmaps and PCA.

PRIMARY   : genome-wide bins (step 15) — universe-free.
SUPPLEMENT: union peak universe (step 02) — "concordance at peaks".

Why bins are primary
--------------------
Any peak-set universe is confounded whenever peak-set sizes differ between
groups: the group contributing most of the universe is scored at its own peaks
while the others are scored largely at background, which depresses their
apparent replicate concordance. With GATA1 (KO51 96k vs KO56 25k) a union
universe does NOT fix this, because KO51's peaks ARE ~92% of the union.
Genome-wide bins have no universe to bias: every sample is measured over the
identical, blacklist-filtered bin set. This is the standard deepTools
replicate-QC design.

The peak-based panel is retained as a supplement. It answers a different
question ("do replicates agree where peaks were called?") and is legitimate as
long as it is read with the coverage asymmetry in mind — it is NOT a clean
measure of replicate quality when peak-set sizes differ.

Both Spearman and Pearson are always written to disk for both panels.

Inputs:
    <RUN_DIR>/15_bin_signal/<assay>_bins_<QC_BIN_KB>kb.tab   (primary)
    <RUN_DIR>/02_signal_at_peaks/<assay>_signal_matrix.tab   (supplement)

NF-YA-inclusive output is written to <STEP_OUT_DIR>/nfya/; ATAC and GATA1
(NF-YA-exclusive) stay in the step dir.

Outputs (to STEP_OUT_DIR):
    <assay>_replicate_correlation.pdf/.png          primary (bins)
    <assay>_replicate_pca.pdf/.png                  primary (bins)
    <assay>_correlation_{spearman,pearson}.tsv      primary (bins)
    <assay>_correlation_matrix.tsv                  primary, plotted metric
    <assay>_supp_peaks_replicate_correlation.pdf/.png
    <assay>_supp_peaks_replicate_pca.pdf/.png
    <assay>_supp_peaks_correlation_{spearman,pearson}.tsv
    replicate_qc_structure_audit.tsv                within- vs between-group check
"""

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# ── Paths ─────────────────────────────────────────────────────────────────────
RUN_DIR    = os.environ.get("RUN_DIR", ".")
OUT        = os.environ.get("STEP_OUT_DIR", os.path.join(RUN_DIR, "03_replicate_qc"))
BINS_STEP  = os.environ.get("BINS_STEP_DIR",  os.path.join(RUN_DIR, "15_bin_signal"))
PEAKS_STEP = os.environ.get("PEAKS_STEP_DIR", os.path.join(RUN_DIR, "02_signal_at_peaks"))
os.makedirs(OUT, exist_ok=True)

# ── Config ────────────────────────────────────────────────────────────────────
CORR_METHOD = os.environ.get("CORR_METHOD", "spearman").strip().lower()
if CORR_METHOD not in ("spearman", "pearson"):
    raise ValueError(f"CORR_METHOD must be 'spearman' or 'pearson', got {CORR_METHOD!r}")
CORR_VMIN = os.environ.get("CORR_VMIN", "").strip()   # blank = auto (never clips)
QC_BIN_KB = os.environ.get("QC_BIN_KB", "5").strip()  # which step-15 bin size to use
# Genome-wide bins are mostly background; bins with no signal in ANY sample carry
# no information and, as a mass of near-identical points, inflate Pearson.
DROP_EMPTY_BINS = os.environ.get("DROP_EMPTY_BINS", "true").strip().lower() == "true"

# NF-YA-INCLUSIVE output -> <step_dir>/nfya/ ; NF-YA-EXCLUSIVE stays in the
# step dir. Keeps the primary BCL11A x GATA1 deliverable unambiguous while the
# NF-YA view remains fully available.
NFYA_ASSAYS = {"nfya"}


def out_dir_for(assay):
    if assay in NFYA_ASSAYS:
        d = os.path.join(OUT, "nfya")
        os.makedirs(d, exist_ok=True)
        return d
    return OUT


def in_path_for(step_dir, assay, filename):
    """
    Locate an upstream input. Steps 02 and 15 write NF-YA-inclusive output to
    <step>/nfya/, mirroring this step. Fall back to the flat legacy location so
    a run dir produced before that change still resolves -- otherwise the file
    would simply not be found and the panel would be SKIPped silently, which is
    easy to miss in a log.
    """
    if assay in NFYA_ASSAYS:
        nested = os.path.join(step_dir, "nfya", filename)
        if os.path.exists(nested):
            return nested
        legacy = os.path.join(step_dir, filename)
        if os.path.exists(legacy):
            print(f"    NOTE: reading {assay} from legacy flat path "
                  f"({os.path.basename(step_dir)}/{filename}); "
                  f"rerun steps 02/15 to move it under nfya/")
            return legacy
        return nested          # report the expected (nested) path when missing
    return os.path.join(step_dir, filename)


SAMPLE_LABELS = ["KO51 rep1", "KO51 rep2", "KO56 rep1", "KO56 rep2", "WT rep1", "WT rep2"]
GROUP_COLORS  = {"KO51": "#d64e12", "KO56": "#e8a020", "WT": "#2c2c2c"}
ASSAY_TITLES  = {"atac": "ATAC-seq", "gata1": "GATA1 ChIP", "nfya": "NF-YA ChIP"}
GROUP_PAIRS   = {"KO51": (0, 1), "KO56": (2, 3), "WT": (4, 5)}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 7, "axes.linewidth": 0.6,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


# ── Load ──────────────────────────────────────────────────────────────────────
def load_matrix(path, drop_empty):
    """
    Load a deepTools multiBigwigSummary .tab (bins or BED-file mode).
    Header starts with '#' and quotes each name — do NOT use comment='#',
    which would eat the header and consume the first data row as column names.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    df = pd.read_csv(path, sep="\t")
    df.columns = [c.strip().lstrip("#").strip().strip("'") for c in df.columns]
    sample_cols = df.columns[3:]          # chr/start/end then samples
    mat = df[sample_cols].copy()
    mat = mat.dropna()
    n_before = len(mat)
    if drop_empty:
        mat = mat[(mat > 0).any(axis=1)]
    mat = np.log2(mat + 1)
    return mat, list(sample_cols), n_before, len(mat)


# ── Correlation ───────────────────────────────────────────────────────────────
def correlations(mat, labels, assay, prefix, out_dir):
    out = {}
    for method in ("spearman", "pearson"):
        cdf = mat.corr(method=method)
        cdf.index, cdf.columns = labels, labels
        cdf.to_csv(os.path.join(out_dir, f"{assay}{prefix}_correlation_{method}.tsv"), sep="\t")
        out[method] = cdf
    return out


def plot_correlation(corr_df, assay, panel, prefix, out_dir):
    n = corr_df.shape[0]
    off = corr_df.values[~np.eye(n, dtype=bool)]
    vmin = float(CORR_VMIN) if CORR_VMIN else min(0.8, np.floor(off.min() * 20) / 20)
    label = "Spearman \u03c1" if CORR_METHOD == "spearman" else "Pearson r"

    fig, ax = plt.subplots(figsize=(3.2, 2.8))
    sns.heatmap(corr_df, ax=ax, vmin=vmin, vmax=1.0, cmap="YlOrRd",
                annot=True, fmt=".3f", annot_kws={"size": 5},
                linewidths=0.3, linecolor="white",
                cbar_kws={"shrink": 0.7, "label": label})
    ax.set_xticklabels(corr_df.columns, fontsize=5.5, rotation=45, ha="right")
    ax.set_yticklabels(corr_df.index, fontsize=5.5, rotation=0)
    ax.set_title(f"{ASSAY_TITLES.get(assay, assay)}\n{panel} ({CORR_METHOD})",
                 fontsize=8, pad=4)
    fig.tight_layout()
    p = os.path.join(out_dir, f"{assay}{prefix}_replicate_correlation.pdf")
    fig.savefig(p, format="pdf", bbox_inches="tight")
    fig.savefig(p.replace(".pdf", ".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"    min off-diagonal = {off.min():.3f}  (colour vmin = {vmin:.2f})")
    print(f"    Saved: {os.path.basename(p)}")


def plot_pca(mat, labels, assay, panel, prefix, out_dir):
    X = StandardScaler().fit_transform(mat.T.values)
    pca = PCA(n_components=2)
    coords = pca.fit_transform(X)
    var = pca.explained_variance_ratio_ * 100

    def grp(l):
        return "KO51" if "KO51" in l else ("KO56" if "KO56" in l else "WT")

    fig, ax = plt.subplots(figsize=(2.8, 2.4))
    for lbl, (x, y) in zip(labels, coords):
        c = GROUP_COLORS[grp(lbl)]
        ax.scatter(x, y, color=c, s=40, edgecolors="white", linewidths=0.5, zorder=3)
        ax.text(x, y, f"  {lbl}", fontsize=4.5, color=c, va="center")
    ax.axhline(0, color="lightgrey", linewidth=0.4, zorder=0)
    ax.axvline(0, color="lightgrey", linewidth=0.4, zorder=0)
    ax.set_xlabel(f"PC1 ({var[0]:.1f}%)", fontsize=7)
    ax.set_ylabel(f"PC2 ({var[1]:.1f}%)", fontsize=7)
    ax.set_title(f"{ASSAY_TITLES.get(assay, assay)}\n{panel} PCA", fontsize=8, pad=4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=6)
    ax.legend(handles=[mpatches.Patch(color=c, label=g) for g, c in GROUP_COLORS.items()],
              fontsize=6, frameon=False)
    fig.tight_layout()
    p = os.path.join(out_dir, f"{assay}{prefix}_replicate_pca.pdf")
    fig.savefig(p, format="pdf", bbox_inches="tight")
    fig.savefig(p.replace(".pdf", ".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"    Saved: {os.path.basename(p)}")


def audit_structure(corr_df, assay, panel):
    """
    Does a replicate pair correlate better with itself than with other samples?

    PRIMARY statistic is within vs the MEAN of the 8 out-group correlations
    (2 reps x 4 out-group samples). Comparing against the MAX is biased: a max
    over 8 draws beats a single draw ~89% of the time even under a null where
    every sample is exchangeable (median null margin ~ -0.03), so a max-based
    flag fires on noise. Mean is the fair comparison.

    n_out_exceeding (0-8) is the interpretable companion: how many out-group
    pairings beat the replicate pair. Expect ~4 under a null, 0 for a clean
    replicate pair, 8 when replicates genuinely disagree.

    best_out_group / margin_vs_best are retained as the STRICT view, but should
    not be read as a test on their own.
    """
    m = corr_df.values
    rows = []
    for g, (i, j) in GROUP_PAIRS.items():
        if max(i, j) >= m.shape[0]:
            continue
        within = float(m[i, j])
        out_idx = [k for k in range(m.shape[0]) if k not in (i, j)]
        out_vals = [float(m[i, k]) for k in out_idx] + [float(m[j, k]) for k in out_idx]
        mean_out = float(np.mean(out_vals))
        best_out = float(np.max(out_vals))
        n_exceed = int(sum(v > within for v in out_vals))
        viol = bool(mean_out > within)
        rows.append({"assay": assay, "panel": panel, "group": g,
                     "within": round(within, 4),
                     "mean_out_group": round(mean_out, 4),
                     "margin_vs_mean": round(within - mean_out, 4),
                     "n_out_exceeding": n_exceed,
                     "n_out_total": len(out_vals),
                     "best_out_group": round(best_out, 4),
                     "margin_vs_best": round(within - best_out, 4),
                     "structure_violation": viol})
        if viol:
            print(f"    WARNING: {g} within={within:.3f} < mean out-group={mean_out:.3f}"
                  f"  ({n_exceed}/{len(out_vals)} out-group pairs beat the replicate pair)"
                  f"  <-- replicate structure violation")
    return rows


# ── Main ──────────────────────────────────────────────────────────────────────
PANELS = [
    ("bins", "", f"Replicate correlation (genome-wide {QC_BIN_KB}kb bins)",
     lambda a: in_path_for(BINS_STEP, a, f"{a}_bins_{QC_BIN_KB}kb.tab"), True),
    ("peaks", "_supp_peaks", "Concordance at peaks (SUPPLEMENT)",
     lambda a: in_path_for(PEAKS_STEP, a, f"{a}_signal_matrix.tab"), False),
]

audit_rows = []
for assay in ["atac", "gata1", "nfya"]:
    print(f"\n=== {ASSAY_TITLES.get(assay, assay)} ===")
    for kind, prefix, panel_title, path_fn, is_bins in PANELS:
        path = path_fn(assay)
        print(f"  [{kind}] {os.path.basename(path)}")
        try:
            mat, raw, n0, n1 = load_matrix(path, is_bins and DROP_EMPTY_BINS)
        except FileNotFoundError:
            print(f"    SKIP: not found (run {'step 15' if kind == 'bins' else 'step 02'} first)")
            continue

        labels = SAMPLE_LABELS if len(SAMPLE_LABELS) == mat.shape[1] else raw
        if labels is raw:
            print(f"    WARNING: expected {len(SAMPLE_LABELS)} samples, got {mat.shape[1]}"
                  f" — using raw column names")
        if is_bins and DROP_EMPTY_BINS:
            print(f"    regions: {n1:,} (dropped {n0 - n1:,} empty of {n0:,})"
                  f"  |  samples: {mat.shape[1]}")
        else:
            print(f"    regions: {n1:,}  |  samples: {mat.shape[1]}")

        a_out = out_dir_for(assay)
        corr = correlations(mat, labels, assay, prefix, a_out)
        cdf = corr[CORR_METHOD]
        if kind == "bins":   # historical filename tracks the primary panel
            cdf.to_csv(os.path.join(a_out, f"{assay}_correlation_matrix.tsv"), sep="\t")
        plot_correlation(cdf, assay, panel_title, prefix, a_out)
        plot_pca(mat, labels, assay, panel_title.split(" (")[0], prefix, a_out)
        audit_rows.extend(audit_structure(cdf, assay, kind))

if audit_rows:
    adf = pd.DataFrame(audit_rows)
    main_adf = adf[~adf["assay"].isin(NFYA_ASSAYS)]
    nfya_adf = adf[adf["assay"].isin(NFYA_ASSAYS)]

    main_adf.to_csv(os.path.join(OUT, "replicate_qc_structure_audit.tsv"),
                    sep="\t", index=False)
    print("\n=== Structure audit — PRIMARY (BCL11A x GATA1) ===")
    print(main_adf.to_string(index=False))
    n_viol = int(main_adf["structure_violation"].sum())
    print(f"\n  {n_viol} structure violation(s) across {len(main_adf)} group-panel checks")

    if not nfya_adf.empty:
        nd = os.path.join(OUT, "nfya")
        os.makedirs(nd, exist_ok=True)
        nfya_adf.to_csv(os.path.join(nd, "replicate_qc_structure_audit_nfya.tsv"),
                        sep="\t", index=False)
        print("\n=== Structure audit — NF-YA (supplement) [nfya/] ===")
        print(nfya_adf.to_string(index=False))
        nv = int(nfya_adf["structure_violation"].sum())
        print(f"\n  {nv} structure violation(s) across {len(nfya_adf)} group-panel checks")

print(f"\n03_replicate_qc complete. Outputs in {OUT}")

#!/usr/bin/env python3
"""
threshold_sweep.py  —  post-hoc robustness check for the Descartes dual
threshold (CPM>=1 AND count>=5).

Reviewer objection: the cutoffs are ad hoc. This answers it by re-deriving the
per-cell-type accessible-peak calls across a grid of (cpm_cutoff, min_count)
and showing the calls are stable, not knife-edge on the chosen values.

It is entirely OUT OF BAND: it reads the pre-threshold CPM matrices the
pseudobulk already wrote and reconstructs raw counts from CPM and library size
(count = CPM/1e6 * lib_size). It does NOT re-run the pseudobulk, does not touch
a live pipeline run, and needs no liftOver.

Inputs:
  --cpm-dir     work/descartes/cpm_matrices  (<tissue>_pseudobulk_CPM.tsv.gz)
  --summary     work/descartes/logs/extraction_summary.tsv  (has lib_size)
  --cpm-grid    default 0.5,1,2
  --count-grid  default 3,5,10
Output (--outdir):
  sweep_present_counts.tsv   n_present per (tissue,cell_type) x grid point
  sweep_stability.tsv        per cell type: n at default, min/max across grid,
                             max fold-change vs default -> the robustness number
  sweep_heatmap.png/.svg     log2(n_present / n_present@default) across the grid

NOTE: this sweeps the accessibility CALLS. A sweep of the *headline cryptic
overlap* would additionally re-lift each grid point's beds to hg19 and
re-intersect the cryptic set; that is a heavier follow-up (kept separate).
"""
import argparse
import glob
import gzip
import os

import numpy as np
import pandas as pd


def parse_grid(s):
    return [float(x) for x in s.split(",")]


def load_cpm(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return pd.read_csv(fh, sep="\t")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cpm-dir", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--cpm-grid", default="0.5,1,2")
    ap.add_argument("--count-grid", default="3,5,10")
    ap.add_argument("--def-cpm", type=float, default=1.0)
    ap.add_argument("--def-count", type=int, default=5)
    ap.add_argument("--outdir", default="sensitivity_out")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    cpm_grid = parse_grid(a.cpm_grid)
    count_grid = [int(x) for x in a.count_grid.split(",")]

    summ = pd.read_csv(a.summary, sep="\t")
    # lib_size per (tissue, cell_type)
    libs = {(r.tissue, r.cell_type): float(r.lib_size) for r in summ.itertuples()}

    files = sorted(glob.glob(os.path.join(a.cpm_dir, "*_pseudobulk_CPM.tsv.gz")))
    if not files:
        raise SystemExit(f"no CPM matrices in {a.cpm_dir}")

    rows = []          # long: tissue, cell_type, cpm, count, n_present
    for f in files:
        tissue = os.path.basename(f).replace("_pseudobulk_CPM.tsv.gz", "")
        df = load_cpm(f)
        cts = [c for c in df.columns if c != "peak"]
        for ct in cts:
            lib = libs.get((tissue, ct))
            if not lib or lib <= 0:
                continue
            cpm = df[ct].to_numpy()
            counts = cpm / 1e6 * lib          # reconstruct raw pseudobulk counts
            for cc in cpm_grid:
                for mc in count_grid:
                    n = int(np.sum((cpm >= cc) & (counts >= mc)))
                    rows.append((tissue, ct, cc, mc, n))

    long = pd.DataFrame(rows, columns=["tissue", "cell_type", "cpm", "count", "n_present"])
    long.to_csv(os.path.join(a.outdir, "sweep_present_counts.tsv"), sep="\t", index=False)

    # stability per cell type relative to the default (cpm,count)
    stab = []
    for (t, ct), g in long.groupby(["tissue", "cell_type"]):
        d = g[(g.cpm == a.def_cpm) & (g["count"] == a.def_count)]
        n_def = int(d.n_present.iloc[0]) if len(d) else np.nan
        nmin, nmax = int(g.n_present.min()), int(g.n_present.max())
        fold = (nmax / n_def) if n_def else np.nan
        fold_lo = (nmin / n_def) if n_def else np.nan
        stab.append((t, ct, n_def, nmin, nmax, fold_lo, fold))
    stab = pd.DataFrame(stab, columns=["tissue", "cell_type", "n_default",
                                       "n_min", "n_max", "fold_min", "fold_max"])
    stab = stab.sort_values("fold_max", ascending=False)
    stab.to_csv(os.path.join(a.outdir, "sweep_stability.tsv"), sep="\t", index=False)

    worst = stab.iloc[0] if len(stab) else None
    print(f"[sweep] {len(files)} tissues, {stab.shape[0]} cell types, "
          f"grid cpm={cpm_grid} count={count_grid}")
    if worst is not None:
        print(f"[sweep] widest swing: {worst.tissue}/{worst.cell_type} "
              f"{worst.n_min}-{worst.n_max} (default {worst.n_default}; "
              f"{worst.fold_min:.2f}x-{worst.fold_max:.2f}x)")
    med_fold = np.nanmedian(np.maximum(stab.fold_max, 1 / stab.fold_min.replace(0, np.nan)))
    print(f"[sweep] median max fold-change across grid: {med_fold:.2f}x "
          f"(1.0x = threshold-invariant)")
    print(f"[sweep] wrote sweep_present_counts.tsv, sweep_stability.tsv")

    # heatmap: log2(n / n_default) averaged over cell types, per grid cell
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        piv = long.merge(
            long[(long.cpm == a.def_cpm) & (long["count"] == a.def_count)]
            [["tissue", "cell_type", "n_present"]].rename(columns={"n_present": "n_def"}),
            on=["tissue", "cell_type"])
        piv = piv[piv.n_def > 0]
        piv["l2"] = np.log2(np.maximum(piv.n_present, 1) / piv.n_def)
        grid = piv.groupby(["cpm", "count"]).l2.mean().reset_index()
        M = grid.pivot(index="cpm", columns="count", values="l2")
        fig, ax = plt.subplots(figsize=(1.4 + len(count_grid), 1.4 + len(cpm_grid)))
        im = ax.imshow(M.values, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
        ax.set_xticks(range(len(M.columns))); ax.set_xticklabels(M.columns)
        ax.set_yticks(range(len(M.index)));   ax.set_yticklabels(M.index)
        ax.set_xlabel("min_count"); ax.set_ylabel("cpm_cutoff")
        ax.set_title("mean log2(peaks / peaks@default)\nacross cell types", fontsize=9)
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                ax.text(j, i, f"{M.values[i,j]:+.2f}", ha="center", va="center", fontsize=8)
        fig.colorbar(im, ax=ax, shrink=0.8, label="log2 fold vs default")
        fig.tight_layout()
        for ext in ("png", "svg"):
            fig.savefig(os.path.join(a.outdir, f"sweep_heatmap.{ext}"), dpi=300, bbox_inches="tight")
        print("[sweep] wrote sweep_heatmap.png/.svg")
    except Exception as e:
        print(f"[sweep] heatmap skipped: {e}")


if __name__ == "__main__":
    main()

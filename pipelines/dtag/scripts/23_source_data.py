#!/usr/bin/env python3
"""
23_source_data.py — Consolidate per-figure source-data tables for the thesis
                    appendix / publication "Source Data" file.

Gathers the summary and coordinate tables already emitted by the figure steps
into one organised directory, and (if openpyxl is available) a single workbook
with one sheet per figure panel.

Usage:
    python 23_source_data.py --run-dir <dtag_analysis_.../> --outdir <output_dir>

Outputs:
    source_data/*.tsv        (one per figure panel, copied + normalised)
    source_data_manifest.tsv (index: figure → file → n_rows)
    source_data.xlsx         (one sheet per figure; only if openpyxl installed)
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

# figure_id -> (step_dir, filename, human title)
FIGURE_TABLES = [
    ("Fig1C", "02_atac_pca",        "fig1C_pca_coords.tsv",             "ATAC PCA coordinates"),
    ("Fig1D", "03_rna_pca",         "fig1D_rna_pca_coords.tsv",         "RNA PCA coordinates"),
    ("SuppS1_corr", "05_replicate_qc", "replicate_qc_summary.tsv",       "Replicate correlations"),
    ("Fig2",  "06_rna_figures",     "fig2_deg_summary.tsv",             "RNA DEG counts"),
    ("Fig3",  "09_atac_figures",    "fig3_atac_peak_summary.tsv",       "ATAC gained/lost counts"),
    ("Fig4",  "12_bcl11a_figures",  "fig4_bcl11a_summary.tsv",          "BCL11A by subclass"),
    ("Fig5",  "14_nfya_figures",    "fig5_nfya_summary.tsv",            "NF-YA by subclass"),
    ("Fig6",  "16_fig_motif",       "fig6_motif_enrichment_combined.tsv","Motif enrichment"),
    ("SuppS1_peaks", "17_fig_qc",   "suppS1_peak_counts.tsv",           "Consensus peak counts"),
    # Optional / new-step tables (included if present)
    ("Fig4_stats",  "21_stats_tests",  "bcl11a_subclass_stats.tsv",     "BCL11A subclass tests"),
    ("Fig5_stats",  "21_stats_tests",  "nfya_subclass_stats.tsv",       "NF-YA subclass tests"),
    ("CrossAssay",  "20_cross_assay",   "atac_rna_linked_summary.tsv",  "ATAC↔RNA linkage"),
]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--run-dir", required=True)
    p.add_argument("--outdir",  required=True)
    return p.parse_args()


def sheet_name(fig_id: str) -> str:
    # Excel sheet names are <=31 chars and cannot contain []:*?/\
    s = fig_id.replace("/", "_").replace("\\", "_")
    return s[:31]


def main():
    args = parse_args()
    run_dir = Path(args.run_dir)
    outdir = Path(args.outdir)
    sd_dir = outdir / "source_data"
    sd_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    collected = []  # (fig_id, title, DataFrame)

    for fig_id, step_dir, fname, title in FIGURE_TABLES:
        src = run_dir / step_dir / fname
        if not src.exists():
            print(f"[INFO] absent (skipping): {fig_id} → {src.name}", file=sys.stderr)
            continue
        try:
            df = pd.read_csv(src, sep="\t")
        except Exception as e:
            print(f"[WARN] could not read {src}: {e}", file=sys.stderr)
            continue
        dest = sd_dir / f"{fig_id}__{fname}"
        df.to_csv(dest, sep="\t", index=False)
        manifest_rows.append({
            "figure": fig_id, "title": title,
            "source": str(src.relative_to(run_dir)),
            "file": dest.name, "n_rows": len(df), "n_cols": df.shape[1],
        })
        collected.append((fig_id, title, df))
        print(f"[INFO] collected {fig_id}: {len(df)} rows")

    if not manifest_rows:
        print("[WARN] no source-data tables found — did the figure steps run?",
              file=sys.stderr)

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(outdir / "source_data_manifest.tsv", sep="\t", index=False)

    # Optional single workbook (one sheet per figure)
    try:
        import openpyxl  # noqa: F401
        xlsx = outdir / "source_data.xlsx"
        with pd.ExcelWriter(xlsx, engine="openpyxl") as xw:
            manifest.to_excel(xw, sheet_name="INDEX", index=False)
            for fig_id, _title, df in collected:
                df.to_excel(xw, sheet_name=sheet_name(fig_id), index=False)
        print(f"[INFO] wrote workbook: {xlsx}")
    except ImportError:
        print("[INFO] openpyxl not installed — skipping .xlsx workbook "
              "(TSV source_data/ still written)", file=sys.stderr)

    print("[INFO] 23_source_data: done")


if __name__ == "__main__":
    main()

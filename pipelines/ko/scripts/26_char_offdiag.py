#!/usr/bin/env python3
"""
26_char_offdiag.py — characterize the off-diagonal 2x2 cell (§4.5 / Ch4 discussion).

THE SITES. The Fig 4.4 fate 2x2 has one off-diagonal cell the accessibility-
coupled framing does not explain: BCL11A sites that LOST accessibility yet GAINED
GATA1 in BOTH clones (~46 sites, 15.8x over the calibrated null). This step
characterizes them so the discussion can state — from data, not speculation —
whether they are artifact, secondary consequence, or a motivated GATA1-repression
signal.

FOUR CHECKS
  1. Signal regime — are they low-signal/low-coverage (the regime where an
     apparent gain can be a normalization artifact, as the dTAG BCL11A "gain"
     was)? Compares their WT GATA1 signal + decile spread to lost/stable/opened.
  2. Offset — is the KO56 IP-efficiency offset (corrected in §4.5) manufacturing
     the gain? Compares raw vs matched-adjusted log2FC. If the adjustment
     INCREASES the effect, the offset reveals the gain rather than creating it.
  3. WT ChromHMM state — do they sit in repressive (Polycomb / Low-Signal) vs
     active (Weak Enhancer) chromatin? Repressive supports GATA1-repression;
     enhancer-like favors secondary-consequence. Coordinate join vs the WT
     segmentation, identical method to step 18 (dominant state by max overlap).
  4. WT mark presence — H3K27me3 (repressive) vs H3K4me1/H3K27ac (enhancer) at
     the 46, by coordinate overlap with the collapsed WT mark BEDs.

The 46 are BCL11A SITES, not gained peaks, so ChromHMM/marks are joined by
COORDINATE (these sites lost accessibility — most are not in the gained set's
peakID space). Reuses step 18's load_annot + dominant-state logic so the state
call matches the gained-set annotation exactly.

Inputs:
    ${RUN_DIR}/21_gata1_fate/bcl11a_sites_fate.tsv   (reconstruct the 46)
    CHROMHMM_10_BED, CHROMHMM_10_ANNOT               (WT segmentation + labels)
    ${RUN_DIR}/18_chromatin_context/marks_collapsed/ (collapsed WT mark BEDs)

Outputs (to STEP_OUT_DIR):
    offdiag_sites.tsv        the 46 with per-site signal, raw/adj log2FC, state, marks
    offdiag_summary.tsv      the four-check summary (the numbers for the discussion)
    offdiag_verdict.txt      one-paragraph plain-language read of which hypothesis
                             the data favor
"""
import os
import sys
import subprocess
import numpy as np
import pandas as pd

RUN_DIR = os.environ.get("RUN_DIR", ".")
OUT     = os.environ.get("STEP_OUT_DIR", os.path.join(RUN_DIR, "26_char_offdiag"))
STEP21  = os.environ.get("GATA1_FATE_STEP_DIR", os.path.join(RUN_DIR, "21_gata1_fate"))
CTX     = os.environ.get("CTX_STEP_DIR", os.path.join(RUN_DIR, "18_chromatin_context"))
os.makedirs(OUT, exist_ok=True)

FATE      = os.path.join(STEP21, "bcl11a_sites_fate.tsv")
SEG_BED   = os.environ.get("CHROMHMM_10_BED", "")
ANNOT     = os.environ.get("CHROMHMM_10_ANNOT", "")
MARKS_DIR = os.environ.get("MARKS_COLLAPSED_DIR",
                           os.path.join(CTX, "marks_collapsed"))

if not os.path.exists(FATE):
    print(f"ERROR: bcl11a_sites_fate.tsv not found — has gata1_fate run?\n"
          f"  missing: {FATE}", file=sys.stderr)
    sys.exit(1)

f = pd.read_csv(FATE, sep="\t")
need = {"atac_class", "gata1_call_ko51", "gata1_call_ko56", "gata1_wt", "wt_bin",
        "gata1_log2fc_ko51", "gata1_log2fc_ko56",
        "gata1_log2fc_adj_ko51", "gata1_log2fc_adj_ko56", "wt_subclass"}
miss = need - set(f.columns)
if miss:
    print(f"ERROR: bcl11a_sites_fate.tsv missing {sorted(miss)} — needs the 2x2 schema "
          f"(re-run step 21).", file=sys.stderr)
    sys.exit(1)

lost   = f[f["atac_class"] == "lost"]
stable = f[f["atac_class"] == "stable"]
opened = f[f["atac_class"] == "opened"]
s46 = lost[(lost["gata1_call_ko51"] == "gained") &
           (lost["gata1_call_ko56"] == "gained")].copy()
N = len(s46)
print(f"Off-diagonal cell (ATAC-lost x GATA1-gained, both clones): n = {N}")
if N == 0:
    print("  no sites in this cell — nothing to characterize.")
    sys.exit(0)

summary = {}

# ── CHECK 1: signal regime ───────────────────────────────────────────────────
def sig(grp): return grp["gata1_wt"]
med46 = sig(s46).median()
summary["signal_median_46"]     = round(float(med46), 2)
summary["signal_median_lost"]   = round(float(sig(lost).median()), 2)
summary["signal_median_stable"] = round(float(sig(stable).median()), 2)
summary["signal_median_opened"] = round(float(sig(opened).median()), 2)
low2 = int((s46["wt_bin"] <= 1).sum())
summary["n_in_bottom_2_deciles"] = low2
summary["pct_in_bottom_2_deciles"] = round(low2 / N * 100, 1)
check1_lowsignal = (med46 < sig(stable).median()) and (low2 / N > 0.5)
summary["check1_is_lowsignal_artifact"] = bool(check1_lowsignal)

# ── CHECK 2: offset ──────────────────────────────────────────────────────────
raw51, raw56 = s46["gata1_log2fc_ko51"].median(), s46["gata1_log2fc_ko56"].median()
adj51, adj56 = s46["gata1_log2fc_adj_ko51"].median(), s46["gata1_log2fc_adj_ko56"].median()
summary["raw_log2fc_ko51"] = round(float(raw51), 3)
summary["raw_log2fc_ko56"] = round(float(raw56), 3)
summary["adj_log2fc_ko51"] = round(float(adj51), 3)
summary["adj_log2fc_ko56"] = round(float(adj56), 3)
summary["stable_baseline_ko51"] = round(float(stable["gata1_log2fc_ko51"].median()), 3)
summary["stable_baseline_ko56"] = round(float(stable["gata1_log2fc_ko56"].median()), 3)
# offset MANUFACTURES the gain if adjustment SHRINKS it toward zero; it REVEALS
# the gain if adjustment grows it (subtracting a negative baseline).
adjustment_grows = (adj56 > raw56) and (adj51 > raw51)
summary["check2_offset_reveals_not_creates"] = bool(adjustment_grows)
summary["both_clones_positive_adj"] = int(((s46["gata1_log2fc_adj_ko51"] > 0) &
                                           (s46["gata1_log2fc_adj_ko56"] > 0)).sum())
summary["clone_concordance_r"] = round(float(
    s46["gata1_log2fc_adj_ko51"].corr(s46["gata1_log2fc_adj_ko56"])), 3)

# ── subclass context (no join) ───────────────────────────────────────────────
summary["n_wt_bcl11a_gata1"] = int((s46["wt_subclass"] == "bcl11a_gata1").sum())
summary["n_wt_bcl11a_only"]  = int((s46["wt_subclass"] == "bcl11a_only").sum())

# ── CHECKS 3 & 4: coordinate join for ChromHMM state + marks ─────────────────
def have_bedtools():
    return subprocess.run(["which", "bedtools"], capture_output=True).returncode == 0

def load_annot(path):
    """Reused from step 18: whitespace-delimited, label may contain spaces."""
    mapping = {}
    with open(path) as fh:
        for line in fh:
            toks = line.split()
            if len(toks) < 5:
                continue
            try:
                order = int(toks[-1])
            except ValueError:
                continue
            mapping[order] = " ".join(toks[:-4])
    return mapping

site_bed = os.path.join(OUT, "_the46.bed")
s46_sorted = s46.sort_values(["chrom", "start"])
s46_sorted[["chrom", "start", "end", "siteID"]].to_csv(
    site_bed, sep="\t", header=False, index=False)

chromhmm_done = marks_done = False
state_by_site = {}
mark_counts = {}

if have_bedtools() and SEG_BED and os.path.exists(SEG_BED):
    # dominant WT state per site by max overlap bp (step-18 method), with a
    # deterministic tie-break on the lower state number.
    seg_sorted = os.path.join(OUT, "_seg.bed")
    with open(seg_sorted, "w") as fh:
        subprocess.run(["sort", "-k1,1", "-k2,2n", SEG_BED], stdout=fh, check=True)
    r = subprocess.run(["bedtools", "intersect", "-wo", "-a", site_bed,
                        "-b", seg_sorted], capture_output=True, text=True)
    if r.returncode == 0 and r.stdout.strip():
        rows = [ln.split("\t") for ln in r.stdout.strip().split("\n")]
        df = pd.DataFrame(rows)
        # a=4 cols (chrom,start,end,siteID), b=4 cols (chrom,start,end,state), ov=last
        df.columns = ["c", "s", "e", "siteID", "bc", "bs", "be", "estate", "ov"][:df.shape[1]]
        df["ov"] = df["ov"].astype(int)
        df["state_num"] = df["estate"].str.replace("E", "", regex=False).astype(int)
        df = df.sort_values(["siteID", "ov", "state_num"], ascending=[True, False, True])
        top = df.groupby("siteID", sort=False).head(1)
        annot = load_annot(ANNOT) if ANNOT and os.path.exists(ANNOT) else {}
        top = top.assign(label=top["state_num"].map(annot).fillna("NA"))
        state_by_site = dict(zip(top["siteID"], top["label"]))
        vc = top["label"].value_counts()
        summary["chromhmm_states"] = "; ".join(f"{k}:{v}" for k, v in vc.items())
        # display rename to match Fig 4.5C
        rep = {"Heterochromatin": "Low-Signal"}
        summary["chromhmm_states_display"] = "; ".join(
            f"{rep.get(k, k)}:{v}" for k, v in vc.items())
        repressive = sum(vc.get(s, 0) for s in ("Polycomb Repressed", "Heterochromatin"))
        enhancerish = sum(vc.get(s, 0) for s in ("Weak Enhancer", "Open Chromatin"))
        summary["n_repressive_state"] = int(repressive)
        summary["n_enhancer_state"]   = int(enhancerish)
        chromhmm_done = True
    else:
        summary["chromhmm_states"] = "join produced no rows"
else:
    summary["chromhmm_states"] = ("SKIPPED — need CHROMHMM_10_BED + bedtools "
                                  "(run on cluster)")

if have_bedtools() and os.path.isdir(MARKS_DIR):
    marks = [m for m in os.listdir(MARKS_DIR) if m.endswith(".bed")]
    for m in sorted(marks):
        name = m[:-4]
        rr = subprocess.run(["bedtools", "intersect", "-u", "-a", site_bed,
                             "-b", os.path.join(MARKS_DIR, m)],
                            capture_output=True, text=True)
        n = len([x for x in rr.stdout.strip().split("\n") if x]) if rr.returncode == 0 else 0
        mark_counts[name] = n
    if mark_counts:
        summary["mark_presence"] = "; ".join(f"{k}:{v}/{N}" for k, v in mark_counts.items())
        marks_done = True
else:
    summary["mark_presence"] = "SKIPPED — need MARKS_COLLAPSED_DIR + bedtools (run on cluster)"

# ── per-site table ───────────────────────────────────────────────────────────
s46_out = s46.copy()
if state_by_site:
    s46_out["wt_chromhmm"] = s46_out["siteID"].map(state_by_site).fillna("NA")
s46_out.to_csv(os.path.join(OUT, "offdiag_sites.tsv"), sep="\t", index=False)
pd.DataFrame([summary]).T.reset_index().rename(
    columns={"index": "metric", 0: "value"}).to_csv(
    os.path.join(OUT, "offdiag_summary.tsv"), sep="\t", index=False)

# ── plain-language verdict ───────────────────────────────────────────────────
V = []
V.append(f"Off-diagonal cell: {N} BCL11A sites lost accessibility yet gained GATA1 "
         f"in both clones.")
V.append("")
V.append("Check 1 (signal regime): " + (
    "LOW-SIGNAL — a chunk may be normalization artifact; the anomaly shrinks."
    if check1_lowsignal else
    f"NOT low-signal. Median WT GATA1 {summary['signal_median_46']} sits at/above "
    f"stable ({summary['signal_median_stable']}); only "
    f"{summary['pct_in_bottom_2_deciles']}% in the bottom two deciles. The "
    f"'just low-coverage noise' explanation is not available."))
V.append("")
V.append("Check 2 (KO56 offset): " + (
    f"offset REVEALS rather than creates the gain — matched adjustment raises the "
    f"effect (KO56 raw {summary['raw_log2fc_ko56']:+} -> adj "
    f"{summary['adj_log2fc_ko56']:+}, subtracting a negative stable baseline "
    f"{summary['stable_baseline_ko56']:+}). {summary['both_clones_positive_adj']}/{N} "
    f"sites positive in both clones, clone r={summary['clone_concordance_r']}. Not a "
    f"noise cell."
    if adjustment_grows else
    f"CAUTION — adjustment shrinks the effect; the offset may inflate the raw "
    f"gain. Interpret conservatively."))
V.append("")
V.append(f"WT subclass: {summary['n_wt_bcl11a_only']} were BCL11A-ONLY in WT "
         f"(no WT GATA1 — GATA1 ARRIVES on loss), {summary['n_wt_bcl11a_gata1']} were "
         f"BCL11A-GATA1 co-localized.")
V.append("")
if chromhmm_done:
    lead = ("repressive context (Polycomb/Low-Signal) — SUPPORTS the "
            "GATA1-repression hypothesis; mention as data-motivated"
            if summary.get("n_repressive_state", 0) >= summary.get("n_enhancer_state", 0)
            else "enhancer-like context (Weak Enhancer/Open) — the repression story "
                 "weakens; SECONDARY-CONSEQUENCE leads")
    V.append(f"Check 3 (WT ChromHMM): {summary.get('chromhmm_states_display','')}. "
             f"-> {lead}.")
else:
    V.append("Check 3 (WT ChromHMM): NOT COMPUTED here — run on the cluster with "
             "CHROMHMM_10_BED set and bedtools available.")
if marks_done:
    V.append(f"Check 4 (WT marks): {summary['mark_presence']}.")
else:
    V.append("Check 4 (WT marks): NOT COMPUTED here — needs collapsed mark BEDs + "
             "bedtools on the cluster.")
with open(os.path.join(OUT, "offdiag_verdict.txt"), "w") as fh:
    fh.write("\n".join(V) + "\n")

for ln in V:
    print(ln)
print(f"\nSaved: {OUT}/offdiag_sites.tsv, offdiag_summary.tsv, offdiag_verdict.txt")

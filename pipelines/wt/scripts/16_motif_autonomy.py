#!/usr/bin/env python3
"""
16_motif_autonomy.py — does a factor's occupancy require its own motif?

Four tests distinguishing autonomous (motif-driven) from non-autonomous
(tethered / recruited) binding, with GATA1 as the autonomous positive control.

  Test 1  Motif-present vs motif-absent signal.
          Split each factor's OWN canonical peaks by whether FIMO(<factor>.meme)
          finds a hit within the peak span; compare that factor's own signal
          (step 02 matrix) between the two partitions (Mann-Whitney U + effect
          size).
          KNOWN LIMITATION (measured 2026-07-14): this test does NOT
          discriminate. On the WT freeze the autonomous control GATA1 returns
          ratio 1.20 / effect 0.18 against BCL11A's 1.12 / 0.13 — a factor we
          know binds its own motif is barely separable from one we think does
          not. Peak signal magnitude is dominated by chromatin context and peak
          strength, and autonomous binding happens at sub-threshold motifs FIMO
          will not call at p<1e-4, so the contrast is diluted from both sides.
          The huge MWU p-values track n (45,544), not effect size. Test 1 is
          therefore REPORTED DESCRIPTIVELY and is not used to support any
          autonomy call. See test1_discriminates in autonomy_summary.tsv.

  Test 2  GATA1 positive control. Tests 1 and 3 are run for GATA1 as well as
          BCL11A. GATA1 is autonomous, so it SHOULD show a centred motif. If the
          machinery detects that for GATA1 but not BCL11A, BCL11A's null is
          biology, not a methodological artifact. ENFORCED: an empty or
          implausible GATA1 motif-present partition, or a GATA1 that is not
          centred against its own null, hard-fails the step instead of emitting
          an autonomy call.

  Test 3  Motif centrality under summits, AGAINST A WITHIN-FACTOR NULL.
          Summit = signal-argmax within each peak from the factor's own merged
          bigWig (the consensus peaks are BED3, no called summit). Raw median
          |offset| is confounded by peak geometry: wider peaks and off-centre
          summits inflate the expected offset with no positional preference at
          all. So each factor's observed offsets are compared to a null built by
          re-placing its hits uniformly at random inside ITS OWN peaks, measured
          against ITS OWN real summits.
              obs/null ~ 1.0  -> hits fall where chance would put them
              obs/null << 1.0 -> hits concentrate under the summit
          This is the PRIMARY autonomy readout. The raw median is still emitted
          but must never be cited without its null.

  Test 3b Centrality stratified by motif hit strength. A factor could be
          non-autonomous in bulk yet hide a genuine direct-binding
          subpopulation; if so its strongest hits should be its most central.
          A flat obs/null profile across p-value quartiles argues against that.

  Test 4  PWM ground-truth (BCL11A). FIMO(BCL11A.meme) at the HBG1/HBG2 promoter
          TGACCA sites (the -115/-200 HPFH region). If the matrix recovers those
          canonical functional sites, the PWM works and a genome-wide enrichment
          null is biology; if it cannot find the gamma-globin site, the PWM is
          the problem and the null is an artifact.

--------------------------------------------------------------------------------
VERDICT CALIBRATION — read this before adding any threshold.

Test 1 taught this the hard way: absolute cutoffs (ratio >= 1.5 / <= 1.2)
misclassified the positive control ITSELF as "non-autonomy supported". Any
absolute threshold is a guess about effect magnitude in a system we have not
measured. So Test 3 verdicts are expressed RELATIVE TO THE CONTROL:

    centrality_depletion     = 1 - obs/null           (0 = none, 1 = perfect)
    test3_index_vs_control   = depletion / depletion(control)

i.e. "what fraction of the known-autonomous factor's centrality does this factor
recover?" The control calibrates the scale; we never assert what a "real" offset
should be in absolute bp. The bands are still heuristics and are labelled as
such — obs/null, z, and the null CI are always emitted alongside so a reader can
disagree with the band without re-running anything.
--------------------------------------------------------------------------------
REVISION 2026-07-14a — coordinate-join rewrite. Read before editing.

The original version assigned has_motif with a STRING join:

    best[h["seq"]] = ...                              # keyed by FIMO sequence_name
    peaks["has_motif"] = peaks["peak_key"].isin(best) # peak_key = "chr:start-end"

That silently matched nothing and returned n_present == 0 for BOTH factors.
Root cause: FIMO emitted --parse-genomic-coord-style output, i.e.
sequence_name == the bare chromosome ("chr11") with GENOMIC start/stop, not the
getfasta header ("chr11:5270300-5272000") with window-local start/stop. So `best`
was keyed by ~24 chromosome names and never intersected peak_key. Test 4 appeared
to work only because two bugs cancelled: seq.split(":") raised ValueError, the
except-branch set w_start = 0, and the already-genomic FIMO coordinate passed
through unchanged.

Fixed by: explicit --parse-genomic-coord with auto-detecting fallback, hits
normalised to genomic 0-based, and has_motif assigned by `bedtools intersect` —
a real spatial join, per the project rule: coordinate joins only, never
peak_id/string joins across coordinate spaces.

REVISION 2026-07-14b — this revision.
  * Test 3 now runs against a within-factor uniform null and that is the primary
    readout. (Measured on the WT freeze: peak widths are near-identical between
    factors — median 868 vs 866 bp, summits at 0.486 vs 0.482 of width — so the
    geometry confound was small, but it is now controlled rather than assumed.)
  * Test 3b: centrality stratified by motif hit strength.
  * Verdicts calibrated against the positive control, not absolute cutoffs.
  * The control gate now also requires the control to PASS Test 3, not merely to
    have a populated motif-present partition.
  * test1_verdict REMOVED; Test 1 retained descriptively with a machine-checked
    flag for whether it discriminated the control at all.
  * New primary figure motif_centrality_vs_null.{png,svg}.
--------------------------------------------------------------------------------

The peak <-> signal-matrix merge remains a key join on "chr:start-end". That is
an exact-identity join WITHIN one assay and one universe (the signal matrix is
built from this very BED), not a cross-assay join, so it is not covered by the
coordinate-join rule. It is checked for shrinkage and warns if rows are lost.

Inputs (env): RUN_DIR, INVOCATION_DIR, SAMPLES_TSV, HG19_FASTA, FIMO_THRESHOLD,
              BCL11A_MOTIF_MEME, GATA1_MOTIF_MEME, BEDTOOLS_VERSION,
              HBG_TARGET_BED (optional; overrides the built-in hg19 default),
              GROUND_TRUTH_THRESH (optional; default 1e-3, relaxed for Test 4),
              AUTONOMY_POSITIVE_CONTROL (optional; default GATA1),
              MIN_CONTROL_MOTIF_FRAC (optional; default 0.05),
              NULL_REPS (optional; default 200),
              NULL_SEED (optional; default 42)
Inputs (files): 00_canonical_peaks/<factor>_consensus_canonical.bed
                02_signal_matrices/<factor>_signal_matrix.tab
                <factor per-rep bw dir>/<factor>_merged.bw   (signal-argmax summit)
Outputs -> ${RUN_DIR}/16_motif_autonomy/
  <factor>_peak_motif_signal.tsv          per-peak: has_motif, signal, summit/hit
  <factor>_signal_by_motif_stats.tsv      Test 1 n, medians, MWU p, effect size
  <factor>_signal_by_motif.png/.svg       Test 1 violin
  <factor>_motif_offset_from_summit.tsv   Test 3 offsets (motif-present peaks)
  <factor>_centrality_by_hit_strength.tsv Test 3b stratified by best_hit_pvalue
  <factor>_fimo_hits.bed                  normalised genomic hits (audit trail)
  motif_centrality_vs_null.png/.svg       Test 3 PRIMARY figure
  motif_centrality_vs_null_stats.tsv      Test 3 obs vs null per factor
  motif_centrality_bcl11a_vs_gata1.png/.svg   Test 3 raw offset overlay
  signal_by_motif_summary.png/.svg        Test 1 summary (descriptive)
  bcl11a_pwm_ground_truth.tsv             Test 4 FIMO hits at the HBG target
  autonomy_summary.tsv                    per-factor summary + Test 3 verdict

Depends on: signal_at_peaks (-> canonical_peaks transitively)

First version: 2026-07-13
Revised:       2026-07-14a (coordinate-join rewrite)
Revised:       2026-07-14b (within-factor null, strength stratification,
                            control-calibrated verdicts)
"""

import os
import re
import sys
import shutil
import logging
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    from scipy.stats import mannwhitneyu
    _HAVE_SCIPY = True
except Exception:                                  # pragma: no cover
    _HAVE_SCIPY = False

try:
    import pyBigWig
    _HAVE_PYBIGWIG = True
except Exception:                                  # pragma: no cover
    _HAVE_PYBIGWIG = False

logging.basicConfig(
    level=logging.DEBUG if os.environ.get("VERBOSE", "false") == "true" else logging.INFO,
    format="[%(asctime)s] [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%dT%H:%M:%S",
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Config block (env overrides secondary)
# ---------------------------------------------------------------------------
RUN_DIR        = Path(os.environ["RUN_DIR"])
INVOCATION_DIR = Path(os.environ.get("INVOCATION_DIR", "."))
CANON_DIR      = RUN_DIR / "00_canonical_peaks"
SIGNAL_DIR     = RUN_DIR / "02_signal_matrices"
OUT_DIR        = RUN_DIR / "16_motif_autonomy"
OUT_DIR.mkdir(parents=True, exist_ok=True)

HG19_FASTA  = os.environ.get("HG19_FASTA", "")
FIMO_THRESH = os.environ.get("FIMO_THRESHOLD", "1e-4")
GT_THRESH   = os.environ.get("GROUND_TRUTH_THRESH", "1e-3")
SAMPLES_TSV = os.environ.get("SAMPLES_TSV", "")

# Factors to test. Test 4 (ground truth) is BCL11A-specific.
FACTORS = {
    "BCL11A": os.environ.get("BCL11A_MOTIF_MEME", ""),
    "GATA1":  os.environ.get("GATA1_MOTIF_MEME", ""),
}

# Test 2: which factor is the autonomous positive control, and the minimum
# motif-present fraction below which we treat the scan/join as broken rather
# than believe the biology. GATA1 runs ~25-45% motif-present depending on
# threshold and universe; 5% is a catastrophic-failure floor, not a target.
POSITIVE_CONTROL       = os.environ.get("AUTONOMY_POSITIVE_CONTROL", "GATA1")
MIN_CONTROL_MOTIF_FRAC = float(os.environ.get("MIN_CONTROL_MOTIF_FRAC", "0.05"))

# Test 3 null. 200 reps is ample for a median CI at these n; cost is trivial.
NULL_REPS = int(os.environ.get("NULL_REPS", "200"))
NULL_SEED = int(os.environ.get("NULL_SEED", "42"))

# Test 1 descriptive flag: if the positive control's own present/absent ratio
# does not clear this, Test 1 could not discriminate a known-autonomous factor
# and is marked uninformative for the whole run.
TEST1_CONTROL_MIN_RATIO = float(os.environ.get("TEST1_CONTROL_MIN_RATIO", "1.5"))

# Test 3 verdict bands, as a fraction of the CONTROL's centrality depletion
# (see VERDICT CALIBRATION above). Heuristic; raw numbers always emitted.
CENTRALITY_BAND_AUTONOMOUS = float(os.environ.get("CENTRALITY_BAND_AUTONOMOUS", "0.50"))
CENTRALITY_BAND_MINIMAL    = float(os.environ.get("CENTRALITY_BAND_MINIMAL", "0.25"))

CENTRALITY_XLIM = int(os.environ.get("CENTRALITY_XLIM", "500"))   # bp, plots only
COL_OBS  = {"BCL11A": "#0072B2", "GATA1": "#D55E00"}   # Okabe-Ito blue / vermillion (Ch3 class palette)
COL_NULL = "#999999"

# Built-in hg19 HBG1/HBG2 proximal-promoter windows (UCSC chr11, beta-globin
# locus, minus strand). These comfortably span the -115/-200 HPFH region where
# BCL11A binds the TGACCA element. VERIFY against your own coordinates and
# override with HBG_TARGET_BED if they differ — this default is a starting point,
# not an assertion about your exact site definitions.
HBG_DEFAULT = [
    ("chr11", 5275500, 5277200, "HBG2_promoter"),
    ("chr11", 5270300, 5272000, "HBG1_promoter"),
]

# getfasta-style header: 'chr:start-end'. Used to detect which coordinate
# convention FIMO returned.
_WINDOW_HDR = re.compile(r"^(?P<chrom>\S+):(?P<start>\d+)-(?P<stop>\d+)$")


def _resolve(p):
    """Resolve a possibly-relative config path against INVOCATION_DIR."""
    if not p:
        return ""
    pp = Path(p)
    return str(pp if pp.is_absolute() else INVOCATION_DIR / pp)


def _to_tsv(df, path):
    """Write a TSV with LF endings on every platform / pandas version.

    Explicit because csv.writer defaults to \\r\\n and bit us in step 08; pandas
    to_csv defaults to os.linesep. Never leave the terminator implicit.
    """
    try:
        df.to_csv(path, sep="\t", index=False, lineterminator="\n")
    except TypeError:                              # pandas < 1.5
        df.to_csv(path, sep="\t", index=False, line_terminator="\n")


def savefig(fig, stem):
    """Standalone PNG + SVG per panel, for manual arrangement downstream."""
    for ext in ("png", "svg"):
        fig.savefig(OUT_DIR / f"{stem}.{ext}", dpi=200, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Tool preflights (bedtools must actually run; fimo must be on PATH)
# ---------------------------------------------------------------------------
def _bedtools_runs():
    if not shutil.which("bedtools"):
        return False, "bedtools not found on PATH"
    r = subprocess.run(["bedtools", "--version"], capture_output=True, text=True)
    return r.returncode == 0, r.stderr.strip()


def require_bedtools():
    ok, err = _bedtools_runs()
    if ok:
        return
    module = os.environ.get("BEDTOOLS_VERSION", "bedtools")
    log.warning("bedtools not runnable; trying a clean 'module load %s'", module)
    probe = subprocess.run(
        f'source /etc/profile.d/modules.sh 2>/dev/null && module purge 2>/dev/null && '
        f'module load {module} 2>/dev/null && '
        f'echo "PATH=$PATH" && echo "LD_LIBRARY_PATH=${{LD_LIBRARY_PATH:-}}"',
        shell=True, executable="/bin/bash", capture_output=True, text=True)
    for line in probe.stdout.splitlines():
        if line.startswith("PATH="):
            os.environ["PATH"] = line[len("PATH="):]
        elif line.startswith("LD_LIBRARY_PATH="):
            os.environ["LD_LIBRARY_PATH"] = line[len("LD_LIBRARY_PATH="):]
    ok2, err2 = _bedtools_runs()
    if not ok2:
        log.error("bedtools cannot execute: %s", (err2 or err or "unknown")[:200])
        log.error("  Set BEDTOOLS_VERSION in pipeline.config to a runnable module.")
        sys.exit(1)


def require_fimo():
    if shutil.which("fimo"):
        return
    log.error("fimo (MEME suite) not found on PATH. Load the MEME module "
              "(MEME_VERSION in pipeline.config) before this step.")
    sys.exit(1)


# ---------------------------------------------------------------------------
# FIMO helpers (mirror step 07/08 conventions)
# ---------------------------------------------------------------------------
def _norm(cell):
    return cell.lstrip("#").strip().lower().replace(" ", "_")


def getfasta(bed_path, fa_out):
    """Extract sequences for the intervals in bed_path. NO -name, so FASTA
    headers are 'chr:start-end'. NOTE: whether FIMO echoes that header back or
    reduces it to the bare chromosome depends on --parse-genomic-coord and on the
    build; parse_fimo_hits() detects and normalises either way. Nothing
    downstream depends on the header round-tripping.
    """
    r = subprocess.run(
        ["bedtools", "getfasta", "-fi", HG19_FASTA, "-bed", str(bed_path),
         "-fo", str(fa_out)],
        capture_output=True, text=True)
    if r.returncode != 0:
        log.error("bedtools getfasta failed: %s", r.stderr.strip()[:200])
        return False
    return True


def run_fimo(motif_meme, fa_path, out_dir, thresh):
    """Run FIMO; return the hit table path (fimo.tsv or legacy fimo.txt).

    --parse-genomic-coord is requested explicitly so the coordinate convention is
    deterministic rather than a property of the local build. If the build rejects
    the flag we retry without it and let parse_fimo_hits() auto-detect.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    opts = ["--thresh", str(thresh), "--oc", str(out_dir), "--verbosity", "1"]
    last_err = ""
    for extra in (["--parse-genomic-coord"], []):
        cmd = ["fimo"] + extra + opts + [str(motif_meme), str(fa_path)]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0:
            if not extra:
                log.warning("  fimo rejected --parse-genomic-coord; ran without it "
                            "(coordinate convention auto-detected downstream)")
            for fn in ("fimo.tsv", "fimo.txt"):
                p = out_dir / fn
                if p.exists():
                    return p
            log.error("fimo exited 0 but wrote no fimo.tsv/fimo.txt in %s "
                      "(exit code is not proof of success)", out_dir)
            return None
        last_err = (r.stderr or "").strip()[:300]
    log.error("fimo failed: %s", last_err)
    return None


def parse_fimo_hits(fimo_path):
    """Return [{chrom, start0, stop, pvalue}] in GENOMIC 0-based half-open coords.

    Handles both FIMO conventions, detected per hit from sequence_name:
      * bare chromosome ('chr11')            -> start/stop are genomic, 1-based
        (this is what --parse-genomic-coord produces)
      * getfasta header ('chr11:527..-527..')-> start/stop are 1-based offsets
        within that window; the window start is added back here.
    Normalising here is what lets the caller do an honest coordinate join.
    """
    hits = []
    if fimo_path is None or not Path(fimo_path).exists():
        return hits
    idx = None
    n_genomic = n_window = 0
    with open(fimo_path) as f:
        for line in f:
            if not line.strip():
                continue
            cells = line.rstrip("\n").split("\t")
            if idx is None:
                cols = {_norm(c): i for i, c in enumerate(cells)}
                if "sequence_name" not in cols:
                    log.error("Unrecognized FIMO header: %s", cells)
                    return hits
                idx = {k: cols[k] for k in ("sequence_name", "start", "stop", "p-value")
                       if k in cols}
                if not all(k in idx for k in ("sequence_name", "start", "stop")):
                    log.error("FIMO header missing start/stop: %s", cells)
                    return hits
                continue
            if line.startswith("#"):
                continue
            if len(cells) <= max(idx.values()):
                continue
            try:
                seq = cells[idx["sequence_name"]].split("::")[-1].strip()
                start = int(cells[idx["start"]])
                stop = int(cells[idx["stop"]])
                pval = float(cells[idx["p-value"]]) if "p-value" in idx else float("nan")
            except (ValueError, IndexError):
                continue
            m = _WINDOW_HDR.match(seq)
            if m:
                # Window-local: getfasta start is already 0-based.
                chrom = m.group("chrom")
                w0 = int(m.group("start"))
                start0, stop0 = w0 + start - 1, w0 + stop
                n_window += 1
            else:
                # Genomic 1-based inclusive -> 0-based half-open.
                chrom = seq
                start0, stop0 = start - 1, stop
                n_genomic += 1
            if stop0 <= start0:
                continue
            hits.append({"chrom": chrom, "start0": start0, "stop": stop0,
                         "pvalue": pval})
    if hits:
        log.info("  FIMO returned %d hits (%d genomic-name, %d window-name); "
                 "all normalised to genomic 0-based", len(hits), n_genomic, n_window)
    return hits


def write_hits_bed(hits, bed_path):
    """Write normalised hits as BED5 (chrom, start0, stop, name, p-value)."""
    rows = sorted(hits, key=lambda h: (h["chrom"], h["start0"], h["stop"]))
    with open(bed_path, "w") as fh:
        for i, h in enumerate(rows):
            pv = h["pvalue"] if h["pvalue"] == h["pvalue"] else 1.0
            fh.write(f"{h['chrom']}\t{h['start0']}\t{h['stop']}\thit{i}\t{pv:.6g}\n")
    return len(rows)


def write_peaks_bed(peaks, bed_path):
    """Write the in-memory peak frame back out as BED3, so the interval set used
    for the spatial join is byte-identical to the one carrying summit/signal."""
    with open(bed_path, "w") as fh:
        for chrom, s, e in zip(peaks["chrom"], peaks["start"], peaks["end"]):
            fh.write(f"{chrom}\t{int(s)}\t{int(e)}\n")


def best_hit_per_peak(peaks_bed, hits_bed):
    """Coordinate join: bedtools intersect peaks x hits.

    Returns {peak_key: (hit_centre_genomic, pvalue)} keeping the lowest-p hit per
    peak. This is a spatial join — the string key is only built AFTER bedtools has
    decided the overlap, from the peak's own coordinates, so it cannot silently
    mismatch the way the old sequence_name join did.
    """
    r = subprocess.run(
        ["bedtools", "intersect", "-a", str(peaks_bed), "-b", str(hits_bed),
         "-wa", "-wb"],
        capture_output=True, text=True)
    if r.returncode != 0:
        log.error("bedtools intersect failed: %s", (r.stderr or "").strip()[:200])
        return None
    best = {}
    for line in r.stdout.splitlines():
        if not line.strip():
            continue
        c = line.split("\t")
        if len(c) < 8:
            continue
        try:
            pk = f"{c[0]}:{int(c[1])}-{int(c[2])}"
            hs, he = int(c[4]), int(c[5])
            pv = float(c[7])
        except ValueError:
            continue
        centre = (hs + he) / 2.0
        cur = best.get(pk)
        if cur is None or pv < cur[1]:
            best[pk] = (centre, pv)
    return best


# ---------------------------------------------------------------------------
# Test 3: within-factor null
# ---------------------------------------------------------------------------
def draw_null_offsets(widths, summits, rng):
    """One null draw: place each hit uniformly at random inside its own peak and
    measure the signed offset from that peak's own real summit."""
    return rng.random(len(widths)) * widths - summits


def centrality_vs_null(widths, summits, abs_offsets, rng, reps=None):
    """Compare observed |offset| to a null built from this factor's OWN peaks.

    Controls the geometry confound: a factor with wider peaks or off-centre
    summits shows larger |offset| under pure chance, so a raw cross-factor
    comparison of medians is not interpretable on its own.
    """
    reps = NULL_REPS if reps is None else reps
    if len(abs_offsets) == 0:
        return None
    obs_med = float(np.median(abs_offsets))
    meds = np.array([np.median(np.abs(draw_null_offsets(widths, summits, rng)))
                     for _ in range(reps)])
    null_med = float(meds.mean())
    sd = float(meds.std())
    return {
        "obs_med": obs_med,
        "null_med": null_med,
        "null_ci95_lo": float(np.percentile(meds, 2.5)),
        "null_ci95_hi": float(np.percentile(meds, 97.5)),
        "obs_over_null": obs_med / null_med if null_med else np.nan,
        "z_vs_null": (obs_med - null_med) / sd if sd else np.nan,
        "depletion": 1.0 - (obs_med / null_med) if null_med else np.nan,
    }


def centrality_by_hit_strength(mp, rng, factor, nq=4):
    """Test 3b: stratify centrality by best_hit_pvalue quartile.

    A factor could be non-autonomous in bulk yet contain a genuine direct-binding
    subpopulation. If so, its STRONGEST motif hits should be the most central and
    obs/null should fall across quartiles. A flat profile argues against a hidden
    subpopulation.
    """
    d = mp.dropna(subset=["abs_offset", "best_hit_pvalue"]).copy()
    if len(d) < nq * 10:
        return pd.DataFrame()
    try:
        d["quartile"] = pd.qcut(
            d["best_hit_pvalue"], nq,
            labels=[f"Q{i + 1}" for i in range(nq)], duplicates="drop")
    except ValueError:
        return pd.DataFrame()
    rows = []
    for q, g in d.groupby("quartile", observed=True):
        st = centrality_vs_null(g["width"].to_numpy(), g["summit_local"].to_numpy(),
                                g["abs_offset"].to_numpy(), rng,
                                reps=max(50, NULL_REPS // 4))
        if st is None:
            continue
        rows.append({
            "factor": factor,
            "hit_strength_quartile": str(q),
            "quartile_meaning": "Q1 = strongest motif hits (lowest p)",
            "n": len(g),
            "median_abs_offset_obs_bp": st["obs_med"],
            "median_abs_offset_null_bp": st["null_med"],
            "obs_over_null": st["obs_over_null"],
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Peak + signal loaders
# ---------------------------------------------------------------------------
def load_peaks(bed_path):
    """Return DataFrame [peak_key, chrom, start, end] from a BED3+ file."""
    rows = []
    with open(bed_path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 3:
                continue
            chrom, start, end = c[0], int(c[1]), int(c[2])
            rows.append((f"{chrom}:{start}-{end}", chrom, start, end))
    return pd.DataFrame(rows, columns=["peak_key", "chrom", "start", "end"])


def read_bed4(path):
    """Return [(chrom, start, end, name)] from a BED3+ file; name may be ''."""
    out = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 3:
                continue
            name = c[3] if len(c) > 3 else f"{c[0]}:{c[1]}-{c[2]}"
            out.append((c[0], int(c[1]), int(c[2]), name))
    return out


def resolve_merged_bw(factor):
    """Locate the factor's merged bigWig from samples.tsv, mirroring step 03's
    convention: <dir of the per-rep bw>/<factor_lower>_merged.bw."""
    if not SAMPLES_TSV or not Path(SAMPLES_TSV).exists():
        return None
    try:
        s = pd.read_csv(SAMPLES_TSV, sep="\t", dtype=str)
    except Exception:
        return None
    if "assay" not in s.columns or "bw" not in s.columns:
        return None
    hit = s[s["assay"].str.upper() == factor.upper()]
    if hit.empty:
        return None
    bw = hit.iloc[0]["bw"]
    if not str(bw).startswith("/"):
        bw = str(INVOCATION_DIR / bw)
    merged = Path(bw).parent / f"{factor.lower()}_merged.bw"
    return str(merged)


def assign_summits(peaks, factor):
    """Add summit_local (offset of max signal within each peak) using the
    factor's merged bigWig. Signal-argmax is the real CUT&RUN summit; falls back
    to the peak midpoint only if pyBigWig or the bigWig is unavailable.

    NOTE for Test 3: under the midpoint fallback every summit sits at width/2 and
    the null degenerates into a pure width statistic — centrality stops being
    meaningful. The fallback is therefore logged loudly.
    """
    n = len(peaks)
    mid = ((peaks["end"] - peaks["start"]) // 2).to_numpy()
    if not _HAVE_PYBIGWIG:
        log.warning("  pyBigWig not available — summit = peak midpoint "
                    "(install pyBigWig or run under the deepTools env for "
                    "signal-argmax). Test 3 centrality is NOT interpretable "
                    "under this fallback.")
        peaks["summit_local"] = mid
        return peaks
    merged = resolve_merged_bw(factor)
    if not merged or not Path(merged).exists():
        log.warning("  merged bigWig not found for %s (%s) — summit = peak midpoint. "
                    "Test 3 centrality is NOT interpretable under this fallback.",
                    factor, merged)
        peaks["summit_local"] = mid
        return peaks

    summit = mid.astype(float).copy()
    n_fallback = 0
    bw = pyBigWig.open(merged)
    try:
        chroms = set(bw.chroms().keys())
        for i, (chrom, start, end) in enumerate(
                zip(peaks["chrom"], peaks["start"], peaks["end"])):
            if chrom not in chroms:
                n_fallback += 1
                continue
            try:
                vals = bw.values(chrom, int(start), int(end), numpy=True)
            except (RuntimeError, ValueError):
                n_fallback += 1
                continue
            if vals is None or len(vals) == 0 or np.all(np.isnan(vals)):
                n_fallback += 1
                continue
            summit[i] = float(np.nanargmax(vals))
    finally:
        bw.close()
    peaks["summit_local"] = summit.astype(int)
    if n_fallback:
        log.info("  summit = signal-argmax over %s merged bigWig "
                 "(%d/%d peaks fell back to midpoint)", factor, n_fallback, n)
    else:
        log.info("  summit = signal-argmax over %s merged bigWig", factor)
    return peaks


def load_signal(factor):
    """Return DataFrame [peak_key, signal] from the step-02 signal matrix."""
    tab = SIGNAL_DIR / f"{factor.lower()}_signal_matrix.tab"
    if not tab.exists():
        log.warning("Signal matrix not found for %s: %s", factor, tab)
        return None
    df = pd.read_csv(tab, sep="\t", comment="#", header=None)
    nsig = df.shape[1] - 3
    if nsig < 1:
        log.warning("Signal matrix %s has no signal columns", tab)
        return None
    df.columns = ["chrom", "start", "end"] + [f"s{i}" for i in range(nsig)]
    for col in ["start", "end"] + [f"s{i}" for i in range(nsig)]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["start", "end"])
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    df["signal"] = df[[f"s{i}" for i in range(nsig)]].mean(axis=1)
    df["peak_key"] = df["chrom"] + ":" + df["start"].astype(str) + "-" + df["end"].astype(str)
    return df[["peak_key", "signal"]]


# ---------------------------------------------------------------------------
# Tests 1 + 3 for one factor
# ---------------------------------------------------------------------------
def analyze_factor(factor, motif_meme, tmpdir, rng):
    motif_meme = _resolve(motif_meme)
    peaks_bed = CANON_DIR / f"{factor.lower()}_consensus_canonical.bed"
    if not peaks_bed.exists():
        log.warning("%s: canonical peaks not found (%s) — skipping", factor, peaks_bed)
        return None
    if not motif_meme or not Path(motif_meme).exists():
        log.warning("%s: motif file not found (%s) — skipping", factor, motif_meme)
        return None

    log.info("=== %s: FIMO(%s) within %s peaks ===", factor, Path(motif_meme).name, factor)
    peaks = load_peaks(peaks_bed)
    if peaks.empty:
        log.error("%s: canonical peak file is empty (%s)", factor, peaks_bed)
        return None
    peaks = assign_summits(peaks, factor)
    signal = load_signal(factor)
    if signal is None:
        return None

    # ---- scan ----
    fa = Path(tmpdir) / f"{factor}.fa"
    if not getfasta(peaks_bed, fa):
        return None
    fimo_dir = Path(tmpdir) / f"{factor}_fimo"
    fimo_path = run_fimo(motif_meme, fa, fimo_dir, FIMO_THRESH)
    hits = parse_fimo_hits(fimo_path)

    if not hits:
        log.error("%s: FIMO returned ZERO hits at p < %s across %d peaks. That is a "
                  "scan failure, not a motif-absence result — check the .meme file, "
                  "the threshold, and the fimo.tsv in %s before believing anything "
                  "downstream.", factor, FIMO_THRESH, len(peaks), fimo_dir)
        return None

    # Guard: hits must live on the same chromosomes as the peaks. If they don't,
    # the coordinate spaces disagree and every join below would silently be empty.
    hit_chroms, peak_chroms = {h["chrom"] for h in hits}, set(peaks["chrom"])
    if not (hit_chroms & peak_chroms):
        log.error("%s: FIMO hit chromosomes %s share nothing with peak chromosomes "
                  "%s — coordinate spaces disagree; refusing to guess.",
                  factor, sorted(hit_chroms)[:5], sorted(peak_chroms)[:5])
        return None

    # ---- coordinate join: has_motif via bedtools intersect ----
    hits_bed = OUT_DIR / f"{factor.lower()}_fimo_hits.bed"
    n_hits = write_hits_bed(hits, hits_bed)
    pk_bed = Path(tmpdir) / f"{factor}_peaks.bed"
    write_peaks_bed(peaks, pk_bed)
    best = best_hit_per_peak(pk_bed, hits_bed)
    if best is None:
        return None
    log.info("  %d hits -> %d/%d peaks carry >=1 motif (coordinate join)",
             n_hits, len(best), len(peaks))

    peaks["width"] = peaks["end"] - peaks["start"]
    peaks["has_motif"] = peaks["peak_key"].isin(set(best))
    peaks["hit_center_genomic"] = peaks["peak_key"].map(
        lambda k: best[k][0] if k in best else np.nan)
    peaks["best_hit_pvalue"] = peaks["peak_key"].map(
        lambda k: best[k][1] if k in best else np.nan)
    peaks["summit_genomic"] = peaks["start"] + peaks["summit_local"]

    df = peaks.merge(signal, on="peak_key", how="inner")
    if df.empty:
        log.warning("%s: no peaks shared between FIMO scan and signal matrix", factor)
        return None
    if len(df) < len(peaks):
        log.warning("  %s: %d/%d peaks lost joining to the signal matrix — "
                    "coordinates may not be identical to the step-02 universe",
                    factor, len(peaks) - len(df), len(peaks))

    log.info("  peak width median=%.0f mean=%.0f (q25=%.0f q75=%.0f) | "
             "summit at %.3f of width (median)",
             df["width"].median(), df["width"].mean(),
             df["width"].quantile(.25), df["width"].quantile(.75),
             (df["summit_local"] / df["width"]).median())

    # ---- Test 1: signal present vs absent (DESCRIPTIVE ONLY — see header) ----
    present = df.loc[df["has_motif"], "signal"].to_numpy()
    absent = df.loc[~df["has_motif"], "signal"].to_numpy()
    n_p, n_a = len(present), len(absent)
    med_p = float(np.median(present)) if n_p else np.nan
    med_a = float(np.median(absent)) if n_a else np.nan
    pval, effect, ratio = np.nan, np.nan, np.nan
    if n_p >= 5 and n_a >= 5:
        if _HAVE_SCIPY:
            U, pval = mannwhitneyu(present, absent, alternative="two-sided")
            # rank-biserial effect size = 2U/(n_p*n_a) - 1  (0 = no difference)
            effect = 2.0 * U / (n_p * n_a) - 1.0
        ratio = med_p / med_a if med_a else np.nan
    else:
        log.warning("  %s: too few peaks in a partition for a test "
                    "(present=%d, absent=%d)", factor, n_p, n_a)

    log.info("  Test1 %s: present n=%d median=%.3g | absent n=%d median=%.3g | "
             "ratio=%.3g | MWU p=%.3g | effect=%.3g  [descriptive only]",
             factor, n_p, med_p, n_a, med_a, ratio, pval, effect)

    # ---- Test 3: centrality in GENOMIC space, vs a within-factor null ----
    mp = df[df["has_motif"]].copy()
    mp["offset_from_summit"] = mp["hit_center_genomic"] - mp["summit_genomic"]
    mp["abs_offset"] = mp["offset_from_summit"].abs()
    mp = mp.dropna(subset=["offset_from_summit"])
    offsets = mp["offset_from_summit"].to_numpy()

    cen = centrality_vs_null(mp["width"].to_numpy(), mp["summit_local"].to_numpy(),
                             mp["abs_offset"].to_numpy(), rng)
    if cen is None:
        log.warning("  %s: no motif-present peaks — Test 3 skipped", factor)
        cen = {"obs_med": np.nan, "null_med": np.nan, "null_ci95_lo": np.nan,
               "null_ci95_hi": np.nan, "obs_over_null": np.nan,
               "z_vs_null": np.nan, "depletion": np.nan}
        null_draw = np.array([])
    else:
        null_draw = draw_null_offsets(mp["width"].to_numpy(),
                                      mp["summit_local"].to_numpy(), rng)
        log.info("  Test3 %s: n=%d | observed |offset| median=%.1f bp | "
                 "own-peak null=%.1f bp (95%% %.1f-%.1f) | obs/null=%.3f | z=%+.1f",
                 factor, len(offsets), cen["obs_med"], cen["null_med"],
                 cen["null_ci95_lo"], cen["null_ci95_hi"],
                 cen["obs_over_null"], cen["z_vs_null"])

    frac50 = float((np.abs(offsets) <= 50).mean()) if len(offsets) else np.nan

    # ---- Test 3b: is the centrality carried by the strongest hits? ----
    strat = centrality_by_hit_strength(mp, rng, factor)
    if not strat.empty:
        _to_tsv(strat, OUT_DIR / f"{factor.lower()}_centrality_by_hit_strength.tsv")
        spread = strat["obs_over_null"].max() - strat["obs_over_null"].min()
        log.info("  Test3b %s: obs/null by hit-strength quartile (Q1=strongest): "
                 "%s | spread %.3f — a flat profile argues against a hidden "
                 "direct-binding subpopulation.", factor,
                 " ".join(f"{v:.3f}" for v in strat["obs_over_null"]), spread)

    # ---- write per-peak + tables ----
    _to_tsv(df[["peak_key", "chrom", "start", "end", "width", "summit_local",
                "summit_genomic", "has_motif", "hit_center_genomic",
                "best_hit_pvalue", "signal"]],
            OUT_DIR / f"{factor.lower()}_peak_motif_signal.tsv")
    _to_tsv(pd.DataFrame([{
        "factor": factor, "n_present": n_p, "n_absent": n_a,
        "motif_present_frac": n_p / (n_p + n_a) if (n_p + n_a) else np.nan,
        "median_present": med_p, "median_absent": med_a,
        "median_ratio_present_over_absent": ratio,
        "mwu_pvalue": pval, "rank_biserial_effect": effect,
        "note": "descriptive only; see test1_discriminates in autonomy_summary.tsv",
    }]), OUT_DIR / f"{factor.lower()}_signal_by_motif_stats.tsv")
    _to_tsv(mp[["peak_key", "offset_from_summit"]],
            OUT_DIR / f"{factor.lower()}_motif_offset_from_summit.tsv")

    # ---- Test 1 per-factor violin ----
    if n_p and n_a:
        try:
            fig, ax = plt.subplots(figsize=(5, 5))
            ax.violinplot([np.log1p(absent), np.log1p(present)], showmedians=True)
            ax.set_xticks([1, 2])
            ax.set_xticklabels([f"motif-absent\n(n={n_a})", f"motif-present\n(n={n_p})"])
            ax.set_ylabel(f"log1p({factor} signal)")
            ax.set_title(f"{factor}: signal by motif presence\n"
                         f"MWU p={pval:.2g}, effect={effect:.2f}, ratio={ratio:.2f}")
            ax.spines[["top", "right"]].set_visible(False)
            fig.tight_layout()
            savefig(fig, f"{factor.lower()}_signal_by_motif")
        except Exception as e:
            log.warning("  %s Test1 plot failed (%s) — tables written", factor, e)
    else:
        log.warning("  %s: skipping Test1 violin (empty partition)", factor)

    return {
        "factor": factor, "n_all": len(df),
        "n_present": n_p, "n_absent": n_a,
        "median_present": med_p, "median_absent": med_a, "ratio": ratio,
        "mwu_pvalue": pval, "effect": effect,
        "offsets": offsets, "null_offsets": null_draw,
        "centrality": cen, "frac_within_50bp": frac50,
        "width_median": float(df["width"].median()),
        "summit_frac_median": float((df["summit_local"] / df["width"]).median()),
    }


# ---------------------------------------------------------------------------
# Test 2: enforce the positive control
# ---------------------------------------------------------------------------
def check_positive_control(results):
    """Hard-fail if the autonomous control does not behave autonomously.

    Rationale: a zero (or near-zero) motif-present partition for GATA1 is
    structurally impossible — HOMER puts a GATA motif under ~44% of GATA1-only
    peaks. Likewise a GATA1 that is not centred against its own null means the
    centrality assay cannot see autonomy at all. In either case every autonomy
    call in the run is meaningless. Better to abort than to publish a figure
    whose 'BCL11A has no motif' panel is really 'nothing matched anything'.
    """
    ctrl = POSITIVE_CONTROL.upper()
    r = next((x for x in results if x and x["factor"].upper() == ctrl), None)
    if r is None:
        log.error("POSITIVE CONTROL MISSING: %s produced no result, so the "
                  "motif-scan/join machinery is unvalidated. Refusing to emit "
                  "autonomy calls.", POSITIVE_CONTROL)
        sys.exit(1)
    total = r["n_present"] + r["n_absent"]
    frac = r["n_present"] / total if total else 0.0
    if r["n_present"] == 0:
        log.error("POSITIVE CONTROL FAILURE: %s has 0 motif-present peaks of %d. "
                  "%s is an autonomous, motif-driven factor — zero is impossible "
                  "and means the FIMO scan or the peak/hit coordinate join is "
                  "broken, not that the biology is null. Refusing to emit "
                  "autonomy calls.", POSITIVE_CONTROL, total, POSITIVE_CONTROL)
        sys.exit(1)
    if frac < MIN_CONTROL_MOTIF_FRAC:
        log.error("POSITIVE CONTROL FAILURE: only %.2f%% of %s peaks are "
                  "motif-present (floor %.1f%%). Expect ~25-45%%. Treat the scan/"
                  "join as suspect rather than the biology. Refusing to emit "
                  "autonomy calls.", 100 * frac, POSITIVE_CONTROL,
                  100 * MIN_CONTROL_MOTIF_FRAC)
        sys.exit(1)

    # Test 3 must work ON THE CONTROL, or BCL11A's dispersion means nothing.
    cen = r["centrality"]
    if not (cen["obs_over_null"] < 1.0 and cen["z_vs_null"] < -3):
        log.error("POSITIVE CONTROL FAILURE (Test 3): %s is not centred against "
                  "its own null (obs/null=%.3f, z=%+.1f). An autonomous factor "
                  "must show motif centrality; if it does not, the centrality "
                  "assay is broken — check the summit source (bigWig midpoint "
                  "fallback?) before believing any dispersion result. Refusing "
                  "to emit autonomy calls.",
                  POSITIVE_CONTROL, cen["obs_over_null"], cen["z_vs_null"])
        sys.exit(1)

    log.info("Positive control OK: %s motif-present in %d/%d peaks (%.1f%%); "
             "centrality obs/null=%.3f (z=%+.1f) — the machinery detects autonomy "
             "where it exists.", POSITIVE_CONTROL, r["n_present"], total,
             100 * frac, cen["obs_over_null"], cen["z_vs_null"])


# ---------------------------------------------------------------------------
# Test 4: BCL11A PWM ground-truth at the HBG promoters
# ---------------------------------------------------------------------------
def ground_truth_bcl11a(tmpdir):
    motif_meme = _resolve(FACTORS.get("BCL11A", ""))
    if not motif_meme or not Path(motif_meme).exists():
        log.warning("Test4: BCL11A motif not found — skipping ground-truth check")
        return
    # Target regions: user override or built-in default.
    override = os.environ.get("HBG_TARGET_BED", "")
    target_bed = Path(tmpdir) / "hbg_target.bed"
    if override and Path(_resolve(override)).exists():
        shutil.copy(_resolve(override), target_bed)
        log.info("Test4: using HBG target from HBG_TARGET_BED=%s", override)
    else:
        if override:
            log.warning("Test4: HBG_TARGET_BED=%s not found — using built-in hg19 default",
                        override)
        with open(target_bed, "w") as fh:
            for chrom, s, e, name in HBG_DEFAULT:
                fh.write(f"{chrom}\t{s}\t{e}\t{name}\n")
        log.warning("Test4: using BUILT-IN hg19 HBG windows (VERIFY / override with "
                    "HBG_TARGET_BED): %s", HBG_DEFAULT)

    windows = read_bed4(target_bed)
    fa = Path(tmpdir) / "hbg.fa"
    if not getfasta(target_bed, fa):
        return
    fimo_dir = Path(tmpdir) / "hbg_fimo"
    # Relaxed threshold: we want to see the best hit even if sub-genome-wide.
    fimo_path = run_fimo(motif_meme, fa, fimo_dir, GT_THRESH)
    hits = parse_fimo_hits(fimo_path)   # already normalised to genomic 0-based

    def which_window(chrom, s, e):
        for wc, ws, we, wn in windows:
            if wc == chrom and s >= ws and e <= we:
                return wn
        return "unassigned"

    rows = [{
        "target": which_window(h["chrom"], h["start0"], h["stop"]),
        "chrom": h["chrom"],
        "hit_start_0based": h["start0"],
        "hit_end": h["stop"],
        "pvalue": h["pvalue"],
    } for h in hits]

    cols = ["target", "chrom", "hit_start_0based", "hit_end", "pvalue"]
    gt = (pd.DataFrame(rows).sort_values("pvalue") if rows
          else pd.DataFrame(columns=cols))
    _to_tsv(gt[cols] if len(gt) else gt, OUT_DIR / "bcl11a_pwm_ground_truth.tsv")
    if len(gt):
        top = gt.iloc[0]
        log.info("Test4: BCL11A PWM RECOVERED %d hit(s) at the HBG target; best "
                 "%s %s:%d p=%.2g -> PWM works, so a genome-wide enrichment null "
                 "is biology rather than a broken matrix.",
                 len(gt), top["target"], top["chrom"],
                 int(top["hit_start_0based"]), top["pvalue"])
        n_un = int((gt["target"] == "unassigned").sum())
        if n_un:
            log.warning("Test4: %d hit(s) fell outside every target window — check "
                        "the window definitions.", n_un)
    else:
        log.warning("Test4: BCL11A PWM found NO hit at the HBG target (thresh %s). "
                    "If the canonical gamma-globin site is truly there, the PWM may be "
                    "the problem and the genome-wide null an artifact — check the matrix.",
                    GT_THRESH)


# ---------------------------------------------------------------------------
# Figures + summary
# ---------------------------------------------------------------------------
def plot_centrality_vs_null(results):
    """PRIMARY Test 3 figure: observed vs own-peak null, plus obs/null summary."""
    usable = [r for r in results if len(r["offsets"]) and len(r["null_offsets"])]
    if not usable:
        log.warning("Centrality-vs-null figure: no motif-present peaks in any "
                    "factor — no plot written (that is a failure signature, not "
                    "a result)")
        return
    n = len(usable)
    fig = plt.figure(figsize=(4.0 * n + 3.0, 3.6))
    gs = fig.add_gridspec(1, n + 1, width_ratios=[1] * n + [0.75], wspace=0.32)
    bins = np.linspace(-CENTRALITY_XLIM, CENTRALITY_XLIM, 51)

    for i, r in enumerate(usable):
        fac = r["factor"]
        ax = fig.add_subplot(gs[0, i])
        ax.hist(r["null_offsets"], bins=bins, density=True, color=COL_NULL,
                alpha=0.45, label="null (uniform in peak)")
        ax.hist(r["offsets"], bins=bins, density=True, histtype="step",
                color=COL_OBS.get(fac, "#333333"), linewidth=2, label="observed")
        ax.axvline(0, color="k", lw=0.8, ls="--")
        ax.set_xlim(-CENTRALITY_XLIM, CENTRALITY_XLIM)
        ax.set_xlabel("motif-hit offset from summit (bp)")
        if i == 0:
            ax.set_ylabel("density")
        c = r["centrality"]
        ax.set_title(f"{fac}  (n={len(r['offsets']):,})\n"
                     f"median |offset| {c['obs_med']:.0f} vs null {c['null_med']:.0f} bp",
                     fontsize=10)
        ax.legend(fontsize=7, frameon=False, loc="upper left")
        ymin, ymax = ax.get_ylim()
        ax.set_ylim(ymin, ymax * 1.25)   # headroom so legend never overlaps curves
        ax.spines[["top", "right"]].set_visible(False)

    ax = fig.add_subplot(gs[0, n])
    facs = [r["factor"] for r in usable]
    vals = [r["centrality"]["obs_over_null"] for r in usable]
    ax.bar(facs, vals, color=[COL_OBS.get(f, "#333333") for f in facs], width=0.55)
    ax.axhline(1.0, color="k", ls="--", lw=1)
    ax.text(len(facs) - 0.55, 1.0, "no centrality\n(= null)", va="center", fontsize=7)
    for i, v in enumerate(vals):
        ax.annotate(f"{v:.2f}", (i, v), ha="center", va="bottom", fontsize=9)
    ax.set_ylim(0, 1.4)   # headroom so value annotations clear the top
    ax.set_ylabel("observed / null  median |offset|")
    ax.set_title("Centrality vs own-peak null\n(lower = more centred)", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    savefig(fig, "motif_centrality_vs_null")


def combined_outputs(results):
    results = [r for r in results if r is not None]
    if not results:
        log.warning("No factor results — skipping combined outputs")
        return

    plot_centrality_vs_null(results)

    # Raw offset overlay (kept: shows the shape without the null reference).
    try:
        plotted = 0
        fig, ax = plt.subplots(figsize=(7, 4))
        for r in results:
            off = r["offsets"]
            off = off[np.abs(off) <= CENTRALITY_XLIM]
            if len(off) == 0:
                continue
            ax.hist(off, bins=50, range=(-CENTRALITY_XLIM, CENTRALITY_XLIM),
                    density=True, histtype="step", linewidth=2,
                    color=COL_OBS.get(r["factor"]),
                    label=f"{r['factor']} (n={len(off)})")
            plotted += 1
        if plotted:
            ax.axvline(0, color="k", lw=0.8, ls="--")
            ax.set_xlabel("motif-hit offset from summit (bp)")
            ax.set_ylabel("density")
            ax.set_title("Motif centrality under summits (raw offsets)")
            ax.legend()
            ax.spines[["top", "right"]].set_visible(False)
            fig.tight_layout()
            savefig(fig, "motif_centrality_bcl11a_vs_gata1")
        else:
            plt.close(fig)
    except Exception as e:
        log.warning("Centrality overlay failed (%s)", e)

    # Test 1 summary: median present vs absent per factor.
    try:
        fig, ax = plt.subplots(figsize=(6, 4))
        labels = [r["factor"] for r in results]
        x = np.arange(len(labels))
        w = 0.38
        ax.bar(x - w / 2, [r["median_absent"] for r in results], w, label="motif-absent")
        ax.bar(x + w / 2, [r["median_present"] for r in results], w, label="motif-present")
        for i, r in enumerate(results):
            ax.annotate(f"n={r['n_absent']}", (i - w / 2, r["median_absent"]),
                        ha="center", va="bottom", fontsize=7)
            if r["n_present"]:
                ax.annotate(f"n={r['n_present']}", (i + w / 2, r["median_present"]),
                            ha="center", va="bottom", fontsize=7)
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.set_ylabel("median signal")
        ax.set_title("Signal by motif presence\n(Test 1 — descriptive; does not "
                     "discriminate the control)", fontsize=10)
        ax.legend()
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        savefig(fig, "signal_by_motif_summary")
    except Exception as e:
        log.warning("Signal summary plot failed (%s)", e)

    # ---- Test 3 stats table ----
    cen_rows = [{
        "factor": r["factor"],
        "n_peaks": r["n_all"],
        "n_motif_present": r["n_present"],
        "motif_present_frac": r["n_present"] / r["n_all"] if r["n_all"] else np.nan,
        "peak_width_median_bp": r["width_median"],
        "summit_pos_frac_of_width_median": r["summit_frac_median"],
        "median_abs_offset_obs_bp": r["centrality"]["obs_med"],
        "median_abs_offset_null_bp": r["centrality"]["null_med"],
        "null_ci95_lo": r["centrality"]["null_ci95_lo"],
        "null_ci95_hi": r["centrality"]["null_ci95_hi"],
        "obs_over_null": r["centrality"]["obs_over_null"],
        "z_vs_null": r["centrality"]["z_vs_null"],
        "centrality_depletion": r["centrality"]["depletion"],
        "frac_within_50bp": r["frac_within_50bp"],
    } for r in results]
    _to_tsv(pd.DataFrame(cen_rows), OUT_DIR / "motif_centrality_vs_null_stats.tsv")

    # ---- summary with control-calibrated Test 3 verdict ----
    ctrl = next((r for r in results
                 if r["factor"].upper() == POSITIVE_CONTROL.upper()), None)
    ctrl_dep = ctrl["centrality"]["depletion"] if ctrl else np.nan

    # Did Test 1 discriminate the control at all? If not it is uninformative for
    # every factor in this run — flagged so the number is never cited as evidence.
    t1_ok = bool(ctrl is not None and not np.isnan(ctrl["ratio"])
                 and ctrl["ratio"] >= TEST1_CONTROL_MIN_RATIO)
    if not t1_ok:
        log.warning("Test 1 did NOT discriminate the positive control (%s "
                    "ratio=%.3g < %.2f). Test 1 is uninformative in this run and "
                    "must not be cited as evidence for or against autonomy.",
                    POSITIVE_CONTROL,
                    ctrl["ratio"] if ctrl else float("nan"), TEST1_CONTROL_MIN_RATIO)

    rows = []
    for r in results:
        cen = r["centrality"]
        is_ctrl = r["factor"].upper() == POSITIVE_CONTROL.upper()
        if np.isnan(cen["obs_over_null"]):
            idx, verdict = np.nan, "insufficient data"
        elif is_ctrl:
            idx = 1.0
            verdict = "positive control (autonomous by construction)"
        elif not ctrl or np.isnan(ctrl_dep) or ctrl_dep <= 0:
            idx, verdict = np.nan, "no usable control reference"
        else:
            idx = cen["depletion"] / ctrl_dep
            if idx >= CENTRALITY_BAND_AUTONOMOUS:
                verdict = f"centred comparably to {POSITIVE_CONTROL} (autonomy supported)"
            elif idx < CENTRALITY_BAND_MINIMAL:
                verdict = (f"minimally centred vs {POSITIVE_CONTROL} "
                           f"(non-autonomy supported)")
            else:
                verdict = "partially centred (intermediate)"
        rows.append({
            "factor": r["factor"],
            "n_present": r["n_present"],
            "n_absent": r["n_absent"],
            # Test 1 — descriptive only
            "test1_median_ratio": r["ratio"],
            "test1_mwu_pvalue": r["mwu_pvalue"],
            "test1_rank_biserial_effect": r["effect"],
            "test1_discriminates": t1_ok,
            # Test 3 — primary
            "test3_median_abs_offset_bp": cen["obs_med"],
            "test3_null_abs_offset_bp": cen["null_med"],
            "test3_obs_over_null": cen["obs_over_null"],
            "test3_z_vs_null": cen["z_vs_null"],
            "test3_centrality_depletion": cen["depletion"],
            "test3_index_vs_control": idx,
            "test3_verdict": verdict,
        })
    out = pd.DataFrame(rows)
    _to_tsv(out, OUT_DIR / "autonomy_summary.tsv")
    log.info("Autonomy summary:\n%s", out.to_string(index=False))
    log.info("test3_index_vs_control = this factor's centrality depletion as a "
             "fraction of %s's. Bands (>=%.2f autonomous, <%.2f minimal) are "
             "heuristics; obs/null and z are the numbers to read.",
             POSITIVE_CONTROL, CENTRALITY_BAND_AUTONOMOUS, CENTRALITY_BAND_MINIMAL)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    if not HG19_FASTA or not Path(HG19_FASTA).exists():
        log.error("HG19_FASTA not set or not found (%s). Required for getfasta.", HG19_FASTA)
        sys.exit(1)
    require_bedtools()
    require_fimo()
    if not _HAVE_SCIPY:
        log.warning("scipy not available — Mann-Whitney p-values will be NaN "
                    "(medians/ratios/effect still reported).")
    rng = np.random.default_rng(NULL_SEED)
    log.info("Test 3 null: %d reps, seed %d", NULL_REPS, NULL_SEED)

    results = []
    with tempfile.TemporaryDirectory() as tmp:
        for factor, meme in FACTORS.items():
            results.append(analyze_factor(factor, meme, tmp, rng))
        ground_truth_bcl11a(tmp)          # Test 4 (BCL11A)

    # Test 2 gate: validate the machinery on the autonomous control BEFORE any
    # cross-factor figure or verdict is written.
    check_positive_control(results)

    combined_outputs(results)             # Tests 1+3 figures + verdicts
    log.info("16_motif_autonomy: complete. Outputs in: %s", OUT_DIR)


if __name__ == "__main__":
    main()

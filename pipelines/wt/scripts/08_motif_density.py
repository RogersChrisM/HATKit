#!/usr/bin/env python3
"""
08_motif_density.py — per-peak motif count tables from FIMO hits

For each co-occupancy subclass, counts how many BCL11A, GATA1, and NFYA
motif hits fall within each peak. Produces one table per subclass with
columns: peak_id, bcl11a_count, gata1_count, nfya_count.

Also writes a summary table across all subclasses.

Inputs (env):
    RUN_DIR     — pipeline run directory
    VERBOSE     — "true" / "false"

FIMO hit TSVs expected at:
    ${RUN_DIR}/07_fimo_hits/<subclass>_<MOTIF>_fimo/fimo.txt

Outputs -> ${RUN_DIR}/08_motif_density/
    <subclass>_motif_counts.tsv
    all_subclasses_motif_density_summary.tsv

Depends on: 07_motif_scanning

Revised 2026-06-25: locate the FIMO sequence-name column from the header (works
for both fimo.tsv and legacy fimo.txt); accept either filename; fix a NameError
in the missing-file path; normalize bedtools getfasta -name doubling.
"""

import os
import sys
import csv
import logging
from collections import defaultdict
from pathlib import Path

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logging.basicConfig(
    level=logging.DEBUG if os.environ.get("VERBOSE", "false") == "true" else logging.INFO,
    format="[%(asctime)s] [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%dT%H:%M:%S",
)
log = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
RUN_DIR = Path(os.environ["RUN_DIR"])
FIMO_DIR = RUN_DIR / "07_fimo_hits"
OUT_DIR  = RUN_DIR / "08_motif_density"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SUBCLASSES = [
    "bcl11a_only", "gata1_only", "nfya_only",
    "bcl11a_gata1", "bcl11a_nfya", "gata1_nfya",
    "bcl11a_gata1_nfya",
]
MOTIFS = ["BCL11A", "GATA1", "NFYA"]

# ---------------------------------------------------------------------------
# Parse FIMO output -> {peak_id: hit_count}
# Works for both modern fimo.tsv (motif_id, motif_alt_id, sequence_name, ...) and
# legacy fimo.txt (pattern_name, sequence_name, ...) by locating the
# sequence-name column from the header rather than assuming a fixed index.
# sequence_name is the peak ID (from -name in bedtools getfasta).
# ---------------------------------------------------------------------------
def find_fimo_file(fimo_dir):
    """MEME >=5 writes fimo.tsv; older MEME writes fimo.txt. Return whichever
    exists (preferring .tsv), else None."""
    for fn in ("fimo.tsv", "fimo.txt"):
        p = fimo_dir / fn
        if p.exists():
            return p
    return None


def _norm(cell):
    """Normalize a header cell: drop leading '#', lowercase, spaces -> underscores."""
    return cell.lstrip("#").strip().lower().replace(" ", "_")


def parse_fimo(fimo_path):
    """Return {peak_id: count} for all hits in a FIMO output file."""
    counts = defaultdict(int)
    if fimo_path is None or not fimo_path.exists():
        log.warning("FIMO output not found: %s", fimo_path)
        return counts

    seq_idx = None
    with open(fimo_path) as f:
        for line in f:
            if not line.strip():
                continue
            cells = line.rstrip("\n").split("\t")
            if seq_idx is None:
                # First non-blank line is the header (may start with '#' in
                # legacy fimo.txt). Locate the sequence-name column.
                cols = {_norm(c): i for i, c in enumerate(cells)}
                if "sequence_name" in cols:
                    seq_idx = cols["sequence_name"]
                    continue
                log.error("Unrecognized FIMO header in %s: %s", fimo_path, cells)
                return counts
            if line.startswith("#"):     # trailing provenance block in fimo.tsv
                continue
            if len(cells) <= seq_idx:
                continue
            # Normalize bedtools getfasta -name doubling (name::chr:start-end)
            peak_id = cells[seq_idx].split("::")[-1]
            counts[peak_id] += 1
    return counts


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
summary_rows = []

for subclass in SUBCLASSES:
    log.info("Processing subclass: %s", subclass)

    # Load hit counts for each motif
    motif_counts = {}
    for motif in MOTIFS:
        fimo_file = find_fimo_file(FIMO_DIR / f"{subclass}_{motif}_fimo")
        motif_counts[motif] = parse_fimo(fimo_file)
        log.debug("  %s x %s: %d peaks with hits", subclass, motif, len(motif_counts[motif]))

    # Union of all peak IDs seen across any motif for this subclass
    all_peaks = set()
    for mc in motif_counts.values():
        all_peaks.update(mc.keys())

    if not all_peaks:
        log.warning("No FIMO hits found for subclass %s — writing empty table", subclass)

    # Write per-subclass table
    out_tsv = OUT_DIR / f"{subclass}_motif_counts.tsv"
    rows_written = 0
    with open(out_tsv, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["peak_id", "bcl11a_count", "gata1_count", "nfya_count"])
        for peak_id in sorted(all_peaks):
            b = motif_counts["BCL11A"].get(peak_id, 0)
            g = motif_counts["GATA1"].get(peak_id, 0)
            n = motif_counts["NFYA"].get(peak_id, 0)
            writer.writerow([peak_id, b, g, n])
            rows_written += 1

    log.info("  Written: %s (%d peaks)", out_tsv, rows_written)

    # Accumulate summary stats
    total_b = sum(motif_counts["BCL11A"].values())
    total_g = sum(motif_counts["GATA1"].values())
    total_n = sum(motif_counts["NFYA"].values())
    summary_rows.append({
        "subclass":          subclass,
        "n_peaks_any_motif": rows_written,
        "total_bcl11a_hits": total_b,
        "total_gata1_hits":  total_g,
        "total_nfya_hits":   total_n,
    })

# Write cross-subclass summary
summary_tsv = OUT_DIR / "all_subclasses_motif_density_summary.tsv"
with open(summary_tsv, "w", newline="") as f:
    writer = csv.DictWriter(f, delimiter="\t",
                            fieldnames=["subclass", "n_peaks_any_motif",
                                        "total_bcl11a_hits", "total_gata1_hits",
                                        "total_nfya_hits"])
    writer.writeheader()
    writer.writerows(summary_rows)

log.info("Summary table: %s", summary_tsv)
log.info("08_motif_density: complete. Outputs in: %s", OUT_DIR)

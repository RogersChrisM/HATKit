#!/usr/bin/env python3
"""
19_motif_scan.py
Literal motif scan of the canonical KO-gained set (step 17) for the BCL11A
motif, within peak spans. Emits a per-peak count + presence flag keyed on
peakID for the freeze step.

Method (parallels the cryptic-paper string_search.py where it matters, fixes
where it was wrong):
  - peak-span restriction: bedtools getfasta on gained_set.bed, so the search
    space is exactly each peak's sequence (no flanking contamination).
  - the IUPAC motif is expanded to its concrete DNA words; if orientation=both,
    the reverse complements are added and the union is DEDUPLICATED. Each
    position is then tested once against that set.
  - reverse strand: PROPER reverse complement (string_search.py used a base-wise
    complement WITHOUT reversal, and silently dropped IUPAC bracket classes;
    both are corrected here). Searching fwd + RC on the + strand == searching
    the motif on both strands.

  orientation = both     -> forward + reverse-complement (default, recommended)
              = forward  -> + strand only

WHY DEDUPLICATION MATTERS -- THIS WAS A BUG
    TGGCCA IS ITS OWN REVERSE COMPLEMENT. The previous version compiled the
    forward and RC patterns separately and summed two independent findall()
    calls:
        fwd TG[AG]CCA -> {TGACCA, TGGCCA}
        rc  TGG[CT]CA -> {TGGCCA, TGGTCA}
    TGGCCA is in BOTH, so every TGGCCA site scored TWICE -- one physical site,
    two counts. bcl11a_motif_count was inflated for the G-spelling only, which
    also biased any TGACCA-vs-TGGCCA comparison. The presence flag was
    unaffected (it only tests count > 0).

    The deduplicated set for the default TGRCCA is three words:
        {TGACCA, TGGCCA, TGGTCA}
    TGGCCA appears once because scanning the + strand for a palindrome already
    catches both orientations. TGGTCA is TGACCA on the minus strand.

    Note this makes the pattern set the SAME as the regex TG[AG]CCA|TGG[CT]CA
    would match; a regex alternation collapses at a position where both
    alternatives match, which is why the regex and the summed-findall disagreed.

SCANNING
    Sliding window with set membership, one test per position -- so a site is
    counted once no matter how many patterns it satisfies, and OVERLAPPING
    occurrences are found (re.finditer resumes past the end of a match and would
    miss them). For TGRCCA this is moot: none of the three words can overlap
    itself or another (no prefix equals a suffix). It matters if BCL11A_MOTIF is
    ever set to a self-overlapping motif.

    The sequence is upper-cased before matching. hg19.fa is SOFT-MASKED -- repeat
    regions are lowercase. The previous version survived this only via
    re.IGNORECASE; a case-sensitive set lookup without .upper() would silently
    drop every hit in a repeat.

NOTE on Chapter-5 parity: because the cryptic n=94 motif call used the
complement-not-RC behavior, this corrected scan is not byte-identical to it
(it will recover true minus-strand hits the old pass missed, so motif-positive
counts can only rise). Counts here are also lower than the previous KO run,
which double-counted TGGCCA. If the n=94 'motif present' set must match
exactly, re-run the miniAID motif call with this script. Flagging, not
deciding.

Inputs (env via pipeline.config):
    GAINED_SET           ${RUN_DIR}/17_gained_set/gained_set.bed
    HG19_FASTA
    BCL11A_MOTIF         IUPAC string (default TGRCCA)
    MOTIF_ORIENTATION    both | forward (default both)

Outputs (to STEP_OUT_DIR):
    motif_by_peak.tsv    peakID, bcl11a_motif_count, bcl11a_motif (0/1)
"""

import os
import subprocess
import tempfile
from itertools import product

import pandas as pd

# ── IUPAC handling ────────────────────────────────────────────────────────────
IUPAC_REGEX = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]",
    "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
}
IUPAC_COMP = {
    "A": "T", "T": "A", "C": "G", "G": "C",
    "R": "Y", "Y": "R", "S": "S", "W": "W",
    "K": "M", "M": "K", "B": "V", "V": "B",
    "D": "H", "H": "D", "N": "N",
}
IUPAC_BASES = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
    "H": "ACT", "V": "ACG", "N": "ACGT",
}


def iupac_to_regex(motif):
    motif = motif.strip().upper()
    bad = [c for c in motif if c not in IUPAC_REGEX]
    if bad:
        raise ValueError(
            f"BCL11A_MOTIF must be IUPAC codes (e.g. TGRCCA); offending: {bad}")
    return "".join(IUPAC_REGEX[c] for c in motif)


def reverse_complement_iupac(motif):
    """Proper RC at the IUPAC level: reverse, then complement each code."""
    return "".join(IUPAC_COMP[c] for c in reversed(motif.strip().upper()))


def expand_iupac(motif):
    """Every concrete DNA word the IUPAC pattern matches."""
    return {"".join(w) for w in product(*[IUPAC_BASES[c] for c in motif])}


def revcomp(dna):
    return dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# ── Paths / params ────────────────────────────────────────────────────────────
RUN_DIR = os.environ.get("RUN_DIR", ".")
OUT = os.environ.get(
    "STEP_OUT_DIR",
    os.path.join(RUN_DIR, os.path.basename(os.path.abspath(__file__)).replace(".py", "")),
)
os.makedirs(OUT, exist_ok=True)

GAINED_SET  = os.environ.get("GAINED_SET", os.path.join(RUN_DIR, "17_gained_set", "gained_set.bed"))
FASTA       = os.environ.get("HG19_FASTA", os.path.join(os.path.expanduser("~"), "hg19.fa"))
MOTIF       = os.environ.get("BCL11A_MOTIF", "TGRCCA").strip().upper()
ORIENTATION = os.environ.get("MOTIF_ORIENTATION", "both").strip().lower()

if not os.path.exists(GAINED_SET):
    raise FileNotFoundError(f"gained_set.bed not found: {GAINED_SET}\nRun step 17 first.")
if not os.path.exists(FASTA):
    raise FileNotFoundError(f"FASTA not found: {FASTA}")

iupac_to_regex(MOTIF)          # validation only: rejects non-IUPAC characters
if ORIENTATION not in ("both", "forward"):
    raise ValueError(f"MOTIF_ORIENTATION must be 'both' or 'forward', got {ORIENTATION!r}")

FWD_WORDS = expand_iupac(MOTIF)
if ORIENTATION == "both":
    rc_motif = reverse_complement_iupac(MOTIF)
    RC_WORDS = {revcomp(w) for w in FWD_WORDS}
    PATTERNS = FWD_WORDS | RC_WORDS          # <- the deduplication
else:
    rc_motif, RC_WORDS = None, set()
    PATTERNS = set(FWD_WORDS)

K = len(MOTIF)
if any(len(w) != K for w in PATTERNS):
    raise ValueError("all expanded words must be the motif length")

print(f"Motif: {MOTIF}  (orientation={ORIENTATION})")
print(f"  forward words : {sorted(FWD_WORDS)}")
if ORIENTATION == "both":
    print(f"  RC motif      : {rc_motif}")
    print(f"  RC words      : {sorted(RC_WORDS)}")
    shared = sorted(FWD_WORDS & RC_WORDS)
    if shared:
        print(f"  PALINDROMIC   : {shared} — its own reverse complement; counted ONCE "
              f"(the previous version counted these twice)")
print(f"  scanning {len(PATTERNS)} deduplicated word(s): {sorted(PATTERNS)}")


# ── Extract peak sequences (peak-span restriction) ────────────────────────────
def get_fasta(bed, fasta, tmp):
    out = os.path.join(tmp, "peaks.fa")
    # -nameOnly: header is the peakID (col4 of gained_set.bed)
    r = subprocess.run(
        ["bedtools", "getfasta", "-nameOnly", "-fi", fasta, "-bed", bed, "-fo", out],
        capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"bedtools getfasta failed:\n{r.stderr}")
    return out


def parse_fasta(path):
    pid, seq = None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if pid is not None:
                yield pid, "".join(seq)
            # strip trailing strand annotation some bedtools versions add: name(+)
            pid = line[1:].split("(")[0].split("::")[0]
            seq = []
        else:
            seq.append(line)
    if pid is not None:
        yield pid, "".join(seq)


# ── Scan ──────────────────────────────────────────────────────────────────────
with tempfile.TemporaryDirectory() as tmp:
    fa = get_fasta(GAINED_SET, FASTA, tmp)
    rows = []
    per_word = {w: 0 for w in PATTERNS}
    for pid, seq in parse_fasta(fa):
        # hg19.fa is soft-masked: upper-case or every repeat-region hit is lost.
        seq = seq.upper()
        count = 0
        for i in range(len(seq) - K + 1):
            w = seq[i:i + K]
            if w in PATTERNS:          # ONE test per position -> no double count
                count += 1
                per_word[w] += 1
        rows.append({"peakID": pid, "bcl11a_motif_count": count,
                     "bcl11a_motif": int(count > 0)})

res = pd.DataFrame(rows)
out_path = os.path.join(OUT, "motif_by_peak.tsv")
res.to_csv(out_path, sep="\t", index=False)

n = len(res)
n_pos = int(res["bcl11a_motif"].sum())
print(f"\nScanned {n} gained peaks")
print(f"  motif-positive: {n_pos} ({n_pos / n * 100:.1f}%)" if n else "  no peaks")
print(f"  total hits    : {int(res['bcl11a_motif_count'].sum())}")
print("\n  per-word breakdown (each site counted once):")
for w in sorted(per_word, key=lambda x: -per_word[x]):
    tag = ""
    if ORIENTATION == "both":
        if w in FWD_WORDS and w in RC_WORDS:
            tag = "  (palindrome: both strands, counted once)"
        elif w in RC_WORDS:
            tag = f"  (= {revcomp(w)} on the minus strand)"
    print(f"    {w}  {per_word[w]:>6}{tag}")
print(f"\nSaved: {out_path}")
print("\n19_motif_scan complete.")

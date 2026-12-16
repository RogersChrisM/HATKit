#!/usr/bin/env bash
# =============================================================================
# 000_edit_check.sh -- BCL11A edit transcription / NMD-escape check (step 000)
#
# Runs FIRST. This is a gate on clone identity: if the clones are not what they
# are labelled, nothing downstream in this pipeline means anything.
#
# QUESTION
#   The KO51/KO56 edits are frameshifts in BCL11A exon 2 (11 bp, 11 bp, 2 bp --
#   all 2 mod 3). A frameshift there should trigger nonsense-mediated decay and
#   drop BCL11A mRNA. The DGE tables say it did not (model logFC +0.26 KO51,
#   +0.21 KO56; q 0.131 / 0.027). Is the edited, PTC-bearing transcript
#   actually present in the clones' mRNA?
#
# METHOD -- alignment-free
#   Each allele creates a novel 20-mer straddling its deletion junction which
#   exists in no other allele. Count reads containing each. No aligner, no
#   index, no BAM: one streaming decompress per fastq, awk to keep sequence
#   lines only, grep -F (Aho-Corasick, one pass for all probes).
#
#   This is deliberately NOT alignment. A read carrying an 11 bp deletion can
#   soft-clip or mismatch against a WT reference and be filtered before you see
#   it -- the same blindness that produced the misleading TPM row. A k-mer is
#   either present or it is not.
#
# OUTPUTS (STEP_OUT_DIR)
#   edit_check_counts.tsv    per sample x probe read counts + library size
#   edit_check_summary.tsv   per sample allele fractions + verdict
#   edit_check_manifest.tsv  cache key: inputs + probe set
#
# CACHING
#   Counts depend only on (fastq set, probe set), neither of which changes
#   between runs. Results are cached OUTSIDE the dated run dir and symlinked
#   in, keyed by a .inputs manifest, exactly like step 15. Delete
#   EDIT_CHECK_CACHE_DIR to force a rescan.
#
# CAVEATS -- read them before quoting a number
#   * BCL11A runs ~5 TPM. Expect TENS of junction-spanning reads per replicate,
#     not hundreds. Good for presence/absence and a rough allele fraction; not
#     for precise quantification. Use the pooled per-clone fraction.
#   * Reads are paired and mates overlap at typical RNA insert sizes, so one
#     fragment can contribute two observations. Counts are READ observations,
#     not fragments. Allele FRACTIONS are unaffected (all alleles inflate
#     equally); absolute counts are inflated. Set EDIT_CHECK_READS=R1 for
#     fragment-like counts at the cost of sensitivity.
# =============================================================================
set -euo pipefail

STEP_NAME="000_edit_check"

# ── Config (wrapper exports these; defaults let the step run standalone) ─────
OUT="${STEP_OUT_DIR:-./${STEP_NAME}}"
CACHE_DIR="${EDIT_CHECK_CACHE_DIR:-./edit_check_cache}"
READS="${EDIT_CHECK_READS:-both}"        # both | R1
GATE="${EDIT_CHECK_GATE:-0}"             # 1 = fail the pipeline on a red flag
THREADS_CFG="${EDIT_CHECK_THREADS:-}"    # blank = auto (max/2, floor 1)

# Sample label -> fastq glob. WT is OPTIONAL but is the negative control.
declare -A FASTQ=(
  [WT_rep1]="${RNA_FASTQ_WT_1:-}"
  [WT_rep2]="${RNA_FASTQ_WT_2:-}"
  [KO51_rep1]="${RNA_FASTQ_KO51_1:-}"
  [KO51_rep2]="${RNA_FASTQ_KO51_2:-}"
  [KO56_rep1]="${RNA_FASTQ_KO56_1:-}"
  [KO56_rep2]="${RNA_FASTQ_KO56_2:-}"
)
ORDER=(WT_rep1 WT_rep2 KO51_rep1 KO51_rep2 KO56_rep1 KO56_rep2)

# The WT reference window and each allele's deletion, as DECLARED DATA. The
# self-check reconstructs every allele from these and re-derives the deletion
# sizes and reading frames at runtime -- so the numbers quoted in the chapter
# are recomputed on every run rather than trusted from a slide.
# Deletion coords are 1-based, inclusive, in WT-window coordinates.
EDIT_WT_WINDOW="${EDIT_WT_WINDOW:-CCAGACCACGGCCCGTTGGGAGCTCCAGAAGGGGATCATGAC}"
EDIT_ALLELE_DELS="${EDIT_ALLELE_DELS:-KO51:9-19;KO56_a1:13-23;KO56_a2:14-15}"

# Optional deep verification against the genome (needs samtools + a GENCODE
# GTF). Off by default so a normal run carries no extra dependencies. Re-derives
# the exon context from scratch: that the window is fully INSIDE an exon (if it
# straddled a boundary the anchor would be partly intronic, which is a rival
# explanation for any exon-level deficit), the exon's length mod 3, and which
# exon carries the ATG.
EDIT_CHECK_VERIFY_GENOME="${EDIT_CHECK_VERIFY_GENOME:-0}"
EDIT_GTF="${GENCODE_GTF:-${HOME}/rgtdata/hg19/gencode.v19.annotation.gtf}"
EDIT_FASTA="${HG19_FASTA:-${HOME}/hg19.fa}"
EDIT_GENE="${EDIT_GENE:-BCL11A}"
EDIT_TRANSCRIPT="${EDIT_TRANSCRIPT:-BCL11A-001}"

# Probes: declared data, overridable from pipeline.config. fwd|revcomp.
declare -A PROBE=(
  [WT_unedited]="${EDIT_PROBE_WT:-CACGGCCCGTTGGGAGCTCC|GGAGCTCCCAACGGGCCGTG}"
  [KO51]="${EDIT_PROBE_KO51:-CCAGACCAGAGCTCCAGAAG|CTTCTGGAGCTCTGGTCTGG}"
  [KO56_a1]="${EDIT_PROBE_KO56_A1:-AGACCACGGCTCCAGAAGGG|CCCTTCTGGAGCCGTGGTCT}"
  [KO56_a2]="${EDIT_PROBE_KO56_A2:-GACCACGGCCTTGGGAGCTC|GAGCTCCCAAGGCCGTGGTC}"
  [ANCHOR]="${EDIT_PROBE_ANCHOR:-TCCAGAAGGGGATCATGAC|GTCATGATCCCCTTCTGGA}"
)
PORDER=(WT_unedited KO51 KO56_a1 KO56_a2 ANCHOR)
# ANCHOR is not an allele -- it sits downstream of every deletion and is present
# in all of them. Excluded from allele arithmetic; used only as the denominator
# for allele coverage.
ALLELE_PROBES=(WT_unedited KO51 KO56_a1 KO56_a2)

# Which allele legitimately belongs to which clone. Anything else is a red flag.
declare -A EXPECT=(
  [WT_rep1]="WT_unedited"    [WT_rep2]="WT_unedited"
  [KO51_rep1]="KO51"         [KO51_rep2]="KO51"
  [KO56_rep1]="KO56_a1 KO56_a2" [KO56_rep2]="KO56_a1 KO56_a2"
)

log()  { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
warn() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] WARNING: $*" >&2; }

mkdir -p "$OUT" "$CACHE_DIR"

# ── Threads: max/2, floor 1. Honour LSF's allocation over the host's cores. ──
resolve_threads() {
    local n
    if [[ -n "$THREADS_CFG" ]]; then
        echo "$THREADS_CFG"; return
    fi
    if [[ -n "${LSB_DJOB_NUMPROC:-}" ]]; then
        n="$LSB_DJOB_NUMPROC"
    elif command -v nproc > /dev/null 2>&1; then
        n=$(nproc)
    else
        n=1
    fi
    n=$(( n / 2 ))
    if [[ "$n" -lt 1 ]]; then n=1; fi
    echo "$n"
}
THREADS=$(resolve_threads)

# ── Probe self-check: a probe matching two alleles would be worthless ────────
log "verifying edit definitions and probe specificity"
export EDIT_WT_WINDOW EDIT_ALLELE_DELS
"${PYTHON_BIN:-python3}" - << 'PY' || { echo "FATAL: self-check failed" >&2; exit 1; }
import os, sys

WT = os.environ["EDIT_WT_WINDOW"]
spec = os.environ["EDIT_ALLELE_DELS"]

# Reconstruct each allele from WT + its deletion. Deletion sizes are DERIVED
# here, not copied off a slide -- counting dashes in a figure is how you get
# "~12 bp, in-frame" for something that is 11 bp and a frameshift.
alleles = {"WT": WT}
print(f"  WT window: {len(WT)} bp  {WT}")
print(f"  {'allele':<9} {'del(1-based)':>13} {'size':>5} {'mod3':>5}  {'frame':<11} deleted")
ok = True
frames = set()
for item in spec.split(";"):
    name, rng = item.split(":")
    a, b = (int(x) for x in rng.split("-"))
    if not (1 <= a <= b <= len(WT)):
        print(f"  {name}: deletion {a}-{b} outside the {len(WT)} bp window"); ok = False; continue
    alleles[name] = WT[:a-1] + WT[b:]
    size = b - a + 1
    frame = "IN-FRAME" if size % 3 == 0 else "FRAMESHIFT"
    frames.add(size % 3)
    print(f"  {name:<9} {rng:>13} {size:>5} {size%3:>5}  {frame:<11} {WT[a-1:b]}")

if len(frames) == 1 and frames != {0}:
    print(f"  -> every allele is {frames.pop()} mod 3: all clones converge on the SAME")
    print(f"     downstream reading frame despite carrying different indels.")

# Flank uniqueness: if a flank recurred, the deletion could not be pinned.
for name, seq in alleles.items():
    if name == "WT":
        continue
    if WT.count(seq[:8]) != 1:
        print(f"  {name}: 5' flank is not unique in the window -- deletion not pinnable"); ok = False

# Probe specificity. Junction probes must hit exactly their own allele; the
# anchor is worthless unless it hits EVERY allele, so assert that too.
env = {"WT_unedited": ("EDIT_PROBE_WT", "CACGGCCCGTTGGGAGCTCC", ["WT"]),
       "KO51":        ("EDIT_PROBE_KO51", "CCAGACCAGAGCTCCAGAAG", ["KO51"]),
       "KO56_a1":     ("EDIT_PROBE_KO56_A1", "AGACCACGGCTCCAGAAGGG", ["KO56_a1"]),
       "KO56_a2":     ("EDIT_PROBE_KO56_A2", "GACCACGGCCTTGGGAGCTC", ["KO56_a2"]),
       "ANCHOR":      ("EDIT_PROBE_ANCHOR", "TCCAGAAGGGGATCATGAC",
                       ["WT", "KO51", "KO56_a1", "KO56_a2"])}
print()
for name, (var, default, expect) in env.items():
    seq = os.environ.get(var, "").split("|")[0] or default
    hits = [a for a in alleles if seq in alleles[a]]
    if sorted(hits) != sorted(expect):
        print(f"  {name}: probe {seq} matches {hits}, expected {expect}"); ok = False

# rc must be the actual reverse complement, not a typo.
rc = lambda x: x.translate(str.maketrans("ACGT", "TGCA"))[::-1]
for name, (var, default, _) in env.items():
    v = os.environ.get(var, "")
    if "|" in v:
        f, r = v.split("|", 1)
        if rc(f) != r:
            print(f"  {name}: declared revcomp {r} != rc({f}) = {rc(f)}"); ok = False

# Probes may OVERLAP each other (the anchor overlaps every junction probe).
# That is fine for the awk counter and fatal for a non-overlapping matcher --
# record it so nobody 'optimises' back to grep -o.
print("  probe specificity: each junction probe hits exactly its own allele; "
      "anchor hits all")
print("  NOTE: the anchor OVERLAPS every junction probe. Counting MUST be "
      "per-probe-independent")
print("        (awk index), never a single non-overlapping pass (grep -o).")
raise SystemExit(0 if ok else 1)
PY

# ── Optional: re-derive the exon context from the genome ─────────────────────
if [[ "${EDIT_CHECK_VERIFY_GENOME}" == "1" ]]; then
    log "verifying exon context against ${EDIT_FASTA}"
    if ! command -v samtools > /dev/null 2>&1; then
        warn "samtools not on PATH -- skipping genome verification"
    elif [[ ! -s "${EDIT_GTF}" ]]; then
        warn "GTF not found (${EDIT_GTF}) -- skipping genome verification"
    else
        export EDIT_GTF EDIT_FASTA EDIT_GENE EDIT_TRANSCRIPT EDIT_WT_WINDOW
        "${PYTHON_BIN:-python3}" - << 'PY' || warn "genome verification reported problems"
import os, subprocess, sys

gtf, fa = os.environ["EDIT_GTF"], os.environ["EDIT_FASTA"]
gene, tx = os.environ["EDIT_GENE"], os.environ["EDIT_TRANSCRIPT"]
W = os.environ["EDIT_WT_WINDOW"]
rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]

exons, start_codon = [], None
with open(gtf) as fh:
    for line in fh:
        if f'gene_name "{gene}"' not in line:
            continue
        f = line.rstrip("\n").split("\t")
        if f'transcript_name "{tx}"' not in f[8]:
            continue
        if f[2] == "exon":
            n = f[8].split('exon_number ')[1].split(';')[0].strip().strip('"')
            exons.append((int(n), f[0], int(f[3]), int(f[4]), f[6]))
        elif f[2] == "start_codon":
            start_codon = (f[0], int(f[3]), int(f[4]))
if not exons:
    print(f"  {gene}/{tx} not found in {gtf}"); raise SystemExit(1)
exons.sort()

def seq_of(c, a, b, strand):
    r = subprocess.run(["samtools", "faidx", fa, f"{c}:{a}-{b}"],
                       capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"samtools faidx failed: {r.stderr.strip()[:120]}")
    s = "".join(r.stdout.split("\n")[1:]).upper()
    return rc(s) if strand == "-" else s

print(f"  {gene} / {tx}: {len(exons)} exons, strand {exons[0][4]}")
print(f"  {'exon':>4} {'coords':>26} {'len':>6} {'mod3':>5}  window")
hit = None
for n, c, a, b, strand in exons:
    s = seq_of(c, a, b, strand)
    where = "-"
    if W in s:
        where = f"INSIDE at {s.find(W)} (of {len(s)}), {len(s)-s.find(W)-len(W)} bp to 3' end"
        hit = (n, s, s.find(W))
    print(f"  {n:>4} {c+':'+str(a)+'-'+str(b):>26} {len(s):>6} {len(s)%3:>5}  {where}")

if hit is None:
    print("\n  *** the WT window is in NO exon of this transcript. It straddles an")
    print("      exon/intron boundary or is intronic -- so the anchor is partly")
    print("      intronic and any exon-level count is confounded by pre-mRNA. ***")
    raise SystemExit(1)

n, s, off = hit
print(f"\n  window is fully INSIDE exon {n}: mRNA positions {off+1}-{off+len(W)} "
      f"of {len(s)}. Both boundaries clear.")
print(f"  exon {n} length {len(s)} bp, mod 3 = {len(s)%3}"
      f"  -> skipping it would be {'IN-FRAME' if len(s)%3==0 else 'a FRAMESHIFT'}")

if start_codon:
    c, a, b = start_codon
    in_exon = [e[0] for e in exons if e[2] <= a <= e[3]]
    print(f"  start codon {c}:{a}-{b} lies in exon {in_exon[0] if in_exon else '?'}")
    if in_exon and in_exon[0] != n:
        print(f"  -> the ATG is NOT in the edited exon, so skipping exon {n} keeps the")
        print(f"     start codon: an in-frame skip yields an INTERNAL DELETION, not a null.")
    elif in_exon:
        print(f"  -> the ATG is IN the edited exon: skipping it removes the start codon.")
PY
    fi
fi

# ── Resolve inputs ───────────────────────────────────────────────────────────
TASKS=$(mktemp)
trap 'rm -f "$TASKS"' EXIT
PRESENT=()
n_missing=0

for s in "${ORDER[@]}"; do
    glob="${FASTQ[$s]}"
    if [[ -z "$glob" ]]; then
        if [[ "$s" == WT_* ]]; then
            warn "$s: no fastq configured. WT is the NEGATIVE CONTROL -- without it a KO junction appearing in the wrong sample cannot be distinguished from index hopping. Set RNA_FASTQ_WT_1/2 in pipeline.config."
        else
            warn "$s: no fastq configured (RNA_FASTQ_${s})"
        fi
        n_missing=$(( n_missing + 1 ))
        continue
    fi
    files=$(ls $glob 2>/dev/null || true)
    if [[ -z "$files" ]]; then
        warn "$s: glob matched nothing -> $glob"
        n_missing=$(( n_missing + 1 ))
        continue
    fi
    if [[ "$READS" == "R1" ]]; then
        files=$(echo "$files" | grep '_R1_' || true)
    fi
    n_files=$(echo "$files" | wc -l)
    log "  $s: $n_files file(s)"
    while IFS= read -r f; do
        printf '%s\t%s\n' "$s" "$f" >> "$TASKS"
    done <<< "$files"
    PRESENT+=("$s")
done

if [[ "${#PRESENT[@]}" -eq 0 ]]; then
    echo "FATAL: no fastqs resolved for any sample. Set the RNA_FASTQ_* block in pipeline.config." >&2
    exit 1
fi

# ── Cache key: inputs (path,size,mtime) + probe set + read mode ──────────────
MANIFEST="${OUT}/edit_check_manifest.tsv"
{
    printf 'kind\tkey\tvalue\n'
    printf 'mode\treads\t%s\n' "$READS"
    printf 'mode\tcounter\tawk_index_independent_v2\n'
    for p in "${PORDER[@]}"; do
        printf 'probe\t%s\t%s\n' "$p" "${PROBE[$p]}"
    done
    while IFS=$'\t' read -r s f; do
        printf 'fastq\t%s\t%s|%s|%s\n' "$s" "$f" \
            "$(stat -c %s "$f" 2>/dev/null || echo 0)" \
            "$(stat -c %Y "$f" 2>/dev/null || echo 0)"
    done < "$TASKS"
} | sort > "$MANIFEST"

KEY=$(md5sum < "$MANIFEST" | cut -d' ' -f1)
CACHE="${CACHE_DIR}/${KEY}"
log "cache key ${KEY}"

if [[ -f "${CACHE}/edit_check_counts.tsv" ]]; then
    log "cache HIT -- inputs and probes unchanged, reusing counts"
    log "  (delete ${CACHE_DIR} to force a rescan)"
else
    log "cache MISS -- scanning with ${THREADS} thread(s), read mode ${READS}"
    mkdir -p "${CACHE}/per_file"

    # Comma-joined fwd+rc patterns for the awk counter.
    PROBE_PATS=""
    for p in "${PORDER[@]}"; do
        PROBE_PATS="${PROBE_PATS}${PROBE_PATS:+,}${PROBE[$p]%%|*},${PROBE[$p]##*|}"
    done
    export PROBE_PATS CACHE

    scan_one() {
        local s f b
        s="${1%%$'\t'*}"
        f="${1#*$'\t'}"
        b="${s}__$(basename "$f" .fastq.gz)"
        # One decompress, one pass, each probe counted INDEPENDENTLY.
        #
        # This was `grep -F -o` with every pattern at once. That is faster, and
        # wrong: grep -o returns NON-OVERLAPPING matches, and the anchor
        # overlaps every junction probe (3 bp against the WT probe, 8 bp against
        # KO51, 10 bp against KO56_a1). Whichever matched leftmost consumed the
        # read and the other was silently skipped -- which strand a read came
        # off decided the winner. Demonstrated: on 800 reads carrying BOTH the
        # WT probe and the anchor, grep reported 800 and 0; awk reports 800 and
        # 800. It also shaved every junction count the moment the anchor was
        # added. The junction probes never collided with each other (a read
        # carries one allele), which is why the anchor-free run looked clean.
        #
        # awk's index() cannot have that failure mode: each probe scans the read
        # from scratch. Cost is ~27% over grep, which is nothing here.
        #
        # NR%4==2 keeps sequence lines only, so a quality string can never fake
        # a hit, and the library size is counted in the same pass.
        zcat -f "$f" | awk -v pats="${PROBE_PATS}" '
        BEGIN { np = split(pats, P, ",") }
        NR % 4 == 2 {
            n = n + 1
            for (i = 1; i <= np; i++) {
                s = $0
                while ((k = index(s, P[i])) > 0) { c[i] = c[i] + 1; s = substr(s, k + 1) }
            }
        }
        END {
            printf "TOTAL_READS\t%d\n", n
            for (i = 1; i <= np; i++) printf "%s\t%d\n", P[i], c[i] + 0
        }' > "${CACHE}/per_file/${b}.cnt"
        printf '%s\n' "$b"
    }
    export -f scan_one

    # xargs -P: portable, no GNU parallel dependency.
    < "$TASKS" xargs -d '\n' -P "$THREADS" -I{} \
        bash -c 'scan_one "$@"' _ {} > /dev/null

    # ── Aggregate per sample ────────────────────────────────────────────────
    {
        printf 'sample\tprobe\treads\n'
        for s in "${PRESENT[@]}"; do
            for p in "${PORDER[@]}"; do
                fwd="${PROBE[$p]%%|*}"
                rev="${PROBE[$p]##*|}"
                n=$(cat "${CACHE}"/per_file/"${s}"__*.cnt 2>/dev/null \
                    | awk -F'\t' -v a="$fwd" -v b="$rev" '$1==a || $1==b {t=t+$2} END {print t+0}')
                printf '%s\t%s\t%s\n' "$s" "$p" "${n:-0}"
            done
            tot=$(cat "${CACHE}"/per_file/"${s}"__*.cnt 2>/dev/null \
                  | awk -F'\t' '$1=="TOTAL_READS" {t=t+$2} END {print t+0}')
            printf '%s\t%s\t%s\n' "$s" "TOTAL_READS" "${tot:-0}"
        done
    } > "${CACHE}/edit_check_counts.tsv"
    cp "$MANIFEST" "${CACHE}/edit_check_manifest.tsv"
    log "scan complete"
fi

ln -sf "${CACHE}/edit_check_counts.tsv" "${OUT}/edit_check_counts.tsv"

# ── Summarise ────────────────────────────────────────────────────────────────
rc=0
python3 - "$OUT" "${CACHE}/edit_check_counts.tsv" << 'PY' || rc=$?
import sys, csv, collections
out, counts = sys.argv[1], sys.argv[2]
d = collections.defaultdict(dict)
with open(counts) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        d[r["sample"]][r["probe"]] = int(r["reads"])

ALLELES = ["WT_unedited", "KO51", "KO56_a1", "KO56_a2"]   # ANCHOR is not one


def rule_of_three(k, n):
    """
    95% upper bound on a proportion when k=0. Reporting '0.0% residual' off a
    zero count asserts a precision the data does not have: 0/38 with a true 5%
    residual happens 14% of the time. Report the bound, not the point estimate.
    """
    if n == 0:
        return None
    if k == 0:
        return 3.0 / n * 100.0
    return None
EXPECT = {"WT_rep1": {"WT_unedited"}, "WT_rep2": {"WT_unedited"},
          "KO51_rep1": {"KO51"}, "KO51_rep2": {"KO51"},
          "KO56_rep1": {"KO56_a1", "KO56_a2"}, "KO56_rep2": {"KO56_a1", "KO56_a2"}}

rows, flags = [], []
print(f"\n{'sample':<11}{'WT_un':>7}{'KO51':>7}{'KO56a1':>8}{'KO56a2':>8}"
      f"{'anchor':>8}{'cov':>7}{'total_reads':>13}{'%edited':>9}  verdict")
print("-" * 93)
for s in ["WT_rep1", "WT_rep2", "KO51_rep1", "KO51_rep2", "KO56_rep1", "KO56_rep2"]:
    if s not in d:
        continue
    c = d[s]
    tot = c.get("TOTAL_READS", 0)
    w = c.get("WT_unedited", 0)
    ed = sum(c.get(a, 0) for a in ALLELES if a != "WT_unedited")
    n = w + ed
    pct = f"{100*ed/n:.1f}" if n else "NA"

    unexpected = [a for a in ALLELES
                  if a != "WT_unedited" and a not in EXPECT.get(s, set()) and c.get(a, 0) > 0]
    if unexpected:
        v = "RED FLAG: foreign allele " + ",".join(unexpected)
        flags.append(f"{s}: {v}")
    elif n == 0:
        v = "NO COVERAGE -- no junction-spanning reads"
        flags.append(f"{s}: no junction-spanning reads at all")
    elif s.startswith("KO") and ed == 0:
        v = "NMD FIRED? edited junction absent"
    elif s.startswith("KO"):
        v = "edited transcript PRESENT -> NMD escape"
    else:
        v = "ok"
    anc = c.get("ANCHOR", 0)
    # anchor / junction ~= transcribed alleles / probed alleles
    cov = f"{anc/n:.2f}" if n else "NA"
    print(f"{s:<11}{w:>7}{c.get('KO51',0):>7}{c.get('KO56_a1',0):>8}"
          f"{c.get('KO56_a2',0):>8}{anc:>8}{cov:>7}{tot:>13}{pct:>8}%  {v}")
    rows.append(dict(sample=s, wt_unedited=w, ko51=c.get("KO51", 0),
                     ko56_a1=c.get("KO56_a1", 0), ko56_a2=c.get("KO56_a2", 0),
                     anchor=anc, allele_coverage=cov,
                     total_reads=tot, junction_reads=n, pct_edited=pct, verdict=v))

# Pooled per clone -- the number to actually quote. Per-replicate counts are
# too thin at ~5 TPM to carry a fraction.
print()
for clone, reps in [("KO51", ["KO51_rep1", "KO51_rep2"]),
                    ("KO56", ["KO56_rep1", "KO56_rep2"])]:
    reps = [r for r in reps if r in d]
    if not reps:
        continue
    w = sum(d[r].get("WT_unedited", 0) for r in reps)
    ed = sum(d[r].get(a, 0) for r in reps for a in ALLELES if a != "WT_unedited")
    n = w + ed
    if not n:
        print(f"  {clone} pooled: no junction-spanning reads")
        continue
    slide = 94.3 if clone == "KO51" else 95.5
    ub = rule_of_three(w, n)
    if ub is not None:
        resid = (f"0 unedited reads seen -> residual < {ub:.1f}% "
                 f"(95% CI, rule of three)")
        if ub > 100 - slide:
            resid += f"; CONSISTENT with the slide's {100-slide:.1f}% -- n too small to say more"
        else:
            resid += f"; BELOW the slide's implied {100-slide:.1f}%"
    else:
        resid = f"{100*w/n:.1f}% residual unedited (slide implies {100-slide:.1f}%)"
    anc = sum(d[r].get("ANCHOR", 0) for r in reps)
    cov = anc / n if n else float("nan")
    print(f"  {clone} pooled: {n} junction reads, {100*ed/n:.1f}% edited")
    print(f"    residual: {resid}")
    print(f"    allele coverage: anchor {anc} / junction {n} = {cov:.2f}"
          f"   ({'~1 -> every transcribed allele is probed' if cov < 1.5 else 'ANCHOR EXCESS -> a transcribed allele that no junction probe sees'})")
    rows.append(dict(sample=clone + "_pooled", wt_unedited=w,
                     ko51=sum(d[r].get("KO51", 0) for r in reps),
                     ko56_a1=sum(d[r].get("KO56_a1", 0) for r in reps),
                     ko56_a2=sum(d[r].get("KO56_a2", 0) for r in reps),
                     anchor=anc, allele_coverage=f"{cov:.2f}",
                     total_reads=sum(d[r].get("TOTAL_READS", 0) for r in reps),
                     junction_reads=n, pct_edited=f"{100*ed/n:.1f}",
                     verdict="pooled"))

with open(f"{out}/edit_check_summary.tsv", "w", newline="") as fh:
    wri = csv.DictWriter(fh, delimiter="\t", lineterminator="\n",
                         fieldnames=["sample", "wt_unedited", "ko51", "ko56_a1",
                                     "ko56_a2", "anchor", "allele_coverage",
                                     "total_reads", "junction_reads",
                                     "pct_edited", "verdict"])
    wri.writeheader()
    wri.writerows(rows)

if not any(s.startswith("WT_") for s in d):
    print("\n  NOTE: no WT sample. The negative control for index hopping is")
    print("        absent -- a foreign allele cannot be ruled out from these")
    print("        data alone.")
if flags:
    print("\n  FLAGS:")
    for f in flags:
        print(f"    {f}")
    sys.exit(2)
PY

echo
echo "  counts : ${OUT}/edit_check_counts.tsv"
echo "  summary: ${OUT}/edit_check_summary.tsv"

if [[ "$rc" -eq 2 ]]; then
    if [[ "$GATE" == "1" ]]; then
        echo "FATAL: edit check raised flags and EDIT_CHECK_GATE=1." >&2
        exit 1
    fi
    warn "edit check raised flags; EDIT_CHECK_GATE=0 so the pipeline continues. Review before using any downstream result."
fi

log "${STEP_NAME} complete"

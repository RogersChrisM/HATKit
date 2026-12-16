#!/usr/bin/env python3
"""
funnel_recompute.py — recompute the cryptic identification funnel from frozen
inputs and write a summary, so the strip count is COMPUTED, never asserted.

For each candidate WT BCL11A CUT&RUN strip target (union AND consensus), it runs:

    gained (165, GAINED_165_BED)
      -> STRIP : gained peaks NOT overlapping the C&R set          (bedtools -v)
      -> MOTIF : survivors whose sequence carries a literal BCL11A
                 motif on EITHER strand.  Literal word set
                 {TGACCA, TGGCCA, TGGTCA}: TGGCCA is its own reverse
                 complement, TGGTCA = revcomp(TGACCA), so scanning the
                 forward sequence for all three IS a both-strand search.
                 Counted PER PEAK (a peak with N hits counts once) -> no
                 palindrome / double-strand double-counting in the funnel.
      -> CERTIFY : cross-check the motif-positive set against the frozen
                   cryptic_final_noBCL11A_wMotifs.bed (the 89).

The strip target whose funnel reproduces the frozen 89 (both count == 89 AND
89/89 of the frozen peaks recovered) is the certified one; its survivor count is
the true funnel intermediate. Nothing here trusts a remembered number.

Writes funnel_summary.tsv + the intermediate beds (survivors_vs_*, final_vs_*).
"""
import argparse
import os
import re
import subprocess
import sys


def sh(cmd):
    return subprocess.run("set -o pipefail; " + cmd, shell=True,
                          executable="/bin/bash", capture_output=True,
                          text=True, check=True).stdout


def wc_bed(path):
    return sum(1 for ln in open(path)
               if ln.strip() and not ln.startswith(("#", "track", "browser")))


def strip_and_motif(gained, cr_bed, fasta, motif_re, outdir, tag):
    surv = os.path.join(outdir, f"survivors_vs_{tag}.bed")
    sh(f"bedtools intersect -v -a {gained} -b {cr_bed} | sort -k1,1 -k2,2n > {surv}")
    n_surv = wc_bed(surv)

    # occupied = the strip complement (gained elements WITH WT BCL11A occupancy). This is
    # the HOMER 'occ' foreground; deriving it here keeps unocc+occ = gained by construction.
    occ = os.path.join(outdir, f"occupied_vs_{tag}.bed")
    sh(f"bedtools intersect -u -a {gained} -b {cr_bed} | sort -k1,1 -k2,2n > {occ}")
    n_occ = wc_bed(occ)

    final = os.path.join(outdir, f"final_vs_{tag}.bed")
    n_motif = 0
    if n_surv:
        fa = sh(f"bedtools getfasta -fi {fasta} -bed {surv} -tab")
        surv_lines = [ln for ln in open(surv) if ln.strip()]
        fa_lines = [l for l in fa.splitlines() if l.strip()]
        with open(final, "w") as out:
            for bedln, fal in zip(surv_lines, fa_lines):
                seq = fal.split("\t")[1].upper()
                if motif_re.search(seq):            # per-PEAK presence
                    n_motif += 1
                    out.write(bedln)
    else:
        open(final, "w").close()
    return surv, n_surv, occ, n_occ, final, n_motif


def recovered(final_bed, frozen):
    if wc_bed(final_bed) == 0:
        return 0
    return int(sh(f"bedtools intersect -u -a {frozen} -b {final_bed} | wc -l").strip())


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gained",         default=os.environ.get("GAINED_165_BED"))
    ap.add_argument("--union",          default=os.environ.get("WT_CUTRUN_UNION"))
    ap.add_argument("--consensus",      default=os.environ.get("WT_CUTRUN_CONSENSUS"))
    ap.add_argument("--frozen-cryptic", default=os.environ.get("CRYPTIC_BED"))
    ap.add_argument("--fasta",          default=os.environ.get("HG19_FASTA"))
    ap.add_argument("--motif",          default=os.environ.get("ISM_MOTIF", "TGACCA|TGGCCA|TGGTCA"))
    ap.add_argument("--outdir",         default=os.path.join(os.environ.get("DATA", "."), "funnel"))
    a = ap.parse_args()
    for name, v in [("--gained", a.gained), ("--frozen-cryptic", a.frozen_cryptic),
                    ("--fasta", a.fasta)]:
        if not v or not os.path.isfile(v):
            sys.exit(f"[funnel] missing {name}: {v}")
    os.makedirs(a.outdir, exist_ok=True)
    motif_re = re.compile(a.motif, re.IGNORECASE)

    n_gained = wc_bed(a.gained)
    n_frozen = wc_bed(a.frozen_cryptic)
    print(f"[funnel] gained={n_gained}  frozen cryptic={n_frozen}  motif={a.motif}")

    rows = []
    for tag, cr in [("union", a.union), ("consensus", a.consensus)]:
        if not cr or not os.path.isfile(cr):
            print(f"[funnel] {tag}: bed not found ({cr}) — skipping")
            continue
        surv, n_surv, occ, n_occ, final, n_motif = strip_and_motif(
            a.gained, cr, a.fasta, motif_re, a.outdir, tag)
        rec = recovered(final, a.frozen_cryptic)
        cert = (n_motif == n_frozen and rec == n_frozen)
        part_ok = (n_surv + n_occ == n_gained)
        rows.append((tag, os.path.basename(cr), n_surv, n_motif, rec, cert))
        print(f"[funnel] strip vs {tag:9s} ({os.path.basename(cr)}): "
              f"{n_gained} -> {n_surv} (unocc/survivors) + {n_occ} (occ) "
              f"-> {n_motif} (motif); recovers frozen {rec}/{n_frozen}  "
              f"{'[CERTIFIED]' if cert else ''}")
        if not part_ok:
            print(f"[funnel] *** WARN {tag}: unocc({n_surv})+occ({n_occ}) != gained({n_gained}) "
                  f"— partition is not disjoint/complete; HOMER foregrounds would be wrong")

    out = os.path.join(a.outdir, "funnel_summary.tsv")
    with open(out, "w") as fh:
        fh.write("strip_target\tstrip_bed\tgained\tafter_strip\tafter_motif\t"
                 "recovers_frozen\tcertified\n")
        for tag, bed, ns, nm, rec, cert in rows:
            fh.write(f"{tag}\t{bed}\t{n_gained}\t{ns}\t{nm}\t{rec}/{n_frozen}\t{cert}\n")
    print(f"[funnel] wrote {out}")

    cert_rows = [r for r in rows if r[5]]
    if len(cert_rows) == 1:
        t = cert_rows[0]
        print(f"[funnel] CERTIFIED: {n_gained} -> {t[2]} -> {t[3]}  "
              f"(strip target = {t[0]}).  Set N_STRIPPED={t[2]} everywhere "
              f"(config, render_funnel, registry, caption).")
    elif len(cert_rows) > 1:
        print("[funnel] both strip targets reproduce the frozen 89 (same survivors for "
              "the gained peaks); report whichever your funnel prose names.")
    else:
        print("[funnel] WARNING: neither strip target reproduces the frozen 89 exactly — "
              "the frozen set descends from a different strip bed or motif convention. Inspect "
              "survivors_vs_*.bed / final_vs_*.bed before trusting any funnel number.")


if __name__ == "__main__":
    main()

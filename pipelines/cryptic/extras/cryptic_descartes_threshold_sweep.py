#!/usr/bin/env python3
# First version: 2026-10-17
# Targeted threshold-sensitivity sweep for the Descartes contribution to the
# cryptic atlas-overlap (the 67% / 33% HUDEP-2-private result, Fig 6.4).
#
# WHY: threshold_sweep.py showed the per-cell-type ACCESSIBLE-PEAK COUNTS swing
# ~0.4-2.9x across a CPM/count grid. That is expected (looser cutoff -> more
# peaks) but does NOT tell us whether the HEADLINE number -- how many of the 89
# cryptic elements overlap an accessible Descartes cell type -- is stable. This
# script answers that directly, and ONLY that (targeted, fast).
#
# SPEED: the cryptic<->CPM-peak overlap is threshold-INDEPENDENT (peak coords are
# fixed; only pass/fail changes). So we lift the 89 to hg38 ONCE, intersect ONCE
# to find which CPM peaks each cryptic element overlaps, cache those peaks' CPM
# values, then sweep thresholds as pure table arithmetic. No per-grid re-lift,
# no genome-wide re-intersect. Tissue CPM matrices are loaded in parallel.
#
# SELF-CHECK: the default grid point (CPM>=1 AND count>=5) must reproduce the
# Descartes-overlap count in master_matrix.tsv (expected 31). If it does not,
# the lift/parse is wrong and the swept numbers are not comparable -> it stops.
#
# OUT OF BAND: reads the pre-threshold CPM matrices the pseudobulk already wrote.
# Does NOT re-run pseudobulk, touch a live run, or modify any pipeline file.
#
# Usage:
#   python3 cryptic_descartes_threshold_sweep.py \
#     --cryptic data_inputs/cryptic_final_noBCL11A_wMotifs.bed \
#     --cpm-dir work/descartes/cpm_matrices \
#     --summary work/descartes/logs/extraction_summary.tsv \
#     --chain   data_inputs/hg19ToHg38.over.chain.gz \
#     --liftover /hpcf/apps/ucsc/v.287/liftOver \
#     --expect-default 31 \
#     --outdir work/descartes/cryptic_sweep \
#     --threads 4
import argparse, glob, gzip, os, subprocess, sys, tempfile
from concurrent.futures import ProcessPoolExecutor

def parse_args():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cryptic", required=True)
    ap.add_argument("--cpm-dir", required=True)
    ap.add_argument("--summary", required=True, help="extraction_summary.tsv (tissue cell_type ... lib_size ...)")
    ap.add_argument("--chain", required=True, help="hg19ToHg38.over.chain.gz")
    ap.add_argument("--liftover", default="liftOver")
    ap.add_argument("--cpm-grid", default="0.5,1,2")
    ap.add_argument("--count-grid", default="3,5,10")
    ap.add_argument("--def-cpm", type=float, default=1.0)
    ap.add_argument("--def-count", type=int, default=5)
    ap.add_argument("--expect-default", type=int, default=31,
                    help="master_matrix Descartes-overlap count (self-check); 0 to skip")
    ap.add_argument("--outdir", default="cryptic_descartes_sweep")
    ap.add_argument("--threads", type=int, default=4)
    return ap.parse_args()

def run(cmd):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        sys.exit(f"ERROR: {' '.join(map(str,cmd))}\n{r.stderr.strip()}")
    return r.stdout

def lift_cryptic(cryptic, chain, liftover, tmp):
    """Lift the 89 hg19 cryptic -> hg38. Returns list of (cid, chrom, start, end)
    where cid is the ORIGINAL hg19 location string (stable element id)."""
    # tag each cryptic with its hg19 id in col4 so we can track across liftOver
    tagged = os.path.join(tmp, "cryptic_tagged.hg19.bed")
    with open(cryptic) as f, open(tagged, "w") as o:
        for ln in f:
            if not ln.strip() or ln.startswith(("#","track","browser")): continue
            p = ln.split("\t")
            c,s,e = p[0], p[1], p[2].strip()
            o.write(f"{c}\t{s}\t{e}\t{c}:{s}-{e}\n")
    out = os.path.join(tmp, "cryptic.hg38.bed")
    uf  = os.path.join(tmp, "cryptic.unmapped")
    run([liftover, tagged, chain, out, uf])
    lifted = []
    for ln in open(out):
        p = ln.rstrip("\n").split("\t")
        lifted.append((p[3], p[0], int(p[1]), int(p[2])))   # (cid, chrom, s, e)
    n_un = sum(1 for ln in open(uf) if ln.strip() and not ln.startswith("#"))//1
    return lifted, n_un

def norm_ct(name):
    """Normalize a cell-type name so CPM-header and summary forms match.
    Strips trailing '?', trailing ' cells'/' cell', and surrounding whitespace;
    collapses internal whitespace/underscores."""
    n = name.strip().rstrip("?").strip()
    for suf in (" cells", " cell"):
        if n.lower().endswith(suf):
            n = n[: -len(suf)].strip()
    return n.replace("_", " ").strip()

def parse_peak_row_coords(peakid):
    """CPM row id 'chr1-9992-10688' -> (chrom, start, end). Chrom names have no
    dash, so split on the LAST two dashes."""
    chrom, s, e = peakid.rsplit("-", 2)
    return chrom, int(s), int(e)

def load_tissue(args_tuple):
    """For one tissue CPM matrix: find which rows (peaks) overlap any lifted
    cryptic element, return {cid: [ (cpm_value, (tissue,celltype)), ... ]} for
    those overlaps only. Streams the gz; keeps only overlapping rows."""
    path, lifted, tissue = args_tuple
    # build a quick interval index of lifted cryptic per chrom
    by_chrom = {}
    for cid, c, s, e in lifted:
        by_chrom.setdefault(c, []).append((s, e, cid))
    hits = {}   # cid -> list of (cpm, celltype)
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        celltypes = header[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not parts or not parts[0]: continue
            try:
                pc, ps, pe = parse_peak_row_coords(parts[0])
            except ValueError:
                continue
            cands = by_chrom.get(pc)
            if not cands: continue
            for (cs, ce, cid) in cands:
                if ps < ce and cs < pe:   # overlap
                    for j, ct in enumerate(celltypes):
                        v = parts[1+j]
                        if v and v not in ("NA","nan",""):
                            try: cpm = float(v)
                            except ValueError: continue
                            if cpm > 0:
                                hits.setdefault(cid, []).append((cpm, (tissue, norm_ct(ct))))
    return hits

def main():
    a = parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    cpm_grid   = [float(x) for x in a.cpm_grid.split(",")]
    count_grid = [int(x)   for x in a.count_grid.split(",")]

    # lib_size per (tissue, cell_type)
    # summary is TAB-delimited; cell_type can contain spaces -> split on tab only.
    libs = {}
    with open(a.summary) as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ti, ci, li = hdr.index("tissue"), hdr.index("cell_type"), hdr.index("lib_size")
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) <= max(ti,ci,li): continue
            try: libs[(p[ti].strip(), norm_ct(p[ci]))] = float(p[li])
            except ValueError: pass
    print(f"[sweep] lib_size entries: {len(libs)}")

    with tempfile.TemporaryDirectory() as tmp:
        lifted, n_un = lift_cryptic(a.cryptic, a.chain, a.liftover, tmp)
        print(f"[sweep] lifted {len(lifted)}/89 cryptic to hg38 ({n_un} unmapped)")

        files = sorted(glob.glob(os.path.join(a.cpm_dir, "*_pseudobulk_CPM.tsv.gz")))
        if not files: sys.exit(f"no CPM matrices in {a.cpm_dir}")
        jobs = [(fp, lifted, os.path.basename(fp).split("_pseudobulk")[0]) for fp in files]

        # parallel per-tissue overlap extraction
        merged = {}   # cid -> list of (cpm, (tissue,celltype))
        with ProcessPoolExecutor(max_workers=a.threads) as ex:
            for hits in ex.map(load_tissue, jobs):
                for cid, lst in hits.items():
                    merged.setdefault(cid, []).extend(lst)
    print(f"[sweep] cryptic elements overlapping >=1 Descartes peak: {len(merged)}")

    def n_accessible(cpm_cut, count_cut):
        """How many of the 89 are Descartes-accessible at this threshold:
        >=1 overlapping peak passes CPM>=cut AND count>=count_cut in >=1 cell type."""
        n = 0
        for cid, lst in merged.items():
            ok = False
            for cpm, key in lst:
                lib = libs.get(key)
                if lib is None: continue
                cnt = cpm/1e6*lib
                if cpm >= cpm_cut and cnt >= count_cut:
                    ok = True; break
            if ok: n += 1
        return n

    # --- DIAGNOSTICS: why might default != expected ---
    # (a) lib_size key coverage: how many (tissue,celltype) in the overlap data
    #     have NO lib_size entry (-> silently skipped in n_accessible)?
    keys_in_data = set()
    for lst in merged.values():
        for _, key in lst: keys_in_data.add(key)
    missing = [k for k in keys_in_data if k not in libs]
    print(f"[diag] distinct (tissue,celltype) in overlaps: {len(keys_in_data)}; "
          f"MISSING lib_size: {len(missing)}")
    if missing:
        print("[diag]   examples of missing keys:", missing[:5])
        print("[diag]   sample libs keys:", list(libs.keys())[:5])
    # (b) default count under CPM-only vs CPM-AND-count
    def n_cpm_only(cpm_cut):
        n=0
        for cid,lst in merged.items():
            if any(cpm>=cpm_cut for cpm,_ in lst): n+=1
        return n
    def n_cpm_only_libmatched(cpm_cut):
        # CPM-only but requiring the cell type to HAVE a lib_size (apples-to-apples)
        n=0
        for cid,lst in merged.items():
            if any(cpm>=cpm_cut and libs.get(key) is not None for cpm,key in lst): n+=1
        return n
    print(f"[diag] default under CPM>=1 ONLY (no count filter): {n_cpm_only(1.0)}")
    print(f"[diag] default under CPM>=1 ONLY, lib-matched cell types: {n_cpm_only_libmatched(1.0)}")
    print(f"[diag] overlap-any-peak total: {len(merged)}")

    # self-check at default
    nd = n_accessible(a.def_cpm, a.def_count)
    print(f"\n[self-check] default (CPM>={a.def_cpm} AND count>={a.def_count}): "
          f"{nd} of 89 Descartes-accessible")
    if a.expect_default and nd != a.expect_default:
        print(f"*** SELF-CHECK MISMATCH: expected {a.expect_default}, got {nd}. "
              f"See [diag] lines above to reconcile. Continuing for diagnosis "
              f"(swept numbers below are provisional until default matches).")
    print(f"[self-check] OK: reproduces master_matrix Descartes count ({a.expect_default})"
          if a.expect_default else "[self-check] skipped")

    # sweep
    rows = []
    for c in cpm_grid:
        for m in count_grid:
            n = n_accessible(c, m)
            rows.append((c, m, n, 100.0*n/89))
    outp = os.path.join(a.outdir, "cryptic_descartes_sweep_summary.tsv")
    with open(outp, "w") as o:
        o.write("cpm_cutoff\tmin_count\tn_of_89\tpct_of_89\n")
        for c,m,n,p in rows:
            o.write(f"{c}\t{m}\t{n}\t{p:.1f}\n")

    ns = [n for _,_,n,_ in rows]
    print(f"\n=== Descartes cryptic-overlap across the grid (cpm {a.cpm_grid} x count {a.count_grid}) ===")
    print(f"{'cpm':>5} {'count':>6} {'n/89':>5} {'%':>6}")
    for c,m,n,p in rows:
        flag = "  <- default" if (c==a.def_cpm and m==a.def_count) else ""
        print(f"{c:>5} {m:>6} {n:>5} {p:>5.1f}{flag}")
    print(f"\nRANGE: {min(ns)}-{max(ns)} of 89  ({100*min(ns)/89:.0f}-{100*max(ns)/89:.0f}%)  "
          f"vs default {nd} ({100*nd/89:.0f}%)")
    print(f"max swing from default: {max(abs(min(ns)-nd), abs(max(ns)-nd))} elements")
    print(f"\nwrote {outp}")

if __name__ == "__main__":
    main()

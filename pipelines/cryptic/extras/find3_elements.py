#!/usr/bin/env python3
# First version: 2026-09-09
# Revised 2026-09-09 (add edge/window-fit test: catches both drop reasons)
# Identify which cryptic elements contribute ZERO in-window motif hits to the
# 6.6A aggregate track (the 89 -> 86 drop), reusing 12_ism_figure's own
# find_motif_hits so the test matches the track exactly. Also reports peak width
# to confirm the "motif outside the centered window on a >500bp peak" mechanism.
import sys, json, re, importlib.util, os

def load_ism(path):
    spec = importlib.util.spec_from_file_location("ism", path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m

def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", required=True, help="treated_cryptic_final_delta.json")
    ap.add_argument("--script", required=True, help="pipeline/scripts/12_ism_figure.py")
    ap.add_argument("--bed", required=True, help="cryptic_final_noBCL11A_wMotifs.bed (for widths)")
    ap.add_argument("--motif", default="TGACCA|TGGCCA|TGGTCA")
    ap.add_argument("--window", type=int, default=100)
    ap.add_argument("--both-strands", action="store_true", default=True)
    a = ap.parse_args()

    ism = load_ism(a.script)
    data = ism.load_dataset([a.json])          # same loader the track uses
    motif_re = re.compile(a.motif, re.IGNORECASE)

    # peak widths from the bed, keyed by chr_start_end-ish (best effort match)
    widths = {}
    for ln in open(a.bed):
        if ln.startswith(("#","track","browser")) or not ln.strip(): continue
        c,s,e = ln.split("\t")[:3]
        widths[(c,int(s),int(e))] = int(e)-int(s)

    no_motif = []       # no in-window motif hit at all
    edge_drop = []       # hit exists but window falls off the region edge
    contributes = 0
    W = a.window
    for region_key, val in data.items():
        seq = val["seq"] if isinstance(val, dict) and "seq" in val else (
              val.get("sequence") if isinstance(val, dict) else None)
        if seq is None:
            seq = ism._region_seq(val) if hasattr(ism, "_region_seq") else None
        hits = ism.find_motif_hits(seq, motif_re, a.both_strands) if seq else []
        if len(hits) < 1:
            no_motif.append(region_key); continue
        n = len(seq)
        # does ANY hit have a full +/-W window that fits inside the region? (lines 53-56)
        any_fit = False
        for h in hits:
            # find_motif_hits returns hit objects/tuples; get the midpoint robustly
            if isinstance(h, (tuple, list)):
                mid = (h[0] + h[1]) // 2 if len(h) >= 2 else h[0]
            elif hasattr(h, "start") and hasattr(h, "end"):
                mid = (h.start + h.end) // 2
            else:
                mid = int(h)
            if (mid - W) >= 0 and (mid + W + 1) <= n:
                any_fit = True; break
        if any_fit:
            contributes += 1
        else:
            edge_drop.append(region_key)

    print(f"total scored (JSON keys):       {len(data)}")
    print(f"contribute to the track:        {contributes}")
    print(f"DROPPED - no in-window motif:    {len(no_motif)}: {no_motif}")
    print(f"DROPPED - window off region edge:{len(edge_drop)}: {edge_drop}")
    print(f"total dropped (89 -> track):     {len(no_motif)+len(edge_drop)}")
    for k in no_motif + edge_drop:
        # peak width from the bed if matchable
        w = None
        for (c,s2,e2),wd in widths.items():
            if f"{c}:{s2}-{e2}" == k or k.startswith(c): w = wd; break
        print(f"  {k}  peak_width={w}")

if __name__ == "__main__":
    main()

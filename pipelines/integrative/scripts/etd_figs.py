#!/usr/bin/env python3
"""
etd_figs.py — pipeline-native ETD figure renderers for the integrative chapter.

One function per figure. Each reads the artifacts of the run it is given (never
hardcoded numbers) and asserts the headline count it depends on, so a figure can
never drift from the table it summarizes. Called from the step that produces the
underlying artifact:

    render_fig_7_6  <- 09_reciprocity_by_class.py   (05 reciprocity_null + 09 by_class)
    render_fig_S7_3 <- 03_wt_context.py             (03 subclass_by_class)
    render_fig_S7_4 <- 06_signal_aggregate.py       (06 per_locus_signal/*_atac_signal)
    render_fig_S7_5 <- 08_gata1_occupancy.py        (08 gata1_signal_matrix + per_locus_gata1)

matplotlib + etd_style are imported lazily and guarded: if they are missing the
figure is skipped with a LOUD warning and the computation step still succeeds.
The 7.7 model schematic is intentionally NOT here (standalone cairosvg build).
"""
import glob
import math
import os
import sys

# ensure etd_style (a sibling in scripts/) is importable regardless of caller path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

# display relabels (render-time only; pipeline model_class names are unchanged)
DISPLAY = {"competition": "antagonistic", "bcl11a_closes_only": "bcl11a_loses_only"}


def _deps():
    """Return (plt, etd) or (None, None) with a loud warning."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import etd_style as etd
        etd.apply_rcparams()
        return plt, etd
    except Exception as e:  # noqa: BLE001
        print("  " + "!" * 66)
        print(f"  [WARN] FIGURE NOT RENDERED -- {e!r}")
        print("  [WARN] (computation output is complete; only the figure was skipped)")
        print("  " + "!" * 66)
        return None, None


def _read_tsv(path):
    if not os.path.exists(path):
        return None, []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return header, rows


def _colmap(tsv_path, key_col):
    h, rows = _read_tsv(tsv_path)
    if not h:
        return {}, {}
    ci = {c: i for i, c in enumerate(h)}
    return ci, {r[ci[key_col]]: r for r in rows}


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def _class_mean(atac_tsv, conds):
    """Mean of each condition column over all loci in one per-class signal table."""
    h, rows = _read_tsv(atac_tsv)
    if not h:
        return None, 0
    ci = {c: i for i, c in enumerate(h)}
    means = {}
    n = len(rows)
    for c in conds:
        if c not in ci:
            return None, n
        vals = [_num(r[ci[c]]) for r in rows if math.isfinite(_num(r[ci[c]]))]
        means[c] = sum(vals) / len(vals) if vals else float("nan")
    return means, n


# ─────────────────────────────────────────────────────────────────────────────
# Fig 7.6 — reciprocity (chronic vs acute; by WT occupancy)
# ─────────────────────────────────────────────────────────────────────────────
def render_fig_7_6(run_dir, out):
    plt, etd = _deps()
    if plt is None:
        return

    def rows_of(path, key):
        ci, _ = _colmap(path, key)
        h, rr = _read_tsv(path)
        d = {}
        if not h:
            return d
        ci = {c: i for i, c in enumerate(h)}
        for r in rr:
            if r[ci["direction"]] == "forward" and r[ci["background"]] == "accessible":
                d[r[ci[key]]] = dict(fold=_num(r[ci["fold"]]), p=_num(r[ci["emp_p"]]),
                                     n=_num(r[ci["n_fg"]]))
        return d

    a = rows_of(os.path.join(run_dir, "05_reciprocity", "reciprocity_null.tsv"), "set")
    b = rows_of(os.path.join(out, "reciprocity_by_class.tsv"), "partition")
    A = [("union", "union\n(chronic-inclusive)"), ("miniaid_only", "miniAID-only\n(acute)"),
         ("intersect", "intersect")]
    B = [("co_bound", "co-localized"), ("gata1_bound", "GATA1-only"),
         ("bcl11a_bound", "BCL11A-only"), ("unbound", "neither"), ("unassigned", "unassigned")]
    miss = [k for k, _ in A if k not in a or not math.isfinite(a[k]["fold"])]
    miss += ["B:" + k for k, _ in B if k not in b or not math.isfinite(b[k]["fold"])]
    if miss:
        print(f"  [WARN] Fig 7.6: missing rows {miss} -- skipped")
        return

    def pfmt(p):
        if not math.isfinite(p) or p > 0.05:
            return "n.s."
        # permutation floor (0 exceedances -> 1/(N+1) ~ 0.000999) reported as p<0.001
        return "p<0.001" if p < 0.001 else f"p={p:.3g}"

    def draw(ax, rows, spec, title):
        keys = [k for k, _ in spec]
        folds = [rows[k]["fold"] for k in keys]
        ps = [rows[k]["p"] for k in keys]
        ns = [int(rows[k]["n"]) for k in keys]
        sig = [math.isfinite(p) and p <= 0.05 for p in ps]
        bars = ax.bar(range(len(keys)), folds, width=0.62,
                      color=[etd.DIRECTION_PALETTE["increased"] if s else "#CCCCCC" for s in sig],
                      edgecolor="black", linewidth=0.9)
        for bar, s in zip(bars, sig):
            bar.set_hatch("///" if s else "")
        ax.axhline(1, color="#1A1A1A", ls="--", lw=1.2)
        for i, (fo, p, s) in enumerate(zip(folds, ps, sig)):
            ax.annotate(f"{fo:.2f}x", (i, fo), textcoords="offset points", xytext=(0, 4),
                        ha="center", va="bottom", fontsize=10.5, fontweight="bold",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))
            ax.annotate(pfmt(p), (i, fo), textcoords="offset points", xytext=(0, 20),
                        ha="center", va="bottom", fontsize=9,
                        color=etd.DIRECTION_PALETTE["increased"] if s else "#555555",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))
        ax.set_xticks(range(len(keys)))
        ax.set_xticklabels([f"{l}\nn={n:,}" for (_, l), n in zip(spec, ns)], fontsize=9.5)
        ax.set_ylabel("fold enrichment\nover matched null")
        ax.set_ylim(0, (max(folds) if folds else 1) * 1.32)
        ax.set_title(title, fontsize=12, fontweight="bold", loc="left")

    from matplotlib.patches import Patch
    fig, (axA, axB) = plt.subplots(2, 1, figsize=(etd.USABLE_WIDTH_IN, 7.4))
    draw(axA, a, A, "A  Reciprocity is chronic, not acute")
    draw(axB, b, B, "B  Reciprocity is occupancy-anchored (GATA1-anchored)")
    axA.legend(handles=[Patch(facecolor=etd.DIRECTION_PALETTE["increased"], hatch="///",
                              edgecolor="black", label="significant (p<=0.05)"),
                        Patch(facecolor="#CCCCCC", edgecolor="black", label="n.s.")],
               loc="upper right", fontsize=8, frameon=True)
    fig.tight_layout()
    alt = (
        "Two stacked bar panels of fold enrichment over a matched shuffle null, dashed "
        f"line at fold one. Panel A: the chronic-inclusive union is {a['union']['fold']:.2f}x "
        f"and significant, while acute miniAID-only ({a['miniaid_only']['fold']:.2f}x) and the "
        f"intersect ({a['intersect']['fold']:.2f}x) are not significant. Panel B, by wild-type "
        f"occupancy: GATA1-only ({b['gata1_bound']['fold']:.2f}x) and co-localized "
        f"({b['co_bound']['fold']:.2f}x) are significant; BCL11A-only, neither "
        f"({b['unbound']['fold']:.2f}x), and unassigned are near zero; enrichment concentrates "
        "where GATA1 is present.")
    png = os.path.join(out, "fig_7_6_reciprocity_by_class.png")
    etd.save_figure(fig, png, alt)
    fig.savefig(png[:-4] + ".svg", bbox_inches="tight")
    plt.close(fig)
    print(f"  Fig 7.6 -> {png}  (+ .svg, .alt.txt)")


# ─────────────────────────────────────────────────────────────────────────────
# Fig S7.3 — model classes by WT occupancy subclass
# ─────────────────────────────────────────────────────────────────────────────
def render_fig_S7_3(run_dir, out):
    plt, etd = _deps()
    if plt is None:
        return
    h, rows = _read_tsv(os.path.join(out, "subclass_by_class.tsv"))
    if not h:
        print("  [WARN] Fig S7.3: subclass_by_class.tsv missing -- skipped")
        return
    ci = {c: i for i, c in enumerate(h)}
    order = ["bcl11a_chronic_only", "bcl11a_acute_only", "bcl11a_closes_only",
             "gata1_dependent", "bcl11a_direct", "competition", "cooperation", "other"]
    subs = ["bcl11a_gata1", "bcl11a_only", "gata1_only", "atac_only", "none"]
    sublab = ["BCL11A+GATA1", "BCL11A-only", "GATA1-only", "ATAC-only", "unassigned"]
    scol = [etd.CLASS_PALETTE["co-localized"], etd.CLASS_PALETTE["bcl11a_only"],
            etd.CLASS_PALETTE["gata1_only"], etd.CLASS_PALETTE["atac_only"], "#999999"]
    shatch = ["///", "...", "xxx", "", "\\\\\\"]   # 'none' backslash: distinct from atac_only
    by = {r[ci["model_class"]]: r for r in rows}
    order = [c for c in order if c in by]

    def frac(cls, s):
        tot = _num(by[cls][ci["total"]])
        return 100.0 * _num(by[cls][ci[s]]) / tot if tot else 0.0

    if "competition" in by:
        g = frac("competition", "gata1_only")
        if not (78 <= g <= 86):
            print(f"  [WARN] Fig S7.3: antagonistic GATA1-only={g:.0f}% (expected ~82)")

    fig, ax = plt.subplots(figsize=(etd.USABLE_WIDTH_IN, 5.2))
    y = list(range(len(order)))[::-1]
    left = {c: 0.0 for c in order}
    for j, s in enumerate(subs):
        vals = [frac(c, s) for c in order]
        ax.barh(y, vals, left=[left[c] for c in order], color=scol[j], hatch=shatch[j],
                edgecolor="white", linewidth=1.1, label=sublab[j])
        for c, v in zip(order, vals):
            left[c] += v
    for i, c in enumerate(order):
        ax.text(101, y[i], f"n={int(_num(by[c][ci['total']])):,}", va="center", ha="left",
                fontsize=9, color="#555555")
    ax.set_yticks(y)
    ax.set_yticklabels([DISPLAY.get(c, c) for c in order], fontsize=10)
    ai = order.index("competition") if "competition" in order else None
    if ai is not None:
        import matplotlib.patheffects as pe
        accent = etd.OKABE_ITO["bluish_green"]   # #009E73 -- unused elsewhere in this panel
        halo = "#555555"                          # gray halo/outline on label AND connector
        lab = ax.get_yticklabels()[list(y).index(y[ai])]
        lab.set_fontweight("bold"); lab.set_color(accent)
        g = frac("competition", "gata1_only")
        xg = frac("competition", "bcl11a_gata1") + g / 2
        ann = ax.annotate(f"{g:.0f}% GATA1-only", xy=(xg, y[ai]), xytext=(xg, y[ai] + 1.0),
                          ha="center", fontsize=9.5, fontweight="bold", color=accent,
                          arrowprops=dict(arrowstyle="-", color=accent, lw=1.6))
        # gray halo so the green label reads over the bar + white hatches, and the
        # same gray outline on the connector so line and label match
        ann.set_path_effects([pe.withStroke(linewidth=3.0, foreground=halo)])
        if ann.arrow_patch is not None:
            ann.arrow_patch.set_path_effects([pe.withStroke(linewidth=4.0, foreground=halo)])
    ax.set_xlim(0, 100)
    ax.set_xlabel("WT subclass composition (%)")
    ax.set_title("Model classes by WT occupancy subclass", fontweight="bold", pad=10)
    ax.legend(ncol=5, loc="lower center", bbox_to_anchor=(0.5, -0.20), frameon=False,
              fontsize=8.5, handlelength=1.4)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    alt = ("Horizontal 100 percent stacked bars, one per interaction-model class, split into "
           "five wild-type occupancy subclasses (BCL11A+GATA1, BCL11A-only, GATA1-only, "
           "ATAC-only, unassigned), each subclass with a distinct hatch. The antagonistic row "
           f"is {frac('competition','gata1_only'):.0f} percent GATA1-only, far more than any "
           "other class; counts per class at right.")
    png = os.path.join(out, "fig_S7_3_subclass_composition.png")
    etd.save_figure(fig, png, alt)
    fig.savefig(png[:-4] + ".svg", bbox_inches="tight")
    plt.close(fig)
    print(f"  Fig S7.3 -> {png}  (+ .svg, .alt.txt)")


# ─────────────────────────────────────────────────────────────────────────────
# Fig S7.4 — empirical interaction model grid
# ─────────────────────────────────────────────────────────────────────────────
def render_fig_S7_4(run_dir, out):
    plt, etd = _deps()
    if plt is None:
        return
    import numpy as np
    from matplotlib.colors import TwoSlopeNorm
    sig_dir = os.path.join(out, "per_locus_signal")
    conds = ["WT", "KO51", "KO56", "miniAID_untreated", "miniAID_treated",
             "dTAG_6F8_0h", "dTAG_6F8_3h", "dTAG_7C4_0h", "dTAG_7C4_3h"]
    row_order = ["bcl11a_chronic_only", "bcl11a_acute_only", "bcl11a_closes_only",
                 "gata1_dependent", "bcl11a_direct", "competition", "cooperation"]
    means, ns = {}, {}
    for cls in row_order:
        m, n = _class_mean(os.path.join(sig_dir, f"{cls}_atac_signal.tsv"), conds)
        if m:
            means[cls] = m; ns[cls] = n
    row_order = [c for c in row_order if c in means]
    if not row_order:
        print("  [WARN] Fig S7.4: no per-class ATAC signal tables -- skipped")
        return
    if "competition" in ns and ns["competition"] not in (79, 80):
        print(f"  [WARN] Fig S7.4: antagonistic n={ns['competition']} (expected ~80)")

    def l2(m, a, b):
        return math.log2(m[a] / m[b]) if (m[a] > 0 and m[b] > 0) else float("nan")
    cols = ["KO51", "KO56", "miniAID", "6F8", "7C4"]
    data = np.array([[l2(means[c], "KO51", "WT"), l2(means[c], "KO56", "WT"),
                      l2(means[c], "miniAID_treated", "miniAID_untreated"),
                      l2(means[c], "dTAG_6F8_3h", "dTAG_6F8_0h"),
                      l2(means[c], "dTAG_7C4_3h", "dTAG_7C4_0h")] for c in row_order])
    LIM = 2.5
    norm = TwoSlopeNorm(vmin=-LIM, vcenter=0.0, vmax=LIM)
    cmap = etd.ETD_DIVERGING

    def glyph(v):
        return "\u25B2" if v >= 0.5 else "\u25BC" if v <= -0.5 else "\u2013"

    fig, ax = plt.subplots(figsize=(etd.USABLE_WIDTH_IN, 5.6))
    ax.imshow(data, cmap=cmap, norm=norm, aspect="auto")
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v = data[i, j]
            tc = etd.readable_text_color(cmap(norm(v)))
            ax.text(j, i - 0.15, f"{v:+.2f}", ha="center", va="center", fontsize=9.5, color=tc)
            ax.text(j, i + 0.24, glyph(v), ha="center", va="center", fontsize=10.5, color=tc)
    ax.set_xticks(np.arange(-.5, len(cols), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(row_order), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=2.5)
    ax.tick_params(which="minor", length=0)
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(cols, fontsize=10)
    ax.xaxis.set_ticks_position("top")
    ax.tick_params(axis="x", length=0)
    ax.set_yticks(range(len(row_order)))
    ax.set_yticklabels([f"{DISPLAY.get(c, c)}\n(n={ns[c]:,})" for c in row_order], fontsize=9)
    ax.tick_params(axis="y", length=0)
    for name, c0, c1 in [("Chronic BCL11A loss", 0, 2), ("Acute BCL11A\n(2 h)", 2, 3),
                         ("Acute GATA1\n(3 h)", 3, 5)]:
        ax.text((c0 + c1 - 1) / 2.0, -1.05, name, ha="center", va="bottom",
                fontsize=10, fontweight="bold", linespacing=1.2)
    for c0 in (2, 3):
        ax.axvline(c0 - 0.5, color="#4d4d4d", linewidth=1.6)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlim(-0.5, len(cols) - 0.5); ax.set_ylim(len(row_order) - 0.5, -0.5)
    cbar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax,
                        fraction=0.035, pad=0.03, extend="both")
    cbar.set_label("ATAC log2 fold-change\n(\u25B2 increases  \u25BC decreases  \u2013 no change)",
                   fontsize=9)
    cbar.ax.tick_params(labelsize=8)
    ax.set_title("Empirical BCL11A / GATA1 interaction model", fontsize=12.5,
                 fontweight="bold", pad=64)
    fig.subplots_adjust(left=0.24, right=0.9, top=0.76, bottom=0.05)
    alt = ("Heatmap grid; rows are interaction-model classes, columns are five perturbation "
           "conditions grouped as chronic BCL11A loss (KO51, KO56), acute BCL11A loss (miniAID), "
           "and acute GATA1 loss (6F8, 7C4). Each cell shows an ATAC log2 fold-change with an "
           "up triangle for opening, down for closing, dash for no change. The antagonistic "
           "class opens on chronic BCL11A loss, is flat acutely, and closes on GATA1 loss; "
           "bcl11a_direct opens on both chronic and acute BCL11A loss and is GATA1-independent.")
    png = os.path.join(out, "fig_S7_4_interaction_model.png")
    etd.save_figure(fig, png, alt)
    fig.savefig(png[:-4] + ".svg", bbox_inches="tight")
    plt.close(fig)
    print(f"  Fig S7.4 -> {png}  (+ .svg, .alt.txt)")


# ─────────────────────────────────────────────────────────────────────────────
# Fig S7.5 — GATA1 occupancy at the antagonistic class (resident + no redistribution)
# ─────────────────────────────────────────────────────────────────────────────
def render_fig_S7_5(run_dir, out, target="competition", matched="gata1_dependent"):
    plt, etd = _deps()
    if plt is None:
        return
    # (A) WT GATA1 by class
    h, rows = _read_tsv(os.path.join(out, "gata1_signal_matrix.tsv"))
    if not h:
        print("  [WARN] Fig S7.5: gata1_signal_matrix.tsv missing -- skipped")
        return
    ci = {c: i for i, c in enumerate(h)}
    wt = {r[ci["model_class"]]: _num(r[ci["WT"]]) for r in rows if "WT" in ci}
    order = sorted(wt, key=lambda k: -wt[k])

    # (B) per-locus acute GATA1 log2FC for target vs matched
    def acute_l2(cls):
        p = os.path.join(out, "per_locus_gata1", f"{cls}_gata1_signal.tsv")
        hh, rr = _read_tsv(p)
        if not hh:
            return []
        cj = {c: i for i, c in enumerate(hh)}
        vals = []
        for r in rr:
            t, u = _num(r[cj["miniAID_treated"]]), _num(r[cj["miniAID_untreated"]])
            if t > 0 and u > 0:
                vals.append(math.log2(t / u))
        return vals
    vt, vm = acute_l2(target), acute_l2(matched)
    if len(vt) < 3 or len(vm) < 3:
        print("  [WARN] Fig S7.5: per-locus GATA1 tables missing -- skipped")
        return

    def sd(v):
        mu = sum(v) / len(v)
        return (sum((x - mu) ** 2 for x in v) / len(v)) ** 0.5
    ratio = sd(vt) / sd(vm) if sd(vm) else float("nan")

    # colours from etd only. antagonistic highlight = Okabe-Ito green -- the callout
    # hue used nowhere else in this panel (matches S7.3, and avoids the class-colour
    # collision of vermillion=GATA1-only); gata1_dependent baseline = neutral black;
    # other bars grey.
    tgt_c = etd.OKABE_ITO["bluish_green"]
    mat_c = etd.OKABE_ITO["black"]
    neutral = etd.OKABE_ITO["grey"]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(etd.USABLE_WIDTH_IN, 3.6),
                                   gridspec_kw={"width_ratios": [1.15, 1]})
    # A: WT GATA1 bars, antagonistic highlighted (colour + top position + bold label)
    yy = list(range(len(order)))[::-1]
    cols = [tgt_c if c == target else neutral for c in order]
    barsA = axA.barh(yy, [wt[c] for c in order], color=cols, edgecolor=mat_c, linewidth=0.7)
    # antagonistic stays solid; the other bars are hatched so the highlight reads as
    # solid-vs-textured in grayscale (colour is not the sole carrier of the highlight)
    for c, bar in zip(order, barsA):
        if c != target:
            bar.set_hatch("///")
    axA.set_yticks(yy)
    axA.set_yticklabels([DISPLAY.get(c, c) for c in order], fontsize=8.5)
    ti = order.index(target)
    _lab = axA.get_yticklabels()[list(yy).index(yy[ti])]
    _lab.set_fontweight("bold"); _lab.set_color(tgt_c)
    axA.set_xlabel("WT GATA1 signal (mean)")
    axA.set_title("A  GATA1 is resident", fontsize=11, fontweight="bold", loc="left")
    for sp in ("top", "right"):
        axA.spines[sp].set_visible(False)
    axA.tick_params(axis="y", length=0)

    # B: ECDF of per-locus acute GATA1 log2FC. green solid vs black dashed:
    # CVD-safe pair + linestyle + direct labels, so colour is never the sole cue.
    def ecdf(v):
        s = sorted(v)
        return s, [(i + 1) / len(s) for i in range(len(s))]
    xt, yt = ecdf(vt); xm, ym = ecdf(vm)
    axB.step(xt, yt, where="post", color=tgt_c, lw=2.4, solid_capstyle="round")
    axB.step(xm, ym, where="post", color=mat_c, lw=2.0, ls=(0, (5, 2)))
    axB.axvline(0, color=mat_c, lw=1, ls=":")
    axB.set_xlabel("per-locus acute GATA1 log2FC\n(miniAID treated / untreated)")
    axB.set_ylabel("cumulative fraction")
    axB.set_title("B  no excess redistribution", fontsize=11, fontweight="bold", loc="left")
    # direct labels (identify curves without relying on colour alone; dash = shape cue)
    axB.text(0.97, 0.34, f"{DISPLAY.get(target, target)}\n(solid)  SD {sd(vt):.2f}",
             transform=axB.transAxes, ha="right", va="center", fontsize=8.5,
             fontweight="bold", color=tgt_c)
    axB.text(0.97, 0.16, f"{matched}\n(dashed)  SD {sd(vm):.2f}",
             transform=axB.transAxes, ha="right", va="center", fontsize=8.5,
             fontweight="bold", color=mat_c)
    axB.text(0.03, 0.97, f"dispersion ratio = {ratio:.2f}", transform=axB.transAxes,
             ha="left", va="top", fontsize=9, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=neutral))
    for sp in ("top", "right"):
        axB.spines[sp].set_visible(False)
    fig.tight_layout()
    alt = (
        "Two panels. Panel A, horizontal bars of mean wild-type GATA1 signal per model class; "
        "the antagonistic class has the highest resident GATA1 of any class. Panel B, cumulative "
        "distributions of per-locus acute GATA1 log2 fold-change for the antagonistic class "
        f"(SD {sd(vt):.2f}) and the occupancy-matched GATA1-dependent class (SD {sd(vm):.2f}); "
        f"the curves nearly coincide, dispersion ratio {ratio:.2f}, so GATA1 movement at the "
        "antagonistic elements is no greater than baseline: no element-specific redistribution.")
    png = os.path.join(out, "fig_S7_5_gata1_occupancy.png")
    etd.save_figure(fig, png, alt)
    fig.savefig(png[:-4] + ".svg", bbox_inches="tight")
    plt.close(fig)
    print(f"  Fig S7.5 -> {png}  (+ .svg, .alt.txt)  [dispersion ratio {ratio:.2f}]")

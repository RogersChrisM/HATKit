"""
etd_style.py — single source of truth for Chapter 7 ETD-compliant figure style.

Locks the thesis-wide conventions so every standalone rebuild (and, once folded
in, the pipeline figures) share one palette, one diverging colormap, one label
treatment, and one alt-text discipline.

Conventions encoded here (from the thesis figure convention):
  - Okabe-Ito occupancy-class palette and differential-direction palette, kept
    non-overlapping so direction colors never reuse class hues.
  - Colour is never the sole carrier: callers add hatches / marker shapes /
    direct labels / threshold lines. Helpers here make that easy.
  - path_effects.withStroke(linewidth=2.0, foreground="#222222") on every in-bar
    / in-cell text label, via _LABEL_STROKE and bar_label().
  - Diverging heatmap colormap sampled from the provided example figure
    (Okabe-Ito blue #0072B2 -> cream -> deep orange #CB8C00).
  - Figures fit within 1" margins (6.5" usable width); captions single-spaced.
  - Alt text is mandatory: save_figure() writes a <name>.alt.txt sidecar.
"""
from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.colors import LinearSegmentedColormap

# ── Palettes ──────────────────────────────────────────────────────────────────
OKABE_ITO = {
    "orange":        "#E69F00",
    "sky_blue":      "#56B4E9",
    "bluish_green":  "#009E73",
    "yellow":        "#F0E442",
    "blue":          "#0072B2",
    "vermillion":    "#D55E00",
    "reddish_purple": "#CC79A7",
    "grey":          "#999999",
    "black":         "#000000",
}

# Occupancy class palette (coordinate-overlap classes)
CLASS_PALETTE = {
    "co-localized": "#CC79A7",   # reddish purple
    "bcl11a_only":  "#0072B2",   # blue
    "gata1_only":   "#D55E00",   # vermillion
    "atac_only":    "#999999",   # grey
}

# Differential-direction palette (must NOT reuse class hues)
DIRECTION_PALETTE = {
    "increased":       "#009E73",  # bluish green
    "decreased":       "#56B4E9",  # sky blue
    "not_significant": "#DDDDDD",  # light grey
}

# Redundant hatch cues so encoding survives grayscale / color vision deficiency
DIRECTION_HATCH = {"increased": "///", "decreased": "\\\\\\", "not_significant": ""}

# ── Diverging colormap, sampled from the example heatmap ──────────────────────
# t = 0 (most negative, blue)  ->  t = 1 (most positive, orange)
_DIVERGING_ANCHORS = [
    (0.00, "#0072B2"),
    (0.15, "#489DCB"),
    (0.30, "#9ACBE6"),
    (0.42, "#DAE9F2"),
    (0.50, "#F7F2EA"),  # near-white cream center
    (0.58, "#F5E4CD"),
    (0.70, "#F0C380"),
    (0.85, "#EBAE37"),
    (1.00, "#CB8C00"),
]
ETD_DIVERGING = LinearSegmentedColormap.from_list(
    "etd_diverging", [(t, c) for t, c in _DIVERGING_ANCHORS], N=256
)
try:  # register so it can also be referenced by name
    mpl.colormaps.register(ETD_DIVERGING, name="etd_diverging")
except Exception:
    pass

# ── Label stroke (halo) for in-figure text over colored fills ─────────────────
_LABEL_STROKE = [pe.withStroke(linewidth=2.0, foreground="#222222")]


def bar_label(ax, x, y, text, *, color="white", ha="center", va="center",
              fontsize=11, fontweight="bold", stroke=True, **kw):
    """Place an in-bar / in-cell label with the standard dark halo so it stays
    legible over any fill. Use for labels that sit ON a colored patch; outside
    labels (dark text on white) do not need the stroke."""
    t = ax.text(x, y, text, color=color, ha=ha, va=va, fontsize=fontsize,
                fontweight=fontweight, **kw)
    if stroke:
        t.set_path_effects(_LABEL_STROKE)
    return t


def readable_text_color(rgba):
    """Pick black/white text for a cell fill by relative luminance."""
    r, g, b = rgba[:3]
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return "black" if lum > 0.55 else "white"


# ── rcParams ──────────────────────────────────────────────────────────────────
def apply_rcparams():
    plt.rcParams.update({
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "font.size": 11,
        "font.family": "DejaVu Sans",
        "axes.titlesize": 13,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 9,
        "legend.frameon": True,
        "savefig.bbox": "tight",
        "savefig.facecolor": "white",
    })


USABLE_WIDTH_IN = 6.5  # within 1" margins


def save_figure(fig, path_png, alt_text):
    """Save at 300 dpi and write the mandatory alt-text sidecar (<name>.alt.txt).
    Alt text is required on every ETD figure; the sidecar travels with the PNG so
    it can be pasted into the Word figure's alt-text field."""
    fig.savefig(path_png, dpi=300, bbox_inches="tight", facecolor="white")
    alt_path = path_png.rsplit(".", 1)[0] + ".alt.txt"
    with open(alt_path, "w") as fh:
        fh.write(alt_text.strip() + "\n")
    return path_png, alt_path

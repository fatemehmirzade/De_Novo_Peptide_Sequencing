"""Shared publication style: fonts, colour-blind-safe palette, export helper.

Imported by the figure scripts (they are run by path, so this sits beside them).
"""
import colorsys
import matplotlib as mpl
import seaborn  # noqa: F401  (registers the rocket/mako colormaps)

# Okabe-Ito (Okabe & Ito 2008): distinguishable under all common colour-vision deficiencies
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442",
             "#0072B2", "#D55E00", "#CC79A7", "#999999"]
OTHER_GREY = "#D9D9D9"
SEQ_CMAP = "rocket_r"       # perceptually uniform, luminance-monotonic, CVD-safe; lowest value ~white = "absent"


def apply_style():
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica Neue", "Helvetica", "DejaVu Sans"],
        "font.size": 9,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 9,
        "pdf.fonttype": 42,   # embed editable TrueType, not Type 3
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.dpi": 600,
        "figure.dpi": 100,
    })


def _shade(hex_color, factor):
    r, g, b = mpl.colors.to_rgb(hex_color)
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    return colorsys.hls_to_rgb(h, max(0.15, min(0.85, l * factor)), s)


def taxon_colors(n):
    """Colour for the n largest taxa (rank order). Same rank -> same colour in every figure."""
    return [mpl.colors.to_hex(_shade(OKABE_ITO[i % 8], 1.25 if i < 8 else (1.0 if i < 16 else 0.7)))
            for i in range(n)]


def text_colour_for(hex_color):
    r, g, b = mpl.colors.to_rgb(hex_color)
    return "black" if 0.299 * r + 0.587 * g + 0.114 * b > 0.5 else "white"


def save(fig, stem, dpi=600, **kw):
    """Vector PDF (+SVG) for the journal, high-res PNG for slides/preview."""
    kw.setdefault("bbox_inches", "tight")
    kw.setdefault("facecolor", "white")
    for ext in ("pdf", "svg"):
        fig.savefig(f"{stem}.{ext}", **kw)
    fig.savefig(f"{stem}.png", dpi=dpi, **kw)

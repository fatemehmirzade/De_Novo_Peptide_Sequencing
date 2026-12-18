"""Grouped figure: a, b, c = taxonomic Sankey diagrams (domain -> phylum -> taxon label) for three
datasets (a, b side by side; c centred below).

The Sankeys use the same grouping, ordering and colours as the interactive HTML
(sankey_per_dataset.py: top 8 phyla, top 12 labels, rest collapsed; flows coloured by phylum) but
are drawn in matplotlib, so the figure is vector (pdf/svg) and 600 dpi (png). Flow = number of
labelled peptide rows. Double-column width (180 mm). Output: fig_sankeys.{pdf,svg,png}.
"""
import argparse
import sys
from pathlib import Path as _Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path

HERE = _Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import pubstyle                      # noqa: E402
import sankey_per_dataset as sps     # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--input", default=str(ROOT / "Labelled_results" /
                                       "all_datasets_labelled.csv"))
ap.add_argument("--datasets", nargs=3, default=["MSV000080763", "MSV000080862", "MSV000080692"])
ap.add_argument("--outstem", default="fig_sankeys")
args = ap.parse_args()

pubstyle.apply_style()
plt.rcParams.update({"font.size": 6.5})

TOP_PHYLA, TOP_LABELS = 8, 12
# palette and phylum colours shared with the interactive HTML (sankey_per_dataset.py)
DOMAIN_COL = sps.DOMAIN_COLORS
GREY = sps.MUTED

df = pd.read_csv(args.input, low_memory=False,
                 usecols=["Dataset", "domain_name", "phylum_name", "custom_taxonomic_label"])
df["phylum_name"] = df["phylum_name"].fillna(df["domain_name"])

# one colour per phylum, identical in all panels and in the HTML (ranked over ALL datasets)
PH_COL = sps.assign_phylum_colors(pd.read_csv(args.input, low_memory=False,
                                              usecols=["domain_name", "phylum_name"]))


def prepare(ds):
    """Nodes ordered so flows run (mostly) in parallel: labels are grouped under their main phylum."""
    d = df[df["Dataset"] == ds].copy()
    top_p = d["phylum_name"].value_counts().nlargest(TOP_PHYLA).index
    d["ph"] = d["phylum_name"].where(d["phylum_name"].isin(top_p), "Other (phylum)")
    top_l = d["custom_taxonomic_label"].value_counts().nlargest(TOP_LABELS).index
    d["lb"] = d["custom_taxonomic_label"].where(d["custom_taxonomic_label"].isin(top_l), "Other (label)")
    doms = d["domain_name"].value_counts().index.tolist()
    # phyla grouped by domain (domain order), then by size; "Other" last
    ph_dom = d.groupby("ph")["domain_name"].agg(lambda x: x.value_counts().index[0])
    ph_n = d["ph"].value_counts()
    phyla = sorted(ph_n.index, key=lambda p: (p == "Other (phylum)", doms.index(ph_dom[p]), -ph_n[p]))
    # labels grouped under their main phylum, then by size; "Other (label)" last
    lb_ph = d.groupby("lb")["ph"].agg(lambda x: x.value_counts().index[0])
    lb_n = d["lb"].value_counts()
    labels = sorted(lb_n.index, key=lambda l: (l == "Other (label)", phyla.index(lb_ph[l]), -lb_n[l]))
    nodes = doms + phyla + labels
    level = [0] * len(doms) + [1] * len(phyla) + [2] * len(labels)
    idx = {(lv, n_): i for i, (lv, n_) in enumerate(zip(level, nodes))}
    col = ([DOMAIN_COL.get(x, GREY) for x in doms] + [PH_COL.get(x, GREY) for x in phyla]
           + [PH_COL.get(lb_ph[x], GREY) if x != "Other (label)" else GREY for x in labels])
    links = []
    for (dm, ph), g in d.groupby(["domain_name", "ph"]):
        links.append((idx[(0, dm)], idx[(1, ph)], len(g), PH_COL.get(ph, GREY)))
    for (ph, lb), g in d.groupby(["ph", "lb"]):
        links.append((idx[(1, ph)], idx[(2, lb)], len(g), PH_COL.get(ph, GREY)))
    return dict(nodes=nodes, level=level, colors=col, links=links, total=len(d))


sk = {ds: prepare(ds) for ds in args.datasets}
for ds, d in sk.items():
    print(ds, d["total"], "rows,", len(d["nodes"]), "nodes")

# ---------------------------------------------------------------------- layout (inches)
W, MARGIN, GAP = 7.09, 0.10, 0.25
half = (W - 2 * MARGIN - GAP) / 2
PANEL_H = 2.71                                     # plot height
TITLE, XLAB = 0.38, 0.10
ROW_H = TITLE + PANEL_H + XLAB
H = 0.06 + 2 * ROW_H + 0.12
fig = plt.figure(figsize=(W, H))


def ax_in(x, y_top, w, h, **kw):
    return fig.add_axes([x / W, (H - y_top - h) / H, w / W, h / H], **kw)


def letter(x, y_top, s):
    fig.text(x / W, 1 - y_top / H, s, fontsize=12, fontweight="bold", va="top", ha="left")


def sankey(ax, ds, d):
    nodes, level, cols_, links, total = d["nodes"], d["level"], d["colors"], d["links"], d["total"]
    n = len(nodes)
    src = [l[0] for l in links]; tgt = [l[1] for l in links]; val = [l[2] for l in links]
    node_w = 0.045
    pad = 0.014 * total
    pos, heights = {}, []
    for lv in range(3):
        y = 0.0
        for i in [i for i in range(n) if level[i] == lv]:
            h = sum(v for s_, v in zip(src, val) if s_ == i) or sum(v for t_, v in zip(tgt, val) if t_ == i)
            pos[i] = (lv, y, h)
            y += h + pad
        heights.append(y - pad)
    top = max(heights)
    out_start, in_start = {}, {}
    for s_ in set(src):
        off = 0
        for k in sorted([k for k in range(len(src)) if src[k] == s_], key=lambda k: tgt[k]):
            out_start[k] = off; off += val[k]
    for t_ in set(tgt):
        off = 0
        for k in sorted([k for k in range(len(tgt)) if tgt[k] == t_], key=lambda k: src[k]):
            in_start[k] = off; off += val[k]
    xs = {0: 0.0, 1: 1.0, 2: 2.0}
    for k in sorted(range(len(src)), key=lambda k: -val[k]):
        s_, t_, v, c = src[k], tgt[k], val[k], links[k][3]
        lv_s, ys0, _ = pos[s_]
        lv_t, yt0, _ = pos[t_]
        x0, x1 = xs[lv_s] + node_w, xs[lv_t]
        ya0 = ys0 + out_start[k]; ya1 = ya0 + v
        yb0 = yt0 + in_start[k]; yb1 = yb0 + v
        xm = (x0 + x1) / 2
        verts = [(x0, ya0), (xm, ya0), (xm, yb0), (x1, yb0),
                 (x1, yb1), (xm, yb1), (xm, ya1), (x0, ya1), (x0, ya0)]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
                 Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=c, alpha=0.40, edgecolor="none", lw=0))
    for i in range(n):
        lv, y0, h = pos[i]
        ax.add_patch(Rectangle((xs[lv], y0), node_w, h, facecolor=cols_[i], edgecolor="none"))
        if h / total >= (0.03 if lv == 1 else 0.022):
            if lv == 0:
                ax.text(xs[lv] - 0.03, y0 + h / 2, nodes[i], ha="right", va="center", fontsize=6.5)
            else:
                ax.text(xs[lv] + node_w + 0.03, y0 + h / 2, nodes[i], ha="left", va="center",
                        fontsize=6.5 if lv == 2 else 6,
                        bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.7) if lv == 1 else None)
    ax.set_xlim(-0.55, 2.0 + node_w + 0.78)
    ax.set_ylim(top * 1.01, -top * 0.01)
    ax.axis("off")
    for lv, name in enumerate(("Domain", "Phylum", "Taxon label")):
        ax.text(xs[lv] + node_w / 2, -top * 0.03, name, ha="center", va="bottom", fontsize=6, color="#555555")


y1 = 0.06
y2 = y1 + ROW_H
x_left, x_right = MARGIN, MARGIN + half + GAP
for key, ds, x, y in (("a", args.datasets[0], x_left, y1), ("b", args.datasets[1], x_right, y1),
                      ("c", args.datasets[2], x_left, y2)):
    ax = ax_in(x, y + TITLE, half, PANEL_H)
    sankey(ax, ds, sk[ds])
    fig.text((x + 0.28) / W, 1 - (y + 0.02) / H, f"{ds}", fontsize=8.5, fontweight="bold", va="top")
    fig.text((x + 0.28 + 1.05) / W, 1 - (y + 0.045) / H, f"n = {sk[ds]['total']:,} peptides",
             fontsize=6.5, va="top", color="#555555")
    letter(x - 0.08, y, key)

# colour key in the free quarter: domains (bars) and phyla (nodes and flows) present in a-c
doms, phyla = [], []
for ds in args.datasets:
    d = sk[ds]
    for nm, lv, col in zip(d["nodes"], d["level"], d["colors"]):
        tgt = doms if lv == 0 else (phyla if lv == 1 else None)
        if tgt is not None and (nm, col) not in tgt:
            tgt.append((nm, col))
phyla = [x for x in phyla if x[0] != "Other (phylum)"]
phyla.sort(key=lambda x: list(sps.FIXED_PHYLA).index(x[0]) if x[0] in sps.FIXED_PHYLA else 99)
kx, ky = x_right + 0.30, y2 + TITLE + 0.12
key = ax_in(kx, ky, half - 0.30, PANEL_H - 0.12)
key.set_xlim(0, 1); key.set_ylim(1, 0); key.axis("off")
STEP = 0.066
COL2 = 0.44                                   # phylum column starts here (axes fraction)


def column(x0, title, items):
    row = 0.02
    key.text(x0, row, title, fontsize=7.5, fontweight="bold", va="center")
    row += STEP * 1.35
    for label, col in items:
        key.add_patch(Rectangle((x0, row - 0.019), 0.05, 0.038, facecolor=col, edgecolor="none"))
        key.text(x0 + 0.085, row, label, fontsize=7, va="center")
        row += STEP
    return row


column(0.0, "Domain (bars)", doms)
column(COL2, "Phylum (nodes, flows)", phyla + [("Other / rare", sps.MUTED)])

print(f"width {W:.2f} in x height {H:.2f} in")
pubstyle.save(fig, args.outstem, bbox_inches=None)
plt.close(fig)
print(f"Saved: {args.outstem}.pdf/.svg/.png")

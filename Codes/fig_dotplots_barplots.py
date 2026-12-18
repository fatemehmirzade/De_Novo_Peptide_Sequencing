"""Grouped figure: a Artiodactyla, b Rodentia, c Lagomorpha dot plots (top 25 proteins x top 25
datasets) and d Protein A, e Streptavidin bar plots.

Dot size (log scale, one shared legend) = unique peptides assigned to a protein in a dataset;
rows/columns hierarchically clustered as in the standalone dot plots (same parsimony and
isoform-collapsing code). Double-column width (180 mm). Output: fig_dotplots_barplots.{pdf,svg,png}.
"""
import argparse
import sys
from pathlib import Path as _Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = _Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import pubstyle                                   # noqa: E402
import peptide_dotplots_batch as pdb              # noqa: E402
from single_protein_barplot import protein_counts  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--matches", default=str(ROOT / "Match_results"))
ap.add_argument("--outstem", default="fig_dotplots_barplots")
ap.add_argument("--top", type=int, default=25)
ap.add_argument("--min-peptides", type=int, default=3)
args = ap.parse_args()
MT = _Path(args.matches)

pubstyle.apply_style()
plt.rcParams.update({"font.size": 7})
BLUE = "#0072B2"

# ------------------------------------------------------------------ dot-plot data
panels = {}
for key, (fname, label) in {"a": ("Artiodactyla_custom_match.csv", "Artiodactyla"),
                            "b": ("Rodentia_custom_match.csv", "Rodentia"),
                            "c": ("Lagomorpha_custom_match.csv", "Lagomorpha")}.items():
    df = pd.read_csv(MT / fname, low_memory=False)
    res = pdb.build_protein_dataset_matrix(df, label, top_n=args.top,
                                           min_peptides=args.min_peptides, max_datasets=args.top)
    ro, co = pdb.cluster_order(res["piv_sub"])
    piv = res["piv_sub"].iloc[ro, co]
    names = [(res["name_lookup"].get(a) or a) for a in piv.index]
    names = [n if len(n) <= 45 else n[:42] + "\u2026" for n in names]      # same cut as the individual plots
    lab_w = 0.053 * max(len(n) for n in names) + 0.08   # inches for this panel's y labels
    panels[key] = dict(label=label, piv=piv, names=names, lab_w=lab_w)
    print(f"{key}: {label}: {piv.shape[0]} proteins x {piv.shape[1]} datasets")

nmax = max(p["piv"].values.max() for p in panels.values())
D0, D1 = 2.4, 7.8                                          # dot diameter (pt) for 1 .. nmax peptides


def diam(n):
    return D0 + (D1 - D0) * np.log10(np.asarray(n, float) + 1) / np.log10(nmax + 1)


# ----------------------------------------------------------------------- layout
# line 1: a   |   line 2: b, c   |   line 3: d, e        (width follows the content)
ROW_H = 0.11                                               # inches per protein row
PXS = {"a": 0.15, "b": 0.14, "c": 0.14}                    # inches per dataset column
n_rows = {k: p["piv"].shape[0] for k, p in panels.items()}
n_cols = {k: p["piv"].shape[1] for k, p in panels.items()}
TITLE, XLAB = 0.22, 0.80                                   # title strip; 45-degree dataset IDs + axis label
BAR_PITCH = 0.165
MARGIN, GAP_H = 0.10, 0.35

lab = {k: panels[k]["lab_w"] for k in panels}
a_end = lab["a"] + n_cols["a"] * PXS["a"]
legend_w = 1.0
b_end = lab["b"] + n_cols["b"] * PXS["b"]
c_x = b_end + GAP_H + lab["c"]
c_end = c_x + n_cols["c"] * PXS["c"]
W = max(a_end + 0.3 + legend_w, c_end) + MARGIN

counts_d, name_d = protein_counts(MT / "Staphylococcus_custom_match.csv",
                                  "Immunoglobulin G-binding protein A", args.min_peptides)
counts_e, name_e = protein_counts(MT / "Streptomyces_custom_match.csv", "Streptavidin", args.min_peptides)
h_bar = max(len(counts_d), len(counts_e)) * BAR_PITCH

row1_h = TITLE + n_rows["a"] * ROW_H + XLAB
row2_h = TITLE + max(n_rows["b"], n_rows["c"]) * ROW_H + XLAB
row3_h = 0.25 + h_bar + 0.75
GAP_V = 0.20
H = 0.08 + row1_h + GAP_V + row2_h + GAP_V + row3_h
fig = plt.figure(figsize=(W, H))


def ax_in(x, y_top, w, h, **kw):
    return fig.add_axes([x / W, (H - y_top - h) / H, w / W, h / H], **kw)


def letter(x, y_top, s):
    fig.text(x / W, 1 - y_top / H, s, fontsize=12, fontweight="bold", va="top", ha="left")


def dotplot(key, x_axes, y_top):
    p = panels[key]
    piv, names = p["piv"], p["names"]
    nr, nc = piv.shape
    ax = ax_in(x_axes, y_top + TITLE, nc * PXS[key], nr * ROW_H)
    ys, xs = np.nonzero(piv.values > 0)
    ax.scatter(xs, ys, s=diam(piv.values[ys, xs]) ** 2, color=BLUE, alpha=0.85, linewidths=0, zorder=3)
    ax.set_xlim(-0.6, nc - 0.4)
    ax.set_ylim(nr - 0.5, -0.5)
    ax.set_yticks(range(nr)); ax.set_yticklabels(names, fontsize=7)
    ax.set_xticks(range(nc))
    ax.set_xticklabels([str(d) for d in piv.columns], rotation=45, ha="right",
                       rotation_mode="anchor", fontsize=6.5)
    ax.tick_params(axis="both", length=1.5, width=0.4, pad=1.5)
    ax.set_xlabel("Dataset", fontsize=7.5, labelpad=2)
    ax.grid(False)                                   # no grid and no frame: dots only
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(p["label"], loc="left", fontsize=8.5, fontweight="bold", pad=3)
    return ax


# ---- line 1: a (+ size legend on the right)
y1 = 0.08
dotplot("a", lab["a"], y1); letter(0.02, y1, "a")
leg = ax_in(a_end + 0.30, y1 + TITLE + 0.05, legend_w, 1.3)
leg.set_xlim(0, 1); leg.set_ylim(0, 1); leg.axis("off")
leg.text(0, 1.0, "Unique peptides", fontsize=7.5, fontweight="bold", va="top")
ticks = sorted({1, 10, 100, int(nmax)} if nmax > 100 else {1, 10, int(nmax)})
for i, n in enumerate(ticks):
    yy = 0.76 - i * 0.20
    leg.scatter([0.08], [yy], s=diam(n) ** 2, color=BLUE, alpha=0.85, linewidths=0, clip_on=False)
    leg.text(0.26, yy, f"{n:,}", fontsize=7.5, va="center")

# ---- line 2: b, c
y2 = y1 + row1_h + GAP_V
dotplot("b", lab["b"], y2); letter(0.02, y2, "b")
dotplot("c", c_x, y2); letter(b_end + GAP_H, y2, "c")

# ---- line 3: d, e
y3 = y2 + row2_h + GAP_V
half = (W - 2 * MARGIN) / 2
bar_lab = 1.00
bar_w = half - bar_lab - 0.55


def barplot(counts, pname, x_axes, y_top, key):
    nb = len(counts)
    ax = ax_in(x_axes, y_top, bar_w, nb * BAR_PITCH)
    bars = ax.barh(counts.index.astype(str), counts.values, height=0.62, color=BLUE, edgecolor="none")
    ax.invert_yaxis()
    xm = counts.max()
    for b, v in zip(bars, counts.values):
        ax.text(v + xm * 0.02, b.get_y() + b.get_height() / 2, f"{v:,}", va="center", fontsize=7)
    ax.set_xlim(0, xm * 1.15)
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=5))
    ax.set_xlabel(f"Unique peptides\n({pname})", fontsize=7.5, labelpad=2, linespacing=1.25)
    ax.set_ylabel("Dataset", fontsize=7.5, labelpad=2)
    ax.tick_params(labelsize=7, length=2, width=0.5, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.5)
    ax.grid(axis="x", linewidth=0.3, alpha=0.25)
    ax.set_axisbelow(True)
    letter(x_axes - bar_lab - 0.0, y_top - 0.20, key)


barplot(counts_d, name_d, MARGIN + bar_lab, y3 + 0.25, "d")
barplot(counts_e, name_e, MARGIN + half + bar_lab, y3 + 0.25, "e")

print(f"width {W:.2f} in x height {H:.2f} in")
pubstyle.save(fig, args.outstem, bbox_inches=None)
plt.close(fig)
print(f"Saved: {args.outstem}.pdf/.svg/.png")

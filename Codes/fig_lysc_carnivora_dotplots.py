"""Grouped figure: a Lysyl endopeptidase (LysC) bar plot, b Carnivora canine/feline/overlap bar
plot, c Mesomycoplasma and d Yeast dot plots (top N proteins x top N datasets).

Same styling and code as fig_dotplots_barplots.py. Double-column width (180 mm).
Output: fig_lysc_carnivora_dotplots.{pdf,svg,png}.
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
import pubstyle                                          # noqa: E402
import peptide_dotplots_batch as pdb                     # noqa: E402
from single_protein_barplot import protein_counts        # noqa: E402
from carnivora_cat_dog_barplot import cat_dog_table, COL, LAB  # noqa: E402

# panel b colour scheme (canine, both, feline): purple / teal / peach, dark - mid - light
PALETTES = {
    "purpleteal": ("#8059B5", "#5BC0B0", "#FFEBD2"),
}

ap = argparse.ArgumentParser()
ap.add_argument("--matches", default=str(ROOT / "Match_results"))
ap.add_argument("--carnivora", default=str(ROOT / "Match_results" / "Carnivora_custom_match.csv"))
ap.add_argument("--outstem", default="fig_lysc_carnivora_dotplots")
ap.add_argument("--top", type=int, default=25)
ap.add_argument("--min-peptides", type=int, default=3)
ap.add_argument("--carnivora-min", type=int, default=7,
                help="minimum unique peptides per dataset in panel b (default 7)")
ap.add_argument("--palette", choices=list(PALETTES), default="purpleteal",
                help="colour scheme of panel b")
args = ap.parse_args()
MT = _Path(args.matches)

pubstyle.apply_style()
plt.rcParams.update({"font.size": 7})
BLUE = "#0072B2"

# ------------------------------------------------------------------------ data
panels = {}
for key, label in {"c": "Mesomycoplasma", "d": "Yeast"}.items():
    df = pd.read_csv(MT / f"{label}_custom_match.csv", low_memory=False)
    res = pdb.build_protein_dataset_matrix(df, label, top_n=args.top,
                                           min_peptides=args.min_peptides, max_datasets=args.top)
    ro, co = pdb.cluster_order(res["piv_sub"])
    piv = res["piv_sub"].iloc[ro, co]
    names = [(res["name_lookup"].get(a) or a) for a in piv.index]
    names = [n if len(n) <= 32 else n[:29] + "\u2026" for n in names]
    panels[key] = dict(label=label, piv=piv, names=names, lab_w=0.053 * max(len(n) for n in names) + 0.08)
    print(f"{key}: {label}: {piv.shape[0]} proteins x {piv.shape[1]} datasets")

nmax = max(p["piv"].values.max() for p in panels.values())
D0, D1 = 2.4, 7.8


def diam(n):
    return D0 + (D1 - D0) * np.log10(np.asarray(n, float) + 1) / np.log10(nmax + 1)


counts_a, name_a = protein_counts(MT / "Pseudomonas_custom_match.csv", "Lysyl endopeptidase", args.min_peptides)
CARN = dict(zip(("dog", "both", "cat"), PALETTES[args.palette]))
tb = cat_dog_table(args.carnivora, args.carnivora_min)

# ---------------------------------------------------------------------- layout
W, MARGIN, GAP = 7.09, 0.10, 0.30
half = (W - 2 * MARGIN - GAP) / 2
ROW_H, TITLE, XLAB, BAR_PITCH = 0.11, 0.22, 0.80, 0.165
nb = len(counts_a)            # both bar panels share panel a's height
row1_h = 0.25 + nb * BAR_PITCH + 0.75
nr = max(p["piv"].shape[0] for p in panels.values())
row2_h = TITLE + nr * ROW_H + XLAB
GAP_V = 0.20
H = 0.08 + row1_h + GAP_V + row2_h
fig = plt.figure(figsize=(W, H))


def ax_in(x, y_top, w, h, **kw):
    return fig.add_axes([x / W, (H - y_top - h) / H, w / W, h / H], **kw)


def letter(x, y_top, s):
    fig.text(x / W, 1 - y_top / H, s, fontsize=12, fontweight="bold", va="top", ha="left")


def style_bar(ax, xm, xlabel):
    ax.set_xlim(0, xm * 1.15)
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=5))
    ax.set_xlabel(xlabel, fontsize=7.5, labelpad=2, linespacing=1.25)
    ax.set_ylabel("Dataset", fontsize=7.5, labelpad=2)
    ax.tick_params(labelsize=7, length=2, width=0.5, pad=2)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.5)
    ax.grid(axis="x", linewidth=0.3, alpha=0.25)
    ax.set_axisbelow(True)


y1 = 0.08
bar_lab, bar_w = 1.00, half - 1.00 - 0.45
# a: LysC
xa = MARGIN + bar_lab
ax = ax_in(xa, y1 + 0.25, bar_w, len(counts_a) * BAR_PITCH)
bars = ax.barh(counts_a.index.astype(str), counts_a.values, height=0.62, color=BLUE, edgecolor="none")
ax.invert_yaxis()
for b, v in zip(bars, counts_a.values):
    ax.text(v + counts_a.max() * 0.02, b.get_y() + b.get_height() / 2, f"{v:,}", va="center", fontsize=7)
style_bar(ax, counts_a.max(), f"Unique peptides\n({name_a})")
letter(MARGIN, y1, "a")
# b: Carnivora stacked
xb = MARGIN + half + GAP + bar_lab
ax = ax_in(xb, y1 + 0.25, bar_w, len(counts_a) * BAR_PITCH)
left = pd.Series(0, index=tb.index)
for c in ("dog", "both", "cat"):
    ax.barh(tb.index.astype(str), tb[c], left=left, height=0.62, color=CARN[c],
            edgecolor="#555555", linewidth=0.35, label=LAB[c])
    left = left + tb[c]
ax.invert_yaxis()
for i, v in enumerate(tb["total"]):
    ax.text(v + tb["total"].max() * 0.02, i, f"{v:,}", va="center", fontsize=7)
style_bar(ax, tb["total"].max(), "Unique peptides\n(Carnivora)")
ax.set_title("Carnivora", loc="left", fontsize=8.5, fontweight="bold", pad=3)
ax.legend(frameon=False, fontsize=7, loc="lower right", handlelength=1.1, handleheight=1.1)
letter(MARGIN + half + GAP, y1, "b")


def dotplot(key, x0, y_top):
    p = panels[key]
    piv, names = p["piv"], p["names"]
    r, c = piv.shape
    pxs = min(0.22, (half - p["lab_w"] - 0.05) / c)
    ax = ax_in(x0 + p["lab_w"], y_top + TITLE, c * pxs, r * ROW_H)
    ys, xs = np.nonzero(piv.values > 0)
    ax.scatter(xs, ys, s=diam(piv.values[ys, xs]) ** 2, color=BLUE, alpha=0.85, linewidths=0, zorder=3)
    ax.set_xlim(-0.6, c - 0.4)
    ax.set_ylim(r - 0.5, -0.5)
    ax.set_yticks(range(r)); ax.set_yticklabels(names, fontsize=7)
    ax.set_xticks(range(c))
    ax.set_xticklabels([str(d) for d in piv.columns], rotation=45, ha="right",
                       rotation_mode="anchor", fontsize=6.5)
    ax.tick_params(axis="both", length=1.5, width=0.4, pad=1.5)
    ax.set_xlabel("Dataset", fontsize=7.5, labelpad=2)
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(p["label"], loc="left", fontsize=8.5, fontweight="bold", pad=3)


y2 = y1 + row1_h + GAP_V
dotplot("c", MARGIN, y2); letter(MARGIN, y2, "c")
dotplot("d", MARGIN + half + GAP, y2); letter(MARGIN + half + GAP, y2, "d")

# size legend for c and d: one horizontal row in the gap above the dot plots, right-aligned
leg = ax_in(W - 2.75, y2 - 0.32, 2.65, 0.2)
leg.set_xlim(0, 1); leg.set_ylim(0, 1); leg.axis("off")
leg.text(0, 0.5, "Unique peptides", fontsize=7, fontweight="bold", va="center")
ticks = sorted({1, 10, 100, int(nmax)} if nmax > 100 else {1, 10, int(nmax)})
for i, n in enumerate(ticks):
    xx = 0.47 + i * 0.19
    leg.scatter([xx], [0.5], s=diam(n) ** 2, color=BLUE, alpha=0.85, linewidths=0, clip_on=False)
    leg.text(xx + 0.045, 0.5, f"{n:,}", fontsize=7, va="center")

print(f"width {W:.2f} in x height {H:.2f} in")
pubstyle.save(fig, args.outstem, bbox_inches=None)
plt.close(fig)
print(f"Saved: {args.outstem}.pdf/.svg/.png")

"""Supplementary figure: the clustered heatmap of fig_waffle_heatmap (panel b) on its own, large enough
that every dataset ID on the x axis is readable (one column = 0.105 in, IDs rotated 90 degrees).

% unique peptides per dataset for the top-20 taxon labels, log colour scale (Blues), Ward clustering of
labels and datasets. Output: fig_heatmap_supplementary.{pdf,svg,png}  (about 25 x 8 in; 600 dpi PNG).
"""
import argparse
from pathlib import Path as _Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from scipy.cluster.hierarchy import dendrogram, linkage

import pubstyle

_ROOT = _Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--input", default=str(_ROOT / "Labelled_results" /
                                       "all_datasets_labelled.csv"))
ap.add_argument("--outstem", default="fig_heatmap_supplementary")
ap.add_argument("--top", type=int, default=20)
ap.add_argument("--col-in", type=float, default=0.105, help="inches per dataset column")
ap.add_argument("--row-in", type=float, default=0.24, help="inches per taxon row")
args = ap.parse_args()

pubstyle.apply_style()
plt.rcParams.update({"font.size": 8})

df = pd.read_csv(args.input, usecols=["Dataset", "peptide", "custom_taxonomic_label"], low_memory=False)
uc = df.groupby(["Dataset", "custom_taxonomic_label"])["peptide"].nunique().unstack(fill_value=0)
totals = uc.sum(axis=1)
cols = uc.sum().nlargest(args.top).index
pct = (uc[cols].div(totals, axis=0) * 100).T.clip(lower=0.01)       # labels x datasets
r_link = linkage(pct.values, method="ward", metric="euclidean")
c_link = linkage(pct.values.T, method="ward", metric="euclidean")
r_dn = dendrogram(r_link, no_plot=True)
c_dn = dendrogram(c_link, no_plot=True)
pct = pct.iloc[r_dn["leaves"], c_dn["leaves"]]
n_r, n_c = pct.shape

# ------------------------------------------------------------------ layout (inches)
hm_w, hm_h = n_c * args.col_in, n_r * args.row_in
LEFT, RIGHT = 0.30 + 0.9 + 0.1, 2.0            # row dendrogram + gap | row labels
DEND_H, DEND_W = 0.9, 0.9
LAB_H = 0.72                                   # rotated dataset IDs (12 characters at 6.5 pt)
XLAB, CB_Y, CB_H = 0.30, 0.55, 0.16           # axis label; colour bar position/height
W = LEFT + hm_w + RIGHT
hm_y = CB_Y + CB_H + 0.45 + XLAB + LAB_H          # leave room for colour-bar ticks and gap
H = 0.12 + DEND_H + 0.04 + hm_h + hm_y
fig = plt.figure(figsize=(W, H))


def axes_in(x, y, w, h, **kw):                  # inches from bottom-left
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


hm_x = LEFT
hm = axes_in(hm_x, hm_y, hm_w, hm_h)
cmap = plt.cm.Blues.copy()
cmap.set_under("white")
cmap.set_bad("white")                           # absent (zero) cells are white
norm = LogNorm(vmin=0.01, vmax=pct.values.max())
im = hm.imshow(np.ma.masked_less_equal(pct.values, 0.01), aspect="auto", cmap=cmap, norm=norm,
               interpolation="nearest")
for s in hm.spines.values():
    s.set_visible(False)
hm.set_xticks(range(n_c))
hm.set_xticklabels(pct.columns, rotation=90, fontsize=6.5, va="top", ha="center")
hm.tick_params(axis="x", length=2, width=0.4, pad=1.5)
hm.yaxis.tick_right()
hm.set_yticks(range(n_r))
hm.set_yticklabels(pct.index, fontsize=9)
hm.tick_params(axis="y", length=0, pad=4)
hm.set_xlabel(f"Dataset (n = {n_c}, hierarchically clustered)", fontsize=9, labelpad=4)

cd = axes_in(hm_x, hm_y + hm_h + 0.04, hm_w, DEND_H)
dendrogram(c_link, ax=cd, no_labels=True, color_threshold=0, above_threshold_color="#555555")
for ln in cd.collections:
    ln.set_linewidth(0.5)
cd.axis("off")
rd = axes_in(hm_x - DEND_W - 0.04, hm_y, DEND_W, hm_h)
dendrogram(r_link, ax=rd, orientation="left", no_labels=True, color_threshold=0,
           above_threshold_color="#555555")
for ln in rd.collections:
    ln.set_linewidth(0.5)
rd.set_ylim(10 * n_r, 0)
rd.axis("off")

cb = axes_in(hm_x + hm_w / 2 - 1.6, CB_Y, 3.2, CB_H)
cbar = fig.colorbar(im, cax=cb, orientation="horizontal")
cbar.set_ticks([0.01, 0.1, 1, 10, 100])
cbar.set_ticklabels(["0.01", "0.1", "1", "10", "100"])
cbar.ax.tick_params(labelsize=8, length=2)
cbar.outline.set_linewidth(0.4)
cbar.set_label("Unique peptides per dataset (%, log scale)", fontsize=9, labelpad=2)

print(f"{n_r} labels x {n_c} datasets; figure {W:.1f} x {H:.1f} in")
pubstyle.save(fig, args.outstem, bbox_inches=None)
plt.close(fig)
print(f"Saved: {args.outstem}.pdf/.svg/.png")

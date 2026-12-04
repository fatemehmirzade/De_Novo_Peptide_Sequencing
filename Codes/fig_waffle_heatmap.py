"""Combined figure: (a) waffle of identified non-human peptides by taxon, (b) clustered
heatmap of % unique peptides per dataset (top-20 labels, log colour scale, Ward clustering).

Double-column width (180 mm). Heatmap uses the original Blues colour scale. Output: fig_waffle_heatmap.{pdf,svg,png}.
"""
import argparse
from pathlib import Path as _Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import dendrogram, linkage

import pubstyle

_ROOT = _Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--input", default=str(_ROOT / "Labelled_results" /
                                       "all_datasets_labelled.csv"))
ap.add_argument("--outstem", default="fig_waffle_heatmap")
ap.add_argument("--waffle-top", type=int, default=25)
ap.add_argument("--heatmap-top", type=int, default=20)
args = ap.parse_args()

pubstyle.apply_style()
plt.rcParams.update({"font.size": 8})

df = pd.read_csv(args.input, usecols=["Dataset", "peptide", "custom_taxonomic_label"], low_memory=False)
counts = df["custom_taxonomic_label"].value_counts()

# ---------------------------------------------------------------- waffle data
TOP_N, ROWS, COLS = args.waffle_top, 20, 20
top, other = counts.head(TOP_N), counts.iloc[TOP_N:].sum()
w_labels = list(top.index) + [f"Other ({len(counts) - TOP_N:,} taxa)"]
w_values = np.array(list(top.values) + [other])
w_colors = pubstyle.taxon_colors(TOP_N) + [pubstyle.OTHER_GREY]
colour_of = dict(zip(top.index, w_colors[:TOP_N]))
N = ROWS * COLS
squares = np.round(w_values / w_values.sum() * N).astype(int)
squares[np.argmax(squares)] += N - squares.sum()
cat = np.repeat(np.arange(len(w_values)), squares)
cat = np.pad(cat, (0, N - len(cat)), constant_values=len(w_values) - 1)

# --------------------------------------------------------------- heatmap data
uc = df.groupby(["Dataset", "custom_taxonomic_label"])["peptide"].nunique().unstack(fill_value=0)
totals = uc.sum(axis=1)
cols = uc.sum().nlargest(args.heatmap_top).index
pct = (uc[cols].div(totals, axis=0) * 100).T.clip(lower=0.01)       # labels x datasets
r_link = linkage(pct.values, method="ward", metric="euclidean")
c_link = linkage(pct.values.T, method="ward", metric="euclidean")
r_dn = dendrogram(r_link, no_plot=True)
c_dn = dendrogram(c_link, no_plot=True)
pct = pct.iloc[r_dn["leaves"], c_dn["leaves"]]
n_r, n_c = pct.shape

# --------------------------------------------------------------------- figure
ROW_H, HM_Y, DEND_H, A_H = 0.135, 1.0, 0.42, 3.3
W = 7.09                                           # inches (180 mm wide)
H = 0.15 + A_H + 0.40 + DEND_H + 0.03 + n_r * ROW_H + HM_Y
fig = plt.figure(figsize=(W, H))


def axes_in(x, y, w, h, **kw):                     # inches from bottom-left
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


# ---- panel a: waffle + legend
a_top, a_h = H - 0.15, A_H
wx = axes_in(0.35, a_top - a_h, a_h, a_h)
gap = 0.12
for i in range(N):
    r, c = divmod(i, COLS)
    wx.add_patch(Rectangle((c, ROWS - r - 1), 1 - gap, 1 - gap, facecolor=w_colors[cat[i]],
                           edgecolor="none"))
wx.set_xlim(0, COLS); wx.set_ylim(0, ROWS); wx.set_aspect("equal"); wx.axis("off")

pc = w_values / w_values.sum() * 100
half = (len(w_labels) + 1) // 2
lx0, lx1 = 0.35 + a_h + 0.25, 0.35 + a_h + 0.25 + 1.62
lax = axes_in(lx0, a_top - a_h, W - lx0 - 0.05, a_h); lax.axis("off")
lax.set_xlim(0, 1); lax.set_ylim(0, 1)
for k, (lab, p, colr) in enumerate(zip(w_labels, pc, w_colors)):
    col, row = divmod(k, half)
    x = col * 0.52
    y = 0.955 - row * 0.0715
    lax.add_patch(Rectangle((x, y - 0.025), 0.030, 0.046, facecolor=colr, edgecolor="none",
                            transform=lax.transAxes, clip_on=False))
    lax.text(x + 0.044, y - 0.002, f"{lab}  {p:.1f}%", fontsize=8, va="center",
             transform=lax.transAxes)

# ---- panel b: clustered heatmap
hm_x, hm_w = 0.95, 4.95
hm_y, hm_h = HM_Y, n_r * ROW_H
dend_h, dend_w = DEND_H, 0.55
hm = axes_in(hm_x, hm_y, hm_w, hm_h)
cmap_blues = plt.cm.Blues.copy()
cmap_blues.set_under("white")
cmap_blues.set_bad("white")      # absent (zero) cells are drawn white
norm = LogNorm(vmin=0.01, vmax=pct.values.max())
im = hm.imshow(np.ma.masked_less_equal(pct.values, 0.01), aspect="auto", cmap=cmap_blues, norm=norm, interpolation="nearest")
hm.set_xticks([]); hm.set_yticks([])
for s in hm.spines.values():
    s.set_visible(False)
hm.set_xlabel(f"Dataset (n = {n_c}, hierarchically clustered)", fontsize=8, labelpad=3)

# row labels + colour chips matching panel a
from matplotlib.transforms import blended_transform_factory as btf
tr = btf(hm.transAxes, hm.transData)
for i, lab in enumerate(pct.index):
    hm.text(1.012, i, lab, transform=tr, va="center", ha="left", fontsize=7.5)

cd = axes_in(hm_x, hm_y + hm_h + 0.03, hm_w, dend_h)
dendrogram(c_link, ax=cd, no_labels=True, color_threshold=0, above_threshold_color="#555555")
for ln in cd.collections:
    ln.set_linewidth(0.45)
cd.axis("off")
rd = axes_in(hm_x - dend_w - 0.03, hm_y, dend_w, hm_h)
dendrogram(r_link, ax=rd, orientation="left", no_labels=True, color_threshold=0,
           above_threshold_color="#555555")
for ln in rd.collections:
    ln.set_linewidth(0.45)
rd.set_ylim(10 * n_r, 0)
rd.axis("off")

cb = axes_in(hm_x + hm_w * 0.5 - 1.2, 0.52, 2.4, 0.12)
cbar = fig.colorbar(im, cax=cb, orientation="horizontal")
cbar.set_ticks([0.01, 0.1, 1, 10, 100])
cbar.set_ticklabels(["0.01", "0.1", "1", "10", "100"])
cbar.ax.tick_params(labelsize=7.5, length=2)
cbar.outline.set_linewidth(0.4)
cbar.set_label("Unique peptides per dataset (%, log scale)", fontsize=8, labelpad=2)

# panel letters
fig.text(0.004, 1 - 0.02 / H, "a", fontsize=13, fontweight="bold", va="top")
fig.text(0.004, (hm_y + hm_h + 0.03 + dend_h + 0.18) / H, "b", fontsize=13, fontweight="bold", va="top")

pubstyle.save(fig, args.outstem, bbox_inches=None)
plt.close(fig)
print("Saved:", args.outstem + ".pdf/.svg/.png")

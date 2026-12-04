"""
plot_taxonomy_heatmap.py
---------------------
Heatmap using the new order-level labelled CSV.

Labels are raw taxonomic order names for eukaryotes, genus/family/order/class
names for bacteria and viruses, and "Yeast" as the one named exception.

Output (--outdir, default ./figures/):
  taxa_clustermap.png / .pdf

Usage:
  python plot_taxonomy_heatmap.py
  python plot_taxonomy_heatmap.py --input /path/to/file.csv --outdir ./figures
  python plot_taxonomy_heatmap.py --top 30 --dpi 300
"""

from pathlib import Path as _Path
_ROOT = _Path(__file__).resolve().parents[1]  # repo root
import argparse
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd
import seaborn as sns

warnings.filterwarnings("ignore")

import pubstyle
pubstyle.apply_style()

# -- CLI -----------------------------------------------------------------------
parser = argparse.ArgumentParser()
parser.add_argument(
    "--input",
    default=str(_ROOT / "Labelled_results" / "all_datasets_labelled.csv"),
)
parser.add_argument("--outdir", default="./figures")
parser.add_argument("--top",  type=int, default=20,
    help="Top N labels by total unique peptide count (default 20)")
parser.add_argument("--dpi",  type=int, default=600)
parser.add_argument("--exclude-labels", nargs="+", default=[],
    metavar="LABEL",
    help="Labels to exclude, e.g. --exclude-labels Primates Yeast")
parser.add_argument("--min-peptides", type=int, default=1,
    metavar="N",
    help="Minimum unique peptides for a cell to be shown as non-zero (default 1).")
args = parser.parse_args()

EXCLUDE = set(args.exclude_labels)
if EXCLUDE:
    print(f"  Excluding labels from plot: {sorted(EXCLUDE)}")
os.makedirs(args.outdir, exist_ok=True)

# -- Load ----------------------------------------------------------------------
print(f"Loading {args.input} ...")
df = pd.read_csv(args.input, low_memory=False)
print(f"  {len(df):,} rows  |  {df['Dataset'].nunique()} datasets  |  "
      f"{df['custom_taxonomic_label'].nunique()} labels")

# -- Unique-peptide pivot ------------------------------------------------------
print("\nCounting unique peptides per Dataset × label ...")
unique_counts = (
    df.groupby(["Dataset", "custom_taxonomic_label"])["peptide"]
    .nunique()
    .unstack(fill_value=0)
)
dataset_totals = unique_counts.sum(axis=1)

if EXCLUDE:
    unique_counts = unique_counts.drop(
        columns=[c for c in EXCLUDE if c in unique_counts.columns]
    )

top_cols   = unique_counts.sum().nlargest(args.top).index
unique_top = unique_counts[top_cols]

pct_unique = unique_top.div(dataset_totals, axis=0) * 100

print(f"  Top {args.top} labels: {list(top_cols)}")

# Transpose: labels -> rows, datasets -> columns
pct_unique = pct_unique.T
N_R, N_C = pct_unique.shape   # N_R = n_labels, N_C = n_datasets

# -- Figure geometry -----------------------------------------------------------
ROW_H = 0.40
COL_W = 0.12
heat_h     = ROW_H * N_R
heat_w     = COL_W * N_C
dendro_row = max(0.6, heat_h * 0.10)
dendro_col = max(1.2, heat_w * 0.08)
fig_w = dendro_col + heat_w + 1.8
fig_h = dendro_row + heat_h + 3.5
y_fs  = max(9,   min(12,  240 / N_R))
x_fs  = max(4.5, min(7.5, 520 / N_C))

print(f"\n  Figure: {fig_w:.1f} × {fig_h:.1f} in  "
      f"({fig_w*args.dpi:.0f} × {fig_h*args.dpi:.0f} px)")

# -- Clustermap ----------------------------------------------------------------
print("\nGenerating heatmap ...")
pct_log = pct_unique.clip(lower=0.01)

if args.min_peptides > 1:
    print(f"  Masking cells with < {args.min_peptides} unique peptides -> white")
    below_threshold = unique_top.T < args.min_peptides
    pct_log = pct_log.where(~below_threshold, other=0.0)

vmin_log = pct_log.values[pct_log.values > 0].min()
vmax_log = pct_log.values.max()
log_norm = LogNorm(vmin=vmin_log, vmax=vmax_log)

cmap_blues = plt.get_cmap(pubstyle.SEQ_CMAP).copy()
cmap_blues.set_under("white")

g = sns.clustermap(
    pct_log,
    method="ward",
    metric="euclidean",
    cmap=cmap_blues,
    norm=log_norm,
    figsize=(fig_w, fig_h),
    yticklabels=True,
    xticklabels=True,
    linewidths=0.3,
    linecolor="#ffffff",
    cbar_kws={"label": "% unique peptides (log scale)", "shrink": 0.6, "aspect": 15},
    dendrogram_ratio=(dendro_row / fig_h, dendro_col / fig_w),
    colors_ratio=0.01,
)

ax = g.ax_heatmap
ax.tick_params(axis="y", labelsize=y_fs, length=0, pad=3)
ax.tick_params(axis="x", labelsize=x_fs, length=2, pad=4, rotation=90)
for lbl in ax.get_xticklabels():
    lbl.set_ha("center")
ax.set_xlabel("Dataset", fontsize=11, labelpad=10)
ax.set_ylabel("Taxonomic label", fontsize=11, labelpad=6)

for i in range(10, N_C, 10):
    ax.axvline(i, color="white", lw=0.8, alpha=0.7)

g.fig.canvas.draw()
hm_pos  = g.ax_heatmap.get_position()
cbar_ax = g.ax_cbar
cbar_ax.set_position([
    hm_pos.x1 + 0.08,
    hm_pos.y0 + hm_pos.height * 0.25,
    0.018,
    hm_pos.height * 0.50,
])
cbar_ax.yaxis.set_major_formatter(
    mticker.FuncFormatter(lambda x, _: f"{x:.3g} %")
)

g.fig.suptitle(
    f"% unique peptides per dataset (log colour scale)  \u2014  "
    f"top {args.top} labels, Ward clustering",
    fontsize=12, fontweight="bold", y=1.002,
)
g.fig.text(
    0.01, 0.003,
    f"Top {args.top} labels by total unique peptide count  |  "
    f"Ward linkage, Euclidean distance",
    fontsize=8, color="#555555", ha="left",
)

fname = "taxa_clustermap.png"
out   = os.path.join(args.outdir, fname)
g.fig.savefig(out, dpi=args.dpi, bbox_inches="tight", facecolor="white")
g.fig.savefig(out[:-4] + ".pdf", bbox_inches="tight", facecolor="white")
print(f"  OK  {fname}  ({os.path.getsize(out)//1024} KB)")
plt.close(g.fig)

print(f"\nDone -> {os.path.abspath(out)}")
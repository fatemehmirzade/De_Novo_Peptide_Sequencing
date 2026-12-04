"""
Journal-ready waffle chart: proportions of custom_taxonomic_label among
identified non-human peptides. Colorblind-safe (viridis), clean typography.
"""
from pathlib import Path as _Path
_ROOT = _Path(__file__).resolve().parents[1]  # repo root
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Rectangle, Patch

CSV_PATH = str(_ROOT / "Labelled_results" / "all_datasets_labelled.csv")
TOP_N = 25
ROWS, COLS = 20, 20  # 400 squares = 0.25% per square (finer resolution)

import pubstyle
pubstyle.apply_style()

df = pd.read_csv(CSV_PATH, low_memory=False)
n_total = len(df)
counts = df["custom_taxonomic_label"].value_counts()

top = counts.head(TOP_N)
other = counts.iloc[TOP_N:].sum()
labels = list(top.index) + [f"Other ({len(counts) - TOP_N} categories)"]
values = np.array(list(top.values) + [other])

colors = pubstyle.taxon_colors(TOP_N) + [pubstyle.OTHER_GREY]

N = ROWS * COLS
squares = np.round(values / values.sum() * N).astype(int)
squares[np.argmax(squares)] += N - squares.sum()
cat = np.repeat(np.arange(len(values)), squares)
cat = np.pad(cat, (0, N - len(cat)), constant_values=len(values) - 1)

fig, ax = plt.subplots(figsize=(8.5, 8.8))
gap = 0.12
for i in range(N):
    row, col = divmod(i, COLS)
    ax.add_patch(Rectangle((col, ROWS - row - 1), 1 - gap, 1 - gap,
                            facecolor=colors[cat[i]], edgecolor="white", linewidth=0.6))

ax.set_xlim(0, COLS)
ax.set_ylim(0, ROWS)
ax.set_aspect("equal")
ax.axis("off")


pct = values / values.sum() * 100
leg_labels = [f"{l}  \u2014  {p:.1f}% (n={v:,})" for l, p, v in zip(labels, pct, values)]
handles = [Patch(facecolor=c, edgecolor="white") for c in colors]
ax.legend(handles, leg_labels, loc="center left", bbox_to_anchor=(1.03, 0.5),
          frameon=False, fontsize=10, handlelength=1.2, handleheight=1.2, labelspacing=0.6)

plt.tight_layout()
pubstyle.save(fig, "taxa_waffle")

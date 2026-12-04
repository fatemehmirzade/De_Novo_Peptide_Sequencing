#!/usr/bin/env python3
"""Per dataset: unique Carnivora peptides matching dog only, cat only, or both (overlap).

A peptide is "canine" if it maps to a Canis lupus familiaris protein, "feline" if it maps to a
Felis catus protein, and "overlap" if it maps to both (the species cannot be told apart).
Bars are stacked, so bar length = unique peptides of that dataset. Datasets with fewer than
--min-peptides unique peptides in total are dropped.

  python carnivora_cat_dog_barplot.py Match_results/Carnivora_custom_match.csv --outdir Figures/barplots
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

import pubstyle

DOG, CAT = "UP000805418", "UP000823872"          # Canis lupus familiaris, Felis catus
COL = {"dog": "#E69F00", "both": "#999999", "cat": "#0072B2"}   # Okabe-Ito orange / grey / blue
LAB = {"dog": "Canine only", "both": "Both (overlap)", "cat": "Feline only"}
MM = 1 / 25.4


def cat_dog_table(path, min_peptides=3):
    """Unique peptides per dataset: columns dog / both / cat / total (datasets >= min_peptides)."""
    d = pd.read_csv(path, usecols=["peptide", "Dataset", "match_type", "proteome_id"], low_memory=False)
    d = d[d["match_type"] != "no_match"].dropna(subset=["proteome_id", "Dataset"])
    g = d.groupby(["Dataset", "peptide"])["proteome_id"].agg(set).reset_index()

    def cls(s):
        dog, cat = DOG in s, CAT in s
        return "both" if dog and cat else ("dog" if dog else ("cat" if cat else None))

    g["cls"] = g["proteome_id"].map(cls)
    t = g.dropna(subset=["cls"]).groupby(["Dataset", "cls"]).size().unstack(fill_value=0)
    for c in COL:
        if c not in t:
            t[c] = 0
    t = t[["dog", "both", "cat"]]
    t["total"] = t.sum(axis=1)
    t = t[t["total"] >= min_peptides].sort_values("total", ascending=False)
    if t.empty:
        raise SystemExit("no dataset passes --min-peptides")
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--min-peptides", type=int, default=3)
    ap.add_argument("--width-mm", type=float, default=88)
    ap.add_argument("--name", default="Carnivora_cat_dog_peptides")
    args = ap.parse_args()

    t = cat_dog_table(args.input, args.min_peptides)

    pubstyle.apply_style()
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8.5, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "axes.linewidth": 0.7})
    fig, ax = plt.subplots(figsize=(args.width_mm * MM, max(60 * MM, (0.19 * len(t) + 0.95) * 25.4 * MM)))
    left = pd.Series(0, index=t.index)
    for c in ("dog", "both", "cat"):
        ax.barh(t.index.astype(str), t[c], left=left, height=0.62, color=COL[c],
                edgecolor="white", linewidth=0.4, label=LAB[c])
        left = left + t[c]
    ax.invert_yaxis()
    xmax = t["total"].max()
    for i, v in enumerate(t["total"]):
        ax.text(v + xmax * 0.02, i, f"{v:,}", va="center", ha="left", fontsize=7.5)
    ax.set_xlabel("Unique peptides", labelpad=3)
    ax.set_ylabel("Dataset", labelpad=3)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis="x", linewidth=0.35, alpha=0.25)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", length=2.5, width=0.6, pad=2.5)
    ax.set_xlim(0, xmax * 1.12)
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=5))
    ax.legend(frameon=False, fontsize=7.5, loc="lower right", handlelength=1.1, handleheight=1.1)
    fig.tight_layout(pad=0.4)

    stem = Path(args.outdir) / args.name
    stem.parent.mkdir(parents=True, exist_ok=True)
    pubstyle.save(fig, str(stem))
    t.to_csv(f"{stem}.csv")
    plt.close(fig)
    print(t.to_string())
    print(f"\nTotals: canine only {t['dog'].sum()}, both {t['both'].sum()}, feline only {t['cat'].sum()}")
    print(f"Saved: {stem}.pdf / .svg / .png / .csv")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Unique peptides per dataset for one protein (horizontal bar plot).

Publication version: single-column width (88 mm), Okabe-Ito blue, embedded Arial,
vector PDF + SVG and a 600 dpi PNG. Peptides are counted as UNIQUE sequences per
dataset across every accession whose cleaned protein name matches (e.g. the two
Streptavidin accessions are pooled); datasets with fewer than --min-peptides are dropped.

  python single_protein_barplot.py Match_results/Streptomyces_custom_match.csv Streptavidin \
      --outdir Figures/barplots
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

import pubstyle

BAR_COLOUR = "#0072B2"      # Okabe-Ito blue
MM = 1 / 25.4


def protein_counts(path, protein, min_peptides=3):
    """Unique peptides per dataset for one protein name -> (counts Series, name as in the data)."""
    df = pd.read_csv(path, usecols=lambda c: c in {"peptide", "Dataset", "protein_name"})
    missing = {"peptide", "Dataset", "protein_name"} - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")
    # "A0ABS4LEM4 \u2014 Streptavidin" (em dash) -> "Streptavidin"
    df["protein"] = df["protein_name"].astype("string").str.split("\u2014", n=1).str[-1].str.strip()
    sel = df[df["protein"].str.casefold() == protein.strip().casefold()]
    if sel.empty:
        avail = sorted(df["protein"].dropna().unique())[:20]
        raise ValueError(f"No protein found matching '{protein}'. Available include: {avail}")
    counts = (sel.dropna(subset=["peptide", "Dataset"]).groupby("Dataset")["peptide"].nunique()
              .sort_values(ascending=False))
    counts = counts[counts >= min_peptides]
    if counts.empty:
        raise ValueError(f"No dataset has >= {min_peptides} unique peptides for '{protein}'.")
    return counts, sel["protein"].iloc[0]


def main():
    ap = argparse.ArgumentParser(description="Plot unique peptides per dataset for a protein.")
    ap.add_argument("input", help="match table CSV (needs peptide, Dataset, protein_name)")
    ap.add_argument("protein", help="protein name, e.g. Streptavidin (case-insensitive, exact)")
    ap.add_argument("-o", "--output", default=None,
                    help="output path stem or .pdf (default: <outdir>/<protein>_peptides)")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--min-peptides", type=int, default=3,
                    help="drop datasets with fewer unique peptides (default 3)")
    ap.add_argument("--title", default=None,
                    help="optional title (default none: put the protein/species in the caption)")
    ap.add_argument("--width-mm", type=float, default=88, help="figure width (default 88 = 1 column)")
    args = ap.parse_args()

    counts, pname = protein_counts(args.input, args.protein, args.min_peptides)

    pubstyle.apply_style()
    plt.rcParams.update({"font.size": 8, "axes.labelsize": 8.5, "xtick.labelsize": 8,
                         "ytick.labelsize": 8, "axes.linewidth": 0.7})

    h = max(55 * MM, (0.19 * len(counts) + 0.75) * 25.4 * MM)
    fig, ax = plt.subplots(figsize=(args.width_mm * MM, h))
    bars = ax.barh(counts.index.astype(str), counts.values, height=0.62,
                   color=BAR_COLOUR, edgecolor="none")
    ax.invert_yaxis()

    xmax = counts.max()
    for bar, v in zip(bars, counts.values):
        ax.text(v + xmax * 0.02, bar.get_y() + bar.get_height() / 2, f"{v:,}",
                va="center", ha="left", fontsize=7.5)

    ax.set_xlabel(f"Unique peptides\n({pname})", labelpad=3, linespacing=1.3)
    ax.set_ylabel("Dataset", labelpad=3)
    if args.title:
        ax.set_title(args.title, fontsize=9, fontweight="bold", loc="left", pad=5)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis="x", linewidth=0.35, alpha=0.25)
    ax.grid(axis="y", visible=False)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", length=2.5, width=0.6, pad=2.5)
    ax.set_xlim(0, xmax * 1.12)
    ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=5))
    fig.tight_layout(pad=0.4)

    if args.output:
        stem = Path(args.output).with_suffix("")
    else:
        stem = Path(args.outdir) / f"{args.protein.replace(' ', '_')}_peptides"
    stem.parent.mkdir(parents=True, exist_ok=True)
    pubstyle.save(fig, str(stem))
    plt.close(fig)

    print(f"\nProtein: {args.protein}   (>= {args.min_peptides} unique peptides per dataset)")
    print(counts.to_string())
    print(f"Saved: {stem}.pdf / .svg / .png")


if __name__ == "__main__":
    main()

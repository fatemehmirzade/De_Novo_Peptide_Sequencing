#!/usr/bin/env python3
"""Run map_peptides.py for every label in proteomes.tsv (needs internet).

Outputs go to Match_results/<file_stem>_custom_match.csv; proteomes are cached in Proteomes/
Labels with an empty `proteomes` column are skipped. Existing outputs are skipped
unless --force.

  python Codes/run_match_all.py                 # all labels
  python Codes/run_match_all.py --only Yeast Rodentia
"""
import argparse, csv, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LAB = ROOT / "Labelled_results/all_datasets_labelled.csv"
OUT = ROOT / "Match_results"

ap = argparse.ArgumentParser()
ap.add_argument("--only", nargs="+", help="labels to run (default: all with a proteome ID)")
ap.add_argument("--force", action="store_true", help="re-run even if the output exists")
ap.add_argument("--kmer-size", type=int, default=5)
args = ap.parse_args()

if not LAB.exists():
    sys.exit(f"Missing {LAB}: run label_peptides.py first")
OUT.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(open(ROOT / "proteomes.tsv"), delimiter="\t"))
summary = []
for r in rows:
    label, prot, stem = r["label"], r["proteomes"].split(), r["file_stem"]
    if args.only and label not in args.only:
        continue
    if not prot:
        summary.append((label, "SKIPPED (no proteome ID in proteomes.tsv)")); continue
    out = OUT / f"{stem}_custom_match.csv"
    if out.exists() and not args.force:
        status = "exists"
    else:
        print(f"\n=== {label}: {' '.join(prot)}", flush=True)
        rc = subprocess.run([sys.executable, str(ROOT / "Codes/map_peptides.py"),
                             "--input", str(LAB), "--output", str(out), "--label", label,
                             "--proteome", *prot, "--kmer-size", str(args.kmer_size)]
                            + ["--proteome-dir", str(ROOT / "Proteomes")]).returncode
        if rc:
            summary.append((label, f"FAILED (exit {rc})")); continue
        status = "ran"
    summary.append((label, status))
print("\n==== summary ====")
for l, s in summary:
    print(f"{l:16} {s}")

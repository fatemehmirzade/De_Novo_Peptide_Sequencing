"""candidate_proteins.py: for each match CSV and each custom_taxonomic_label, list the proteins
supported by at least --min-peptides distinct peptides (default 3) in at least --min-datasets
distinct datasets (default 2).

Peptides are assigned to one protein by the same parsimony (greedy set cover) as
peptide_dotplots_batch.py, so the counts agree with the dot plots. n_unique_peptides counts the
peptides that match only that protein; --require-unique filters on it.

  python candidate_proteins.py --input-dir Match_results/ --output-dir candidates/
  python candidate_proteins.py --input-dir Match_results/ --output-dir candidates/ --min-peptides 4 --min-datasets 3
"""

import argparse
from collections import defaultdict
from pathlib import Path

import pandas as pd


def greedy_set_cover(peptide_to_proteins):
    """Same parsimony algorithm as peptide_dotplots_batch.py: greedily picks
    the protein that covers the most still-uncovered peptides, repeats until
    everything is covered. Returns (selected_proteins, assignment), where
    `assignment` maps each peptide to the protein that "claimed" it -- so
    peptides shared between proteins only ever count toward one of them."""
    uncovered = set(peptide_to_proteins.keys())
    prot_map = defaultdict(set)
    for pep, prots in peptide_to_proteins.items():
        for p in prots:
            prot_map[p].add(pep)

    selected = []
    assignment = {}
    while uncovered:
        # sorted(): deterministic tie-break (alphabetical accession) so runs are reproducible
        best = max(sorted(prot_map), key=lambda p: len(prot_map[p] & uncovered))
        newly_covered = prot_map[best] & uncovered
        if not newly_covered:
            break
        selected.append(best)
        for pep in newly_covered:
            assignment[pep] = best
        uncovered -= newly_covered
    return selected, assignment


def build_candidate_table(df, label, min_peptides, min_datasets, require_unique):
    sub = df[df["custom_taxonomic_label"] == label].copy() if label else df.copy()
    if "match_type" not in sub.columns or "matched_protein" not in sub.columns:
        return None
    matched = sub[sub["match_type"] != "no_match"].copy()
    if matched.empty or "Dataset" not in matched.columns:
        return None

    def lookup(col):
        if col not in matched.columns:
            return {}
        tmp = matched.dropna(subset=["matched_protein", col])
        return dict(zip(tmp["matched_protein"], tmp[col]))

    name_lookup = lookup("protein_name")
    species_lookup = lookup("protein_species")
    proteome_id_lu = lookup("proteome_id")
    proteome_name_lu = lookup("proteome_name")

    # peptide -> set of matching proteins (within this label). Used both for
    # the n_unique_peptides column and to run the parsimony assignment.
    pep_to_prots = defaultdict(set)
    for pep, prot in zip(matched["peptide"], matched["matched_protein"]):
        pep_to_prots[pep].add(prot)

    # parsimony (greedy set cover): each peptide is credited to exactly one
    # protein, the same logic peptide_dotplots_batch.py uses for its dot
    # plot cells and peptide_table.csv, so the numbers here line up with
    # what you'll see there. This also means only proteins that are part of
    # the minimal parsimony solution can appear as candidates at all -- a
    # protein whose peptides are *all* better explained by other, higher-
    # coverage proteins won't get its own row, since it never "wins" any
    # peptide in the assignment.
    _, assignment = greedy_set_cover(pep_to_prots)

    pep_dataset = matched[["peptide", "Dataset"]].drop_duplicates().copy()
    pep_dataset["assigned_protein"] = pep_dataset["peptide"].map(assignment)
    pep_dataset = pep_dataset.dropna(subset=["assigned_protein"])

    n_peptides = pep_dataset.groupby("assigned_protein")["peptide"].nunique()
    n_datasets = pep_dataset.groupby("assigned_protein")["Dataset"].nunique()
    dataset_lists = pep_dataset.groupby("assigned_protein")["Dataset"].agg(
        lambda s: ";".join(sorted(set(s)))
    )

    # unique-peptide count per protein: peptides in pep_to_prots with size 1,
    # tallied against the protein they exclusively match (independent of the
    # parsimony assignment -- a peptide is either exclusive to one protein
    # or it isn't, regardless of who it ends up "credited" to)
    unique_counts = defaultdict(int)
    for pep, prots in pep_to_prots.items():
        if len(prots) == 1:
            unique_counts[next(iter(prots))] += 1

    rows = []
    for prot in n_peptides.index:
        rows.append({
            "matched_protein": prot,
            "protein_name": name_lookup.get(prot, ""),
            "protein_species": species_lookup.get(prot, ""),
            "proteome_id": proteome_id_lu.get(prot, ""),
            "proteome_name": proteome_name_lu.get(prot, ""),
            "n_peptides": int(n_peptides.get(prot, 0)),
            "n_unique_peptides": int(unique_counts.get(prot, 0)),
            "n_datasets": int(n_datasets.get(prot, 0)),
            "datasets": dataset_lists.get(prot, ""),
        })
    table = pd.DataFrame(rows)
    if table.empty:
        return table

    peptide_count_col = "n_unique_peptides" if require_unique else "n_peptides"
    table = table[
        (table[peptide_count_col] >= min_peptides) & (table["n_datasets"] >= min_datasets)
    ].copy()
    table = table.sort_values(["n_peptides", "n_datasets"], ascending=False)

    return table


def process_file(csv_path, output_dir, min_peptides, min_datasets, require_unique):
    print(f"Loading {csv_path.name} \u2026")
    try:
        df = pd.read_csv(csv_path, low_memory=False)
    except Exception:
        df = pd.read_csv(csv_path, low_memory=False, on_bad_lines="warn", engine="python")
        print("  \u26a0 some malformed rows were skipped.")

    if "custom_taxonomic_label" in df.columns:
        labels = sorted(df["custom_taxonomic_label"].dropna().unique().tolist())
    else:
        labels = [None]

    stem = csv_path.stem
    all_tables = []

    for label in labels:
        label_name = label if label else "All"
        table = build_candidate_table(df, label, min_peptides, min_datasets, require_unique)
        if table is None or table.empty:
            print(f"  [{label_name}] no proteins meet the threshold, skipping.")
            continue

        safe_label = str(label_name).replace(" ", "_").replace("/", "_")
        out_path = output_dir / f"{stem}__{safe_label}__candidate_proteins.csv"
        table.insert(0, "source_file", csv_path.name)
        table.insert(1, "label", label_name)
        table.to_csv(out_path, index=False)
        all_tables.append(table)
        print(f"  [{label_name}] wrote {out_path.name} ({len(table)} candidate proteins)")

    return all_tables


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", required=True, help="Folder containing match CSV files")
    parser.add_argument("--output-dir", required=True, help="Folder to write candidate lists into")
    parser.add_argument("--pattern", default="*.csv",
                         help="Glob pattern for input files within --input-dir (default: *.csv)")
    parser.add_argument("--min-peptides", type=int, default=3,
                         help="Minimum distinct peptides required (default: 3)")
    parser.add_argument("--min-datasets", type=int, default=2,
                         help="Minimum distinct datasets those peptides must span (default: 2)")
    parser.add_argument("--require-unique", action="store_true",
                         help="Filter on n_unique_peptides (peptides matching only this "
                              "protein) instead of the total n_peptides count. Stricter.")
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    csv_files = sorted(input_dir.glob(args.pattern))
    if not csv_files:
        print(f"No files matching '{args.pattern}' found in {input_dir}")
        return

    combined = []
    for csv_path in csv_files:
        combined += process_file(csv_path, output_dir, args.min_peptides, args.min_datasets,
                                  args.require_unique)

    if combined:
        all_df = pd.concat(combined, ignore_index=True)
        all_path = output_dir / "all_candidate_proteins.csv"
        all_df.to_csv(all_path, index=False)
        print(f"\nWrote combined list: {all_path.name} ({len(all_df)} rows total)")


if __name__ == "__main__":
    main()

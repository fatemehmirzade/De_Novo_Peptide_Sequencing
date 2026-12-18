"""
label_peptides.py
--------------
Loads all Unipept result CSVs, applies the custom taxonomic classifier,
resolves remaining 'Other' rows, and saves the result to:

    <OUTPUT_DIR>/all_datasets_labelled.csv

Usage:
    python label_peptides.py
"""

from pathlib import Path as _Path
_ROOT = _Path(__file__).resolve().parents[1]  # repo root
import os
import re
import pandas as pd

# -- Paths ----------------------------------------------------------------------
UNIPEPT_FOLDER = str(_ROOT / "Unipept_results")
OUTPUT_DIR     = str(_ROOT / "Labelled_results")
OUTPUT_FILE    = os.path.join(OUTPUT_DIR, "all_datasets_labelled.csv")
os.makedirs(OUTPUT_DIR, exist_ok=True)

# -- 1. Load & combine ----------------------------------------------------------
print("Loading Unipept CSVs...")
dfs = []
for file in os.listdir(UNIPEPT_FOLDER):
    if not file.endswith(".csv"):
        continue
    fpath = os.path.join(UNIPEPT_FOLDER, file)
    if os.path.getsize(fpath) == 0:
        print(f"  Skipping empty file: {file}")
        continue
    df = pd.read_csv(fpath, encoding="latin1")
    m = re.search(r"(MSV\d+|PXD\d+|PRD\d+)", file, re.IGNORECASE)
    df["Dataset"] = m.group(1) if m else file.replace("_unipept.csv", "")
    dfs.append(df)

combined_df = pd.concat(dfs, ignore_index=True)
combined_df["length"] = combined_df["peptide"].apply(len)
combined_df = combined_df[combined_df["length"] >= 10].reset_index(drop=True)
print(f"Loaded: {len(combined_df):,} rows  |  {combined_df['Dataset'].nunique()} datasets")

# -- 2. Rank specificity --------------------------------------------------------
RANK_ORDER = [
    "no rank", "domain", "realm", "kingdom", "subkingdom", "superphylum",
    "phylum", "subphylum", "superclass", "class", "subclass", "superorder",
    "order", "suborder", "infraorder", "superfamily", "family", "subfamily",
    "tribe", "subtribe", "genus", "subgenus", "species group",
    "species subgroup", "species", "subspecies", "strain", "varietas", "forma",
]
RANK_SPECIFICITY = {rank: i for i, rank in enumerate(RANK_ORDER)}
ORDER_LEVEL = RANK_SPECIFICITY["order"]
GENUS_LEVEL = RANK_SPECIFICITY["genus"]

YEAST_GENERA = {
    "saccharomyces", "candida", "pichia", "kluyveromyces",
    "schizosaccharomyces", "yarrowia", "cryptococcus", "torulaspora",
}


def is_specific_enough(row):
    """True if:
    - Yeast genera:   genus-level or more specific
    - Everything else: order-level or more specific
    """
    rank = str(row["taxon_rank"]).strip().lower() if pd.notna(row["taxon_rank"]) else ""
    specificity = RANK_SPECIFICITY.get(rank, -1)
    genus = str(row.get("genus_name", "")).strip().lower()
    if genus in YEAST_GENERA:
        return specificity >= GENUS_LEVEL
    return specificity >= ORDER_LEVEL


# -- 3. Classifier --------------------------------------------------------------
def assign_custom_label(row):
    def safe_get(col):
        try:
            val = row[col]
            return str(val).strip().lower() if pd.notna(val) else ""
        except KeyError:
            return ""

    def safe_get_raw(col):
        try:
            val = row[col]
            return str(val).strip() if pd.notna(val) else ""
        except KeyError:
            return ""

    domain_name  = safe_get("domain_name")
    kingdom_name = safe_get("kingdom_name")
    genus_name   = safe_get_raw("genus_name")

    # Priority 1: Bacteria -> genus / family / order / class name
    if domain_name == "bacteria" or kingdom_name == "bacteria":
        for col in ["genus_name", "family_name", "order_name", "class_name"]:
            val = safe_get_raw(col)
            if val:
                return val
        return "Bacteria (unclassified)"

    # Priority 2: Viruses -> genus / family / order / class name
    if "vir" in domain_name or "vir" in kingdom_name:
        for col in ["genus_name", "family_name", "order_name", "class_name"]:
            val = safe_get_raw(col)
            if val:
                return val
        return "Virus (unclassified)"

    # Priority 3: Yeast
    if genus_name.lower() in YEAST_GENERA:
        return "Yeast"

    # Priority 4: Eukaryotes -> order name
    order = safe_get_raw("order_name")
    if order:
        return order

    return "Other"


# -- 4. Filter and apply labels -------------------------------------------------
print("\nFiltering: yeast to genus-level+, all others to order-level+...")
df = combined_df.copy()
df["is_specific_enough"] = df.apply(is_specific_enough, axis=1)
print(f"  Rows before : {len(df):,}")
print(f"  Excluded    : {(~df['is_specific_enough']).sum():,}")

df_filtered = df[df["is_specific_enough"]].copy().reset_index(drop=True)
print(f"  Rows after  : {len(df_filtered):,}")

print("\nApplying classifier...")
errors, results = [], []
for i, row in df_filtered.iterrows():
    try:
        results.append(assign_custom_label(row))
    except Exception as e:
        errors.append((i, str(e)))
        results.append("ERROR")

df_filtered["custom_taxonomic_label"] = results

if errors:
    print(f"WARNING  {len(errors)} rows errored:")
    for idx, msg in errors[:10]:
        print(f"  Row {idx}: {msg}")
else:
    print("OK All rows labelled successfully")

# Drop any remaining 'Other' rows
n_before = len(df_filtered)
df_filtered = df_filtered[df_filtered["custom_taxonomic_label"] != "Other"].reset_index(drop=True)
print(f"'Other' rows dropped: {n_before - len(df_filtered):,}")
print(f"Final row count: {len(df_filtered):,}")

# -- 5. Save --------------------------------------------------------------------
print(f"\nSaving to {OUTPUT_FILE} ...")
df_filtered.to_csv(OUTPUT_FILE, index=False)
print(f"OK Saved {len(df_filtered):,} rows -> {OUTPUT_FILE}")

print("\nLabel counts:")
print(df_filtered["custom_taxonomic_label"].value_counts().to_string())
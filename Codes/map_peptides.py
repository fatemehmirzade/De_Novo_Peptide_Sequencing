"""
map_peptides.py
---------------
Map peptides from a labelled CSV to a UniProt reference proteome.
Stores protein names (gene + description) alongside accessions.

Now supports I/L equivalence (Isoleucine <-> Leucine treated as identical).
"""

import argparse
import gzip
import io
import os
import re
import sys
import time
from urllib.parse import urlencode
from collections import defaultdict

import pandas as pd
import requests
from Bio import SeqIO
from tqdm import tqdm

# ---------------------------------------------------------------------------
# Optional fast edit-distance
# ---------------------------------------------------------------------------
try:
    from Levenshtein import distance as lev_distance
except ImportError:
    def lev_distance(a, b):
        if len(a) < len(b):
            a, b = b, a
        prev = list(range(len(b) + 1))
        for i, ca in enumerate(a):
            curr = [i + 1]
            for j, cb in enumerate(b):
                curr.append(min(prev[j] + (ca != cb),
                                curr[j] + 1,
                                prev[j + 1] + 1))
            prev = curr
        return prev[-1]


# ---------------------------------------------------------------------------
# I/L normalisation
# ---------------------------------------------------------------------------
def normalize_il(seq: str) -> str:
    """Convert I -> L so they are treated as identical."""
    return seq.replace("I", "L")


# ---------------------------------------------------------------------------
# FASTA header parsing
# ---------------------------------------------------------------------------
_HEADER_RE = re.compile(
    r"^(?:sp|tr)\|([A-Z0-9]+)\|(\S+)\s+(.+?)\s+OS=(.+?)\s+OX="
)

def parse_fasta_header(description):
    m = _HEADER_RE.match(description)
    if m:
        acc = m.group(1)
        entry = m.group(2)
        desc = m.group(3)
        species = m.group(4)
        gene = entry.split("_")[0]
        name = f"{gene} \u2014 {desc}"
        return acc, name, species

    parts = description.split("|")
    if len(parts) >= 2:
        acc = parts[1].split()[0]
        return acc, "", ""

    tok = description.split()[0]
    return tok, "", ""


# ---------------------------------------------------------------------------
# Proteome download
# ---------------------------------------------------------------------------
def fetch_proteome_name(proteome_id, retries=3, cache_dir=None):
    """Look up a human-readable name (organism) for a UniProt proteome ID.
    With cache_dir the name is stored/reused (<ID>.name.txt) so cached runs work offline."""
    name_file = os.path.join(cache_dir, f"{proteome_id}.name.txt") if cache_dir else None
    if name_file and os.path.exists(name_file):
        return open(name_file, encoding="utf-8").read().strip()
    url = f"https://rest.uniprot.org/proteomes/{proteome_id}.json"

    for attempt in range(1, retries + 1):
        try:
            r = requests.get(url, timeout=30)
            r.raise_for_status()
            data = r.json()
            organism = data.get("taxonomy", {}).get("scientificName", "")
            label = data.get("proteomeName") or organism or proteome_id
            if organism and organism not in label:
                label = f"{label} ({organism})" if label != proteome_id else organism
            label = label or proteome_id
            if name_file:
                os.makedirs(cache_dir, exist_ok=True)
                open(name_file, "w", encoding="utf-8").write(label)
            return label
        except Exception as exc:
            print(f"    Could not fetch name for proteome {proteome_id}: {exc}", flush=True)
            if attempt < retries:
                time.sleep(2 * attempt)

    return proteome_id


def fetch_proteome(proteome_id, retries=3, cache_dir=None):
    # current UniProt proteome; with cache_dir it is stored once and reused
    url = ("https://rest.uniprot.org/uniprotkb/stream?"
           + urlencode({"query": f"proteome:{proteome_id}", "format": "fasta", "compressed": "true"}))
    cache_file = os.path.join(cache_dir, f"{proteome_id}.fasta.gz") if cache_dir else None
    if cache_file and os.path.exists(cache_file):
        print(f"  Using cached proteome {cache_file}", flush=True)
    else:
        print(f"  Downloading proteome {proteome_id} ...", flush=True)

    for attempt in range(1, retries + 1):
        try:
            if cache_file and os.path.exists(cache_file):
                content = open(cache_file, "rb").read()
            else:
                r = requests.get(url, stream=True, timeout=120)
                r.raise_for_status()
                content = r.content
                if cache_file:
                    os.makedirs(cache_dir, exist_ok=True)
                    open(cache_file + ".part", "wb").write(content)
                    os.replace(cache_file + ".part", cache_file)   # only complete files get cached

            proteins = {}
            names = {}
            species_map = {}

            with gzip.open(io.BytesIO(content)) as fh:
                for rec in SeqIO.parse(io.TextIOWrapper(fh, encoding="utf-8"), "fasta"):
                    acc, name, species = parse_fasta_header(rec.description)
                    seq = str(rec.seq)

                    proteins[acc] = seq
                    names[acc] = name
                    species_map[acc] = species

            print(f"    -> {len(proteins):,} sequences loaded.", flush=True)

            sample = list(names.items())[:3]
            for a, n in sample:
                print(f"      e.g. {a}: {n}")

            return proteins, names, species_map

        except Exception as exc:
            print(f"    Attempt {attempt} failed: {exc}", flush=True)
            if attempt < retries:
                time.sleep(5 * attempt)

    sys.exit(f"ERROR: Could not download proteome {proteome_id}")


# ---------------------------------------------------------------------------
# K-mer index
# ---------------------------------------------------------------------------
def build_kmer_index(proteins_norm, k):
    index = defaultdict(list)
    for acc, seq in proteins_norm.items():
        for i in range(len(seq) - k + 1):
            index[seq[i:i + k]].append((acc, i))
    return index


# ---------------------------------------------------------------------------
# Matching with I/L equivalence
# ---------------------------------------------------------------------------
def find_matches(peptide, peptide_norm, proteins, proteins_norm, kmer_index, k):
    pep_len = len(peptide)
    results = []

    # -------------------------
    # EXACT MATCH (normalized)
    # -------------------------
    for acc, seq_norm in proteins_norm.items():
        pos = 0
        while True:
            pos = seq_norm.find(peptide_norm, pos)
            if pos == -1:
                break

            orig_seq = proteins[acc][pos:pos + pep_len]

            results.append({
                "matched_protein": acc,
                "match_start": pos,
                "match_end": pos + pep_len,
                "match_type": "exact",
                "edit_distance": 0,
                "matched_sequence": orig_seq,
            })
            pos += 1

    if results:
        return results

    # -------------------------
    # 1-variant matching
    # -------------------------
    candidates = set()

    for i in range(pep_len - k + 1):
        kmer = peptide_norm[i:i + k]
        for acc, hit_pos in kmer_index.get(kmer, []):
            win_start = max(0, hit_pos - i - 1)
            win_end = win_start + pep_len + 2
            candidates.add((acc, win_start, win_end))

    seen = set()

    for acc, win_start, win_end in candidates:
        seq_norm = proteins_norm[acc]
        seq_orig = proteins[acc]

        window = seq_norm[win_start: win_end + pep_len]

        for j in range(len(window) - pep_len + 1):
            substr = window[j: j + pep_len]

            if len(substr) != pep_len:
                continue

            dist = lev_distance(peptide_norm, substr)

            if dist == 1:
                abs_pos = win_start + j
                key = (acc, abs_pos)

                if key not in seen:
                    seen.add(key)

                    orig_substr = seq_orig[abs_pos: abs_pos + pep_len]

                    results.append({
                        "matched_protein": acc,
                        "match_start": abs_pos,
                        "match_end": abs_pos + pep_len,
                        "match_type": "1_variant",
                        "edit_distance": 1,
                        "matched_sequence": orig_substr,
                    })

    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--label", required=True)
    parser.add_argument("--proteome", required=True, nargs="+")
    parser.add_argument("--kmer-size", type=int, default=0)
    parser.add_argument("--proteome-dir", default=None,
                        help="cache folder: reuse proteomes stored here, download+store missing ones")

    args = parser.parse_args()

    print(f"\n[1/4] Loading {args.input} ...")
    df = pd.read_csv(args.input, low_memory=False)

    missing = {"peptide", "custom_taxonomic_label", "Dataset"} - set(df.columns)
    if missing:
        sys.exit(f"ERROR: Missing columns: {missing}")

    subset = df[df["custom_taxonomic_label"] == args.label].copy()

    if subset.empty:
        sys.exit(f"ERROR: No rows for label '{args.label}'")

    print(f"  -> {len(subset):,} rows for label '{args.label}'")

    # -------------------------
    print(f"\n[2/4] Fetching proteome(s): {args.proteome} ...")
    proteins, names, species_map = {}, {}, {}
    acc_to_proteome = {}     # accession -> proteome_id (last one wins on overlap)
    proteome_names  = {}     # proteome_id -> human-readable name

    for pid in args.proteome:
        p, n, sp = fetch_proteome(pid, cache_dir=args.proteome_dir)
        proteins.update(p)
        names.update(n)
        species_map.update(sp)
        for acc in p:
            acc_to_proteome[acc] = pid
        proteome_names[pid] = fetch_proteome_name(pid, cache_dir=args.proteome_dir)
        print(f"    Proteome {pid} -> '{proteome_names[pid]}'", flush=True)

    print(f"  -> {len(proteins):,} proteins loaded.")

    # Create normalized sequences
    proteins_norm = {acc: normalize_il(seq) for acc, seq in proteins.items()}

    # -------------------------
    min_len = int(subset["peptide"].dropna().str.len().min())
    k = args.kmer_size if args.kmer_size > 0 else max(3, min_len // 2)

    print(f"\n[3/4] Building {k}-mer index ...")
    kmer_index = build_kmer_index(proteins_norm, k)
    print(f"  -> {len(kmer_index):,} unique {k}-mers indexed.")

    # -------------------------
    print(f"\n[4/4] Searching {len(subset):,} peptides ...")
    rows = []

    for _, row in tqdm(subset.iterrows(), total=len(subset), unit="peptide"):
        peptide = row["peptide"]

        if not isinstance(peptide, str) or not peptide.strip():
            continue

        peptide_norm = normalize_il(peptide)

        matches = find_matches(
            peptide,
            peptide_norm,
            proteins,
            proteins_norm,
            kmer_index,
            k
        )

        if matches:
            for m in matches:
                pid = acc_to_proteome.get(m["matched_protein"], "")
                rows.append({
                    **row.to_dict(),
                    **m,
                    "protein_name": names.get(m["matched_protein"], ""),
                    "protein_species": species_map.get(m["matched_protein"], ""),
                    "proteome_searched": ",".join(args.proteome),
                    "proteome_id": pid,
                    "proteome_name": proteome_names.get(pid, ""),
                })
        else:
            rows.append({
                **row.to_dict(),
                "matched_protein": None,
                "match_start": None,
                "match_end": None,
                "match_type": "no_match",
                "edit_distance": None,
                "matched_sequence": None,
                "protein_name": None,
                "protein_species": None,
                "proteome_searched": ",".join(args.proteome),
                "proteome_id": None,
                "proteome_name": None,
            })

    result_df = pd.DataFrame(rows)

    print("\n  Match summary:")
    print(result_df["match_type"].value_counts())

    # Overwrite (not append): re-running used to silently stack results onto an existing file.
    # To search several proteomes together, pass them all to --proteome in a single run.
    result_df.to_csv(
        args.output,
        mode="w",
        header=True,
        index=False
    )

    print(f"\n  Results written: {len(result_df):,} rows\n")


if __name__ == "__main__":
    main()
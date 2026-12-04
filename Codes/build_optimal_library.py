#!/usr/bin/env python3
"""build_optimal_library.py: build the final library folder (default library_optimal) from the folder
made by run_fetch_uniprot_fasta_batch.py (default library_final), plus the curated sequences
that the UniProt substitution lost. The substitution works by name, so it can swap a curated
protein for one with a different sequence or merge several entries, and peptides that only occur in
the curated sequence disappear. For every substituted entry the original sequence is fetched and
added if it has a tryptic peptide (7-30 aa) that is not yet in that FASTA. Needs internet.

  python build_optimal_library.py --final library_final --base library_final_unlabelled_backup --out library_optimal

--base is the copy of the fetched FASTAs that label_fasta.py keeps on its first run (<dir>_unlabelled_backup).
Afterwards label_fasta.py --dir library_optimal marks the entries as contaminant. The result is the
contaminant_library/ folder of this repository.
"""
import argparse
import csv
import re
import shutil
import urllib.parse
import urllib.request
from pathlib import Path

csv.field_size_limit(10**9)
SEARCH = "https://rest.uniprot.org/uniprotkb/search?format=fasta&size=500&query="


def read_fasta(path):
    """{accession: [header, sequence]} (accession = 2nd field of the sp|/tr| header)."""
    d, k = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            k = line[1:].split("|")[1] if "|" in line else line[1:].split()[0]
            d[k] = [line, ""]
        elif k:
            d[k][1] += line.strip()
    return d


def tryptic(seq, lo=7, hi=30):
    return {p for p in re.sub(r"([KR])(?!P)", r"\1,", seq).split(",") if lo <= len(p) <= hi}


def fetch(accessions):
    out = {}
    accessions = sorted(accessions)
    for i in range(0, len(accessions), 50):
        q = " OR ".join(f"accession:{a}" for a in accessions[i:i + 50])
        text = urllib.request.urlopen(SEARCH + urllib.parse.quote(q), timeout=60).read().decode()
        for rec in text.split(">")[1:]:
            head, *seq = rec.split("\n")
            out[head.split("|")[1]] = [">" + head, "".join(seq)]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--final", default="library_final", help="holds the *_uniprot_info.csv substitution tables")
    ap.add_argument("--base", default="library_final_unlabelled_backup", help="FASTAs to start from")
    ap.add_argument("--out", default="library_optimal")
    a = ap.parse_args()
    final, base, out = Path(a.final), Path(a.base), Path(a.out)

    infos = {p: list(csv.DictReader(open(p))) for p in sorted(final.glob("*/*_uniprot_info.csv"))}
    subs = {r["requested_accession"] for rows in infos.values() for r in rows if r["substituted"] == "True"}
    print(f"{len(subs)} substituted accessions; fetching their curated sequences ...")
    req = fetch(subs)
    missing = subs - set(req)
    if missing:
        print("WARNING: not returned by UniProt (obsolete/merged?):", sorted(missing))

    if out.exists():
        shutil.rmtree(out)
    shutil.copytree(base, out, ignore=shutil.ignore_patterns("uniprot_snapshot"))

    total = 0
    for fa in sorted(out.glob("*/*.fasta")):
        key = f"{fa.parent.name}/{fa.stem}"
        info = infos[final / f"{key}_uniprot_info.csv"]
        have = read_fasta(fa)
        seqs = {v[1] for v in have.values()}
        peps = set().union(*(tryptic(v[1]) for v in have.values()))
        added = []
        for r in info:
            acc = r["requested_accession"]
            if r["substituted"] != "True" or acc in have or acc not in req:
                continue
            head, seq = req[acc]
            if seq in seqs or not (tryptic(seq) - peps):
                continue
            added.append((head, seq))
            seqs.add(seq)
            peps |= tryptic(seq)
        with open(fa, "a") as fh:
            for head, seq in added:
                fh.write(head + "\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
        if added:
            print(f"{key:60s} {len(have):4d} + {len(added)}")
        total += len(added)
    print(f"added {total} entries -> {out}/")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""mask_queries.py: write I/L-merged ("masked") copies of query peptide FASTA files, so BLAST
treats I and L as identical. Every I in the sequence becomes L, and the original sequence is
appended to the record ID (>peptide_001 MKLIST -> >peptide_001_MKLIST with sequence MKLLST), so it
is found in the qseqid column of the BLAST output. If IDs already contain underscores, split qseqid
on the first underscore only (id.split("_", 1)).

  python3 mask_queries.py <input_dir> <output_dir>

Needs: biopython
"""

import sys
import os
from Bio import SeqIO


def mask_fasta(input_path, output_path):
    records = []
    for rec in SeqIO.parse(input_path, "fasta"):
        original_seq = str(rec.seq)
        merged_seq = original_seq.replace("I", "L")
        rec.id = f"{rec.id}_{original_seq}"
        rec.description = rec.id  # prevents Biopython from re-appending the old description
        rec.seq = rec.seq.__class__(merged_seq)
        records.append(rec)
    SeqIO.write(records, output_path, "fasta")


def main():
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <input_dir> <output_dir>")
        sys.exit(1)

    input_dir, output_dir = sys.argv[1], sys.argv[2]
    os.makedirs(output_dir, exist_ok=True)

    fasta_files = sorted(f for f in os.listdir(input_dir) if f.endswith(".fasta"))
    if not fasta_files:
        print(f"No .fasta files found in {input_dir}")
        sys.exit(1)

    for filename in fasta_files:
        in_path = os.path.join(input_dir, filename)
        out_path = os.path.join(output_dir, filename)
        mask_fasta(in_path, out_path)
        print(f"Masked: {filename}")

    print(f"\nDone. {len(fasta_files)} file(s) masked into {output_dir}")


if __name__ == "__main__":
    main()

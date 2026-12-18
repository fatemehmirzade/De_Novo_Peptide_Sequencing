#!/bin/bash
#
# mask_database.sh
#
# Purpose:
#   Create an Isoleucine/Leucine-merged ("masked") version of a protein
#   FASTA database so that BLAST treats I and L as identical residues
#   during alignment scoring and percent-identity calculations. All
#   instances of I are converted to L in the sequence lines only;
#   header/description lines are left untouched.
#
#   Builds TWO BLAST databases from the same source FASTA:
#     - "original": unmodified sequences, kept for looking up the true
#       residue identity of any hit after searching.
#     - "masked": I converted to L, used as the actual search target.
#   Both databases retain identical sequence IDs/accessions, so a hit's
#   sseqid can be used to fetch its real sequence from the original
#   database via blastdbcmd.
#
# Usage:
#   ./mask_database.sh <original_proteome.fasta> <db_output_dir> <db_name>
#
# Example:
#   ./mask_database.sh human_proteome.fasta $HOME/blast_db human_db
#
# Produces:
#   <db_output_dir>/original/<db_name>.*   (BLAST db, unmodified sequences)
#   <db_output_dir>/masked/<db_name>.*     (BLAST db, I->L merged sequences)
#   <db_output_dir>/<source>_merged.fasta  (intermediate masked FASTA)

set -e

if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <original_proteome.fasta> <db_output_dir> <db_name>"
    exit 1
fi

ORIGINAL_FASTA="$1"
DB_DIR="$2"
DB_NAME="$3"

mkdir -p "$DB_DIR/original" "$DB_DIR/masked"

# Step 1: Create the I->L merged FASTA. Header lines (starting with ">")
# are printed unchanged; all other lines (sequence lines) have every I
# replaced with L.
MASKED_FASTA="$DB_DIR/$(basename "${ORIGINAL_FASTA%.fasta}")_merged.fasta"
awk '/^>/ {print; next} {gsub(/I/,"L"); print}' "$ORIGINAL_FASTA" > "$MASKED_FASTA"
echo "Created masked FASTA: $MASKED_FASTA"

# Step 2: Build the unmodified ("original") BLAST database, used later
# only to look up true sequences for hits of interest.
makeblastdb -in "$ORIGINAL_FASTA" -dbtype prot -out "$DB_DIR/original/$DB_NAME"

# Step 3: Build the I/L-merged ("masked") BLAST database. This is the
# database that should be passed to blastp's -db argument for searching.
makeblastdb -in "$MASKED_FASTA" -dbtype prot -out "$DB_DIR/masked/$DB_NAME"

echo ""
echo "Done."
echo "  Original (unmasked) database, for lookups: $DB_DIR/original/$DB_NAME"
echo "  Masked (I->L merged) database, for searching: $DB_DIR/masked/$DB_NAME"
echo ""
echo "To recover a hit's true sequence later, run:"
echo "  blastdbcmd -db $DB_DIR/original/$DB_NAME -entry <sseqid>"

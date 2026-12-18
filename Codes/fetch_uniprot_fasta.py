"""fetch_uniprot_fasta.py: take a curated list of UniProt accessions and write one FASTA with the
full sequences and one CSV (name, gene, organism, length, reviewed status, reference proteome).
Needs internet (UniProt REST API).

By default an unreviewed accession is replaced by a reviewed entry with the same gene or protein
name in the same organism, else by the entry with the higher annotation score. Every row of the CSV
records requested_accession, used_accession, substituted and reason; check the substituted rows.
--no-prefer-reviewed keeps exactly the requested accessions.

--input: text file with one accession per line, or a CSV (column assigned_protein, matched_protein,
protein, accession or uniprot_id; otherwise the column that looks like accessions, or --column).

  python fetch_uniprot_fasta.py --input my_shortlist.csv --output-dir uniprot_out/

Needs: pandas requests
"""

import argparse
import re
import sys
import time
from io import StringIO
from pathlib import Path

import pandas as pd
import requests

UNIPROT_API = "https://rest.uniprot.org"

PROTEIN_COLUMN_CANDIDATES = [
    "assigned_protein", "matched_protein", "protein", "accession", "uniprot_id",
]

# Official UniProtKB accession pattern, used only as a fallback to
# auto-detect the right column when the header isn't one of the names above
ACCESSION_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)

METADATA_FIELDS = [
    "accession", "id", "protein_name", "gene_names", "organism_name",
    "organism_id", "length", "reviewed", "annotation_score", "xref_proteomes", "lineage",
]


def looks_like_accession(value):
    return bool(ACCESSION_RE.match(str(value).strip().upper()))


def find_accession_column(df, path):
    """Column with a recognized name first; otherwise whichever column's
    values look most like UniProt accessions (useful for CSVs from
    different sources with inconsistent headers)."""
    col = next((c for c in PROTEIN_COLUMN_CANDIDATES if c in df.columns), None)
    if col:
        return col

    best_col, best_frac = None, 0.0
    for c in df.columns:
        vals = df[c].dropna().astype(str)
        if vals.empty:
            continue
        frac = vals.map(looks_like_accession).mean()
        if frac > best_frac:
            best_col, best_frac = c, frac

    if best_col is not None and best_frac >= 0.5:
        print(f"  (no standard column name found; auto-detected '{best_col}' as the "
              f"accession column -- {best_frac:.0%} of its values look like UniProt "
              f"accessions, e.g. P02769)")
        return best_col

    print(f"Could not find or auto-detect a protein accession column in {path}.")
    print(f"  Columns present: {', '.join(df.columns)}")
    print(f"  Expected one of {PROTEIN_COLUMN_CANDIDATES}, or a column where most values "
          f"look like UniProt accessions (e.g. P02769, Q9XSJ4). Rename the column, or pass "
          f"--column '<name>' to specify it directly.")
    sys.exit(1)


def load_accessions(path, column=None):
    path = Path(path)
    if path.suffix.lower() == ".csv":
        # sep=None + engine="python" auto-detects the delimiter, so this
        # handles both plain comma-separated CSVs and semicolon-separated
        # ones -- e.g. from Excel on a comma-decimal locale (common in much
        # of Europe), which re-saves "CSV" files with ';' instead of ','
        df = pd.read_csv(path, sep=None, engine="python")
        if column:
            if column not in df.columns:
                print(f"Column '{column}' not found in {path}. "
                      f"Columns present: {', '.join(df.columns)}")
                sys.exit(1)
            col = column
        else:
            col = find_accession_column(df, path)
        raw = df[col].dropna().astype(str).tolist()
    else:
        lines = path.read_text().splitlines()
        raw = [ln.strip() for ln in lines if ln.strip() and not ln.strip().startswith("#")]

    accessions = sorted({r.strip().upper() for r in raw if r.strip()})
    return accessions


def chunked(seq, size):
    for i in range(0, len(seq), size):
        yield seq[i:i + size]


RETRYABLE_STATUS_CODES = {429, 500, 502, 503, 504}


def get_with_retry(url, headers, params=None, timeout=60, max_retries=5, backoff=3):
    """requests.get with retry-with-backoff for transient errors -- UniProt's
    backend occasionally returns 503 "Backend fetch failed" or similar for a
    request that would succeed a few seconds later, so a bare failure there
    shouldn't take down an entire file's worth of accessions."""
    last_exc = None
    for attempt in range(1, max_retries + 1):
        try:
            resp = requests.get(url, params=params, headers=headers, timeout=timeout)
            if resp.status_code in RETRYABLE_STATUS_CODES and attempt < max_retries:
                wait = backoff * attempt
                print(f"    \u26a0 UniProt returned {resp.status_code} (transient), "
                      f"retrying in {wait}s ({attempt}/{max_retries}) \u2026")
                time.sleep(wait)
                continue
            resp.raise_for_status()
            return resp
        except requests.RequestException as e:
            last_exc = e
            if attempt < max_retries:
                wait = backoff * attempt
                print(f"    \u26a0 request failed ({e}), retrying in {wait}s "
                      f"({attempt}/{max_retries}) \u2026")
                time.sleep(wait)
    raise last_exc


def fetch_fasta(accessions, chunk_size, headers):
    """Returns (fasta_text, found_accessions)."""
    fasta_parts = []
    found = set()
    for chunk in chunked(accessions, chunk_size):
        resp = get_with_retry(
            f"{UNIPROT_API}/uniprotkb/accessions",
            headers, params={"accessions": ",".join(chunk), "format": "fasta"},
        )
        text = resp.text
        fasta_parts.append(text)
        for line in text.splitlines():
            if line.startswith(">"):
                m = re.match(r">\w+\|([A-Za-z0-9]+)\|", line)
                if m:
                    found.add(m.group(1).upper())
        time.sleep(0.2)  # be polite to the API
    return "".join(fasta_parts), found


def fetch_metadata(accessions, chunk_size, headers):
    """Returns a DataFrame with one row per accession found, columns
    lower_snake_case-normalized."""
    frames = []
    for chunk in chunked(accessions, chunk_size):
        resp = get_with_retry(
            f"{UNIPROT_API}/uniprotkb/accessions",
            headers, params={
                "accessions": ",".join(chunk),
                "format": "tsv",
                "fields": ",".join(METADATA_FIELDS),
            },
        )
        frames.append(pd.read_csv(StringIO(resp.text), sep="\t"))
        time.sleep(0.2)
    if not frames:
        return pd.DataFrame()
    meta = pd.concat(frames, ignore_index=True)
    meta.columns = [c.strip().lower().replace(" ", "_") for c in meta.columns]
    return meta


def fetch_proteome_names(proteome_ids, headers):
    """proteome_ids: iterable of UPxxxxxxxxx strings. Returns dict id -> name."""
    names = {}
    for pid in sorted(proteome_ids):
        if not pid:
            continue
        try:
            resp = get_with_retry(f"{UNIPROT_API}/proteomes/{pid}", headers,
                                   params={"format": "json"}, timeout=30)
            data = resp.json()
            organism = data.get("taxonomy", {}).get("scientificName", "")
            description = data.get("description", "")
            names[pid] = organism or description or pid
        except requests.RequestException as e:
            print(f"  \u26a0 could not fetch proteome name for {pid}: {e}")
            names[pid] = ""
        time.sleep(0.1)
    return names


# ---------------------------------------------------------------------------
# Reviewed / best-annotated entry preference
# ---------------------------------------------------------------------------

def find_col(df, *keywords):
    """First column whose name contains any of the given substrings."""
    for c in df.columns:
        for kw in keywords:
            if kw in c:
                return c
    return None


def is_reviewed_value(v):
    return str(v).strip().lower() == "reviewed"


def first_token(cell):
    if pd.isna(cell) or not str(cell).strip():
        return None
    return str(cell).split()[0].split(";")[0].strip() or None


def primary_name(cell):
    if pd.isna(cell) or not str(cell).strip():
        return None
    name = str(cell).split(" (")[0].strip()
    return name.replace('"', "") or None


PROTEOME_ID_RE = re.compile(r"(UP\d+)")


def extract_proteome_id(token):
    """UniProt's xref_proteomes field looks like 'UP000005640: Chromosome 1;
    UP000005640: Unplaced', so naive space-splitting leaves a trailing colon
    on the ID (e.g. 'UP000005640:'). Pull out just the clean UPxxxxxxxxx."""
    m = PROTEOME_ID_RE.search(str(token))
    return m.group(1) if m else None


def uniprot_search_top(query, headers):
    """Top hit (by annotation score) for a UniProtKB search query, or None."""
    try:
        resp = get_with_retry(
            f"{UNIPROT_API}/uniprotkb/search", headers,
            params={"query": query, "format": "json", "size": 1,
                    "sort": "annotation_score desc"},
            timeout=30, max_retries=3, backoff=2,
        )
    except requests.RequestException:
        return None
    results = resp.json().get("results", [])
    if not results:
        return None
    r = results[0]
    return {
        "accession": r.get("primaryAccession", ""),
        "reviewed": "unreviewed" not in str(r.get("entryType", "")).lower(),
        "annotation_score": r.get("annotationScore"),
    }


def resolve_better_accessions(meta, headers):
    """For every accession in `meta` that isn't already reviewed, look for a
    better entry on UniProt (see module docstring for the search order).
    Returns a DataFrame: requested_accession, used_accession, substituted,
    reason -- one row per input accession, in the same order as `meta`."""
    acc_col = find_col(meta, "accession", "entry")
    reviewed_col = find_col(meta, "reviewed")
    score_col = find_col(meta, "annotation")
    organism_col = find_col(meta, "organism_id", "organism_(id)", "taxon")
    gene_col = find_col(meta, "gene")
    pname_col = find_col(meta, "protein_name", "protein_names")

    if acc_col is None:
        print("  \u26a0 could not identify an accession column in UniProt metadata; "
              "skipping reviewed-preference lookup and using requested accessions as-is.")
        return None

    rows = []
    total = len(meta)
    for i, (_, row) in enumerate(meta.iterrows(), start=1):
        if i == 1 or i % 25 == 0 or i == total:
            print(f"  \u2026 {i}/{total} accessions checked", flush=True)
        acc = str(row[acc_col]).strip().upper()

        if reviewed_col is not None and is_reviewed_value(row[reviewed_col]):
            rows.append({"requested_accession": acc, "used_accession": acc,
                         "substituted": False, "reason": "already reviewed"})
            continue

        organism_id = row[organism_col] if organism_col is not None else None
        try:
            organism_id_int = int(float(organism_id))
        except (TypeError, ValueError):
            rows.append({"requested_accession": acc, "used_accession": acc,
                         "substituted": False,
                         "reason": "unreviewed, no usable organism_id to search with"})
            continue

        gene = first_token(row[gene_col]) if gene_col is not None else None
        pname = primary_name(row[pname_col]) if pname_col is not None else None
        try:
            own_score = float(row[score_col]) if score_col is not None else 0.0
        except (TypeError, ValueError):
            own_score = 0.0

        best, reason = None, "unreviewed, no better entry found"

        if gene:
            hit = uniprot_search_top(
                f'gene:{gene} AND organism_id:{organism_id_int} AND reviewed:true', headers)
            if hit and hit["accession"] and hit["accession"] != acc:
                best, reason = hit, "substituted with reviewed entry (matched by gene name)"
        if best is None and pname:
            hit = uniprot_search_top(
                f'protein_name:"{pname}" AND organism_id:{organism_id_int} AND reviewed:true',
                headers)
            if hit and hit["accession"] and hit["accession"] != acc:
                best, reason = hit, "substituted with reviewed entry (matched by protein name)"
        if best is None and (gene or pname):
            # no reviewed entry available at all -- fall back to whichever
            # matching entry has the best UniProt annotation score
            match_clause = f'gene:{gene}' if gene else f'protein_name:"{pname}"'
            hit = uniprot_search_top(f'{match_clause} AND organism_id:{organism_id_int}', headers)
            if hit and hit["accession"] and hit["accession"] != acc:
                hit_score = hit.get("annotation_score") or 0.0
                if hit_score > own_score:
                    best, reason = hit, "substituted with better-annotated entry (still unreviewed)"

        if best:
            rows.append({"requested_accession": acc, "used_accession": best["accession"],
                         "substituted": True, "reason": reason})
        else:
            rows.append({"requested_accession": acc, "used_accession": acc,
                         "substituted": False, "reason": reason})
        time.sleep(0.15)

    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True,
                         help="Plain text list or CSV of curated protein accessions")
    parser.add_argument("--column", default=None,
                         help="Name of the column holding accessions, if --input is a CSV "
                              "whose header isn't one of the standard names (assigned_protein, "
                              "matched_protein, protein, accession, uniprot_id) and you don't "
                              "want to rely on auto-detection")
    parser.add_argument("--output-dir", required=True, help="Folder to write outputs into")
    parser.add_argument("--output-name", default="curated_proteins",
                         help="Base name for the output .fasta and .csv (default: curated_proteins)")
    parser.add_argument("--chunk-size", type=int, default=90,
                         help="Accessions per UniProt API request (default: 90)")
    parser.add_argument("--contact-email", default=None,
                         help="Your email, sent in the User-Agent header as UniProt's API "
                              "usage policy requests. Optional but recommended.")
    parser.add_argument("--prefer-reviewed", dest="prefer_reviewed", action="store_true",
                         default=True,
                         help="For unreviewed accessions, look for a reviewed or "
                              "better-annotated substitute on UniProt (default: on).")
    parser.add_argument("--no-prefer-reviewed", dest="prefer_reviewed", action="store_false",
                         help="Disable reviewed/best-annotated substitution; always use "
                              "exactly the requested accessions.")
    args = parser.parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    ua = "peptide-pipeline-fetch-uniprot-fasta/1.0"
    if args.contact_email:
        ua += f" ({args.contact_email})"
    headers = {"User-Agent": ua}

    requested = load_accessions(args.input, column=args.column)
    if not requested:
        print("No protein accessions found in input, exiting.")
        return
    print(f"Loaded {len(requested)} unique protein accessions.")

    print("Fetching metadata for requested accessions \u2026")
    meta_requested = fetch_metadata(requested, args.chunk_size, headers)

    if args.prefer_reviewed and not meta_requested.empty:
        print("Checking for reviewed / better-annotated entries \u2026")
        mapping = resolve_better_accessions(meta_requested, headers)
        if mapping is None:
            mapping = pd.DataFrame({
                "requested_accession": requested, "used_accession": requested,
                "substituted": False, "reason": "accession column not found, no substitution",
            })
        else:
            n_sub = int(mapping["substituted"].sum())
            print(f"  substituted {n_sub} of {len(mapping)} accession(s)")
    else:
        mapping = pd.DataFrame({
            "requested_accession": requested, "used_accession": requested,
            "substituted": False, "reason": "reviewed-preference disabled",
        })

    final_accessions = sorted(set(mapping["used_accession"]))

    print("Fetching FASTA sequences \u2026")
    fasta_text, found = fetch_fasta(final_accessions, args.chunk_size, headers)
    missing = [a for a in final_accessions if a not in found]

    fasta_path = output_dir / f"{args.output_name}.fasta"
    fasta_path.write_text(fasta_text)
    print(f"  wrote {fasta_path.name} ({len(found)} unique sequences)")

    print("Fetching metadata for final accessions \u2026")
    meta_final = fetch_metadata(final_accessions, args.chunk_size, headers)

    if not meta_final.empty:
        proteome_col = find_col(meta_final, "proteome")
        if proteome_col:
            all_pids = set()
            for cell in meta_final[proteome_col].dropna():
                for token in str(cell).split(";"):
                    pid = extract_proteome_id(token)
                    if pid:
                        all_pids.add(pid)
            print(f"Looking up {len(all_pids)} reference proteome name(s) \u2026")
            proteome_names = fetch_proteome_names(all_pids, headers)

            def first_proteome_name(cell):
                if pd.isna(cell):
                    return ""
                for token in str(cell).split(";"):
                    pid = extract_proteome_id(token)
                    if pid and pid in proteome_names:
                        return proteome_names[pid]
                return ""

            meta_final["proteome_name"] = meta_final[proteome_col].map(first_proteome_name)

    acc_col_final = find_col(meta_final, "accession", "entry") if not meta_final.empty else None
    if acc_col_final:
        meta_final[acc_col_final] = meta_final[acc_col_final].astype(str).str.upper()
        out_table = mapping.merge(meta_final, left_on="used_accession", right_on=acc_col_final,
                                   how="left")
    else:
        out_table = mapping.copy()

    table_path = output_dir / f"{args.output_name}_uniprot_info.csv"
    out_table.to_csv(table_path, index=False)
    print(f"  wrote {table_path.name} ({len(out_table)} rows)")

    if missing:
        missing_path = output_dir / f"{args.output_name}_not_found.txt"
        missing_path.write_text("\n".join(missing) + "\n")
        print(f"  \u26a0 {len(missing)} accession(s) not found on UniProt, see "
              f"{missing_path.name}: {', '.join(missing[:10])}{' ...' if len(missing) > 10 else ''}")


if __name__ == "__main__":
    main()

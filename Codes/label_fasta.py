#!/usr/bin/env python3
"""label_fasta.py: label the contaminant FASTAs in a library folder (--dir, default library_final) so contaminants are recognisable
in any tool. Default style 'genename': the gene name gets a '_contam' suffix (GN=contam when there
is none); category and reason are in contaminant_labels.tsv (join on the accession).
Other styles: plain (CONTAM_CAT/CONTAM_REASON tags), fragpipe (contam_ prefix), maxquant (CON__
prefix), hao (sp|Cont_ACC|NAME, Hao et al. convention); --tags adds the tags to genename and hao.
Sequences are never changed, re-running is safe, and the first run keeps a copy in --backup-dir.

  python label_fasta.py --dir library_final
  python label_fasta.py --dir library_final --style fragpipe
"""
import argparse
import csv
import re
import shutil
from pathlib import Path

CATEGORY = {"Cell culture": "CellCulture", "Enzymes": "Enzyme", "Environmental_contamination": "Environment",
            "Immunoprecipitation": "IP", "Other": "Other"}
SKIP_DIRS = {"uniprot_snapshot"}
ACC_RE = re.compile(r"^>(?:contam_(?:[A-Za-z+]+_)?|CON__)?(?:sp|tr)\|(?:Cont_)?([^|\s]+)\|")
PREFIX_RE = re.compile(r"^>(?:contam_(?:[A-Za-z+]+_)?(?=(?:sp|tr)\|)|CON__)")
TAG_RE = re.compile(r"\s+CONTAM_CAT=\S+(?:\s+CONTAM_REASON=\S+)?\s*$")


def reason_of(path: Path) -> str:
    s = path.stem
    s = re.sub(r"_(contaminants?|contamination|proteins)$", "", s)
    return re.sub(r"\s+", "_", s)


def accession(header: str):
    m = ACC_RE.match(header)
    return m.group(1) if m else None


def fasta_files(root: Path):
    for f in sorted(root.glob("*/*.fasta")):
        if f.parent.name not in SKIP_DIRS:
            yield f


GN_SUFFIX_RE = re.compile(r" GN=(\S+?)_contam(?= |$)")
GN_ONLY_RE = re.compile(r" GN=contam(?= |$)")


def strip_label(header: str) -> str:
    h = header.rstrip("\n")
    h = TAG_RE.sub("", PREFIX_RE.sub(">", h, count=1))
    h = re.sub(r"^>((?:sp|tr)\|)Cont_", r">\1", h)               # Hao-style accession prefix
    return GN_ONLY_RE.sub("", GN_SUFFIX_RE.sub(r" GN=\1", h))


def label_gene(rest: str) -> str:
    """Add the _contam suffix to GN= (or GN=contam when there is none) in a header's description."""
    if re.search(r"(^|\s)GN=\S+", rest):
        return re.sub(r"(^|\s)GN=(\S+)", r"\1GN=\2_contam", rest, count=1)
    spaced = " " + rest
    if " PE=" in spaced:                           # UniProt order: ... OX= GN= PE= SV=
        return spaced.replace(" PE=", " GN=contam PE=", 1).lstrip()
    return rest + " GN=contam"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="library_final")
    ap.add_argument("--backup-dir", default=None, help="default: <dir>_unlabelled_backup next to --dir")
    ap.add_argument("--style", choices=["genename", "plain", "fragpipe", "maxquant", "hao"], default="genename")
    ap.add_argument("--out-dir", default=None, help="non-plain styles: default <dir>_<style>")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--tags", action="store_true",
                    help="genename and hao styles: also append CONTAM_CAT=.. CONTAM_REASON=.. to every header, "
                         "so the category/reason travel with the entry (accession and header format stay UniProt)")
    args = ap.parse_args()
    root = Path(args.dir)
    backup = Path(args.backup_dir) if args.backup_dir else root.parent / (root.name + "_unlabelled_backup")
    out_root = root if args.style in ("genename", "plain") else Path(args.out_dir or f"{root}_{args.style}")
    files = list(fasta_files(root))
    if not files:
        raise SystemExit(f"no FASTA files in {root}/<category>/")

    # accession -> categories / reasons / files (from every category list except All)
    info = {}
    for f in files:
        if f.parent.name == "All":
            continue
        cat = CATEGORY.get(f.parent.name, f.parent.name.replace(" ", ""))
        for line in f.read_text().splitlines():
            if line.startswith(">"):
                acc = accession(line)
                if acc:
                    d = info.setdefault(acc, {"cat": set(), "reason": set(), "file": set()})
                    d["cat"].add(cat); d["reason"].add(reason_of(f)); d["file"].add(f.name)

    rows, n_files, n_hdr = {}, 0, 0
    for f in files:
        lines = f.read_text().splitlines()
        stripped = [strip_label(l) + "\n" if l.startswith(">") else l + "\n" for l in lines]
        rel = f.relative_to(root)
        if not args.dry_run and not (backup / rel).exists():
            (backup / rel).parent.mkdir(parents=True, exist_ok=True)
            (backup / rel).write_text("".join(stripped))
        out = []
        for l in stripped:
            if not l.startswith(">"):
                out.append(l)
                continue
            acc = accession(l)
            d = info.get(acc)
            cats = "+".join(sorted(d["cat"])) if d else "General"
            reasons = ",".join(sorted(d["reason"])) if d else "complete_list_only"
            body = l.rstrip("\n")
            first, _, rest = body[1:].partition(" ")
            tags = f"CONTAM_CAT={cats} CONTAM_REASON={reasons}"
            if args.style == "genename":
                head = f">{first} {label_gene(rest)}" if rest else f">{first}"
                out.append(head + (f" {tags}" if args.tags else "") + "\n")
                rows[acc or first] = (cats, reasons, ",".join(sorted(d["file"])) if d else f.name)
                n_hdr += 1
                continue
            if args.style == "hao":
                kind, _, tail = first.partition("|")
                out.append(f">{kind}|Cont_{tail}" + (f" {rest}" if rest else "") + (f" {tags}" if args.tags else "") + "\n")
                rows[acc or first] = (cats, reasons, ",".join(sorted(d["file"])) if d else f.name)
                n_hdr += 1
                continue
            if args.style == "fragpipe":
                head = f">contam_{first}" + (f" {rest}" if rest else "")
            elif args.style == "maxquant":
                head = f">CON__{acc or first}" + (f" {first.split('|')[-1]}" if acc else "") + (f" {rest}" if rest else "")
            else:
                head = f">{first}" + (f" {rest}" if rest else "")
            out.append(f"{head} {tags}\n")
            rows[acc or first] = (cats, reasons, ",".join(sorted(d["file"])) if d else f.name)
            n_hdr += 1
        n_files += 1
        if not args.dry_run:
            dest = out_root / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text("".join(out))
    if not args.dry_run:
        with open(out_root / "contaminant_labels.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["accession", "category", "reason", "source_files"])
            for acc, r in sorted(rows.items()):
                w.writerow([acc, *r])
    print(f"{n_hdr} headers in {n_files} FASTA files labelled ({len(rows)} accessions); "
          f"{'dry run' if args.dry_run else f'written to {out_root}/, originals kept in {backup}/'}")


if __name__ == "__main__":
    main()

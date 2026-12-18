"""run_fetch_uniprot_fasta_batch.py: run fetch_uniprot_fasta.py once per CSV found under
--input-dir. The results go to the same relative subfolder under --output-dir, as
<name>.fasta and <name>_uniprot_info.csv. Other options (e.g. --no-prefer-reviewed) are forwarded.

Folder names are free to choose; the other library scripts default to library_curated (hand-curated
CSVs) and library_final (this output). The finished library is published as contaminant_library/.

  python run_fetch_uniprot_fasta_batch.py --input-dir library_curated --output-dir library_final
  ... --dry-run     # print what would be run, no API calls
"""

import argparse
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                      formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", required=True,
                         help="Root folder to search recursively for CSV files")
    parser.add_argument("--output-dir", required=True,
                         help="Root folder to mirror the input structure into")
    parser.add_argument("--pattern", default="*.csv",
                         help="Glob pattern for input files (default: *.csv)")
    parser.add_argument("--script", default=None,
                         help="Path to fetch_uniprot_fasta.py (default: look for it next to "
                              "this batch script)")
    # forwarded straight through to fetch_uniprot_fasta.py
    parser.add_argument("--contact-email", default=None)
    parser.add_argument("--chunk-size", type=int, default=None)
    parser.add_argument("--prefer-reviewed", dest="prefer_reviewed", action="store_true",
                         default=None)
    parser.add_argument("--no-prefer-reviewed", dest="prefer_reviewed", action="store_false")
    parser.add_argument("--dry-run", action="store_true",
                         help="Print what would be run for each file, but don't call it")
    args = parser.parse_args()

    script_path = Path(args.script) if args.script else Path(__file__).parent / "fetch_uniprot_fasta.py"
    if not args.dry_run and not script_path.exists():
        sys.exit(f"Could not find fetch_uniprot_fasta.py at {script_path}. "
                  f"Pass --script /path/to/fetch_uniprot_fasta.py")

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    if not input_dir.is_dir():
        sys.exit(f"{input_dir} is not a directory")

    csv_files = sorted(input_dir.rglob(args.pattern))
    if not csv_files:
        print(f"No files matching '{args.pattern}' found under {input_dir}")
        return
    print(f"Found {len(csv_files)} CSV file(s) under {input_dir}\n")

    n_ok, n_failed = 0, 0
    for csv_path in csv_files:
        rel_dir = csv_path.parent.relative_to(input_dir)
        out_subdir = output_dir / rel_dir
        out_subdir.mkdir(parents=True, exist_ok=True)
        output_name = csv_path.stem

        cmd = [sys.executable, str(script_path),
               "--input", str(csv_path),
               "--output-dir", str(out_subdir),
               "--output-name", output_name]
        if args.contact_email:
            cmd += ["--contact-email", args.contact_email]
        if args.chunk_size is not None:
            cmd += ["--chunk-size", str(args.chunk_size)]
        if args.prefer_reviewed is True:
            cmd += ["--prefer-reviewed"]
        elif args.prefer_reviewed is False:
            cmd += ["--no-prefer-reviewed"]

        print(f"[{rel_dir}/{csv_path.name}]")
        if args.dry_run:
            print("  would run:", " ".join(cmd))
            continue

        result = subprocess.run(cmd)
        if result.returncode == 0:
            n_ok += 1
        else:
            n_failed += 1
            print(f"  \u26a0 failed (exit code {result.returncode}), continuing with the rest")
        print()

    if not args.dry_run:
        print(f"Done: {n_ok} succeeded, {n_failed} failed, out of {len(csv_files)} files.")


if __name__ == "__main__":
    main()

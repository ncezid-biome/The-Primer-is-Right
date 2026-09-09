#!/usr/bin/env python3
"""
Batch blastn runner.
Reads a TSV of assembly/HMAS pairs and runs blastn for each row sequentially.

CHANGE LOG:
- Added qcovhsp (query coverage per HSP) to -outfmt. This is used downstream by
  blast_primer_pair_categories.R to distinguish genuine 0-mismatch competing alleles
  from partial/truncated alignments that also happen to have 0 mismatches over their
  (shorter) aligned span. See blast_primer_pair_categories.R change log for details.
"""

import argparse
import csv
import subprocess
import sys
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser(description="Batch blastn runner")
    p.add_argument("--tsv",         required=True, help="TSV file with assemblyID and HMASdir columns")
    p.add_argument("--assemblyDir", required=True, help="Directory containing genome assembly .fasta files")
    p.add_argument("--ampDir",      required=True, help="Directory containing HMAS subdirectories")
    p.add_argument("--outDir",      required=True, help="Directory for blastn output files")
    return p.parse_args()


def validate_input_dirs(*dirs):
    missing = [str(d) for d in dirs if not d.is_dir()]
    if missing:
        print("ERROR: The following required input directories do not exist:")
        for m in missing:
            print(f"  {m}")
        sys.exit(1)


def ensure_output_dir(out_dir: Path):
    if not out_dir.exists():
        print(f"Output directory not found — creating: {out_dir}")
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        print(f"Output directory exists: {out_dir}")


def load_tsv(tsv_path: Path):
    rows = []
    with tsv_path.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def run_blast(query: Path, subject: Path, out_file: Path) -> subprocess.CompletedProcess:
    cmd = [
        "blastn",
        "-query",   str(query),
        "-subject", str(subject),
        "-outfmt",  "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp",
        "-out",     str(out_file),
        "-max_hsps","1",
    ]
    return subprocess.run(cmd, capture_output=True, text=True)


def main():
    args = parse_args()

    tsv_path    = Path(args.tsv)
    assembly_dir = Path(args.assemblyDir)
    amp_dir      = Path(args.ampDir)
    out_dir      = Path(args.outDir)

    # ── Validate input ────────────────────────────────────────────────────────
    if not tsv_path.is_file():
        print(f"ERROR: TSV file not found: {tsv_path}")
        sys.exit(1)

    validate_input_dirs(assembly_dir, amp_dir)
    ensure_output_dir(out_dir)

    # ── Load TSV ──────────────────────────────────────────────────────────────
    rows = load_tsv(tsv_path)
    print(f"\nLoaded {len(rows)} entr{'y' if len(rows) == 1 else 'ies'} from {tsv_path}\n")

    # ── Run BLAST for each row ────────────────────────────────────────────────
    succeeded = []
    failed    = []

    for row in rows:
        assembly_id = row["assemblyID"].strip()   # e.g. genomeIdentifier.fasta
        hmas_dir    = row["HMASdir"].strip()       # e.g. some_directory_name

        # Derive the genome identifier by stripping the .fasta suffix
        genome_id = assembly_id.removesuffix(".fasta")

        query   = amp_dir / hmas_dir / f"{hmas_dir}.final.unique.fasta"
        subject = assembly_dir / assembly_id
        out_file = out_dir / f"{genome_id}.txt"

        print(f"[{genome_id}] Running blastn ...")

        # Check that both input files exist before calling BLAST
        missing_files = [p for p in (query, subject) if not p.is_file()]
        if missing_files:
            print(f"  SKIPPED — input file(s) not found:")
            for mf in missing_files:
                print(f"    {mf}")
            failed.append(genome_id)
            continue

        result = run_blast(query, subject, out_file)

        if result.returncode == 0:
            print(f"  OK")
            succeeded.append(genome_id)
        else:
            print(f"  FAILED (exit code {result.returncode})")
            if result.stderr:
                print(f"  stderr: {result.stderr.strip()}")
            failed.append(genome_id)

    # ── Summary ───────────────────────────────────────────────────────────────
    total = len(rows)
    print("\n" + "=" * 60)
    print(f"DONE — {len(succeeded)}/{total} commands completed successfully.")
    if failed:
        print(f"\nFailed genome identifiers ({len(failed)}):")
        for gid in failed:
            print(f"  {gid}")
    else:
        print("No failures.")
    print("=" * 60)


if __name__ == "__main__":
    main()

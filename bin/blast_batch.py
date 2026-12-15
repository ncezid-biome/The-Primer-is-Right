#!/usr/bin/env python3
"""
Batch blastn runner.
Reads a TSV of assembly/HMAS pairs and runs blastn for each row sequentially.

For every row of the input TSV this script pairs one HMAS amplicon FASTA
(the BLAST *query*) with one genome assembly FASTA (the BLAST *subject*),
runs a single blastn invocation, and writes one tabular output file per
genome into --outDir. Rows are processed one at a time, in file order;
there is no parallelism and no early exit, so a bad row is reported and
skipped rather than aborting the batch.

Pipeline position:
    blast_batch.py  ->  *.txt (outfmt 6 tables, one per genome)
                    ->  blast_primer_pair_categories.R (consumes those tables)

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
    """Define and parse the four required command-line paths.

    All four are mandatory: there are no sensible defaults, and silently
    guessing a directory would scatter output across the filesystem.
    """
    p = argparse.ArgumentParser(description="Batch blastn runner")
    p.add_argument("--tsv",         required=True, help="TSV file with assemblyID and HMASdir columns")
    p.add_argument("--assemblyDir", required=True, help="Directory containing genome assembly .fasta files")
    p.add_argument("--ampDir",      required=True, help="Directory containing HMAS subdirectories")
    p.add_argument("--outDir",      required=True, help="Directory for blastn output files")
    return p.parse_args()


def validate_input_dirs(*dirs):
    """Abort immediately if any required *input* directory is missing.

    Collects every missing path before exiting rather than failing on the
    first one, so a user fixing a bad invocation sees all the problems at
    once instead of discovering them one run at a time.
    """
    missing = [str(d) for d in dirs if not d.is_dir()]
    if missing:
        print("ERROR: The following required input directories do not exist:")
        for m in missing:
            print(f"  {m}")
        sys.exit(1)


def ensure_output_dir(out_dir: Path):
    """Create the output directory if needed; never an error.

    Unlike the input directories, a missing --outDir is expected on a first
    run, so it is created (parents included) instead of being fatal. The
    message printed either way makes it obvious in the log where results
    are going.
    """
    if not out_dir.exists():
        print(f"Output directory not found — creating: {out_dir}")
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        print(f"Output directory exists: {out_dir}")


def load_tsv(tsv_path: Path):
    """Read the manifest TSV into memory and return it as a list of dicts.

    ---------------------------------------------------------------------
    WHAT THE RETURNED `rows` LIST ACTUALLY CONTAINS
    ---------------------------------------------------------------------
    Type: list[dict[str, str]]

    One dict per *data* line of the TSV (the header line is consumed by
    DictReader and does not appear as an element). Order is preserved
    exactly as written in the file, which is why the BLAST runs in main()
    happen in TSV order.

    Each dict's KEYS come from the header line of the TSV — they are not
    hardcoded here. Each dict's VALUES are the raw strings from that row.
    csv does no type conversion, so every value is a `str`, and no
    whitespace is stripped (hence the .strip() calls at the point of use
    in main()).

    This script requires exactly two columns to be present:

      row["assemblyID"]
          The *filename* of the genome assembly FASTA, including its
          ".fasta" extension — e.g. "2013K-1234.fasta". Resolved against
          --assemblyDir to form the BLAST subject path. The extension is
          also stripped in main() to derive `genome_id`, which names the
          output file and labels all console/summary output.

      row["HMASdir"]
          The *name* of a per-sample subdirectory under --ampDir — e.g.
          "2013K-1234_hmas". This value is used twice: once as the
          directory name and once as the basename of the FASTA inside it,
          because the amplicon file is expected at the doubled path
          <ampDir>/<HMASdir>/<HMASdir>.final.unique.fasta

    A concrete example. Given this TSV:

        assemblyID        HMASdir
        2013K-1234.fasta  2013K-1234_hmas
        2016K-0877.fasta  2016K-0877_hmas

    `rows` is:

        [
          {"assemblyID": "2013K-1234.fasta", "HMASdir": "2013K-1234_hmas"},
          {"assemblyID": "2016K-0877.fasta", "HMASdir": "2016K-0877_hmas"},
        ]

    Notes and failure modes worth knowing:
      * Extra columns are preserved in each dict but ignored by this
        script, so the manifest can carry additional metadata harmlessly.
      * A missing or misspelled required column is NOT caught here — it
        surfaces as a KeyError on row["assemblyID"] / row["HMASdir"] in
        main(), on the first row, before any BLAST runs.
      * A short row (fewer fields than headers) yields None for the
        missing values, which would fail on .strip() rather than
        producing a clean error message.
      * The whole file is read into memory at once. These manifests are
        one line per sample, so this is not a concern at realistic sizes.
    ---------------------------------------------------------------------
    """
    rows = []
    with tsv_path.open(newline="") as f:
        # DictReader maps each line onto the header row, giving dicts
        # keyed by column name instead of fragile positional indexes.
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def run_blast(query: Path, subject: Path, out_file: Path) -> subprocess.CompletedProcess:
    """Run one blastn comparison and return the completed process.

    Note the orientation, which is easy to get backwards: the HMAS
    amplicon FASTA is the QUERY and the genome assembly is the SUBJECT.
    That is what makes qcovhsp meaningful downstream — it reports how much
    of the *amplicon* aligned, not how much of the genome.

    -subject is used rather than -db, so no makeblastdb step is required;
    the cost is that each assembly is re-parsed on every invocation.

    Output is tabular format 6 with an explicit 13-column specification:

        qseqid    amplicon (query) sequence ID
        sseqid    assembly contig (subject) sequence ID
        pident    % identical matches over the aligned span
        length    alignment length, in bases
        mismatch  number of mismatches
        gapopen   number of gap openings
        qstart    alignment start on the query (amplicon)
        qend      alignment end on the query
        sstart    alignment start on the subject (contig)
        send      alignment end on the subject
        evalue    expect value
        bitscore  bit score
        qcovhsp   % of the QUERY covered by this HSP — see module change
                  log; lets the R step separate a true 0-mismatch
                  competing allele from a truncated alignment that is
                  only 0-mismatch because it aligned over a short span

    -max_hsps 1 keeps only the single best HSP per query/subject pair, so
    one amplicon hitting one contig contributes at most one line.

    Errors are not raised here: capture_output + text hand stdout/stderr
    back to the caller as strings, and the caller decides what to do based
    on returncode. (One exception: if the `blastn` executable is not on
    PATH at all, subprocess.run raises FileNotFoundError and the batch
    aborts.)
    """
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

    # Convert the raw string arguments to Path objects once, up front, so
    # everything downstream can use / joining and .is_file() / .is_dir().
    tsv_path    = Path(args.tsv)
    assembly_dir = Path(args.assemblyDir)
    amp_dir      = Path(args.ampDir)
    out_dir      = Path(args.outDir)

    # ── Validate input ────────────────────────────────────────────────────────
    # Fail fast on a bad invocation: checking all three inputs before any
    # BLAST runs avoids a half-finished output directory.
    if not tsv_path.is_file():
        print(f"ERROR: TSV file not found: {tsv_path}")
        sys.exit(1)

    validate_input_dirs(assembly_dir, amp_dir)
    ensure_output_dir(out_dir)

    # ── Load TSV ──────────────────────────────────────────────────────────────
    # See load_tsv() for a full description of what each element of `rows`
    # holds. In short: one dict per sample, keyed by TSV column name, with
    # "assemblyID" and "HMASdir" being the two columns this script needs.
    rows = load_tsv(tsv_path)
    print(f"\nLoaded {len(rows)} entr{'y' if len(rows) == 1 else 'ies'} from {tsv_path}\n")

    # ── Run BLAST for each row ────────────────────────────────────────────────
    # Genome identifiers are accumulated into two lists so the run can end
    # with a single actionable summary instead of making the user scroll
    # back through the log.
    succeeded = []
    failed    = []

    for row in rows:
        # .strip() guards against trailing spaces or stray \r in the TSV,
        # which would otherwise become part of the constructed filenames.
        assembly_id = row["assemblyID"].strip()   # e.g. genomeIdentifier.fasta
        hmas_dir    = row["HMASdir"].strip()       # e.g. some_directory_name

        # Derive the genome identifier by stripping the .fasta suffix.
        # removesuffix() (Python 3.9+) is a no-op if the extension is
        # absent, so a bare ID in the TSV still works.
        genome_id = assembly_id.removesuffix(".fasta")

        # Build the three paths for this row. Note the doubled hmas_dir in
        # the query path — the amplicon FASTA is named after its own
        # containing directory.
        query   = amp_dir / hmas_dir / f"{hmas_dir}.final.unique.fasta"
        subject = assembly_dir / assembly_id
        out_file = out_dir / f"{genome_id}.txt"
        # Caution: out_file is keyed on genome_id alone. Two rows naming the
        # same assemblyID with different HMASdir values will collide, and
        # the later row silently overwrites the earlier one.

        print(f"[{genome_id}] Running blastn ...")

        # Check that both input files exist before calling BLAST.
        # Pre-checking gives a clear "which file is missing" message rather
        # than leaving the user to decode BLAST's own error text.
        missing_files = [p for p in (query, subject) if not p.is_file()]
        if missing_files:
            print(f"  SKIPPED — input file(s) not found:")
            for mf in missing_files:
                print(f"    {mf}")
            failed.append(genome_id)
            # continue, not exit: one missing sample should not kill the
            # whole batch. The ID is recorded in `failed` for the summary.
            continue

        result = run_blast(query, subject, out_file)

        # BLAST signals success with exit code 0. A non-zero code leaves
        # out_file either absent or incomplete, so the ID goes to `failed`.
        if result.returncode == 0:
            print(f"  OK")
            succeeded.append(genome_id)
        else:
            print(f"  FAILED (exit code {result.returncode})")
            if result.stderr:
                print(f"  stderr: {result.stderr.strip()}")
            failed.append(genome_id)

    # ── Summary ───────────────────────────────────────────────────────────────
    # Final tally, with every failed genome listed so the set can be
    # re-run from a trimmed TSV without re-reading the whole log.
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
    # Note: the script exits 0 even when some rows failed. A calling
    # workflow that needs to detect partial failure must parse this
    # summary or check for expected output files.


if __name__ == "__main__":
    main()

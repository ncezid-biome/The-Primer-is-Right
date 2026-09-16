#!/usr/bin/env python3
"""
extract_raw_alleles.py

Purpose
-------
Given an allele table produced downstream of blast_allele_tab.R, trace each unique-
sequence record (qseqid) back to its ORIGINAL, pre-cutadapt FASTQ record in the raw
paired-end Illumina reads.

CHANGE LOG (2026-08-24, part 1):
- Generalized from single-PPID input to MULTI-PPID input (e.g.
  catB_single_sample_seqid_extraction.txt), which contains rows for multiple PPIDs
  mixed together, each tagged with a sample_role of catA/catB.
- The input TSV now optionally carries "PPID" and "sample_role" columns. If present,
  both are threaded through into the output FASTQ header annotations.

CHANGE LOG (2026-08-24, part 2):
- Added automatic per-PPID output splitting. When the input TSV has a PPID column,
  --out is treated as an OUTPUT DIRECTORY (created if it doesn't exist), and one
  FASTQ file is written per distinct PPID: <out_dir>/<PPID>_raw_alleles.fastq.
- If the input TSV has NO PPID column, --out is a single FILE, unchanged from before.

CHANGE LOG (2026-08-24, part 3):
- Added optional absAbun column support. If present in the input TSV, the abundance
  value is appended to each output FASTQ header as "size=<value>", matching the same
  convention already used in the original qseqid header (e.g. "...;size=104").
"""

import argparse
import csv
import gzip
import re
import sys
from pathlib import Path
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser(
        description="Extract raw pre-cutadapt FASTQ records matching allele-table qseqids."
    )
    p.add_argument("--tsv", required=True, help="Input allele table TSV (single- or multi-PPID)")
    p.add_argument("--input_dir", required=True, help="Root directory containing raw fastq.gz files (per-sample subdirs or flat)")
    p.add_argument("--out", default="raw_alleles.fastq",
                   help="Output FASTQ filename (single-PPID input) OR output directory "
                        "(multi-PPID input, i.e. when the TSV has a PPID column)")
    return p.parse_args()


def load_sample_seq(tsv_path: Path):
    """
    Returns a list of dicts: [{"sampleID": ..., "seq_id": ..., "PPID": ... or None,
    "sample_role": ... or None, "absAbun": ... or None}, ...]
    seq_id is the parsed sequencer read ID (portion of qseqid before first '=').

    PPID, sample_role, and absAbun are carried through IF present as columns in the
    input TSV. If any is absent, that field is set to None for every row.
    """
    sample_seq = []
    with tsv_path.open(newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if "sampleID" not in reader.fieldnames or "qseqid" not in reader.fieldnames:
            sys.exit(
                f"ERROR: expected columns 'sampleID' and 'qseqid' in {tsv_path}, "
                f"found columns: {reader.fieldnames}"
            )

        has_ppid = "PPID" in reader.fieldnames
        has_role = "sample_role" in reader.fieldnames
        has_abun = "absAbun" in reader.fieldnames
        print(f"Input TSV columns detected: {reader.fieldnames}")
        print(f"PPID column: {'present' if has_ppid else 'ABSENT'} | "
              f"sample_role column: {'present' if has_role else 'ABSENT'} | "
              f"absAbun column: {'present' if has_abun else 'ABSENT'}")

        for row in reader:
            sample_id = row["sampleID"].strip()
            qseqid = row["qseqid"].strip()
            seq_id = qseqid.split("=")[0]
            sample_seq.append({
                "sampleID": sample_id,
                "seq_id": seq_id,
                "PPID": row["PPID"].strip() if has_ppid else None,
                "sample_role": row["sample_role"].strip() if has_role else None,
                "absAbun": row["absAbun"].strip() if has_abun else None,
            })
    return sample_seq


def find_matching_paths(sample_id: str, input_dir: Path):
    boundary_pattern = re.compile(rf"^{re.escape(sample_id)}(_|$)")

    matched_subdirs = [
        d for d in input_dir.iterdir()
        if d.is_dir() and boundary_pattern.match(d.name)
    ]

    search_roots = matched_subdirs if matched_subdirs else [input_dir]

    fastq_candidates = []
    for root in search_roots:
        for f in root.iterdir():
            if not f.is_file():
                continue
            if not (f.name.endswith(".fastq.gz") or f.name.endswith(".fq.gz")
                     or f.name.endswith(".fastq") or f.name.endswith(".fq")):
                continue
            if root in matched_subdirs or boundary_pattern.match(f.name):
                fastq_candidates.append(f)

    r1_path = None
    r2_path = None
    for f in fastq_candidates:
        name = f.name
        if re.search(r"(_R1_|_R1\.|[^A-Za-z0-9]R1[^A-Za-z0-9]|R1)", name, re.IGNORECASE) and "R2" not in name.upper():
            r1_path = f
        elif re.search(r"(_R2_|_R2\.|[^A-Za-z0-9]R2[^A-Za-z0-9]|R2)", name, re.IGNORECASE) and "R1" not in name.upper():
            r2_path = f

    return r1_path, r2_path, fastq_candidates


def open_fastq(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def find_fastq_records(path: Path, seq_ids_wanted: set):
    found = {}
    remaining = set(seq_ids_wanted)

    with open_fastq(path) as fh:
        while remaining:
            header = fh.readline()
            if not header:
                break
            seq_line = fh.readline()
            plus_line = fh.readline()
            qual_line = fh.readline()
            if not qual_line:
                break

            header = header.rstrip("\n")

            matched_ids = [sid for sid in remaining if sid in header]
            if matched_ids:
                for sid in matched_ids:
                    if sid in found:
                        print(f"    WARNING: seq_id '{sid}' matched more than one header "
                              f"in {path.name}; keeping the first match found.")
                        continue
                    found[sid] = [
                        header,
                        seq_line.rstrip("\n"),
                        plus_line.rstrip("\n"),
                        qual_line.rstrip("\n"),
                    ]
                    remaining.discard(sid)

    return found


def detect_read_number_from_header(header: str):
    parts = header.split(" ")
    if len(parts) < 2:
        return None
    desc_fields = parts[1].split(":")
    if desc_fields and desc_fields[0] in ("1", "2"):
        return f"R{desc_fields[0]}"
    return None


def detect_read_number_from_filename(filename: str):
    if re.search(r"(_R1_|_R1\.|(?<![A-Za-z0-9])R1(?![A-Za-z0-9]))", filename, re.IGNORECASE):
        return "R1"
    if re.search(r"(_R2_|_R2\.|(?<![A-Za-z0-9])R2(?![A-Za-z0-9]))", filename, re.IGNORECASE):
        return "R2"
    return None


def annotate_header(header: str, sample_id: str, read_number_hint: str, ppid: str = None, sample_role: str = None, abs_abun: str = None):
    """
    Append sampleID, R1/R2, and (if provided) PPID/sample_role/absAbun to the header,
    pipe-delimited. Only sampleID/R1R2 are conditionally checked against existing
    header content; PPID/sample_role/absAbun are always appended when supplied, since
    there's no way to detect whether a raw Illumina header already encodes them.
    absAbun is prefixed with "size=" in the header annotation (matching the same
    convention already used in the original qseqid header, e.g. "...;size=104").
    """
    annotations = []

    if sample_id not in header:
        annotations.append(sample_id)

    existing_read_num = detect_read_number_from_header(header)
    if existing_read_num is None:
        if read_number_hint:
            annotations.append(read_number_hint)
        else:
            annotations.append("Runknown")

    if ppid:
        annotations.append(ppid)
    if sample_role:
        annotations.append(sample_role)
    if abs_abun:
        annotations.append(f"size={abs_abun}")

    if annotations:
        return header + "|" + "|".join(annotations)
    return header


def main():
    args = parse_args()
    tsv_path = Path(args.tsv)
    input_dir = Path(args.input_dir)
    out_arg = Path(args.out)

    if not tsv_path.is_file():
        sys.exit(f"ERROR: TSV file not found: {tsv_path}")
    if not input_dir.is_dir():
        sys.exit(f"ERROR: input_dir not found or not a directory: {input_dir}")

    sample_seq = load_sample_seq(tsv_path)
    print(f"Loaded {len(sample_seq)} sampleID/qseqid rows from {tsv_path}")

    splitting_by_ppid = any(row["PPID"] for row in sample_seq)
    print(f"splitting_by_ppid = {splitting_by_ppid}")

    if splitting_by_ppid:
        out_dir = out_arg
        out_dir.mkdir(parents=True, exist_ok=True)
        distinct_ppids = sorted({row["PPID"] for row in sample_seq if row["PPID"]})
        print(f"PPID column detected -- splitting output by PPID into directory: {out_dir}")
        print(f"Distinct PPIDs found ({len(distinct_ppids)}): {distinct_ppids}\n")
        out_handles = {
            ppid: (out_dir / f"{ppid}_raw_alleles.fastq").open("w")
            for ppid in distinct_ppids
        }
    else:
        out_path = out_arg
        print(f"No PPID column detected -- writing all records to single file: {out_path}\n")
        out_handles = {None: out_path.open("w")}

    rows_by_sample = defaultdict(list)
    for row in sample_seq:
        rows_by_sample[row["sampleID"]].append(row)

    print(f"Unique sampleIDs to process: {len(rows_by_sample)}\n")

    n_written = 0
    n_warned = 0

    try:
        for sample_id, rows in rows_by_sample.items():
            r1_path, r2_path, all_candidates = find_matching_paths(sample_id, input_dir)

            print(f"[{sample_id}] matched files: {[p.name for p in all_candidates]}")

            if r1_path is None or r2_path is None:
                print(f"  WARNING: could not confidently identify both R1 and R2 files "
                      f"for sample '{sample_id}'. R1={r1_path}, R2={r2_path}. Skipping this sample.")
                n_warned += len(rows)
                continue

            r1_read_hint = detect_read_number_from_filename(r1_path.name)
            r2_read_hint = detect_read_number_from_filename(r2_path.name)

            seq_id_set = {row["seq_id"] for row in rows}
            n_ppids_this_sample = len(set(r["PPID"] for r in rows if r["PPID"]))
            print(f"  Searching R1 ({r1_path.name}) for {len(seq_id_set)} seq_ids "
                  f"(pooled across {n_ppids_this_sample} PPID(s) for this sample, if applicable)...")
            records_r1 = find_fastq_records(r1_path, seq_id_set)
            print(f"  Searching R2 ({r2_path.name}) for {len(seq_id_set)} seq_ids...")
            records_r2 = find_fastq_records(r2_path, seq_id_set)

            for row in rows:
                seq_id = row["seq_id"]
                ppid = row["PPID"]
                sample_role = row["sample_role"]
                abs_abun = row["absAbun"]

                record_r1 = records_r1.get(seq_id)
                record_r2 = records_r2.get(seq_id)

                if record_r1 is None or record_r2 is None:
                    missing = []
                    if record_r1 is None:
                        missing.append("R1")
                    if record_r2 is None:
                        missing.append("R2")
                    ppid_note = f" (PPID={ppid})" if ppid else ""
                    print(f"  WARNING: seq_id '{seq_id}'{ppid_note} not found in {', '.join(missing)} "
                          f"for sample '{sample_id}'. Skipping this seq_id.")
                    n_warned += 1
                    continue

                header_r1 = annotate_header(record_r1[0], sample_id, r1_read_hint, ppid, sample_role, abs_abun)
                header_r2 = annotate_header(record_r2[0], sample_id, r2_read_hint, ppid, sample_role, abs_abun)

                out_f = out_handles[ppid] if splitting_by_ppid else out_handles[None]

                out_f.write(header_r1 + "\n")
                out_f.write(record_r1[1] + "\n")
                out_f.write(record_r1[2] + "\n")
                out_f.write(record_r1[3] + "\n")

                out_f.write(header_r2 + "\n")
                out_f.write(record_r2[1] + "\n")
                out_f.write(record_r2[2] + "\n")
                out_f.write(record_r2[3] + "\n")

                n_written += 2
    finally:
        for fh in out_handles.values():
            fh.close()

    print("\n" + "=" * 60)
    print(f"DONE — {n_written} FASTQ records written.")
    if splitting_by_ppid:
        print(f"Output written to {len(out_handles)} PPID-specific file(s) under: {out_dir}")
        for ppid in distinct_ppids:
            print(f"  - {out_dir / f'{ppid}_raw_alleles.fastq'}")
    else:
        print(f"Output written to single file: {out_arg}")
    print(f"{n_warned} seq_id/sample lookups skipped due to warnings (see above).")
    print("=" * 60)


if __name__ == "__main__":
    main()

<table border="0" style="border: none; border-collapse: collapse;">
<tr style="border: none;">
<td style="border: none;">

# The Primer is Right

</td>
<td width="20%">

<img src="ThePrimerIsRightLogo.png" width="100%" />

</td>
</tr>
</table>

## HMAS Allele Categorization — Nextflow Pipeline

Standardized Nextflow workflow covering blast-result ingestion through the
cross-sample collapsed PPID summary for HMAS (Hierarchical Multiplex Amplicon
Sequencing) allele categorization.

**Full design rationale:** [`docs/DESIGN.md`](docs/DESIGN.md)
**External reference file locations/formats:** [`docs/DATA_SOURCES.md`](docs/DATA_SOURCES.md)
**Pre-Nextflow scripts (step 1, and superseded steps 2–4):** [`draft_scripts/`](draft_scripts/README.md)

## Scope

This workflow covers steps [2]→[4] of the original pipeline:

```
raw blastn .txt (per sample)   <-- produced upstream by draft_scripts/blast_batch_v2.py (NOT part of this workflow)
    |
    v  [ALLELE_TAB]              (scattered per sample)
    |
<sampleID>_allele_tab.txt (per sample)
    |
    v  [CATEGORIZE]               (single process, all samples gathered)
    |
sample_cat{A,B,Tie,NoMatch,NA}_PPIDs.txt  +  run_manifest.txt
    |
    v  [CROSS_SAMPLE_COMPARE]     (single process)
    |
ppids_consistent_cat{A,B,Tie,NoMatch,NA}.txt, ppids_varied.txt, ppids_missing.txt
```

Step 1 (raw blastn generation) is **not** included here — see
[`draft_scripts/README.md`](draft_scripts/README.md) for its current usage.
Exploratory/manual-review scripts are also out of scope and not currently
tracked in this repository — see `docs/DESIGN.md` §1.2.

## Requirements

- Nextflow >= 23.04.0
- R with packages: `optparse`, `readr`, `dplyr`, `purrr`, `stringr`
  (see `renv.lock` for pinned versions — reproducibility note in
  `docs/DESIGN.md` §6)

## Required parameters (no defaults — all three must be supplied every run)

| Parameter | Description |
|---|---|
| `--raw_blast_dir` | Directory of raw blastn `.txt` output files, one per sample |
| `--oligo_file` | Path to the 4-column, no-header oligo reference file (`2472primers_11rc_oligo.txt`) — see `docs/DATA_SOURCES.md` for its current canonical path and format |
| `--output_dir` | Base output directory. **Each run creates its own timestamped subfolder** (`run_YYYYMMDD_HHMMSS/`) underneath this — outputs are never overwritten between runs. |

No parameter has a hard-coded default, by design — see `docs/DESIGN.md` §3.1
for why.

## Optional parameter

| Parameter | Description |
|---|---|
| `--samplesheet` | TSV with columns `sampleID`, `filepath`. If provided, overrides directory globbing. If omitted, the pipeline globs `*.txt` in `--raw_blast_dir` and derives `sampleID` from each filename (stripping `.txt`). |

## Example usage

Directory-glob mode (no samplesheet):
```bash
nextflow run main.nf \
  --raw_blast_dir /scicomp/.../20260825_output_frozen/blastn \
  --oligo_file    /scicomp/.../2472primers_11rc_oligo.txt \
  --output_dir    /scicomp/.../nextflow_runs
```

Explicit samplesheet mode:
```bash
nextflow run main.nf \
  --raw_blast_dir /unused_when_samplesheet_given \
  --samplesheet   samplesheet_example.tsv \
  --oligo_file    /scicomp/.../2472primers_11rc_oligo.txt \
  --output_dir    /scicomp/.../nextflow_runs
```

## Output layout

```
<output_dir>/
└── run_<YYYYMMDD_HHMMSS>/
    ├── allele_tabs/
    │   └── <sampleID>_allele_tab.txt
    ├── categorization/
    │   ├── sample_catA_PPIDs.txt
    │   ├── sample_catB_PPIDs.txt
    │   ├── sample_catTie_PPIDs.txt
    │   ├── sample_catNoMatch_PPIDs.txt
    │   ├── sample_catNA_PPIDs.txt
    │   └── run_manifest.txt
    └── cross_sample_summary/
        ├── ppids_consistent_catA.txt
        ├── ppids_consistent_catB.txt
        ├── ppids_consistent_catTie.txt
        ├── ppids_consistent_catNoMatch.txt
        ├── ppids_consistent_catNA.txt
        ├── ppids_varied.txt
        └── ppids_missing.txt
```

## Testing

See [`tests/README.md`](tests/README.md). This workflow uses
[nf-test](https://www.nf-test.com/) with a small, fully synthetic,
hand-verifiable fixture — see [`tests/fixture_design.md`](tests/fixture_design.md)
for the hand-computed expected outcomes, including a regression case for the
2026-08-25 gapopen classification fix. Run `nf-test test` from the repo root
to verify your environment before pointing the pipeline at real data.

## What changed vs. the original scripts, and why

See [`docs/DESIGN.md`](docs/DESIGN.md) for the full rationale behind every
design decision below (parallelization strategy, simplified sanity checks,
timestamped output directories, etc.). Summary table:

| Change | Rationale (short) |
|---|---|
| Hard-coded paths → CLI arguments | Scripts independently testable/reusable; Nextflow owns path/looping logic |
| Per-sample directory loop → Nextflow scatter (step 2 only) | Step 2 has no cross-sample dependency; steps 3–4 need a whole-dataset view |
| Dual dplyr + base-R cross-check → row/category-count reconciliation | Lower two-person-team maintenance burden; see `docs/DESIGN.md` §4.1 for the explicit trade-off |
| SHA256 provenance hashing → plain-text `run_manifest.txt` | Addressed by structural fix (below) instead; see `docs/DESIGN.md` §4.2 |
| Fixed output filenames (silently overwritten) → per-run timestamped subdirectory | Directly closes a named risk from the original pipeline's lessons-learned |

Classification logic itself (Category A/B/Tie/NoMatch/NA, including both the
2026-08-13 qcovhsp fix and the 2026-08-25 gapopen fix) is **unchanged** — see
`docs/DESIGN.md` §2.3.

## Repository structure

```
.
├── README.md                           # this file
├── ThePrimerIsRightLogo.png
├── CHANGELOG.md
├── main.nf
├── nextflow.config
├── samplesheet_example.tsv
├── renv.lock
│
├── docs/
│   ├── DESIGN.md
│   ├── DATA_SOURCES.md
│   └── frozen_reference_2026-08-25.md
│
├── draft_scripts/                      # pre-Nextflow originals; step 1 still active here
│   ├── README.md
│   ├── blast_batch_v2.py
│   ├── blast_allele_tab_v2.r
│   ├── blast_primer_pair_categories_v3.r
│   └── primer_pair_cross_sample_comp_v2.r
│
├── bin/                                # Nextflow-standardized scripts (steps 2-4)
│   ├── blast_allele_tab.R
│   ├── blast_primer_pair_categories.R
│   └── primer_pair_cross_sample_comp.R
│
└── tests/
    ├── README.md
    ├── fixture_design.md
    ├── pipeline.nf.test
    ├── blast_allele_tab.nf.test
    ├── blast_primer_pair_categories.nf.test
    ├── primer_pair_cross_sample_comp.nf.test
    └── fixtures/
        ├── oligo_reference.txt
        ├── raw_blastn/
        └── cross_sample/
```

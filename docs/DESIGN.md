# HMAS Allele Categorization Pipeline — Design Document

**Status:** Planned / in review
**Scope:** raw blastn result ingestion → cross-sample collapsed PPID summary
**Audience:** collaborators taking over or extending this workflow
**Repository:** "The Primer is Right"

---

## 1. Purpose and scope

This document describes the design of a standardized Nextflow pipeline that
replaces three previously hand-run R scripts from the original HMAS
(Hierarchical Multiplex Amplicon Sequencing) allele categorization project.
The goal of standardization is **repeatability across collaborators** — the
original scripts worked, but relied on hard-coded paths, manual run ordering,
and manually-maintained "lessons learned" discipline (see the frozen
reference doc, §6) to avoid mistakes like stale directories or silently
overwritten output files.

### 1.1 What this pipeline covers

```
raw blastn .txt (per sample)
    │
    ▼  [Process: ALLELE_TAB]        — per-sample allele table construction
    │
<sampleID>_allele_tab.txt (per sample)
    │
    ▼  [Process: CATEGORIZE]        — per-sample, per-PPID classification
    │
sample_cat{A,B,Tie,NoMatch,NA}_PPIDs.txt
    │
    ▼  [Process: CROSS_SAMPLE_COMPARE] — cross-sample rollup
    │
ppids_consistent_cat{A,B,Tie,NoMatch,NA}.txt, ppids_varied.txt, ppids_missing.txt
```

This corresponds to steps **[2] through [4]** of the original pipeline
described in the frozen reference document.

### 1.2 What this pipeline explicitly does NOT cover

- **Step [1] (`blast_batch_v2.py`)** — running blastn itself. This is
  upstream of "ingesting the blast results," which is the stated starting
  point. It remains an actively-run, standalone script — see
  [`draft_scripts/README.md`](../draft_scripts/README.md) for current usage.
- **Steps [5]/[6]** — exploratory and manual-review scripts (`primer_char.R`,
  the `varied_catA_catB_*` breakdown scripts, `catB_gapopen_breakdown.R`,
  `catB_single_sample_seqid_extraction.R`, `extract_raw_alleles.py`). These
  are investigative tools run selectively in response to specific findings
  (e.g. the gapopen bug investigation), not a fixed linear pipeline stage,
  and were explicitly excluded from the standardization scope by agreement.
  **These scripts are not currently tracked in this repository** — if a
  future task requires referencing their actual content or location, that
  should be raised explicitly rather than assumed.

**Rationale for this boundary:** steps [2]–[4] are the part of the workflow
that runs identically, in the same order, every single time, regardless of
what the data shows. Steps [5]/[6] are exploratory branches whose scripts,
parameters, and even existence depend on what's found — forcing them into a
rigid Nextflow DAG would fight their actual usage pattern rather than support
it. They remain plain R scripts, run manually, downstream of this pipeline's
output.

---

## 2. Why Nextflow, and why this particular process structure

### 2.1 Why Nextflow

Nextflow was specified as the lab's preferred pipelining language, so this
wasn't an open choice — but it's worth noting *why* it's a good fit
independent of that preference: the underlying computation is naturally a
scatter/gather DAG (many independent per-sample units feeding into
whole-dataset aggregation steps), which is exactly the shape Nextflow is
built around. A plain sequential R/bash script can express the same logic,
but loses automatic parallelization, resumability (`-resume`), and built-in
execution reporting (timeline/trace/report) essentially for free.

### 2.2 Why only ALLELE_TAB is scattered per-sample

This was the single most consequential structural decision, so the reasoning
is laid out in full:

**ALLELE_TAB (step 2) is scattered — one Nextflow process instance per
sample.**

- The original `blast_allele_tab_v2.r` script (see
  [`draft_scripts/blast_allele_tab_v2.r`](../draft_scripts/blast_allele_tab_v2.r))
  processes each sample's raw blastn file in complete isolation: all its
  `group_by(PPID)` operations (computing `rankAbun`, `propAbun`,
  `numUniqAlleles`, `totAbunAllAlleles`) happen *within* one sample's data
  only. There is no cross-sample dependency anywhere in this step's logic.
- Because of this, scattering is free parallelism with zero semantic risk —
  no result changes depending on whether samples are processed in sequence
  or concurrently.

**CATEGORIZE (step 3) and CROSS_SAMPLE_COMPARE (step 4) each remain a single,
whole-dataset process.**

- Step 3's classification is computed per `sampleID × PPID` group, but the
  *validity* of the run as a whole depends on seeing every sample's data
  together — the original script
  ([`draft_scripts/blast_primer_pair_categories_v3.r`](../draft_scripts/blast_primer_pair_categories_v3.r))
  intentionally reads all `_allele_tab.txt` files into one combined table
  before classifying, so that a single provenance/sanity check can vouch for
  the entire run.
- If step 3 were scattered per sample, you would get N independent partial
  outputs and N independent (partial, and therefore less meaningful) sanity
  checks, which would then need to be re-merged before step 4 — more moving
  parts and more failure surface, for no compute-time benefit, since
  classification itself is cheap (the expensive step, blastn, already
  happened upstream in step 1).
- Step 4 is inherently a whole-dataset operation by definition — it exists
  specifically to look *across* all samples per PPID — so scattering it
  would not make sense under any design.

**Net effect:** the DAG has a fan-out at step 2 and two fan-in points at
steps 3 and 4. This mirrors the actual data-dependency shape of the science,
rather than parallelizing for its own sake.

### 2.3 Why the "5 categories" classification logic itself is unchanged

The classification rule in step 3 — Category A/B/Tie/NoMatch/NA, including
both the 2026-08-13 `qcovhsp`-relative-coverage fix and the 2026-08-25
`gapopen` fix — is carried over **verbatim** in logic from
[`draft_scripts/blast_primer_pair_categories_v3.r`](../draft_scripts/blast_primer_pair_categories_v3.r)
into [`bin/blast_primer_pair_categories.R`](../bin/blast_primer_pair_categories.R).
This was a deliberate non-decision: the standardization work is about
*execution mechanics* (paths, parallelism, output layout, testing), not about
revisiting the categorization science, which has its own separately
documented history of two hard-won bug fixes (see the frozen reference doc,
§3.1). Changing classification logic during a repeatability refactor would
conflate two different kinds of changes and make it harder to know, if
something looks different later, whether it's a plumbing change or a science
change.

---

## 3. Input/output contract

### 3.1 Required parameters (no defaults)

| Parameter | Description | Rationale for no default |
|---|---|---|
| `--raw_blast_dir` | Directory of raw blastn `.txt` files, one per sample | A hard-coded default path (as the original scripts had) is exactly the kind of thing that causes a second user to silently run against the wrong — possibly stale — data. Forcing explicit specification makes every run's provenance visible in its invocation command/history. |
| `--oligo_file` | 4-column, no-header oligo reference file (PPID in column 4) — see [`docs/DATA_SOURCES.md`](DATA_SOURCES.md) for its current canonical path | Same rationale — this file defines the universe of "expected" PPIDs and must be explicit. |
| `--output_dir` | Base output directory | Same rationale. |

This was a specific, deliberate choice discussed and agreed on directly: **no
parameter may silently fall back to the path that happened to be correct for
the original single user.** Anyone running this pipeline must state their
inputs explicitly every time.

### 3.2 Optional parameter

| Parameter | Description |
|---|---|
| `--samplesheet` | TSV with columns `sampleID`, `filepath`. If provided, overrides directory-globbing sample discovery. If omitted, the pipeline globs `*.txt` in `--raw_blast_dir` and derives `sampleID` from each filename (stripping `.txt`) — identical to the original script's discovery behavior. |

**Rationale for supporting both modes:** directory-globbing is simplest for
the common case (a clean, flat directory where filename == sample ID, as in
the current frozen setup), but is fragile the moment file naming drifts from
that convention, or samples live in multiple directories, or a specific
subset of samples needs to be run. A samplesheet is the standard, more robust
mechanism for that second case. Supporting both, gated on whether
`--samplesheet` is supplied, avoids forcing every user through the heavier
mechanism for the common simple case, while still making the robust option
available.

### 3.3 Output layout

```
<output_dir>/
└── run_<YYYYMMDD_HHMMSS>/
    ├── allele_tabs/
    │   └── <sampleID>_allele_tab.txt   (one per sample)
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

**Rationale for the timestamped `run_<timestamp>/` subdirectory:** this
directly addresses a specific, named risk in the frozen reference doc's
"Lessons Learned" section (§6) — several of the original scripts
intentionally overwrite fixed-name output files on every run, and the doc
explicitly notes that nothing in the pipeline backs this up automatically,
which caused at least one prior loss of round-1 manual-review data. Giving
every invocation its own timestamped folder makes that entire class of
mistake structurally impossible: no run can ever silently clobber another
run's output. The cost — accumulating output directories over time — is
minor and easily managed (e.g. periodic archival), and is a much safer
default than the alternative.

---

## 4. Simplifications relative to the original scripts, and why

Two pieces of the original `blast_primer_pair_categories_v3.r` added real
verification value but also real onboarding complexity. Both were
deliberately simplified for the standardized version, on the reasoning that
**a second collaborator's ability to understand and trust the pipeline is
itself a form of correctness** — an unused or misunderstood safety mechanism
protects nobody.

### 4.1 Cross-check: dual implementation → lightweight reconciliation

**Original:** the classification was computed twice per run, using two
independently-written code paths (a `dplyr` pipeline and a hand-written
base-R loop with no shared code), and the script would halt if they ever
disagreed on any row.

**Standardized:** a single, lightweight reconciliation — confirm that (a)
every distinct `sampleID × PPID` group present in the input received exactly
one classified row (no groups dropped or duplicated), and (b) the 5 output
category counts sum to that same total.

**Rationale:** the full dual-implementation check is genuinely powerful — it
catches subtle *implementation*-level bugs (an off-by-one, a misplaced
parenthesis) that a single code path could hide. But maintaining two parallel
implementations of the same rule going forward means every future logic
change (e.g. a hypothetical third bug fix, per the frozen doc's open thread
about the unexplained per-sample `sample_catB` gradient) must be made
correctly in *two places* to keep the check meaningful — a maintenance burden
that scales badly for a two-person team who are not primarily software
engineers. The simplified check still catches the most common and highest-
consequence failure mode (rows silently dropped, duplicated, or
miscounted — the exact category of bug a `case_when` refactor error would
produce) at a fraction of the ongoing cost. This is an explicit trade-off,
not a free simplification: a bug that exists identically in a hypothetical
future single implementation, in a way that's internally self-consistent,
would not be caught by the simplified check. That risk was judged acceptable
given the team's size and the fact that the classification *rule itself* is
frozen and not under active development.

### 4.2 Provenance: SHA256 fingerprinting → plain-text run manifest

**Original:** the script read back its own classification-rule source lines
at runtime, hashed them (SHA256), and separately hashed the sorted list of
input filenames + file sizes — printing and logging both hashes so that two
runs could be compared for exact logic/data equality without a manual diff.

**Standardized:** a plain-text `run_manifest.txt` recording the run
timestamp, the exact list of input files read, and the resulting category
counts.

**Rationale:** the hashing mechanism solves a real problem — "did the code
that ran match the code I think ran, on the data I think it ran on" — but it
solves it in a way that requires understanding hashing as a verification
concept, and produces an artifact (a hash string) that isn't directly
human-readable or actionable without also having the *previous* run's hash
to compare against. The specific failure mode that motivated it in the
original project — a stale/wrong directory being silently read — is now
addressed structurally in the standardized version instead: **every run gets
its own timestamped, non-overwritable output folder, and the manifest lists
the exact input files by name.** A collaborator can open the manifest and
directly see what ran and on what, without needing a second hash to compare
against. This is judged sufficient for a two-person team; if the pipeline
were to be run unattended at larger scale or by many users, reintroducing
stronger fingerprinting would be a reasonable future addition.

### 4.3 `sample_catNA` non-empty: warning, not hard failure

**Original:** the frozen doc treats `sample_catNA` (the catch-all bucket,
expected to always be empty) as something to "investigate immediately if
non-zero," though the original script did not hard-fail on it either — it
emitted an R `warning()`.

**Standardized:** unchanged in spirit — non-empty `sample_catNA` produces a
loud warning, surfaced both in console output and in `run_manifest.txt`, but
does not halt the pipeline.

**Rationale:** this was a specific, deliberate choice (not a default) to keep
behavior consistent with the original script rather than making the pipeline
*stricter* than the process it replaces. A hard failure here would mean a
single unanticipated edge case blocks the entire run, including the
otherwise-valid classification of every other PPID — for a bucket whose
entire purpose is to catch genuinely rare, unanticipated cases that warrant
human judgment, not an automatic abort.

---

## 5. Discovery, validation, and fail-fast behavior

The pipeline validates aggressively and fails fast, rather than allowing a
run to proceed on incomplete or ambiguous input:

- **Missing required parameters** halt execution immediately, before any
  process is scheduled, with a usage message — rather than failing partway
  through with a less legible Nextflow stack trace.
- **Zero discovered input files** (whether via directory glob or samplesheet)
  halts execution immediately with a message identifying which discovery
  mode was used and where it looked.
- **Missing referenced files** (e.g. a samplesheet row pointing at a
  nonexistent path, or `--oligo_file` not existing) halt execution at the
  earliest possible point.
- **Sanity check failures** in `CATEGORIZE` or `CROSS_SAMPLE_COMPARE` (the
  reconciliation checks described in §4.1, and the original "every PPID
  accounted for exactly once" check in cross-sample rollup) halt the
  pipeline with an explicit, human-readable diagnosis of which numbers
  disagreed.

**Rationale:** the frozen reference doc's single most-repeated lesson (§6) is
that silent, partial, or stale execution — not outright logic errors — was
the dominant real-world source of confusion in this project ("the first
signal that something was wrong... was pure directory mismatch, not logic").
The standardized pipeline is designed around that lesson directly: prefer a
loud, early, explicit failure over any form of quiet partial success.

---

## 6. Reproducibility: environment management

**Decision:** plain `Rscript` invocations, with an `renv.lock` file committed
to the repository as a version-pinning record, but *not* wired into pipeline
execution (i.e. Nextflow does not currently call `renv::restore()` before
running the R scripts).

**Rationale:** the two collaborators are expected to share the same
institutional HPC environment (the original paths point at a shared
`/scicomp/groups-pure/...` filesystem, implying a common R installation is
already available). Introducing a full conda/renv execution layer now would
add a real onboarding cost — a second dependency-management tool to learn,
on top of Nextflow itself and the domain science — to guard against a
version-drift failure mode that is realistically low-probability for the
specific packages used here (`readr`, `dplyr`, `purrr`, `stringr`,
`optparse` — all long-stable, low-churn APIs), and notably *not* a risk for
anything like a fast-moving Bioconductor package. Committing the lockfile
without wiring it in costs nothing today and creates a restorable snapshot
the moment a real version-drift issue is ever observed, at which point
enabling `renv::restore()` in each process is a small, contained change
rather than a redesign. If a future collaborator works from a genuinely
different environment (e.g. no shared filesystem, different OS), this
decision should be revisited in favor of an active conda/renv layer.

---

## 7. Testing strategy

**Decision:** [nf-test](https://www.nf-test.com/), with a small, fully
synthetic, hand-verifiable fixture, rather than a custom bash smoke test or
no automated testing at all.

### 7.1 Why nf-test specifically

- It is the de facto standard testing framework in the Nextflow ecosystem
  (used throughout nf-core), so a collaborator is more likely to already know
  it, or be able to find help for it, than for a bespoke test harness.
- It supports testing at exactly the granularity this pipeline needs:
  individual **process**-level tests (for `ALLELE_TAB`, `CATEGORIZE`, and
  `CROSS_SAMPLE_COMPARE` independently) plus one **pipeline**-level
  end-to-end test — matching the natural unit boundaries already established
  by the process structure described in §2.2.
- Its snapshot-assertion mechanism (`assert snapshot(...)`) is well suited to
  this pipeline's TSV-file outputs: correctness is verified once by hand,
  snapshotted, and future runs are diffed against that snapshot automatically
  rather than requiring brittle line-by-line string assertions.

### 7.2 Why a synthetic (not real-data) fixture

A small, fully synthetic fixture — 3 fake samples, 7 PPIDs — was built
specifically so that **every expected output can be hand-computed and
verified independently of the code being tested** (documented in full in
[`tests/fixture_design.md`](../tests/fixture_design.md)). Real HMAS data was
deliberately not used for this purpose: with real data, "does this look
right" can only be checked by re-deriving trust in the same pipeline being
tested, which is circular. A synthetic fixture lets a reviewer confirm the
*expected* answer by arithmetic alone before ever running the code.

The fixture was specifically designed to include:

- **One PPID per sample-level category** (A, B-genuine, Tie, NoMatch), so
  every classification branch is exercised.
- **One deliberately-constructed gapopen-artifact case**
  (`PP_CATB_GAPARTIFACT`: `mismatch=0, gapopen=1`, otherwise identical in
  shape to the real historical case
  `OG0001522primerGroup6`/`2019K-0475` documented in
  `catB_gapopen_breakdown_detail.txt`) — this is a **regression test**, not
  just a coverage test: if a future edit to the classification logic ever
  reintroduces the pre-2026-08-25 bug, this specific assertion will fail.
- **One `varied` case** (mixed categories across samples for the same PPID),
  to test the cross-sample rollup's least-trivial branch.
- **One `missing` case** (a PPID present in the oligo reference file but with
  zero blastn rows in any sample), to test that `CROSS_SAMPLE_COMPARE`
  correctly accounts for PPIDs that never appeared in the data at all.

**Rationale for including the gapopen-artifact and missing cases
specifically:** these were the two edge cases explicitly called out as
historically significant or currently unresolved in the frozen reference
document (the gapopen bug is documented at length in §3.1 of that doc; the
missing-PPID bucket is one of the seven possible cross-sample outcomes the
original script was built to handle correctly). Testing exactly these cases,
rather than an arbitrary set, means the test suite's coverage is anchored to
the project's own documented history of what has actually gone wrong or
needed careful handling before.

### 7.3 Known gaps (explicitly not glossed over)

Two of the four planned `.nf.test` files depend on fixture files
(`tests/fixtures/cross_sample/sample_cat*_PPIDs.txt`) that have not yet been
created. This is intentional rather than an oversight: those fixtures should
be transcribed directly from the summary table in
[`tests/fixture_design.md`](../tests/fixture_design.md), and generating them
independently risked creating a second, potentially inconsistent source of
truth for "what the correct fixture values are." Completing them is a
documented, mechanical follow-up task, not a design question, and the
end-to-end `pipeline.nf.test` already exercises the same logic these
isolated tests would cover.

---

## 8. Summary of key decisions and rationale

| Decision | Rationale (one line) |
|---|---|
| Scatter step 2 only; steps 3–4 stay single-process | Matches actual data dependencies — step 2 is per-sample-independent, steps 3–4 need a whole-dataset view for their sanity checks to mean anything |
| All main params required, no defaults | Prevents a second user from silently running against stale/wrong paths |
| Directory-glob discovery by default, samplesheet as opt-in override | Keeps the common case simple while supporting more complex/robust sample selection when needed |
| Timestamped output subdirectory per run | Directly closes a named, documented risk (silent overwrite of fixed-name outputs) from the original pipeline's lessons-learned |
| Classification rule logic unchanged | Keeps this refactor scoped to execution mechanics, not re-litigating already-hard-won categorization science |
| Dual-implementation cross-check → lightweight reconciliation | Trades some bug-catching power for dramatically lower two-person-team maintenance burden |
| SHA256 provenance → plain-text manifest | The structural fix (per-run folders) addresses the original motivating problem more directly than hashing does |
| `sample_catNA` non-empty is a warning, not a failure | Keeps behavior consistent with the original script; avoids blocking a whole run over one rare, human-judgment-requiring bucket |
| Plain Rscript + committed `renv.lock`, no active env isolation yet | Matches current shared-HPC-environment reality; cheap to commit now, easy to activate later if needed |
| nf-test with a synthetic, hand-verifiable fixture | Matches ecosystem convention; makes correctness checkable independent of the code under test; anchors edge cases to documented project history |
| `draft_scripts/` retained as the home for step 1 and superseded steps 2–4 | Avoids an unnecessary rename of an existing, already-established repo directory; step 1 remains actively run from there |
| Step 5/6 exploratory scripts not tracked in this repository | Out of scope for the standardized pipeline; will be added explicitly if a future task requires referencing them |

---

## 9. Open items for team review

These are the specific points where team input directly shaped the design,
listed here for visibility rather than buried in the sections above:

1. **Environment isolation** (§6) — currently deferred; revisit if a
   collaborator's environment diverges from the shared HPC assumption.
2. **Two isolated nf-test files remain stubs** pending manual transcription
   of `tests/fixtures/cross_sample/*.txt` from `fixture_design.md` (§7.3).
3. **Nextflow executor/scheduler config** (`nextflow.config`'s `slurm`
   profile) contains placeholder values (`process.queue`,
   `process.clusterOptions`) that must be filled in for the specific scicomp
   cluster before cluster execution is attempted.
4. **Step 5/6 exploratory scripts are not present in this repository.** If a
   future task depends on their actual content or location (rather than just
   referencing them by name, as this document does), that dependency should
   be raised explicitly rather than assumed available.

---

## 10. Related documents

This design document is the rationale layer. Several other documents in this
repository carry the actual content — script code, test fixtures, external
data provenance — that this document explains the *reasoning* behind.
They're listed here so a new collaborator can navigate outward from this doc
to everything it assumes or points to.

### 10.1 In this repository

| Document | Relationship to this design doc |
|---|---|
| [`../README.md`](../README.md) | User-facing quickstart: parameters, example invocations, output layout. This design doc explains *why* those parameters/behaviors were chosen; the README explains *how* to use them. |
| [`DATA_SOURCES.md`](DATA_SOURCES.md) | Inventory of the external reference files (oligo reference, pool mapping, Sal_v1.1 oligo) that this pipeline's scripts consume by path but which are not stored in this repo. Referenced from §3.1's discussion of `--oligo_file`. |
| [`../tests/README.md`](../tests/README.md) | How to install and run the nf-test suite described in §7. |
| [`../tests/fixture_design.md`](../tests/fixture_design.md) | The hand-computed expected outcomes for the synthetic fixture described in §7.2 — this is the source of truth that `tests/fixtures/cross_sample/*.txt` must be transcribed from (§7.3, §9.2), and that all `.nf.test` assertions are checked against. |
| [`../CHANGELOG.md`](../CHANGELOG.md) | Human-readable history of changes to this pipeline going forward, including any future changes to classification-relevant logic — the natural continuation of the frozen reference doc's own §3.1 bug-fix history, now under version control. |
| [`../draft_scripts/README.md`](../draft_scripts/README.md) | Documents the pre-Nextflow original scripts: step 1 (`blast_batch_v2.py`, still actively run, not part of this pipeline) and the superseded originals of steps 2–4 (kept for reference/comparison against `../bin/`). |

### 10.2 External / upstream (not stored in this repo)

| Document | Why it matters here |
|---|---|
| `HMAS Allele Categorization Pipeline — Frozen Reference (2026-08-25).md` | The authoritative source for *why* the classification rule in `CATEGORIZE` looks the way it does — both the 2026-08-13 qcovhsp fix and the 2026-08-25 gapopen fix are documented there in full, including the manual investigation that found each one. This design doc's §2.3 and §7.2 both assume familiarity with that history. **Recommend copying this file verbatim into the repo** (e.g. `docs/frozen_reference_2026-08-25.md`) since it is explicitly described as frozen and so carries no risk of drifting out of sync with a live document elsewhere. |
| `catB_gapopen_breakdown_detail.txt` | The real data underlying the synthetic `PP_CATB_GAPARTIFACT` fixture case (§7.2) — this is the file that shows the actual `mismatch=0, gapopen=1` rows from the historical bug (e.g. `OG0001522primerGroup6`/`2019K-0475`) that the fixture case was modeled on. |
| Step [5]/[6] exploratory scripts: `primer_char.R`, `varied_catA_catB_breakdown.R`, `varied_catA_catB_sample_breakdown.R`, `catB_occurrences_vs_sample_depth.R`, `catB_single_sample_seqid_extraction.R`, `catB_gapopen_breakdown.R`, `extract_raw_alleles.py` | Consume this pipeline's output but are explicitly out of scope (§1.2) and **not currently tracked in this repository**. Listed here by name only, for context; do not assume a path for these without confirming first (§9.4). |

---

## 11. Repository structure

```
The-Primer-is-Right/                    (repo root — actual existing name/identity)
├── README.md                           # Nextflow-focused root README
├── ThePrimerIsRightLogo.png
├── CHANGELOG.md                        # recommended, not yet created
├── main.nf
├── nextflow.config
├── samplesheet_example.tsv
├── renv.lock                           # pending generation, see §6
├── .gitignore
│
├── docs/
│   ├── DESIGN.md                       # this document
│   ├── DATA_SOURCES.md                 # external reference file inventory
│   └── frozen_reference_2026-08-25.md  # recommended verbatim copy, see §10.2
│
├── draft_scripts/                      # EXISTING — pre-Nextflow originals
│   ├── README.md                       # repurposed from the original root README
│   ├── blast_batch_v2.py               # step 1 — still actively used, not in Nextflow
│   ├── blast_allele_tab_v2.r           # superseded by ../bin/blast_allele_tab.R
│   ├── blast_primer_pair_categories_v3.r   # superseded by ../bin/blast_primer_pair_categories.R
│   └── primer_pair_cross_sample_comp_v2.r  # superseded by ../bin/primer_pair_cross_sample_comp.R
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
        │   ├── TESTA.txt
        │   ├── TESTB.txt
        │   └── TESTC.txt
        └── cross_sample/
            ├── sample_catA_PPIDs.txt
            ├── sample_catB_PPIDs.txt
            ├── sample_catTie_PPIDs.txt
            ├── sample_catNoMatch_PPIDs.txt
            └── sample_catNA_PPIDs.txt
```

**Note on `draft_scripts/`:** this directory already existed in the
repository prior to this design work and is retained under its original
name rather than renamed to something like `legacy/`. It serves two
distinct purposes that are worth keeping straight: (1) it is the **active**
home for step 1 (`blast_batch_v2.py`), which has not been reimplemented in
Nextflow and is not part of this pipeline's scope, and (2) it is a
**reference-only** archive for the original steps 2–4 scripts, which have
been superseded by `bin/` for all current work.

# HMAS Allele Categorization Pipeline — Frozen Reference

> **Note on this copy:** this file is a verbatim copy of the original frozen
> reference document, preserved here because it is the authoritative source
> for *why* the classification logic in [`../bin/blast_primer_pair_categories.R`](../bin/blast_primer_pair_categories.R)
> (and its pre-Nextflow original,
> [`../draft_scripts/blast_primer_pair_categories_v3.r`](../draft_scripts/blast_primer_pair_categories_v3.r))
> looks the way it does. See [`DESIGN.md`](DESIGN.md) §2.3, §4, and §7.2 for
> where this document's content is cited. This copy is intentionally frozen
> and should not be edited — if the categorization logic changes in the
> future, record that as new history (e.g. in `../CHANGELOG.md`), not by
> editing this file.

**Date frozen:** 2026-08-25
**Canonical data directory (all scripts read/write here):**
`/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn`

**Stable reference files (unchanged, NOT under the frozen dir):**
- Oligo reference: `/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/2472primers_11rc_oligo.txt`
- Pool mapping: `/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260728_output/primer-plate-pool-mapping.txt`
- Sal_v1.1 oligo: `/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/hmas_oligo/Sal_v1.1.oligo`

This document is the source of truth going forward. Treat any script version
discussed in prior chat threads as superseded unless it matches what's
written here.

> See [`DATA_SOURCES.md`](DATA_SOURCES.md) for the current, actively-maintained
> record of these three reference file paths and formats — that document
> should be treated as authoritative going forward if these paths ever
> change, since this file is frozen and will not be updated.

---

## 1. Purpose

Assess allele diversity in HMAS (Hierarchical Multiplex Amplicon Sequencing)
lab data from 14 *Salmonella* isolates, by comparing HMAS-derived unique
sequences against matched high-quality ONT whole-genome assemblies of the
same isolates, and classifying each primer pair (PPID) by how consistently
its most-abundant allele matches the reference across samples.

## 2. Pipeline order

```
raw fastq.gz (R1/R2, per sample)
    │
    ▼ cutadapt (primer trimming) — external mothur pipeline step, upstream of this repo
    │
    ▼ HMAS final.unique.fasta (one representative seq per unique variant, size= in header)
    │
    ▼ [1] blast_batch.py            → raw blastn .txt per sample
    │
    ▼ [2] blast_allele_tab.R        → <sampleID>_allele_tab.txt per sample
    │
    ▼ [3] blast_primer_pair_categories.R  → sample_cat{A,B,Tie,NoMatch,NA}_PPIDs.txt
    │
    ▼ [4] primer_pair_cross_sample_comp.R → ppids_consistent_cat*.txt, ppids_varied.txt, ppids_missing.txt
    │
    ▼ [5, optional/exploratory] primer_char.R, varied_catA_catB_breakdown.R,
      varied_catA_catB_sample_breakdown.R, catB_occurrences_vs_sample_depth.R,
      catB_single_sample_seqid_extraction.R, catB_gapopen_breakdown.R
    │
    ▼ [6, optional] extract_raw_alleles.py → pulls raw pre-cutadapt FASTQ records
      for manual alignment review, keyed off seqids extracted in step 5
```

> **Repo mapping note:** steps [1]-[4] above correspond to
> [`draft_scripts/blast_batch_v2.py`](../draft_scripts/blast_batch_v2.py),
> [`draft_scripts/blast_allele_tab_v2.r`](../draft_scripts/blast_allele_tab_v2.r),
> [`draft_scripts/blast_primer_pair_categories_v3.r`](../draft_scripts/blast_primer_pair_categories_v3.r),
> and [`draft_scripts/primer_pair_cross_sample_comp_v2.r`](../draft_scripts/primer_pair_cross_sample_comp_v2.r)
> respectively in this repository. Steps [2]-[4] have been reimplemented as
> the standardized Nextflow pipeline in [`../bin/`](../bin/) — see
> [`DESIGN.md`](DESIGN.md). Steps [5]-[6] are **not currently tracked in this
> repository** (see `DESIGN.md` §1.2, §9.4).

Run scripts in this order. Every script prints a directory sanity check (file
count, and for the two most critical scripts, file modification times and/or
data fingerprint hashes) at the very start of execution — **always read this
output before trusting a run**, since a wrong/stale directory has been the
single biggest source of confusion in this project to date (see §6, Lessons
Learned).

---

## 3. Classification logic (current, as of the gapopen fix)

Applied per `sampleID × PPID` group in `blast_primer_pair_categories.R`:

| Category | Condition | Meaning |
|---|---|---|
| `sample_catB` | `any(rankAbun > 1 & mismatch == 0 & gapopen == 0 & qcovhsp >= rank1_qcovhsp)` | A non-dominant allele is a genuine, gapless, full-coverage perfect match — checked **first**, overrides everything else |
| `sample_catA` | `n_rank1 == 1 & rank1 has mismatch==0` (and catB condition false) | Single, untied, dominant allele with a perfect match — the "well-behaved" case |
| `sample_catTie` | `n_rank1 > 1` (tie for most abundant) & at least one tied allele has `mismatch==0` (and catB false) | Abundance tie at rank 1, at least one tied allele is perfect |
| `sample_catNoMatch` | No row in the group has `mismatch==0` anywhere (and catB false) | Genuinely no perfect match at any rank |
| `sample_catNA` | Catch-all; should be empty | Unanticipated edge case — **investigate immediately if non-zero** |

`rank1_qcovhsp` = `max(qcovhsp)` among the `rankAbun==1` row(s) for that group
(max used to keep tie-handling conservative).

**Cross-sample rollup** (`primer_pair_cross_sample_comp.R`) collapses across
all 14 samples per PPID:
- `consistent_catA` / `consistent_catB` / `consistent_catTie` / `consistent_catNoMatch` / `consistent_catNA` — PPID was that one label in every sample where it appeared
- `varied` — PPID showed 2+ distinct `sample_cat*` labels across its samples. The `varied_labels` column (sorted, comma-separated) records exactly which labels mixed, e.g. `"sample_catA,sample_catB"`.
- `missing` — PPID never appeared in any sample's allele table

### 3.1 Why the logic looks like this — two bugs found and fixed

**Bug 1 (fixed 2026-08-13): truncated-read false positives.**
Original Category B only checked `mismatch==0` at `rankAbun>1`. A read
truncated by 1bp (e.g. `length=205` instead of full `206`, `qstart=2` instead
of `1`) could still show `mismatch==0` over its shorter aligned span, since
blastn's mismatch count is computed only over the aligned region. **Fix:**
added the `qcovhsp >= rank1_qcovhsp` requirement — a *relative*,
self-calibrating coverage floor (not a fixed threshold), so a competitor only
counts if its coverage matches or exceeds rank1's own coverage. Confirmed via
manual raw-read review (sample 2022K-0160, PPID OG0002647primerGroup5) that
cutadapt trimming was not the cause; the truncation was present at the
blastn alignment level itself.

**Bug 2 (fixed 2026-08-25): gapped-alignment false positives.**
Even after Bug 1's fix, some PPID/sample combinations with a clean, untied
rank1 allele were still landing in `sample_catB`. Investigation (3 PPIDs
chosen at random from the `sample_catA,sample_catB` "varied" subset,
seed=42) found: `mismatch==0` does **not** imply gapless. blastn's
`mismatch` field counts substitutions only, not gap characters. A
single-base indel (`gapopen==1`) can produce `mismatch==0` while
`pident<100`, and critically, `qcovhsp` can still read ~100% for such an
allele (since qcovhsp measures how much of the query aligned at all, not
whether that alignment was gap-free) — so Bug 1's fix did not catch this
case. **Fix:** added `gapopen==0` to the Category B condition. Verified
directly (not inferred) via `gapopen` column: both
`OG0001522primerGroup6`/`2019K-0475` and `OG0001697primerGroup8`/`2021K-0443`
had a `mismatch==0, gapopen==1` competitor row.

**Quantified impact of Bug 2 fix** (`catB_gapopen_breakdown.R`, run against
the pre/post-fix `sample_catB_PPIDs.txt`):
- Pre-fix `sample_catB` total: 408
- Post-fix `sample_catB` total: 308
- Removed by fix: 100 (100/100 directly confirmed via the `gapopen>0` mechanism check — zero unconfirmed, zero unexpected additions)

> **Test coverage note:** this exact bug pattern (`mismatch=0, gapopen=1`) is
> reproduced as a synthetic regression case (`PP_CATB_GAPARTIFACT`) in the
> Nextflow pipeline's test suite — see
> [`../tests/fixture_design.md`](../tests/fixture_design.md).

A third originally-reviewed case, `OG0002920primerGroup0`/`2023K-0110`, was
**not** a logic bug — it reflects genuine low read-depth ambiguity (rank1=9
reads, a tied-quality competitor=8 reads, out of only 21 total reads for that
PPID/sample). This is a data-quality/coverage-depth limitation, not a
classification error, and remains correctly `sample_catB`.

---

## 4. Script inventory (final, frozen versions)

All paths below assume the frozen directory. Every script's
`output_dir`/`input_dir` variable must read exactly:
`/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn`

| # | Script | Reads | Writes | Notes |
|---|---|---|---|---|
| 1 | `blast_batch.py` | `assembly-hmas-mapping.txt`, assembly `.fasta`, HMAS `final.unique.fasta` dirs | raw blastn `.txt` per sample | `-outfmt` includes `qcovhsp` (added 2026-08-13) |
| 2 | `blast_allele_tab.R` | raw blastn `.txt` | `<sampleID>_allele_tab.txt` | adds sampleID, PPID, absAbun, rankAbun, propAbun, etc. col spec includes `qcovhsp` |
| 3 | `blast_primer_pair_categories.R` | `*_allele_tab.txt` | `sample_cat{A,B,Tie,NoMatch,NA}_PPIDs.txt`, `provenance_log_<timestamp>.txt` | **includes provenance/data-fingerprint hashing and an independent base-R cross-check of the dplyr classification — script halts if the two disagree.** Current logic includes both the qcovhsp-relative fix and the gapopen fix. |
| 4 | `primer_pair_cross_sample_comp.R` | `sample_cat*_PPIDs.txt`, oligo reference file | `ppids_consistent_cat*.txt`, `ppids_varied.txt` (3 cols incl. `varied_labels`), `ppids_missing.txt` | |
| 5a | `primer_char.R` | `*_allele_tab.txt`, `ppids_*.txt`, pool-mapping file, Sal_v1.1.oligo | exploratory plots + per-PPID export | `category_map` maps the 7 `ppids_*.txt` files to plain-English `behavior` labels. `"never most abund"` label kept for `consistent_catB` for plot continuity, but see §3 — its underlying meaning narrowed with the qcovhsp fix. |
| 5b | `varied_catA_catB_breakdown.R` | `ppids_varied.txt`, `sample_catA/B_PPIDs.txt` | `varied_catA_catB_ppid_counts.txt`, histogram bins + PNG, low-sample-count file | Histogram x-axis is **proportion** (`n_catB/numSampleIDs`), not raw count. `LOW_SAMPLE_WARNING_THRESHOLD=12` flags PPIDs with denominator <12. |
| 5c | `varied_catA_catB_sample_breakdown.R` | `sample_catB_PPIDs.txt`, `ppids_varied.txt` | per-sample counts TSV + bar chart PNG | Chart title dynamically reflects the current PPID count (fixed 2026-08-25 — was previously hard-coded to "248" and gave a false stale-data signal after the gapfix rerun). Includes a reference-only chi-square test; **interpret the bar chart shape, not just the p-value.** |
| 5d | `catB_occurrences_vs_sample_depth.R` | `sample_catB` per-sample counts, `*_allele_tab.txt` | correlation table + scatterplot PNG | Depth proxy = total `absAbun` summed across **all** PPIDs per sample (whole-panel), not just the target subset, to avoid circularity |
| 5e | `catB_single_sample_seqid_extraction.R` | `varied_catA_catB_ppid_counts.txt`, `sample_catA/B_PPIDs.txt`, `*_allele_tab.txt` | `catB_single_sample_seqid_extraction.txt` | Randomly selects N PPIDs (default 3) with `n_catB==1`. **`RANDOM_SEED` and `PREVIOUSLY_EXAMINED_PPIDS` must be updated by hand each round** — this script does not auto-track prior draws. **Output filename does not change between rounds — back up before re-running or prior round's data is lost.** |
| 5f | `catB_gapopen_breakdown.R` | pre/post-fix `sample_catB_PPIDs.txt` backups, `*_allele_tab.txt` | breakdown detail/unconfirmed/unexpected TSVs | Requires a manual backup of the pre-fix file (`sample_catB_PPIDs_PRE_GAPFIX.txt`) to exist — cannot run retroactively without it |
| 6 | `extract_raw_alleles.py` | any qseqid-bearing TSV (single- or multi-PPID), raw fastq.gz root | FASTQ file (single-PPID input) or **directory of one FASTQ per PPID** (multi-PPID input, auto-detected via presence of a `PPID` column) | Headers annotated with sampleID, R1/R2, PPID, sample_role, and `size=<absAbun>` (pipe-delimited). Multi-PPID splitting is automatic based on column presence, not a flag. |

> **Repo status note:** scripts 1-4 exist in this repository under
> [`../draft_scripts/`](../draft_scripts/) (as their `_v2`/`_v3` originals)
> and, for steps 2-4, under [`../bin/`](../bin/) as the Nextflow-standardized
> versions. Scripts 5a-5f and 6 are **not currently tracked in this
> repository** (see `DESIGN.md` §1.2, §9.4).

---

## 5. Open threads / unfinished investigation

1. **`sample_catNA = 1`** in the post-gapfix run (2026-08-25 run, provenance
   hash `b53961217fb78dbd0b6970b767506b772d69648a1441680bae6af4a590a15d57`).
   This bucket is designed to be empty. **Not yet investigated** — pull the
   single row from `sample_catNA_PPIDs.txt` and trace it through the same
   manual process used for the gapopen bug.

2. **Unexplained per-sample gradient in `sample_catB` occurrences.** Among
   the (post-gapfix) 188-PPID `sample_catA,sample_catB` "varied" subset, two
   samples — `2023K-0035` (46 occurrences) and `2022K-0160` (37) — dominate,
   well above the expected-if-uniform value (~17). This pattern:
   - Is **not** explained by sequencing depth (Pearson r=0.15 p=0.60,
     Spearman rho=0.03 p=0.93 against whole-panel total absAbun — tested
     pre-gapfix, on the original 248-PPID/408-call population, but the same
     two samples remained the top two post-fix).
   - Is **not** a batch effect per the researcher (all 14 samples processed
     together, extraction through sequencing).
   - Survived the gapopen correction essentially unchanged in shape (smooth
     gradient, same top 2 samples), suggesting it reflects something real
     about these two samples or their interaction with this specific PPID
     subset, not noise from either fixed bug.
   - **Round 2 of the manual-review process was in progress** at the time
     this document was written: 3 new PPIDs (excluding the 3 gap-artifact
     examples from round 1) drawn with `RANDOM_SEED=22` from the corrected
     188-PPID population, via `catB_single_sample_seqid_extraction.R`, for
     manual alignment review using `extract_raw_alleles.py`. **Continue this
     in the new chat**: run the script, manually review the 3 chosen PPIDs'
     alignments (particularly if either `2023K-0035` or `2022K-0160` happens
     to be the catB sample for any of them), and look for a third failure
     mode the way the gapopen issue was found.

3. **Not yet decided:** whether to apply an abundance-proportion floor
   (previously discussed as "Option C" and explicitly declined) or any other
   additional guard to Category B. Current position: declined for now: pure
   coverage+gap check only. Revisit only if round 2 (or later rounds)
   surfaces a third artifact mechanism that an abundance floor would
   specifically address.

4. **`primer_char.R`'s exploratory degeneracy-vs-behavior analysis** has not
   been re-run against the corrected (post-gapfix) categorization. Its
   `behavior` labels and any conclusions drawn from the pool/degeneracy
   boxplots predate both bug fixes for any prior analysis session — treat
   any earlier interpretation of that output as stale until re-run against
   the current frozen data.

> **Status note (added for this repo copy):** items 1-4 above describe
> investigation state as of the original freeze date and are **not**
> addressed by the Nextflow standardization work described in `DESIGN.md`.
> That work deliberately left the classification rule itself unchanged
> (`DESIGN.md` §2.3) and did not attempt to resolve these open threads. If
> any of these threads are picked back up, note the outcome in
> `../CHANGELOG.md` rather than editing this frozen file.

---

## 6. Lessons learned (process, not science — worth keeping in mind for the next chat)

- **A stale/wrong directory was the single most common source of apparent
  "bugs" today.** Two of the three originally-suspicious PPIDs turned out to
  be a genuine logic bug (gapopen), but the *first* signal that something was
  wrong (a `blast_primer_pair_categories.R` run reading `20260701_output`
  while manual review was done against `20260813` data) was pure directory
  mismatch, not logic. **Always check the directory sanity-check output at
  the top of a run before interpreting results.**
- **A cross-check that passes only proves internal consistency of the code,
  not that the code was pointed at the right data.** The provenance block's
  data-fingerprint hash (filenames + sizes of the `_allele_tab.txt` files
  actually read) was added specifically to close this gap — compare it
  across runs, don't rely on the logic hash alone.
- **Two artifacts ended up with the identical title**
  (`catB_single_sample_seqid_extraction.R`) at one point in this project's
  history, with only one of them being actively kept up to date. If
  retrieving a script from a chat's artifact history in the future, always
  verify the actual content (random seed, path variables) rather than
  trusting the title alone.
- **Several scripts intentionally overwrite fixed-name output files on every
  run** (`sample_catA/B_PPIDs.txt`, `catB_single_sample_seqid_extraction.txt`,
  etc.). If you want to preserve a "before" snapshot for comparison (as was
  done for the gapopen fix impact analysis), back it up to a
  manually-renamed copy *before* re-running — nothing in the pipeline does
  this automatically.
- Going forward, the person using this pipeline has asked to be prompted to
  upload their own working copy of a script if they mention having made
  edits without pasting them, rather than have edits proceed against a
  potentially-stale assumed version.

> **Repo status note:** the Nextflow pipeline in this repository directly
> addresses the first and fourth bullets above — see `DESIGN.md` §3.3
> (timestamped per-run output directories, closing the silent-overwrite
> risk) and §5 (fail-fast validation, closing the stale-directory risk). The
> second and third bullets (provenance hashing, duplicate-artifact-title
> confusion) are addressed differently in the standardized pipeline — see
> `DESIGN.md` §4.2 for the provenance simplification rationale.

---

## 7. Quick-start for a new chat

Paste this document at the start of a new conversation, along with the
current versions of whichever specific script(s) need further work. State
clearly which of the open threads (§5) you want to continue, and confirm the
frozen directory path is still current before running anything.

> **Repo status note:** for the standardized Nextflow pipeline (steps 2-4),
> this quick-start instruction is superseded by [`../README.md`](../README.md)
> and [`DESIGN.md`](DESIGN.md). This section remains accurate for continuing
> work on the exploratory steps [5]-[6] scripts, which are not part of the
> Nextflow pipeline and are not tracked in this repository.

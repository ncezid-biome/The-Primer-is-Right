# External Data Sources

This pipeline's scripts consume three reference files that are **not stored
in this repository**. They live on the shared scicomp filesystem and are
referenced by absolute path. This document exists because
`--oligo_file` (and the two other files below, for out-of-scope steps) has
**no default** — see [`DESIGN.md` §3.1](DESIGN.md#31-required-parameters-no-defaults)
— so a collaborator running this pipeline for the first time needs to know
where to point it and what format to expect.

None of these files change as part of normal pipeline operation; they are
inputs, not outputs, of every run.

---

## 1. Oligo reference file (`2472primers_11rc_oligo.txt`)

**Consumed by:** this pipeline's `CROSS_SAMPLE_COMPARE` process
(`bin/primer_pair_cross_sample_comp.R`, via `--oligo_file`)

**Current canonical path** (as of the frozen reference, 2026-08-25):
```
/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/2472primers_11rc_oligo.txt
```

**Format:** tab-delimited, **no header row**, 4 columns:

| Column position | Name used in scripts | Content |
|---|---|---|
| 1 | `tag` | Literal string `"primer"` — not used downstream |
| 2 | `fwd_primer` | Forward primer sequence for the primer pair |
| 3 | `rev_primer` | Reverse primer sequence for the primer pair |
| 4 | `PPID` | Primer pair identifier (e.g. `OG0001522primerGroup6`) — **this is the only column this pipeline actually uses** |

**Why it matters to this pipeline specifically:** `CROSS_SAMPLE_COMPARE` uses
the full set of unique PPIDs in column 4 as the universe of "PPIDs that
should exist," which is what makes the `ppids_missing.txt` output (PPIDs with
zero blastn rows in any sample) possible to compute at all — see the
`PP_MISSING` test case in
[`tests/fixture_design.md`](../tests/fixture_design.md).

**Stability:** per the frozen reference doc, this file's path was explicitly
unchanged across the 2026-08-25 directory freeze — described there as one of
the "Stable reference files (unchanged, NOT under the frozen dir)."

---

## 2. Primer-plate-pool mapping file (`primer-plate-pool-mapping.txt`)

**Consumed by:** *not* used by this pipeline (steps 2–4). Used only by
`primer_char.R`, a step-[5a] exploratory script — **out of scope** for this
pipeline per [`DESIGN.md` §1.2](DESIGN.md#12-what-this-pipeline-explicitly-does-not-cover).
Documented here anyway for completeness, since it's part of the same data
lineage and a collaborator picking up the exploratory scripts will need it.

**Current canonical path:**
```
/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260728_output/primer-plate-pool-mapping.txt
```

**Format:** tab-delimited with header row. Relevant columns (per
`primer_char.R`'s usage):

| Column | Content |
|---|---|
| `Assay_name` | PPID (renamed to `PPID` on read) |
| `Pool` | Pool assignment (renamed to `pool` on read) |

---

## 3. Sal_v1.1 oligo file (`Sal_v1.1.oligo`)

**Consumed by:** *not* used by this pipeline (steps 2–4). Used only by
`primer_char.R` — **out of scope**, documented here for the same reason as
above.

**Current canonical path:**
```
/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/hmas_oligo/Sal_v1.1.oligo
```

**Format:** tab-delimited, **no header row**, 4 columns (same shape as the
2472-primer oligo file above):

| Column position | Name used in scripts | Content |
|---|---|---|
| 1 | `col1` | Not used downstream |
| 2 | `fseq` | Forward primer sequence — degeneracy (`str_count(fseq, "(?i)[^ATCG]")`) is computed from this in `primer_char.R` |
| 3 | `rseq` | Reverse primer sequence — same degeneracy calculation |
| 4 | `PPID` | Primer pair identifier |

---

## Why these files are not copied into this repository

All three are lab reference data, not pipeline code — they're large-ish,
change on a different (much slower) cadence than the pipeline itself, and
copying them into git would create a second copy that could silently drift
out of sync with the canonical scicomp version. Instead, this document
records their current paths and formats, and the pipeline's `--oligo_file`
parameter has **no default** specifically so that a stale or wrong path
can't be silently assumed (see `DESIGN.md` §3.1's rationale for the
no-defaults policy generally).

**If any of these three paths change**, this document should be updated
immediately — a stale path recorded here is exactly the kind of "confidently
wrong" documentation that's worse than no documentation. Whoever moves or
regenerates one of these files should treat updating this doc as part of
that change, not an afterthought.

---

## Format quick-reference (for writing new scripts against these files)

If you're writing a new script that needs to join against PPID, note that
**both oligo-format files** (`2472primers_11rc_oligo.txt` and
`Sal_v1.1.oligo`) share the same 4-column, no-header, tab-delimited shape
with PPID in column 4 — but they are **not** guaranteed to contain the same
PPIDs (the Sal_v1.1 file is a Salmonella-specific reference oligo set, not
necessarily the full 2472-primer panel). Do not assume interchangeability
between them without checking.

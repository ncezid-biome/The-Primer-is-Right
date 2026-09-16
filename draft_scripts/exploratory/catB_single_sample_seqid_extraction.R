# --- Script Info ---
# Purpose: for 3 randomly chosen PPIDs where exactly ONE sample was classified
# sample_catB (i.e. that single sample is solely responsible for the PPID's "varied"
# cross-sample outcome), extract the sequence identifiers needed to manually inspect
# alignments and understand what's driving the sample_catB call in that one sample.
#
# For each of the 3 chosen PPIDs, this script extracts:
#   (a) For EACH sample_catA sample where this PPID appears: the qseqid of that sample's
#       single perfect-match unique sequence (its rankAbun==1, mismatch==0 allele).
#   (b) For the ONE sample_catB sample: ALL qseqid values belonging to this PPID in that
#       sample (every unique sequence observed, at every rankAbun).
#
# --- UPDATE 2026-08-25 (round 2, post-gapfix) ---
# Re-run against the CORRECTED sample_catB/sample_catA data (after the gapopen fix to
# blast_primer_pair_categories.R removed 100 confirmed gap-artifact false positives --
# see catB_gapopen_breakdown_detail.txt), on the now-188-PPID sample_catA+sample_catB
# varied subset (down from the original 248).
#
# RANDOM_SEED set to 22 (chosen by IGY7, overriding the initially-suggested seed of 43)
# so this draw is unambiguously a FRESH, independent sample -- not a re-display of the
# original 3 examples (OG0001522primerGroup6, OG0001697primerGroup8,
# OG0002920primerGroup0) that revealed the gap issue in round 1. Those 3 PPIDs are
# explicitly excluded from this draw via PREVIOUSLY_EXAMINED_PPIDS below, regardless of
# whether they'd still qualify (n_catB==1) under the corrected data, to guarantee zero
# overlap with round 1's findings.
#
# output_dir and input_dir both point at the FROZEN canonical directory
# (20260825_output_frozen/blastn), established after a prior stale-directory mismatch.
#
# NOTE ON OUTPUT FILENAME COLLISION: this script writes to
# catB_single_sample_seqid_extraction.txt -- the SAME filename used for round 1's
# output. write_tsv() overwrites silently. If you have not already backed up round 1's
# file (e.g. to catB_single_sample_seqid_extraction_ROUND1.txt), do so BEFORE running
# this script, or round 1's extraction data will be permanently lost.
#
# Selection: PPIDs are drawn from the "varied_labels == sample_catA,sample_catB" subset
# in varied_catA_catB_ppid_counts.txt, restricted to n_catB == 1, excluding the 3
# previously-examined PPIDs. 3 are chosen at random with seed 22.
#
# Inputs required:
#   - varied_catA_catB_ppid_counts.txt (from varied_catA_catB_breakdown.R, current/
#     corrected version) -- provides n_catA / n_catB / numSampleIDs per PPID.
#   - sample_catA_PPIDs.txt, sample_catB_PPIDs.txt (from blast_primer_pair_categories.R,
#     current/corrected v3 with the gapopen fix)
#   - all 14 *_allele_tab.txt files (from blast_allele_tab.R)
#
# Output: a single TSV (catB_single_sample_seqid_extraction.txt) with columns:
#   PPID, sampleID, sample_role (catA / catB), qseqid, rankAbun, mismatch, absAbun

# --- Setup ---
library(readr)
library(dplyr)
library(purrr)

output_dir <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn"
input_dir  <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn"

# --- DIRECTORY SANITY CHECK ---
cat("=== DIRECTORY SANITY CHECK ===\n")
cat("input_dir:  ", input_dir, "\n")
cat("output_dir: ", output_dir, "\n")
if (!dir.exists(input_dir)) {
  stop("input_dir does not exist: ", input_dir, ". Check the path before proceeding.")
}
cat("Files present in input_dir: ", length(list.files(input_dir)), "\n")
existing_extraction_file <- file.path(output_dir, "catB_single_sample_seqid_extraction.txt")
if (file.exists(existing_extraction_file)) {
  cat("*** WARNING: catB_single_sample_seqid_extraction.txt ALREADY EXISTS in output_dir.\n")
  cat("    Running this script WILL OVERWRITE it. If this is round 1's data and you have\n")
  cat("    not backed it up yet, STOP NOW and copy it to a different filename first. ***\n")
}
cat("===============================\n\n")

PREVIOUSLY_EXAMINED_PPIDS <- c("OG0001522primerGroup6", "OG0001697primerGroup8", "OG0002920primerGroup0")

RANDOM_SEED <- 22
N_PPIDS_TO_SAMPLE <- 3

set.seed(RANDOM_SEED)

cat("RANDOM_SEED for this run:", RANDOM_SEED, "\n")
cat("Previously examined PPIDs excluded from this draw:", paste(PREVIOUSLY_EXAMINED_PPIDS, collapse = ", "), "\n\n")

# --- Read the per-PPID catA/catB counts from the current breakdown script output ---
ppid_counts_path <- file.path(input_dir, "varied_catA_catB_ppid_counts.txt")
if (!file.exists(ppid_counts_path)) {
  stop(
    "Expected input file not found: ", ppid_counts_path,
    ". Run varied_catA_catB_breakdown.R (current version) before this script."
  )
}

ppid_counts <- read_tsv(ppid_counts_path, col_types = cols())
cat("Total PPIDs in varied_catA_catB_ppid_counts.txt: ", nrow(ppid_counts), "\n")

# --- Filter to PPIDs where exactly 1 sample was sample_catB, excluding round 1 PPIDs ---
single_catB_ppids <- ppid_counts %>%
  filter(n_catB == 1) %>%
  filter(!(PPID %in% PREVIOUSLY_EXAMINED_PPIDS))

cat("PPIDs with exactly 1 sample_catB sample, excluding previously-examined PPIDs:",
    nrow(single_catB_ppids), "\n")

if (nrow(single_catB_ppids) < N_PPIDS_TO_SAMPLE) {
  stop(
    "Only ", nrow(single_catB_ppids), " PPID(s) available with n_catB == 1 (after ",
    "excluding previously-examined PPIDs), but ", N_PPIDS_TO_SAMPLE, " were requested. ",
    "Reduce N_PPIDS_TO_SAMPLE or check upstream data."
  )
}

chosen_ppids <- single_catB_ppids %>%
  slice_sample(n = N_PPIDS_TO_SAMPLE) %>%
  pull(PPID)

cat("\nRandomly chosen PPIDs (seed =", RANDOM_SEED, "):\n")
print(chosen_ppids)

# --- Read sample_catA / sample_catB per-sample classification files (current, post-gapfix) ---
sample_catA <- read_tsv(
  file.path(input_dir, "sample_catA_PPIDs.txt"),
  col_types = cols(.default = col_character())
)
sample_catB <- read_tsv(
  file.path(input_dir, "sample_catB_PPIDs.txt"),
  col_types = cols(.default = col_character())
)

# --- Identify catA and catB sampleIDs for each chosen PPID ---
catA_assignments <- sample_catA %>% filter(PPID %in% chosen_ppids) %>% mutate(sample_role = "catA")
catB_assignments <- sample_catB %>% filter(PPID %in% chosen_ppids) %>% mutate(sample_role = "catB")

catB_per_ppid_check <- catB_assignments %>% count(PPID, name = "n_catB_actual")
mismatched_ppids <- catB_per_ppid_check %>% filter(n_catB_actual != 1)
if (nrow(mismatched_ppids) > 0) {
  stop(
    "Mismatch: the following chosen PPID(s) do not currently have exactly 1 sample_catB ",
    "row in sample_catB_PPIDs.txt, contradicting varied_catA_catB_ppid_counts.txt: ",
    paste(mismatched_ppids$PPID, collapse = ", "),
    ". This likely means the input files are out of sync -- re-run the full pipeline ",
    "in order before using this script."
  )
}

cat("\nCatA sample counts per chosen PPID:\n")
print(catA_assignments %>% count(PPID, name = "n_catA_actual"))
cat("\nCatB sample confirmed as exactly 1 per chosen PPID.\n")

all_assignments <- bind_rows(catA_assignments, catB_assignments)

# --- Read all _allele_tab.txt files, restricted to the chosen PPIDs only ---
allele_files <- list.files(input_dir, pattern = "_allele_tab\\.txt$", full.names = TRUE)

if (length(allele_files) == 0) {
  stop("No _allele_tab.txt files found in input_dir. Check the path and pattern.")
}

allele_data_chosen <- map_dfr(allele_files, function(f) {
  read_tsv(f, col_types = cols()) %>%
    filter(PPID %in% chosen_ppids)
})

cat("\nRows read from allele_tab files for the", length(chosen_ppids), "chosen PPIDs:",
    nrow(allele_data_chosen), "\n")

# --- Extract (a): for each catA sample, its single rank1/mismatch==0 qseqid ---
catA_seqids <- allele_data_chosen %>%
  inner_join(
    catA_assignments %>% select(PPID, sampleID, sample_role),
    by = c("PPID", "sampleID")
  ) %>%
  filter(rankAbun == 1, mismatch == 0) %>%
  select(PPID, sampleID, sample_role, qseqid, rankAbun, mismatch, absAbun)

catA_row_check <- catA_seqids %>% count(PPID, sampleID, name = "n_rows")
catA_bad_rows <- catA_row_check %>% filter(n_rows != 1)
if (nrow(catA_bad_rows) > 0) {
  warning(paste0(
    nrow(catA_bad_rows), " catA sample x PPID combination(s) did not yield exactly 1 ",
    "rank1/mismatch==0 row as expected -- inspect these before trusting the extracted ",
    "seqids: ",
    paste(paste0(catA_bad_rows$PPID, "/", catA_bad_rows$sampleID), collapse = "; ")
  ))
}

# --- Extract (b): for the catB sample, ALL qseqid rows for this PPID ---
catB_seqids <- allele_data_chosen %>%
  inner_join(
    catB_assignments %>% select(PPID, sampleID, sample_role),
    by = c("PPID", "sampleID")
  ) %>%
  select(PPID, sampleID, sample_role, qseqid, rankAbun, mismatch, absAbun)

cat("\nExtracted", nrow(catA_seqids), "catA seqid rows (1 per catA sample x PPID) and",
    nrow(catB_seqids), "catB seqid rows (all alleles for the 1 catB sample x PPID).\n")

# --- Combine and write output ---
result <- bind_rows(catA_seqids, catB_seqids) %>%
  arrange(PPID, sample_role, sampleID, rankAbun)

cat("\nPreview of extracted data:\n")
print(result, n = 30)

out_path <- file.path(output_dir, "catB_single_sample_seqid_extraction.txt")
write_tsv(result, out_path)

cat("\nOutput written to:", out_path, "\n")
cat("\nChosen PPIDs for this run (seed =", RANDOM_SEED, "):\n")
for (p in chosen_ppids) {
  n_catA_rows <- sum(result$PPID == p & result$sample_role == "catA")
  n_catB_rows <- sum(result$PPID == p & result$sample_role == "catB")
  cat("  -", p, ":", n_catA_rows, "catA seqid(s),", n_catB_rows, "catB seqid(s)\n")
}
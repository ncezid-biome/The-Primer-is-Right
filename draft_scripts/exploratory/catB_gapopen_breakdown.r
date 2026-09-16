# --- Script Info ---
# Purpose: quantify the impact of the 2026-08-25 gapopen fix to
# blast_primer_pair_categories.R. That fix added a "gapopen == 0" requirement to the
# sample_catB condition, after finding that a single-base indel (mismatch == 0 but
# gapopen == 1) could masquerade as a genuine full-coverage perfect-match competitor,
# incorrectly triggering sample_catB even when the true rank1 allele was clean and
# untied.
#
# This script compares the PRE-fix and POST-fix sample_catB_PPIDs.txt files to:
#   1. Identify every sampleID x PPID that WAS sample_catB before the fix but is NOT
#      sample_catB after -- these are the calls the fix changed.
#   2. For each of those, confirm (by re-checking the underlying _allele_tab.txt data)
#      that the change was indeed driven by a gapopen > 0, mismatch == 0 row -- i.e.
#      directly verify the mechanism, not just infer it from the before/after counts.
#   3. Report how many PRE-fix sample_catB calls REMAIN sample_catB post-fix (these are
#      the "genuine" catB calls, like OG0002920primerGroup0/2023K-0110, that were not
#      artifacts of the gap issue) as a comparison point.
#   4. Flag (but do not attempt to explain) any PRE-fix->POST-fix changes that do NOT
#      show a gapopen>0 row driving them -- this would indicate the fix had some other,
#      unanticipated effect and needs manual investigation.
#
# Inputs required:
#   - sample_catB_PPIDs_PRE_GAPFIX.txt (manually backed up copy of the file BEFORE
#     re-running blast_primer_pair_categories.R with the gapopen fix)
#   - sample_catB_PPIDs.txt (current, POST-fix output)
#   - all 14 *_allele_tab.txt files (to directly verify the mechanism per PPID/sample)
#
# Output: a summary printed to console, plus a detailed TSV
# (catB_gapopen_breakdown_detail.txt) with one row per PPID x sampleID that changed
# category, showing the specific row(s) that drove the original (incorrect) catB call.

# --- Setup ---
library(readr)
library(dplyr)
library(purrr)

output_dir <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn"

cat("=== DIRECTORY SANITY CHECK ===\n")
cat("output_dir: ", output_dir, "\n")
if (!dir.exists(output_dir)) {
  stop("output_dir does not exist: ", output_dir, ". Check the path before proceeding.")
}
cat("Files present: ", length(list.files(output_dir)), "\n")
cat("===============================\n\n")

pre_path  <- file.path(output_dir, "sample_catB_PPIDs_PRE_GAPFIX.txt")
post_path <- file.path(output_dir, "sample_catB_PPIDs.txt")

if (!file.exists(pre_path)) {
  stop(
    "Expected backup file not found: ", pre_path, ". This script requires a manually-",
    "created backup of sample_catB_PPIDs.txt taken BEFORE re-running ",
    "blast_primer_pair_categories.R with the gapopen fix. If you did not make this ",
    "backup, this before/after comparison cannot be performed retroactively -- the ",
    "PRE-fix sample_catB_PPIDs.txt no longer exists once overwritten."
  )
}
if (!file.exists(post_path)) {
  stop("Expected current output file not found: ", post_path, ". Run blast_primer_pair_categories.R first.")
}

pre_catB  <- read_tsv(pre_path,  col_types = cols(.default = col_character())) %>% distinct(sampleID, PPID)
post_catB <- read_tsv(post_path, col_types = cols(.default = col_character())) %>% distinct(sampleID, PPID)

cat("PRE-fix sample_catB count:", nrow(pre_catB), "\n")
cat("POST-fix sample_catB count:", nrow(post_catB), "\n\n")

# --- Identify changed vs. unchanged calls ---
changed <- pre_catB %>%
  anti_join(post_catB, by = c("sampleID", "PPID")) %>%
  mutate(change_type = "removed_by_fix")

unchanged <- pre_catB %>%
  inner_join(post_catB, by = c("sampleID", "PPID")) %>%
  mutate(change_type = "remained_catB")

newly_added <- post_catB %>%
  anti_join(pre_catB, by = c("sampleID", "PPID"))

cat("sampleID x PPID combinations REMOVED from sample_catB by the fix:", nrow(changed), "\n")
cat("sampleID x PPID combinations that REMAINED sample_catB (genuine calls):", nrow(unchanged), "\n")
cat("sampleID x PPID combinations NEWLY added to sample_catB post-fix:", nrow(newly_added), "\n")

if (nrow(newly_added) > 0) {
  warning(paste0(
    nrow(newly_added), " sampleID x PPID combination(s) are sample_catB POST-fix but were ",
    "NOT sample_catB pre-fix. Adding a stricter condition (gapopen == 0) should only ever ",
    "REMOVE calls from sample_catB, never add new ones -- this is unexpected and should be ",
    "investigated before trusting the fix. Affected combinations are in ",
    "catB_gapopen_breakdown_unexpected_additions.txt."
  ))
  write_tsv(newly_added, file.path(output_dir, "catB_gapopen_breakdown_unexpected_additions.txt"))
}

# --- Verify mechanism: for each REMOVED call, confirm a gapopen>0, mismatch==0 row exists ---
cat("\nVerifying mechanism for each removed call (checking for a gapopen>0, mismatch==0 ",
    "competitor row in the underlying allele data)...\n")

allele_files <- list.files(output_dir, pattern = "_allele_tab\\.txt$", full.names = TRUE)
if (length(allele_files) == 0) {
  stop("No _allele_tab.txt files found in output_dir.")
}

target_combos <- changed %>% select(sampleID, PPID)

allele_data_changed <- map_dfr(allele_files, function(f) {
  read_tsv(f, col_types = cols()) %>%
    semi_join(target_combos, by = c("sampleID", "PPID"))
})

# For each changed PPID x sampleID, find the rank1 qcovhsp baseline (same logic as the
# main script) and identify whether a gapopen>0, mismatch==0, qcovhsp>=baseline row
# exists -- this would be the row that incorrectly triggered catB under the OLD logic.
mechanism_check <- allele_data_changed %>%
  group_by(sampleID, PPID) %>%
  mutate(
    rank1_qcovhsp = suppressWarnings(max(qcovhsp[rankAbun == 1], na.rm = TRUE))
  ) %>%
  mutate(rank1_qcovhsp = ifelse(is.infinite(rank1_qcovhsp), NA_real_, rank1_qcovhsp)) %>%
  filter(rankAbun > 1, mismatch == 0, gapopen > 0, qcovhsp >= rank1_qcovhsp) %>%
  ungroup() %>%
  select(sampleID, PPID, rankAbun, absAbun, mismatch, gapopen, pident, length, qstart, qend, qcovhsp, qseqid)

confirmed_mechanism <- changed %>%
  semi_join(mechanism_check, by = c("sampleID", "PPID"))

unconfirmed_mechanism <- changed %>%
  anti_join(mechanism_check, by = c("sampleID", "PPID"))

cat("\nRemoved calls where the gapopen>0 mechanism was DIRECTLY CONFIRMED in the data:",
    nrow(confirmed_mechanism), "of", nrow(changed), "\n")

if (nrow(unconfirmed_mechanism) > 0) {
  warning(paste0(
    nrow(unconfirmed_mechanism), " sampleID x PPID combination(s) were removed from ",
    "sample_catB by the fix, but no gapopen>0/mismatch==0/qualifying-coverage row was ",
    "found to explain the change via the expected mechanism. This means something ELSE ",
    "about the fix (or a data/logic issue) caused these to change -- investigate before ",
    "assuming all changes are explained by the gap-artifact mechanism. See ",
    "catB_gapopen_breakdown_unconfirmed.txt."
  ))
  write_tsv(unconfirmed_mechanism, file.path(output_dir, "catB_gapopen_breakdown_unconfirmed.txt"))
}

# --- Write detailed output ---
write_tsv(mechanism_check, file.path(output_dir, "catB_gapopen_breakdown_detail.txt"))

cat("\n" , strrep("=", 60), "\n", sep = "")
cat("SUMMARY\n")
cat(strrep("=", 60), "\n", sep = "")
cat("PRE-fix sample_catB total:                    ", nrow(pre_catB), "\n")
cat("POST-fix sample_catB total:                   ", nrow(post_catB), "\n")
cat("Removed by fix (total):                       ", nrow(changed), "\n")
cat("  - confirmed gapopen>0 mechanism:            ", nrow(confirmed_mechanism), "\n")
cat("  - UNCONFIRMED (needs investigation):        ", nrow(unconfirmed_mechanism), "\n")
cat("Remained sample_catB post-fix (genuine calls):", nrow(unchanged), "\n")
cat("Newly added post-fix (should be 0):           ", nrow(newly_added), "\n")
cat(strrep("=", 60), "\n", sep = "")

cat("\nOutputs written:\n")
cat("-", file.path(output_dir, "catB_gapopen_breakdown_detail.txt"), "(the specific gapopen>0 rows that drove each removed call)\n")
if (nrow(unconfirmed_mechanism) > 0) {
  cat("-", file.path(output_dir, "catB_gapopen_breakdown_unconfirmed.txt"), "(removed calls NOT explained by the gap mechanism -- investigate)\n")
}
if (nrow(newly_added) > 0) {
  cat("-", file.path(output_dir, "catB_gapopen_breakdown_unexpected_additions.txt"), "(unexpected new catB calls -- investigate)\n")
}
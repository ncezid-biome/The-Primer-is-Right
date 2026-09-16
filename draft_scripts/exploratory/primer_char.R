library(tidyverse)
 
# --- Script Info ---
# --- UPDATE 2026-08-13 ---
# primer_pair_cross_sample_comp.R was updated to produce 7 output files instead of the
# original 5 (5 "consistent_*" files replacing the old catA/catB/missing/varied set, plus
# the pre-existing missing and varied files). This script's category_map is updated below
# to match the new filenames and to add plain-English "behavior" labels for the 2 newly
# split categories (consistent_catTie, consistent_catNoMatch) and the edge-case bucket
# (consistent_catNA).
#
# LABEL CAVEAT: "never most abund" is KEPT as the behavior label for consistent_catB for
# continuity with prior analysis/plots, but its underlying meaning has narrowed. It no
# longer means simply "a 0-mismatch allele existed at rank > 1 in every sample" -- it now
# specifically means "a rank>1, 0-mismatch competitor matched or exceeded rank 1's own
# query coverage (qcovhsp) in every sample," per the coverage-relative fix applied to
# blast_primer_pair_categories.R. If you're comparing this behavior label against older
# results/plots generated before that fix, be aware the underlying PPID membership of
# "never most abund" may have changed (specifically, PPIDs like OG0002647primerGroup5 that
# were previously misclassified as "varied" due to truncated-allele false positives should
# no longer appear there, and should now be under "always most abund" instead).
#
# consistent_catNA is included in category_map (previously "ppids_na.txt" was explicitly
# EXCLUDED via a keep() filter in the old code). This bucket is expected to be empty per
# the guarantees in blast_primer_pair_categories.R, but is included here rather than
# silently dropped so that if it's ever non-empty, allele_data rows for those PPIDs still
# get a "behavior" label instead of silently becoming unmatched/NA in the join below.
#
# --- UPDATE 2026-08-25 (frozen output directory) ---
# input_dir updated to 20260825_output_frozen/blastn, the single canonical directory for
# this pipeline going forward. pool_mapping_dir and oligo_path are UNCHANGED -- both live
# at stable paths that have not moved. A directory sanity check is printed at runtime.
 
# --- Configuration ---
input_dir <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn"
 
cat("=== DIRECTORY SANITY CHECK ===\n")
cat("input_dir: ", input_dir, "\n")
if (!dir.exists(input_dir)) {
  stop("input_dir does not exist: ", input_dir, ". Check the path before proceeding.")
}
cat("Files present: ", length(list.files(input_dir)), "\n")
cat("===============================\n\n")
 
# --- Identify files matching the naming convention ---
allele_files <- list.files(
  path = input_dir,
  pattern = "^.+_allele_tab\\.txt$",
  full.names = TRUE
)
 
# --- Read and combine all matching files ---
allele_data <- allele_files %>%
  set_names(basename(.)) %>%
  map_dfr(
    ~ read_tsv(.x, col_types = cols(), show_col_types = FALSE),
    .id = "source_file"
  ) %>%
  select(-source_file)
 
# --- Build ppid_cats from ppids_*.txt category files ---
# NOTE: ppids_varied.txt now has 3 columns (PPID, numSampleIDs, varied_labels) instead of
# 2. The select(PPID = 1) call below only pulls the first column by position, so this
# still works correctly and silently ignores the extra varied_labels column for purposes
# of this script. If you want per-PPID visibility into WHICH sample_cat labels were mixed
# for a "varied" PPID here in primer_char.R (e.g. to facet plots by mixture type instead
# of just "varied"), that would require a separate join against ppids_varied.txt's
# varied_labels column -- not implemented here since it wasn't requested, flagging as a
# possible future enhancement.
category_map <- c(
  "ppids_consistent_catA.txt"       = "always most abund",
  "ppids_consistent_catB.txt"       = "never most abund",
  "ppids_consistent_catTie.txt"     = "consistent tie",
  "ppids_consistent_catNoMatch.txt" = "consistent no match",
  "ppids_consistent_catNA.txt"      = "consistent unclassified",
  "ppids_missing.txt"               = "missing",
  "ppids_varied.txt"                = "varied"
)
 
ppid_files <- list.files(
  path = input_dir,
  pattern = "^ppids_.*\\.txt$",
  full.names = TRUE
) %>%
  set_names(basename(.))
 
# Warn about any ppids_*.txt files present on disk that this script doesn't know how to
# categorize (e.g. stale files from a prior version of the pipeline that weren't cleaned
# up). These are skipped, not silently merged in with no label.
unmapped_files <- setdiff(names(ppid_files), names(category_map))
if (length(unmapped_files) > 0) {
  warning(paste0(
    "Found ", length(unmapped_files), " ppids_*.txt file(s) in input_dir with no entry ",
    "in category_map (skipped): ", paste(unmapped_files, collapse = ", "),
    ". If these are stale files from a previous pipeline version (e.g. old ",
    "ppids_catA.txt/ppids_catB.txt/ppids_na.txt naming), consider deleting them to avoid ",
    "confusion in future runs."
  ))
}
 
# Warn about any category_map entries that reference a file NOT found on disk (e.g. if
# primer_pair_cross_sample_comp.R hasn't been re-run with the current version yet).
missing_expected_files <- setdiff(names(category_map), names(ppid_files))
if (length(missing_expected_files) > 0) {
  warning(paste0(
    length(missing_expected_files), " expected ppids_*.txt file(s) not found in ",
    "input_dir: ", paste(missing_expected_files, collapse = ", "),
    ". Re-run primer_pair_cross_sample_comp.R (current version) before trusting output ",
    "from this script -- PPIDs belonging to these missing categories will not receive a ",
    "behavior label."
  ))
}
 
ppid_cats <- ppid_files %>%
  imap_dfr(function(path, fname) {
    category <- category_map[[fname]]
    if (is.null(category)) {
      # Already warned about above; skip silently here to avoid duplicate warnings.
      return(tibble(PPID = character(), behavior = character()))
    }
    read_tsv(path, col_types = cols(), show_col_types = FALSE) %>%
      select(PPID = 1) %>%
      mutate(behavior = category)
  })
 
# --- Check for PPIDs appearing in more than one category file ---
duplicate_ppids <- ppid_cats %>%
  count(PPID) %>%
  filter(n > 1) %>%
  pull(PPID)
 
if (length(duplicate_ppids) > 0) {
  warning(paste0(
    length(duplicate_ppids),
    " PPID(s) appear in more than one ppids_*.txt category file: ",
    paste(duplicate_ppids, collapse = ", ")
  ))
}
 
# --- Join behavior onto allele_data ---
allele_data <- allele_data %>%
  left_join(ppid_cats, by = "PPID")
 
# --- Warn on any PPIDs in allele_data with no matching category ---
missing_ppids <- allele_data %>%
  filter(is.na(behavior)) %>%
  distinct(PPID) %>%
  pull(PPID)
 
if (length(missing_ppids) > 0) {
  warning(paste0(
    length(missing_ppids),
    " PPID(s) in allele_data were not found in any ppids_*.txt category file: ",
    paste(missing_ppids, collapse = ", ")
  ))
}
 
# --- Add "pool" column via primer-plate-pool-mapping.txt ---
pool_mapping_dir <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260728_output"
 
pool_mapping <- read_tsv(
  file.path(pool_mapping_dir, "primer-plate-pool-mapping.txt"),
  col_types = cols(),
  show_col_types = FALSE
) %>%
  select(PPID = Assay_name, pool = Pool)
 
# --- Check for PPIDs appearing more than once in the pool mapping file ---
duplicate_pool_ppids <- pool_mapping %>%
  count(PPID) %>%
  filter(n > 1) %>%
  pull(PPID)
 
if (length(duplicate_pool_ppids) > 0) {
  warning(paste0(
    length(duplicate_pool_ppids),
    " PPID(s) appear more than once in primer-plate-pool-mapping.txt: ",
    paste(duplicate_pool_ppids, collapse = ", ")
  ))
}
 
allele_data <- allele_data %>%
  left_join(pool_mapping, by = "PPID")
 
# --- Warn on any PPIDs in allele_data with no matching pool ---
missing_pool_ppids <- allele_data %>%
  filter(is.na(pool)) %>%
  distinct(PPID) %>%
  pull(PPID)
 
if (length(missing_pool_ppids) > 0) {
  warning(paste0(
    length(missing_pool_ppids),
    " PPID(s) in allele_data were not found in primer-plate-pool-mapping.txt: ",
    paste(missing_pool_ppids, collapse = ", ")
  ))
}
 
# --- Add "fseq" and "rseq" columns via Sal_v1.1.oligo ---
oligo_path <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/hmas_oligo/Sal_v1.1.oligo"
 
oligo_mapping <- read_tsv(
  oligo_path,
  col_names = c("col1", "fseq", "rseq", "PPID"),
  col_types = cols(),
  show_col_types = FALSE
) %>%
  select(PPID, fseq, rseq)
 
# --- Check for PPIDs appearing more than once in the oligo file ---
duplicate_oligo_ppids <- oligo_mapping %>%
  count(PPID) %>%
  filter(n > 1) %>%
  pull(PPID)
 
if (length(duplicate_oligo_ppids) > 0) {
  warning(paste0(
    length(duplicate_oligo_ppids),
    " PPID(s) appear more than once in Sal_v1.1.oligo: ",
    paste(duplicate_oligo_ppids, collapse = ", ")
  ))
}
 
allele_data <- allele_data %>%
  left_join(oligo_mapping, by = "PPID")
 
# --- Warn on any PPIDs in allele_data with no matching oligo entry ---
missing_oligo_ppids <- allele_data %>%
  filter(is.na(fseq) | is.na(rseq)) %>%
  distinct(PPID) %>%
  pull(PPID)
 
if (length(missing_oligo_ppids) > 0) {
  warning(paste0(
    length(missing_oligo_ppids),
    " PPID(s) in allele_data were not found in Sal_v1.1.oligo: ",
    paste(missing_oligo_ppids, collapse = ", ")
  ))
}
 
# --- Calculate degeneracy counts for fseq and rseq ---
allele_data <- allele_data %>%
  mutate(
    fseq_degen = str_count(fseq, "(?i)[^ATCG]"),
    rseq_degen = str_count(rseq, "(?i)[^ATCG]"),
    total_degen = fseq_degen + rseq_degen
  )
 
# --- Eyeball relationship between pool and total_degen ---
ppid_pool_degen <- allele_data %>%
  distinct(PPID, pool, total_degen)
 
ggplot(ppid_pool_degen, aes(x = factor(pool), y = total_degen)) +
  geom_boxplot() +
  labs(x = "pool", y = "total_degen", title = "Total degeneracy by pool")
 
# Summary stats per pool for reference
pool_degen_summary <- ppid_pool_degen %>%
  group_by(pool) %>%
  summarise(
    n = n(),
    mean_degen = mean(total_degen, na.rm = TRUE),
    median_degen = median(total_degen, na.rm = TRUE),
    sd_degen = sd(total_degen, na.rm = TRUE)
  )
 
# --- Eyeball relationship between behavior and total_degen ---
ppid_behavior_degen <- allele_data %>%
  distinct(PPID, behavior, total_degen)
 
ggplot(ppid_behavior_degen, aes(x = behavior, y = total_degen)) +
  geom_boxplot() +
  labs(y = "total_degen", title = "Total degeneracy by behavior")
 
# Summary stats per behavior for reference
behavior_degen_summary <- ppid_behavior_degen %>%
  group_by(behavior) %>%
  summarise(
    n = n(),
    mean_degen = mean(total_degen, na.rm = TRUE),
    median_degen = median(total_degen, na.rm = TRUE),
    sd_degen = sd(total_degen, na.rm = TRUE)
  )
 
# --- Quick sanity check ---
glimpse(allele_data)
 
# --- Spot checking exploratory analysis ---
never_most <- filter(allele_data, behavior == "never most abund")
varied <- filter(allele_data, behavior == "varied")
varied <- filter(allele_data, behavior == "varied") %>% arrange(PPID)
OG0002647primerGroup5 <- filter(varied, PPID == "OG0002647primerGroup5")
write_tsv(OG0002647primerGroup5, "OG002647primerGroup5_allele_data.tsv")

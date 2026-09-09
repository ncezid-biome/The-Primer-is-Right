# --- Script Info ---
# Generated on 2026-07-08 by IGY7@cdc.gov using Claude Sonnet 5.
# The goal: summarize output from blast_primer_pair_categories.R resulting in 5
# output files containing PPIDs in different categories and the number of genomes
# out of 14 where the categorization held true.Claude was prompted as follows:
# For the next analysis script, the inputs will be the category_x_PPIDs.txt files
# and a new file called 2472primers_11rc_oligo.txt. The oligo file is a 4 column
# tab-delimited file without headers. The first column always contains the word 
# "primer" and is unimportant. The second and third columns contain the forward 
# and reverse primer sequences for a primer pair, respectively. The fourth column 
# contains the name of the primer pair. We will use only the fourth column from 
# this file to obtain a complete list of all 2472 unique primer pairs (i.e. PPIDs) 
# that may appear in each sampleID.The first outputs I want the script to generate are 
# five files containing two columns in each: PPID and numSampleIDs. Each PPID 
# should be written to only one output file.
#
# --- UPDATE 2026-08-13 (b) ---
# blast_primer_pair_categories.R now splits its per-sample classification into 5
# categories instead of 3: sample_catA, sample_catB, sample_catTie, sample_catNoMatch,
# and sample_catNA (catch-all, expected empty). This script now reads all 5 input files
# and its cross-sample "varied" / "consistent_*" outcome reflects the fuller label set --
# a PPID is only "consistent_catA" if EVERY sample where it appeared was sample_catA,
# and so on for each category; any mix of two or more different sample_cat labels across
# samples is "varied".

# --- Output Description ---
# One output file for each outcome. Each file contains 2 tab-delimited
# columns: PPID and numSampleIDs. For more info, see the script blast_allele_tab.R used
# to generate the input files.

# --- UPDATE 2026-08-25 (frozen output directory) ---
# output_dir updated to 20260825_output_frozen/blastn, the single canonical directory
# for this pipeline going forward. oligo_file is UNCHANGED -- it lives at a stable path
# that has not moved. A directory sanity check is printed at runtime.

# --- Setup ---
library(readr)
library(dplyr)

output_dir <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn"
oligo_file <- file.path("/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/2472primers_11rc_oligo.txt")

cat("=== DIRECTORY SANITY CHECK ===\n")
cat("output_dir: ", output_dir, "\n")
if (!dir.exists(output_dir)) {
  stop("output_dir does not exist: ", output_dir, ". Check the path before proceeding.")
}
sample_cat_preview <- list.files(output_dir, pattern = "^sample_cat.*_PPIDs\\.txt$", full.names = TRUE)
cat("sample_cat*_PPIDs.txt files found: ", length(sample_cat_preview), "\n")
if (length(sample_cat_preview) > 0) {
  print(data.frame(file = basename(sample_cat_preview), mtime = file.info(sample_cat_preview)$mtime))
} else {
  cat("WARNING: no sample_cat*_PPIDs.txt files found -- run blast_primer_pair_categories.R\n")
  cat("  against this directory first.\n")
}
cat("oligo_file: ", oligo_file, " (unchanged path) | exists: ", file.exists(oligo_file), "\n")
cat("===============================\n\n")

# --- Read the oligo reference file (no header) ---
oligo_df <- read_tsv(
  oligo_file,
  col_names = c("tag", "fwd_primer", "rev_primer", "PPID"),
  col_types = cols(.default = col_character())
)

all_ppids <- unique(oligo_df$PPID)
cat("Total unique PPIDs in oligo reference file:", length(all_ppids), "\n")

# --- Read all 5 per-sample category files and tag each with its sample-level category ---
sample_cat_files <- c(
  sample_catA       = "sample_catA_PPIDs.txt",
  sample_catB       = "sample_catB_PPIDs.txt",
  sample_catTie     = "sample_catTie_PPIDs.txt",
  sample_catNoMatch = "sample_catNoMatch_PPIDs.txt",
  sample_catNA      = "sample_catNA_PPIDs.txt"
)

all_classifications <- purrr::imap_dfr(sample_cat_files, function(fname, label) {
  path <- file.path(output_dir, fname)
  if (!file.exists(path)) {
    stop("Expected input file not found: ", path,
         ". Re-run blast_primer_pair_categories.R before this script.")
  }
  read_tsv(path, col_types = cols(.default = col_character())) %>%
    mutate(sample_category = label)
})

cat("Total sampleID x PPID classified rows:", nrow(all_classifications), "\n")

# --- Determine per-PPID consistency across sampleIDs ---
ppid_summary <- all_classifications %>%
  group_by(PPID) %>%
  summarise(
    numSampleIDs = n_distinct(sampleID),
    n_unique_sample_categories = n_distinct(sample_category),
    single_sample_category = first(sample_category),
    # Sorted, comma-separated set of all distinct sample_cat labels seen for this PPID
    # across its samples. For non-"varied" outcomes this will just equal the single
    # label (e.g. "sample_catA"); for "varied" outcomes this shows exactly which labels
    # were mixed (e.g. "sample_catA,sample_catTie"), so you don't have to go back to
    # all_classifications to see what combination triggered "varied" for a given PPID.
    varied_labels = paste(sort(unique(sample_category)), collapse = ","),
    .groups = "drop"
  ) %>%
  mutate(
    cross_sample_outcome = case_when(
      n_unique_sample_categories > 1 ~ "varied",
      single_sample_category == "sample_catA"       ~ "consistent_catA",
      single_sample_category == "sample_catB"       ~ "consistent_catB",
      single_sample_category == "sample_catTie"     ~ "consistent_catTie",
      single_sample_category == "sample_catNoMatch" ~ "consistent_catNoMatch",
      single_sample_category == "sample_catNA"      ~ "consistent_catNA",
      TRUE ~ NA_character_
    )
  )

# --- Identify PPIDs from the oligo file with zero appearances in any category file ---
ppids_present <- unique(all_classifications$PPID)
ppids_missing <- setdiff(all_ppids, ppids_present)

cat("PPIDs with at least one classification:", length(ppids_present), "\n")
cat("PPIDs missing entirely from category files:", length(ppids_missing), "\n")

# --- Build the output tables ---
# Note: consistent_* outputs keep the original 2-column format (PPID, numSampleIDs)
# since varied_labels is redundant there (it will just equal the single consistent
# label). The varied output additionally includes varied_labels so you can see at a
# glance which sample_cat combination is driving each "varied" PPID without cross-
# referencing all_classifications.
ppids_consistent_catA       <- ppid_summary %>% filter(cross_sample_outcome == "consistent_catA")       %>% select(PPID, numSampleIDs)
ppids_consistent_catB       <- ppid_summary %>% filter(cross_sample_outcome == "consistent_catB")       %>% select(PPID, numSampleIDs)
ppids_consistent_catTie     <- ppid_summary %>% filter(cross_sample_outcome == "consistent_catTie")     %>% select(PPID, numSampleIDs)
ppids_consistent_catNoMatch <- ppid_summary %>% filter(cross_sample_outcome == "consistent_catNoMatch") %>% select(PPID, numSampleIDs)
ppids_consistent_catNA      <- ppid_summary %>% filter(cross_sample_outcome == "consistent_catNA")      %>% select(PPID, numSampleIDs)
ppids_varied                <- ppid_summary %>% filter(cross_sample_outcome == "varied")                %>% select(PPID, numSampleIDs, varied_labels)
ppids_missing_df            <- tibble(PPID = ppids_missing)

cat("\nBreakdown:\n")
cat("- consistent_catA:", nrow(ppids_consistent_catA), "\n")
cat("- consistent_catB:", nrow(ppids_consistent_catB), "\n")
cat("- consistent_catTie:", nrow(ppids_consistent_catTie), "\n")
cat("- consistent_catNoMatch:", nrow(ppids_consistent_catNoMatch), "\n")
cat("- consistent_catNA:", nrow(ppids_consistent_catNA), "\n")
cat("- varied across samples:", nrow(ppids_varied), "\n")
cat("- missing from all category files:", nrow(ppids_missing_df), "\n")

if (nrow(ppids_varied) > 0) {
  cat("\nBreakdown of 'varied' PPIDs by which sample_cat labels were mixed:\n")
  varied_label_counts <- ppids_varied %>%
    count(varied_labels, sort = TRUE, name = "n_ppids")
  print(varied_label_counts, n = Inf)
}

total_check <- sum(
  nrow(ppids_consistent_catA), nrow(ppids_consistent_catB), nrow(ppids_consistent_catTie),
  nrow(ppids_consistent_catNoMatch), nrow(ppids_consistent_catNA),
  nrow(ppids_varied), nrow(ppids_missing_df)
)
cat("Sum of all outputs:", total_check, "| Total PPIDs in oligo file:", length(all_ppids), "\n")
if (total_check == length(all_ppids)) {
  cat("Sanity confirmed: every PPID accounted for exactly once.\n")
} else {
  cat("Sanity FAILED: totals do not match. Investigate before proceeding.\n")
}

# --- Write output files ---
write_tsv(ppids_consistent_catA, file.path(output_dir, "ppids_consistent_catA.txt"))
write_tsv(ppids_consistent_catB, file.path(output_dir, "ppids_consistent_catB.txt"))
write_tsv(ppids_consistent_catTie, file.path(output_dir, "ppids_consistent_catTie.txt"))
write_tsv(ppids_consistent_catNoMatch, file.path(output_dir, "ppids_consistent_catNoMatch.txt"))
write_tsv(ppids_consistent_catNA, file.path(output_dir, "ppids_consistent_catNA.txt"))
write_tsv(ppids_varied, file.path(output_dir, "ppids_varied.txt"))
write_tsv(ppids_missing_df, file.path(output_dir, "ppids_missing.txt"))

cat("\nOutput files written to:", output_dir, "\n")
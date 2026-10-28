#!/usr/bin/env Rscript
# --- Script Info ---
# Cross-sample rollup (gather step). Adapted from primer_pair_cross_sample_comp.R:
#   - Reads a DIRECTORY of per-sample long-format category files (<id>_sample_cat.txt,
#     columns sampleID,PPID,sample_category) via --input_dir, instead of the old 5 split
#     sample_cat*_PPIDs.txt files. This matches the single-sample PRIMER_CATEGORIES output.
#   - --oligo and --output_dir are explicit arguments (no hardcoded frozen path).
#   - Cross-sample consistency logic (consistent_* / varied / missing + varied_labels)
#     is UNCHANGED.

suppressPackageStartupMessages({
  library(optparse); library(readr); library(dplyr); library(purrr)
})

option_list <- list(
  make_option(c("-d","--input_dir"),  type="character", default=NULL, help="Directory of per-sample *_sample_cat.txt files (required)", metavar="DIR"),
  make_option(c("-g","--oligo"),      type="character", default=NULL, help="2472primers oligo reference (4-col, no header; col4=PPID) (required)", metavar="FILE"),
  make_option(c("-o","--output_dir"), type="character", default=".",  help="Directory for ppids_*.txt outputs [default: .]", metavar="DIR")
)
opt <- parse_args(OptionParser(option_list=option_list,
       description="Roll up per-sample categories into cross-sample consistent/varied/missing."))
if (is.null(opt$input_dir) || is.null(opt$oligo)) stop("--input_dir and --oligo are required.", call.=FALSE)

cat("=== DIRECTORY SANITY CHECK ===\n")
cat("input_dir:", opt$input_dir, "| oligo:", opt$oligo, "| output_dir:", opt$output_dir, "\n")
if (!dir.exists(opt$input_dir)) stop("input_dir does not exist: ", opt$input_dir)
if (!file.exists(opt$oligo))    stop("oligo file does not exist: ", opt$oligo)
if (!dir.exists(opt$output_dir)) dir.create(opt$output_dir, recursive=TRUE)
cat("==============================\n\n")

# --- Oligo reference: full universe of PPIDs (col4) ---
oligo_df <- read_tsv(opt$oligo, col_names=c("tag","fwd_primer","rev_primer","PPID"),
                     col_types=cols(.default=col_character()))
all_ppids <- unique(oligo_df$PPID)
cat("Total unique PPIDs in oligo reference:", length(all_ppids), "\n")

# --- Read all per-sample category files ---
cat_files <- list.files(opt$input_dir, pattern="_sample_cat\\.txt$", full.names=TRUE)
if (length(cat_files) == 0) stop("No *_sample_cat.txt files found in ", opt$input_dir)
cat("Per-sample category files found:", length(cat_files), "\n")

all_classifications <- map_dfr(cat_files, read_tsv, col_types=cols(.default=col_character()))
# Expect columns: sampleID, PPID, sample_category
req <- c("sampleID","PPID","sample_category")
if (!all(req %in% names(all_classifications)))
  stop("Category files must contain columns: ", paste(req, collapse=", "))
cat("Total sampleID x PPID rows:", nrow(all_classifications), "\n")

# --- Per-PPID cross-sample consistency (logic unchanged from original) ---
ppid_summary <- all_classifications %>%
  group_by(PPID) %>%
  summarise(
    numSampleIDs = n_distinct(sampleID),
    n_unique_sample_categories = n_distinct(sample_category),
    single_sample_category = first(sample_category),
    varied_labels = paste(sort(unique(sample_category)), collapse=","),
    .groups="drop"
  ) %>%
  mutate(cross_sample_outcome = case_when(
    n_unique_sample_categories > 1                 ~ "varied",
    single_sample_category == "sample_catA"        ~ "consistent_catA",
    single_sample_category == "sample_catB"        ~ "consistent_catB",
    single_sample_category == "sample_catTie"      ~ "consistent_catTie",
    single_sample_category == "sample_catNoMatch"  ~ "consistent_catNoMatch",
    single_sample_category == "sample_catNA"       ~ "consistent_catNA",
    TRUE ~ NA_character_
  ))

ppids_present <- unique(all_classifications$PPID)
ppids_missing <- setdiff(all_ppids, ppids_present)
cat("PPIDs classified:", length(ppids_present), "| missing entirely:", length(ppids_missing), "\n")

w <- function(df, name) write_tsv(df, file.path(opt$output_dir, name))
sel <- function(oc) ppid_summary %>% filter(cross_sample_outcome==oc) %>% select(PPID, numSampleIDs)

w(sel("consistent_catA"),       "ppids_consistent_catA.txt")
w(sel("consistent_catB"),       "ppids_consistent_catB.txt")
w(sel("consistent_catTie"),     "ppids_consistent_catTie.txt")
w(sel("consistent_catNoMatch"), "ppids_consistent_catNoMatch.txt")
w(sel("consistent_catNA"),      "ppids_consistent_catNA.txt")
w(ppid_summary %>% filter(cross_sample_outcome=="varied") %>% select(PPID, numSampleIDs, varied_labels), "ppids_varied.txt")
w(tibble(PPID=ppids_missing), "ppids_missing.txt")

# --- Sanity: every PPID accounted for exactly once ---
total <- sum(
  nrow(sel("consistent_catA")), nrow(sel("consistent_catB")), nrow(sel("consistent_catTie")),
  nrow(sel("consistent_catNoMatch")), nrow(sel("consistent_catNA")),
  nrow(ppid_summary %>% filter(cross_sample_outcome=="varied")), length(ppids_missing)
)
cat("Sum of outputs:", total, "| Total PPIDs:", length(all_ppids), "\n")
if (total == length(all_ppids)) cat("Sanity confirmed.\n") else cat("Sanity FAILED -- investigate.\n")
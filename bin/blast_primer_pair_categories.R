#!/usr/bin/env Rscript
# --- Script Info ---
# SINGLE-SAMPLE rewrite of blast_primer_pair_categories.R.
#
# CHANGES vs the batch original:
#   - Reads ONE sample's *_allele_tab.txt (--input) instead of globbing a directory.
#   - Writes ONE long-format table (--output): columns sampleID, PPID, sample_category
#     (values sample_catA/B/Tie/NoMatch/NA). The downstream cross-sample script consumes
#     these long files instead of the old 5 split files -- see that script's --input_dir.
#   - PRESERVED: the exact classification rule (incl. the qcovhsp coverage-floor fix and
#     the gapopen==0 fix), the logic-fingerprint provenance hash, AND the independent
#     dplyr-vs-baseR cross-check that HALTS on any disagreement. All now scoped to the
#     single input sample.
#   - The whole-run DATA fingerprint is reduced to a single-file hash (Nextflow handles
#     cross-run/whole-dataset provenance via task input hashing + -with-trace/-report).

suppressPackageStartupMessages({
  library(optparse); library(readr); library(dplyr); library(purrr); library(digest)
})

option_list <- list(
  make_option(c("-i","--input"),      type="character", default=NULL, help="One sample's _allele_tab.txt (required)", metavar="FILE"),
  make_option(c("-o","--output"),     type="character", default=NULL, help="Output long-format category table (required)", metavar="FILE"),
  make_option(c("-s","--sample_id"),  type="character", default=NULL, help="sampleID [default: from input filename]", metavar="STRING"),
  make_option(c("-p","--provenance"), type="character", default=NULL, help="Provenance log path [default: <output>.provenance.txt]", metavar="FILE")
)
opt <- parse_args(OptionParser(option_list=option_list,
       description="Classify a single sample's alleles into sample_cat categories."))
if (is.null(opt$input) || is.null(opt$output)) stop("Both --input and --output are required.", call.=FALSE)

sample_id <- if (!is.null(opt$sample_id)) opt$sample_id else sub("_allele_tab\\.txt$","",basename(opt$input))
prov_path <- if (!is.null(opt$provenance)) opt$provenance else paste0(opt$output, ".provenance.txt")

SCRIPT_VERSION <- "blast_primer_pair_categories.R single-sample v1 (derived from batch v3, provenance+crosscheck preserved)"

# --- INPUT SANITY CHECK ---
cat("=== INPUT FILE SANITY CHECK ===\n")
cat("Input:", opt$input, "| sampleID:", sample_id, "\n")
if (!file.exists(opt$input)) stop("input does not exist: ", opt$input)
cat("===============================\n\n")

# =============================================================================
# --- PROVENANCE: logic fingerprint (unchanged rule text) + single-file data hash ---
# =============================================================================
# NOTE: this fingerprint text MUST stay byte-identical to the batch version's rule so
# the logic hash is comparable across the batch and single-sample implementations. If
# you change the rule, expect (and want) the hash to change.
classification_rule_fingerprint_text <- "
any_nonrank1_mismatch_zero = any(rankAbun > 1 & mismatch == 0 & gapopen == 0 & qcovhsp >= rank1_qcovhsp)
sample_category = case_when(
  any_nonrank1_mismatch_zero              ~ 'sample_catB',
  n_rank1 == 1 & single_rank1_mismatch_zero ~ 'sample_catA',
  n_rank1 > 1  & rank1_tie_mismatch_zero    ~ 'sample_catTie',
  !any_mismatch_zero_anywhere              ~ 'sample_catNoMatch',
  TRUE ~ NA_character_
)
"
fingerprint_hash    <- digest::digest(classification_rule_fingerprint_text, algo="sha256")
data_fingerprint    <- digest::digest(paste(basename(opt$input), file.size(opt$input)), algo="sha256")

provenance_lines <- c(
  paste0("Run timestamp: ", Sys.time()),
  paste0("Script version: ", SCRIPT_VERSION),
  paste0("sampleID: ", sample_id),
  paste0("Input file: ", opt$input),
  paste0("Classification rule fingerprint (SHA256): ", fingerprint_hash),
  paste0("Input DATA fingerprint (SHA256, filename+size): ", data_fingerprint),
  "--- Exact classification rule text ---",
  classification_rule_fingerprint_text
)
cat(paste(provenance_lines, collapse="\n"), "\n\n")
writeLines(provenance_lines, prov_path)

# =============================================================================
# --- Read this sample's allele table ---
# =============================================================================
combined_df <- read_tsv(opt$input, show_col_types=FALSE)

if (!"qcovhsp" %in% names(combined_df))
  stop("Column 'qcovhsp' not found. Re-run blast_batch/BLAST (qcovhsp in -outfmt) and ALLELE_TAB.")

# Defensive: mismatch must be integer-valued.
non_int <- combined_df %>% filter(abs(mismatch - round(mismatch)) > 1e-9)
if (nrow(non_int) > 0)
  warning(nrow(non_int), " non-integer mismatch value(s) -- inspect upstream data: ",
          paste(head(non_int$qseqid,5), collapse=", "))

# =============================================================================
# --- Method 1: main classification (dplyr) ---
# =============================================================================
classification <- combined_df %>%
  group_by(sampleID, PPID) %>%
  mutate(rank1_qcovhsp = suppressWarnings(max(qcovhsp[rankAbun==1], na.rm=TRUE))) %>%
  mutate(rank1_qcovhsp = ifelse(is.infinite(rank1_qcovhsp), NA_real_, rank1_qcovhsp)) %>%
  summarise(
    n_rank1 = sum(rankAbun==1),
    rank1_tie_mismatch_zero    = any(rankAbun==1 & mismatch==0 & n_rank1>1),
    single_rank1_mismatch_zero = any(rankAbun==1 & mismatch==0 & n_rank1==1),
    any_mismatch_zero_anywhere = any(mismatch==0),
    any_nonrank1_mismatch_zero = any(rankAbun>1 & mismatch==0 & gapopen==0 & qcovhsp>=rank1_qcovhsp),
    .groups="drop"
  ) %>%
  mutate(sample_category = case_when(
    any_nonrank1_mismatch_zero                ~ "sample_catB",
    n_rank1==1 & single_rank1_mismatch_zero   ~ "sample_catA",
    n_rank1>1  & rank1_tie_mismatch_zero      ~ "sample_catTie",
    !any_mismatch_zero_anywhere               ~ "sample_catNoMatch",
    TRUE ~ NA_character_
  ))

# =============================================================================
# --- Method 2: INDEPENDENT base-R cross-check (halts on disagreement) ---
# =============================================================================
cat("Running independent base-R cross-check...\n")
groups <- split(combined_df, list(combined_df$sampleID, combined_df$PPID), drop=TRUE)
cc_res <- vector("character", length(groups)); cc_keys <- names(groups)
for (i in seq_along(groups)) {
  g <- groups[[i]]
  r1 <- g[g$rankAbun==1,,drop=FALSE]; n1 <- nrow(r1)
  r1q <- if (n1>0) max(r1$qcovhsp, na.rm=TRUE) else NA_real_
  if (is.infinite(r1q)) r1q <- NA_real_
  nr1 <- g[g$rankAbun>1,,drop=FALSE]; qual <- FALSE
  if (nrow(nr1)>0 && !is.na(r1q)) for (j in seq_len(nrow(nr1))) {
    if (!is.na(nr1$mismatch[j]) && nr1$mismatch[j]==0 &&
        !is.na(nr1$gapopen[j])  && nr1$gapopen[j]==0 &&
        !is.na(nr1$qcovhsp[j])  && nr1$qcovhsp[j]>=r1q) { qual <- TRUE; break }
  }
  s1 <- (n1==1) && any(r1$mismatch==0)
  t1 <- (n1>1)  && any(r1$mismatch==0)
  az <- any(g$mismatch==0)
  cr <- if (qual) "sample_catB" else if (n1==1 && s1) "sample_catA" else
        if (n1>1 && t1) "sample_catTie" else if (!az) "sample_catNoMatch" else NA_character_
  cc_res[i] <- ifelse(is.na(cr), "sample_catNA", cr)
}
crosscheck_df <- tibble(group_key=cc_keys, sample_category_crosscheck=cc_res) %>%
  mutate(sampleID=sub("\\..*$","",group_key), PPID=sub("^[^.]*\\.","",group_key)) %>%
  select(sampleID, PPID, sample_category_crosscheck)

cmp <- classification %>%
  mutate(sample_category_main = ifelse(is.na(sample_category),"sample_catNA",sample_category)) %>%
  select(sampleID, PPID, sample_category_main) %>%
  inner_join(crosscheck_df, by=c("sampleID","PPID"))

if (nrow(cmp) != nrow(classification))
  stop("Cross-check join row-count mismatch (", nrow(cmp), " vs ", nrow(classification), ").")
bad <- cmp %>% filter(sample_category_main != sample_category_crosscheck)
if (nrow(bad) > 0) {
  print(bad, n=min(50,nrow(bad)))
  stop("CROSS-CHECK FAILED: ", nrow(bad), " disagreeing row(s). Do NOT trust output.")
}
cat("*** CROSS-CHECK PASSED:", nrow(cmp), "classifications agree. ***\n\n")

# =============================================================================
# --- Write long-format output: sampleID, PPID, sample_category ---
# =============================================================================
out <- classification %>%
  mutate(sample_category = ifelse(is.na(sample_category), "sample_catNA", sample_category)) %>%
  select(sampleID, PPID, sample_category)

# Warn (don't halt) if this sample produced any catNA -- matches original guarantee that
# this bucket should be empty.
n_na <- sum(out$sample_category == "sample_catNA")
if (n_na > 0) warning(n_na, " sample_catNA row(s) for ", sample_id, " -- investigate (bucket should be empty).")

write_tsv(out, opt$output)
cat("Wrote", nrow(out), "PPID classifications for", sample_id, "->", opt$output, "\n")
cat("Category counts:\n"); print(table(out$sample_category))
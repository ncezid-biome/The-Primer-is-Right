#!/usr/bin/env Rscript
# --- Script Info ---
# Originally generated 2026-07-07 by IGY7@cdc.gov using Claude Sonnet 5.
# Claude was given explicit instructions on each column manipulation performed, and each
# manipulation was tested on a subset of the data prior to the final run.
# Input: a SINGLE sample's raw blastn output file, obtained by blasting that sample's
# HMAS lab data against a high-quality ONT assembly of the same isolate. See
# blast_batch.py for how the raw blastn output is generated.
#
# --- UPDATE 2026-08-13 ---
# blast_batch.py adds qcovhsp (query coverage per HSP) to the blastn -outfmt string.
# This column is added below (col_names + col_types) so it is carried through into the
# _allele_tab.txt output. qcovhsp is used downstream by blast_primer_pair_categories.R
# to distinguish genuine competing alleles from truncated/partial-alignment artifacts
# that also happen to have 0 mismatches.
#
# --- UPDATE 2026-09-22 (single-sample refactor) ---
# Rewritten to process ONE sample per invocation, with explicit --input/--output
# arguments, instead of looping over every *.txt file in a hardcoded directory. This
# makes the script suitable for per-sample parallelization (e.g. one job/task per
# sample in an array job or Nextflow process) rather than requiring a single serial
# batch run over a whole directory.
#
# Batch orchestration (looping over all samples, calling this script once per sample)
# is now expected to live OUTSIDE this script -- e.g. a shell loop, an array job
# scheduler, or a workflow manager such as Nextflow. This script no longer contains any
# directory-listing or multi-sample looping logic.
#
# All core per-sample transformation logic (column spec, PPID/absAbun extraction,
# numUniqAlleles/totAbunAllAlleles/rankAbun/propAbun calculations, and the NA sanity
# check) is UNCHANGED from the prior batch version -- that logic already operated
# per-file (i.e. per-sample) via the for-loop body, so no computational behavior
# differs here, only how the input file and sampleID are supplied.

# --- Output Description ---
# | Column | Description |
# | sampleID | Sample identifier -- derived from input filename by default, or supplied explicitly via --sample_id |
# | PPID | Primer/group ID extracted from qseqid |
# | rankAbun | Dense rank of absAbun within each PPID (1 = highest abundance) |
# | propAbun | absAbun / totAbunAllAlleles, rounded to 3 decimals |
# | absAbun | Abundance value extracted from size= in qseqid |
# | numUniqAlleles | Count of rows (alleles) sharing the same PPID |
# | totAbunAllAlleles | Sum of absAbun across all rows sharing the same PPID |
# | qseqid | Query Sequence ID (HMAS lab sequence ID with embedded metadata) |
# | sseqid | Subject (Target) Sequence ID (ONT assembly contig ID) |
# | pident | Percentage of identical matches |
# | length | Alignment length |
# | mismatch | Number of mismatches |
# | gapopen | Number of gap openings |
# | qstart | Start of alignment in query sequence |
# | qend | End of alignment in query sequence |
# | sstart | Start of alignment in subject sequence |
# | send | End of alignment in subject sequence |
# | evalue | Expected value (E-value) of the match |
# | bitscore | Bit score of the alignment |
# | qcovhsp | Percent of query sequence covered by this alignment (HSP) |

# --- Setup ---
suppressPackageStartupMessages({
  library(optparse)
  library(readr)
  library(dplyr)
  library(stringr)
})

# =============================================================================
# --- Argument parsing ---
# =============================================================================
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = NULL,
              help = "Path to a single sample's raw blastn output file (required). \
                      Expected columns (no header): qseqid sseqid pident length \
                      mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp",
              metavar = "FILE"),
  make_option(c("-o", "--output"), type = "character", default = NULL,
              help = "Path to write this sample's formatted allele table (required). \
                      Suggested convention: <sampleID>_allele_tab.txt",
              metavar = "FILE"),
  make_option(c("-s", "--sample_id"), type = "character", default = NULL,
              help = "Sample identifier to record in the sampleID column. \
                      [default: input filename with .txt stripped]",
              metavar = "STRING")
)

opt_parser <- OptionParser(
  option_list = option_list,
  description = "Convert a single sample's raw blastn output into a formatted allele table."
)
opt <- parse_args(opt_parser)

if (is.null(opt$input) || is.null(opt$output)) {
  print_help(opt_parser)
  stop("Both --input and --output are required.", call. = FALSE)
}

input_path  <- opt$input
output_path <- opt$output

# Default sampleID: input filename with .txt suffix stripped (matches original
# batch-version behavior, where sampleID was derived from each looped filename).
sample_id <- if (!is.null(opt$sample_id)) {
  opt$sample_id
} else {
  sub("\\.txt$", "", basename(input_path))
}

col_names <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
               "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qcovhsp")

# =============================================================================
# --- INPUT FILE SANITY CHECK ---
# =============================================================================
# Single-file analogue of the original directory sanity check: print exactly what's
# being read and confirm it exists/looks reasonable, up front, so a wrong/stale path is
# visible in the first few lines of console output rather than discovered later.
cat("=== INPUT FILE SANITY CHECK ===\n")
cat("Input file: ", input_path, "\n")
if (!file.exists(input_path)) {
  stop("input file does not exist: ", input_path, ". Check the path before proceeding.")
}
finfo <- file.info(input_path)
cat("File size (bytes): ", finfo$size, "\n")
cat("Modification time: ", format(finfo$mtime), "\n")
cat("Derived/assigned sampleID: ", sample_id, "\n")
cat("Output will be written to: ", output_path, "\n")
cat("================================\n\n")

if (finfo$size == 0) {
  stop("input file is empty (0 bytes): ", input_path, ". Check the upstream blastn run.")
}

# =============================================================================
# --- Read and process this sample's blastn output ---
# =============================================================================
df <- read_tsv(
  input_path,
  col_names = col_names,
  col_types = cols(
    qseqid   = col_character(),
    sseqid   = col_character(),
    pident   = col_double(),
    length   = col_double(),
    mismatch = col_double(),
    gapopen  = col_double(),
    qstart   = col_double(),
    qend     = col_double(),
    sstart   = col_double(),
    send     = col_double(),
    evalue   = col_double(),
    bitscore = col_double(),
    qcovhsp  = col_double()
  ),
  show_col_types = FALSE
) %>%
  mutate(sampleID = sample_id) %>%
  mutate(
    PPID = str_extract(qseqid, "(?<==)[^=]+(?==)"),
    absAbun = as.numeric(str_extract(qseqid, "(?<=size=)\\d+"))
  ) %>%
  relocate(sampleID, .before = everything()) %>%
  relocate(PPID, absAbun, .after = sampleID) %>%
  group_by(PPID) %>%
  mutate(
    numUniqAlleles = n(),
    totAbunAllAlleles = sum(absAbun, na.rm = TRUE),
    rankAbun = dense_rank(desc(absAbun))
  ) %>%
  ungroup() %>%
  mutate(propAbun = round(absAbun / totAbunAllAlleles, 3)) %>%
  relocate(rankAbun, .before = absAbun) %>%
  relocate(propAbun, .after = rankAbun) %>%
  relocate(numUniqAlleles, totAbunAllAlleles, .after = absAbun)

if (nrow(df) == 0) {
  stop("No rows parsed from input file: ", input_path,
       ". Check that the file is valid tab-delimited blastn -outfmt 6 output.")
}

# --- Non-blocking NA check — warn and continue rather than stop ---
n_na_ppid <- sum(is.na(df$PPID))
n_na_abun <- sum(is.na(df$absAbun))

if (n_na_ppid > 0 || n_na_abun > 0) {
  warning(paste0(
    "Sample '", sample_id, "' (", basename(input_path), ") has ", n_na_ppid,
    " NA PPID value(s) and ", n_na_abun, " NA absAbun value(s). ",
    "Output written anyway -- inspect this file."
  ))
}

# =============================================================================
# --- Write output ---
# =============================================================================
write_tsv(df, output_path)

cat(basename(input_path), "->", output_path, "|", nrow(df), "rows written\n")

if (n_na_ppid == 0 && n_na_abun == 0) {
  cat("No NA issues detected in PPID or absAbun for this sample.\n")
} else {
  cat("*** NA issues detected -- see warning above. ***\n")
}

cat("\nDone.\n")

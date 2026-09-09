# --- Script Info ---
# Generated on 2026-07-07 by IGY7@cdc.gov using Claude Sonnet 5.
# Claude was given explicit instructions on each column manipulation performed, and each manipulation
# was tested on a subset of the data prior to the final run.
# Input files were blastn outputs obtained by blasting HMAS lab data from 14 isolates against high
# quality ONT assemblies of the same isolate. See script blast_batch.py for details.
#
# --- UPDATE 2026-08-13 ---
# blast_batch.py now adds qcovhsp (query coverage per HSP) to the blastn -outfmt string.
# This column is added below (col_names + col_types) so it is carried through into the
# _allele_tab.txt output files. qcovhsp is used downstream by
# blast_primer_pair_categories.R to distinguish genuine competing alleles from
# truncated/partial-alignment artifacts that also happen to have 0 mismatches.

# --- Output Description ---
# | Column | Description |
# | sampleID | Derived from input filename (.txt stripped) |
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

# --- UPDATE 2026-08-25 ---
# output_dir updated to point at the new FROZEN output directory
# (20260825_output_frozen/blastn), established after a stale-path mismatch was
# discovered between blast_primer_pair_categories.R (reading 20260701_output) and the
# actual data being manually reviewed (20260813). This directory is intended to be used
# EXCLUSIVELY going forward -- see directory-listing sanity check below, printed at
# runtime so a wrong/stale path is caught immediately rather than discovered after a
# full run completes.

# --- Setup ---
library(readr)
library(dplyr)
library(stringr)

# Ingest blast result input files
input_dir <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn"
col_names <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qcovhsp")

# --- DIRECTORY SANITY CHECK ---
# Print exactly what directory is being read and what's in it, up front, so a stale or
# incorrect input_dir is visible in the first few lines of console output rather than
# discovered only after inspecting output files later.
cat("=== INPUT DIRECTORY SANITY CHECK ===\n")
cat("Reading raw blast output files from: ", input_dir, "\n")
if (!dir.exists(input_dir)) {
  stop("input_dir does not exist: ", input_dir, ". Check the path before proceeding.")
}
all_files_in_dir <- list.files(input_dir, full.names = FALSE)
cat("Total files found in input_dir: ", length(all_files_in_dir), "\n")
# Print file modification times for a handful of files, so a stale directory (old
# files sitting untouched) is visually distinguishable from a freshly-generated one.
sample_files_for_check <- head(list.files(input_dir, full.names = TRUE), 5)
if (length(sample_files_for_check) > 0) {
  file_info <- file.info(sample_files_for_check)
  cat("Modification times of first 5 files in input_dir (confirm these are recent/expected):\n")
  print(data.frame(file = basename(sample_files_for_check), mtime = file_info$mtime))
}
cat("=====================================\n\n")

# Get all input files — file names only, no path
input_files <- list.files(input_dir, pattern = "\\.txt$", full.names = FALSE)

# --- Sanity check before processing ---
cat("Found", length(input_files), "files to process:\n")
print(input_files)

if (length(input_files) == 0) {
  stop("No matching files found in input_dir. Check the path and pattern.")
}

# Track any files with NA issues for a final summary
na_warning_log <- list()

# --- Process each file in sequence ---
for (f in input_files) {
  
  full_path <- file.path(input_dir, f)
  sample_id <- sub("\\.txt$", "", f)
  
  df <- read_tsv(
    full_path,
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
  
  # Non-blocking NA check — warn and continue rather than stop
  n_na_ppid <- sum(is.na(df$PPID))
  n_na_abun <- sum(is.na(df$absAbun))
  
  if (n_na_ppid > 0 || n_na_abun > 0) {
    msg <- paste0(
      "WARNING: ", f, " has ", n_na_ppid, " NA PPID value(s) and ",
      n_na_abun, " NA absAbun value(s). Output written anyway — inspect this file."
    )
    warning(msg)
    na_warning_log[[f]] <- msg
  }
  
  # Build output filename: sampleID_allele_tab.txt
  out_name <- paste0(sample_id, "_allele_tab.txt")
  out_path <- file.path(input_dir, out_name)
  
  # Write out result
  write_tsv(df, out_path)
  
  # Lightweight logging
  cat(f, "->", out_name, "|", nrow(df), "rows written\n")
  
  # Clean up before next iteration
  rm(df)
  gc()
}

# --- Final summary ---
cat("\nProcessing complete.", length(input_files), "files processed.\n")

if (length(na_warning_log) > 0) {
  cat("\n*** Files with NA warnings — review these ***\n")
  for (msg in na_warning_log) cat("-", msg, "\n")
} else {
  cat("No NA issues detected in PPID or absAbun across any file.\n")
}
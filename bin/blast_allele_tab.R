#!/usr/bin/env Rscript
# --- Script Info ---
# Single-sample allele-table formatter. See pipeline README for lineage.
# Reads ONE sample's raw blastn output (outfmt 6 incl. qcovhsp) and writes a formatted
# allele table. Core transform logic UNCHANGED from the original batch script; only I/O
# is now argument-driven. (This is the same rewrite delivered earlier, included here so
# bin/ is self-contained for Nextflow, which auto-adds bin/ to PATH inside each task.)

suppressPackageStartupMessages({
  library(optparse); library(readr); library(dplyr); library(stringr)
})

option_list <- list(
  make_option(c("-i","--input"),     type="character", default=NULL, help="Raw blastn output for one sample (required)", metavar="FILE"),
  make_option(c("-o","--output"),    type="character", default=NULL, help="Output allele table path (required)",        metavar="FILE"),
  make_option(c("-s","--sample_id"), type="character", default=NULL, help="sampleID [default: input filename minus .txt]", metavar="STRING")
)
opt <- parse_args(OptionParser(option_list=option_list,
       description="Format a single sample's blastn output into an allele table."))
if (is.null(opt$input) || is.null(opt$output)) stop("Both --input and --output are required.", call.=FALSE)

sample_id <- if (!is.null(opt$sample_id)) opt$sample_id else sub("\\.txt$","",basename(opt$input))
col_names <- c("qseqid","sseqid","pident","length","mismatch","gapopen","qstart","qend","sstart","send","evalue","bitscore","qcovhsp")

cat("=== INPUT FILE SANITY CHECK ===\n")
cat("Input:", opt$input, "| sampleID:", sample_id, "| Output:", opt$output, "\n")
if (!file.exists(opt$input)) stop("input file does not exist: ", opt$input)
if (file.info(opt$input)$size == 0) stop("input file is empty: ", opt$input)
cat("===============================\n\n")

df <- read_tsv(opt$input, col_names=col_names,
    col_types=cols(qseqid=col_character(), sseqid=col_character(), pident=col_double(),
      length=col_double(), mismatch=col_double(), gapopen=col_double(), qstart=col_double(),
      qend=col_double(), sstart=col_double(), send=col_double(), evalue=col_double(),
      bitscore=col_double(), qcovhsp=col_double()), show_col_types=FALSE) %>%
  mutate(sampleID = sample_id) %>%
  mutate(PPID = str_extract(qseqid, "(?<==)[^=]+(?==)"),
         absAbun = as.numeric(str_extract(qseqid, "(?<=size=)\\d+"))) %>%
  relocate(sampleID, .before=everything()) %>%
  relocate(PPID, absAbun, .after=sampleID) %>%
  group_by(PPID) %>%
  mutate(numUniqAlleles=n(), totAbunAllAlleles=sum(absAbun,na.rm=TRUE),
         rankAbun=dense_rank(desc(absAbun))) %>%
  ungroup() %>%
  mutate(propAbun=round(absAbun/totAbunAllAlleles,3)) %>%
  relocate(rankAbun, .before=absAbun) %>%
  relocate(propAbun, .after=rankAbun) %>%
  relocate(numUniqAlleles, totAbunAllAlleles, .after=absAbun)

if (nrow(df)==0) stop("No rows parsed from: ", opt$input)

n_na_ppid <- sum(is.na(df$PPID)); n_na_abun <- sum(is.na(df$absAbun))
if (n_na_ppid>0 || n_na_abun>0)
  warning("Sample '", sample_id, "' has ", n_na_ppid, " NA PPID and ", n_na_abun, " NA absAbun value(s). Inspect this file.")

write_tsv(df, opt$output)
cat(basename(opt$input), "->", opt$output, "|", nrow(df), "rows written\n")
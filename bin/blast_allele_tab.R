#!/usr/bin/env Rscript
# =============================================================================
# blast_allele_tab.R — Step 2 of the pipeline
#
# Single-sample allele-table formatter. See pipeline README for lineage.
# Reads ONE sample's raw blastn output (outfmt 6 incl. qcovhsp) and writes a
# formatted allele table. Core transform logic UNCHANGED from the original
# batch script; only I/O is now argument-driven. (This is the same rewrite
# delivered earlier, included here so bin/ is self-contained for Nextflow,
# which auto-adds bin/ to PATH inside each task.)
#
# PIPELINE POSITION
#   [1] blast_batch.py          -> <sampleID>.txt            (raw blastn, outfmt 6)
#   [2] blast_allele_tab.R      -> <sampleID>_allele_tab.txt (THIS SCRIPT)
#   [3] blast_primer_pair_categories.R  -> sample_cat*_PPIDs.txt
#
# Invoked by modules/local/allele_tab.nf, once per sample, inside the
# r-tidyverse container. Nextflow puts bin/ on PATH, which is why this is
# called as a bare command with no interpreter prefix.
#
# WHAT THIS SCRIPT ADDS
# The raw blastn table carries no sample or primer-pair identity — that
# information is encoded inside the qseqid string. This script unpacks it,
# derives per-primer-pair abundance statistics, and reorders the columns so
# the identity/abundance fields lead and the raw BLAST fields trail.
# =============================================================================

# optparse -> CLI parsing; readr -> fast TSV I/O; dplyr -> the transform;
# stringr -> the qseqid regex extraction.
# Startup messages are suppressed so they don't pollute the Nextflow task log
# (tidyverse's attach banners would otherwise appear once per sample).
suppressPackageStartupMessages({
  library(optparse); library(readr); library(dplyr); library(stringr)
})

# --- Command-line interface -------------------------------------------------
# --input and --output are required (enforced below; optparse has no built-in
# "required" flag, hence default=NULL plus an explicit check).
option_list <- list(
  make_option(c("-i","--input"),     type="character", default=NULL, help="Raw blastn output for one sample (required)", metavar="FILE"),
  make_option(c("-o","--output"),    type="character", default=NULL, help="Output allele table path (required)",        metavar="FILE"),
  make_option(c("-s","--sample_id"), type="character", default=NULL, help="sampleID [default: input filename minus .txt]", metavar="STRING")
)
opt <- parse_args(OptionParser(option_list=option_list,
       description="Format a single sample's blastn output into an allele table."))
if (is.null(opt$input) || is.null(opt$output)) stop("Both --input and --output are required.", call.=FALSE)

# sampleID resolution. The fallback strips ".txt" from the input basename,
# which lines up with blast_batch.py naming its output "<genome_id>.txt" — so
# a manual run without --sample_id still recovers the right ID. The Nextflow
# module always passes --sample_id ${meta.id} explicitly, so in pipeline runs
# the fallback never fires.
sample_id <- if (!is.null(opt$sample_id)) opt$sample_id else sub("\\.txt$","",basename(opt$input))

# Column names for the incoming BLAST table.
#
# *** COUPLING: this vector must match blast_batch.py's -outfmt string exactly,
# *** in the same order. blastn's outfmt 6 writes NO header line, so these
# *** names are positional — a column added to -outfmt without being added
# *** here (or vice versa) silently misaligns every field after it.
# The 13 fields, in order:
#   qseqid   amplicon (query) ID — also carries PPID and size=, parsed below
#   sseqid   assembly contig (subject) ID
#   pident   % identity over the aligned span
#   length   alignment length in bases
#   mismatch number of mismatches
#   gapopen  number of gap openings
#   qstart   alignment start on the query (amplicon)
#   qend     alignment end on the query
#   sstart   alignment start on the subject (contig)
#   send     alignment end on the subject
#   evalue   expect value
#   bitscore bit score
#   qcovhsp  % of the QUERY covered by this HSP — added 2026-08-13; step [3]
#            uses it to separate genuine 0-mismatch competing alleles from
#            truncated alignments that are only 0-mismatch over a short span
col_names <- c("qseqid","sseqid","pident","length","mismatch","gapopen","qstart","qend","sstart","send","evalue","bitscore","qcovhsp")

# --- Input sanity check -----------------------------------------------------
# Echoed to stdout so each Nextflow task log records exactly which file it
# processed and under which sampleID. Both failure modes stop the task hard:
# a missing file is a staging error, and a zero-byte file means BLAST produced
# no hits at all, which should be investigated rather than silently yielding
# an empty allele table.
cat("=== INPUT FILE SANITY CHECK ===\n")
cat("Input:", opt$input, "| sampleID:", sample_id, "| Output:", opt$output, "\n")
if (!file.exists(opt$input)) stop("input file does not exist: ", opt$input)
if (file.info(opt$input)$size == 0) stop("input file is empty: ", opt$input)
cat("===============================\n\n")

# --- Read and transform -----------------------------------------------------
# col_types is declared explicitly rather than letting readr guess. Guessing
# samples only the first 1000 rows, so a column that looks integer early but
# holds a decimal later would be mis-typed mid-file; declaring types also
# suppresses the per-file type-summary message in the task log.
df <- read_tsv(opt$input, col_names=col_names,
    col_types=cols(qseqid=col_character(), sseqid=col_character(), pident=col_double(),
      length=col_double(), mismatch=col_double(), gapopen=col_double(), qstart=col_double(),
      qend=col_double(), sstart=col_double(), send=col_double(), evalue=col_double(),
      bitscore=col_double(), qcovhsp=col_double()), show_col_types=FALSE) %>%
  # Stamp every row with the sample this file came from. Needed because step
  # [3] concatenates allele tables across samples and groups by sampleID×PPID.
  mutate(sampleID = sample_id) %>%
  # Unpack the two identifiers hidden inside qseqid.
  #
  # The HMAS unique-sequence FASTA headers are '='-delimited with a mothur
  # style size annotation, e.g.
  #     2013K-1234=OG0001522primerGroup6=1;size=4271;
  #
  # PPID: "(?<==)[^=]+(?==)" is a lookbehind for '=', a run of non-'='
  #   characters, and a lookahead for '='. str_extract returns the FIRST
  #   match, i.e. the first fully '='-delimited field — the primer pair ID
  #   (e.g. OG0001522primerGroup6). This is the key every downstream step
  #   groups and joins on.
  #
  # absAbun: "(?<=size=)\\d+" grabs the digits after "size=" — the absolute
  #   abundance, i.e. how many reads collapsed into this unique amplicon
  #   sequence. as.numeric because str_extract returns character.
  #
  # Both yield NA when the pattern is absent (unexpected header format);
  # that NA is counted and warned about at the bottom of the script rather
  # than failing, so one malformed header doesn't kill the whole sample.
  mutate(PPID = str_extract(qseqid, "(?<==)[^=]+(?==)"),
         absAbun = as.numeric(str_extract(qseqid, "(?<=size=)\\d+"))) %>%
  # Pull the identity columns to the front for readability.
  relocate(sampleID, .before=everything()) %>%
  relocate(PPID, absAbun, .after=sampleID) %>%
  # Per-primer-pair statistics, computed WITHIN this one sample (the script
  # is single-sample by design — see DESIGN.md §3 on why cross-sample work is
  # deferred to step [4]).
  group_by(PPID) %>%
  #   numUniqAlleles    rows in this PPID group (see caveat below)
  #   totAbunAllAlleles total reads across all alleles of this primer pair;
  #                     na.rm=TRUE so one unparseable header doesn't NA out
  #                     the whole group's total
  #   rankAbun          1 = most abundant allele. dense_rank leaves no gaps
  #                     after ties, and tied alleles share a rank — so two
  #                     alleles tied at rank 1 are followed by rank 2.
  #
  # CAVEAT on numUniqAlleles: n() counts BLAST hit ROWS, which equals the
  # number of unique allele sequences only if each allele hits exactly one
  # contig. blast_batch.py passes -max_hsps 1, which caps HSPs per
  # query/subject PAIR, but an assembly is multi-contig — so one amplicon
  # aligning to several contigs contributes several rows and inflates this
  # count. Worth checking against assembly fragmentation before treating
  # numUniqAlleles as a literal allele count.
  mutate(numUniqAlleles=n(), totAbunAllAlleles=sum(absAbun,na.rm=TRUE),
         rankAbun=dense_rank(desc(absAbun))) %>%
  ungroup() %>%
  # Safe to compute after ungroup(): totAbunAllAlleles was already broadcast
  # to every row of its group above, so this stays a per-PPID proportion.
  # Rounding to 3 dp means a PPID's propAbun values need not sum to exactly 1.
  mutate(propAbun=round(absAbun/totAbunAllAlleles,3)) %>%
  # Final column ordering. relocate() MOVES existing columns, and the three
  # calls below are order-dependent — read them as a sequence, not a spec.
  relocate(rankAbun, .before=absAbun) %>%
  relocate(propAbun, .after=rankAbun) %>%
  relocate(numUniqAlleles, totAbunAllAlleles, .after=absAbun)

# RESULTING COLUMN ORDER (20 columns), derived by tracing the mutate/relocate
# sequence above — mutate() appends new columns at the end, relocate() then
# moves them:
#
#    1 sampleID            7 totAbunAllAlleles   14 qstart
#    2 PPID                8 qseqid              15 qend
#    3 rankAbun            9 sseqid              16 sstart
#    4 propAbun           10 pident              17 send
#    5 absAbun            11 length              18 evalue
#    6 numUniqAlleles     12 mismatch            19 bitscore
#                         13 gapopen             20 qcovhsp
#
# i.e. identity (sampleID, PPID), then abundance (rankAbun, propAbun,
# absAbun, numUniqAlleles, totAbunAllAlleles), then the 13 raw BLAST fields
# unchanged and in their original order.
#
# NOTE: the stub block in modules/local/allele_tab.nf declares this header as
# ...PPID, absAbun, rankAbun, propAbun... — columns 3-5 in a different order
# from what the relocate() chain above produces. Consumers that read by NAME
# are unaffected; anything reading by POSITION would differ between a stub
# run and a real run. Flagged, not changed.

# Guard against a file that existed and was non-empty but yielded no parseable
# rows (e.g. only blank lines). Checked after the transform rather than before,
# so this is a correctness backstop, not a fast path.
if (nrow(df)==0) stop("No rows parsed from: ", opt$input)

# Surface unparseable qseqid headers. A warning rather than an error: the rest
# of the sample is still usable, but NA PPIDs are worth inspecting because
# dplyr collapses ALL NA-PPID rows into a single group above, so their
# numUniqAlleles / totAbunAllAlleles / rankAbun values lump together records
# from unrelated primer pairs and are not meaningful.
n_na_ppid <- sum(is.na(df$PPID)); n_na_abun <- sum(is.na(df$absAbun))
if (n_na_ppid>0 || n_na_abun>0)
  warning("Sample '", sample_id, "' has ", n_na_ppid, " NA PPID and ", n_na_abun, " NA absAbun value(s). Inspect this file.")

# write_tsv emits a header row; step [3] reads these back by column name.
# The closing cat() gives the task log a one-line confirmation of row count.
write_tsv(df, opt$output)
cat(basename(opt$input), "->", opt$output, "|", nrow(df), "rows written\n")

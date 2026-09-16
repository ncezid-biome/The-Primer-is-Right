# --- Script Info ---
# Purpose: for the 248 "varied" PPIDs whose sample_cat labels were EXACTLY the mix
# {sample_catA, sample_catB} (varied_labels == "sample_catA,sample_catB" from
# primer_pair_cross_sample_comp.R), determine whether the sample_catB calls are
# concentrated in a small number of samples, or spread evenly across all 14 samples.
#
# Motivation: varied_catA_catB_breakdown.R showed that prop_catB is heavily right-
# skewed -- most of these 248 PPIDs have only 1 (occasionally 2-3) of their samples
# classified sample_catB. This script checks WHICH sample(s) are responsible for those
# single-sample sample_catB calls. If a small number of samples account for a
# disproportionate share of them, that points to a sample-level issue (e.g. one poor
# DNA extraction or sequencing run) rather than 233 individual problem primers.
#
# Output: a bar chart (count of sample_catB PPID-occurrences per sampleID, restricted to
# this 248-PPID subset), plus the underlying table, plus a chi-square goodness-of-fit
# test against a uniform-across-samples null (for reference only -- see caveats below).
#
# Inputs required:
#   - sample_catB_PPIDs.txt  (from blast_primer_pair_categories.R)
#   - ppids_varied.txt       (from primer_pair_cross_sample_comp.R; must have the
#                              varied_labels column added in the current version of
#                              that script)

# --- Setup ---
library(readr)
library(dplyr)
library(ggplot2)

output_dir <- "/scicomp/groups-pure/EDLB/projects/CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen/blastn"

cat("=== DIRECTORY SANITY CHECK ===\n")
cat("output_dir: ", output_dir, "\n")
if (!dir.exists(output_dir)) {
  stop("output_dir does not exist: ", output_dir, ". Check the path before proceeding.")
}
cat("Files present: ", length(list.files(output_dir)), "\n")
cat("===============================\n\n")

# --- Read sample_catB per-sample classification file ---
sample_catB <- read_tsv(
  file.path(output_dir, "sample_catB_PPIDs.txt"),
  col_types = cols(.default = col_character())
)

# --- Read cross-sample varied summary, filter to the exact catA/catB mix ---
ppids_varied <- read_tsv(
  file.path(output_dir, "ppids_varied.txt"),
  col_types = cols(.default = col_character(), numSampleIDs = col_double())
)

if (!"varied_labels" %in% names(ppids_varied)) {
  stop(
    "Column 'varied_labels' not found in ppids_varied.txt. This script requires the ",
    "current version of primer_pair_cross_sample_comp.R (the one that adds ",
    "varied_labels) to have been run. Re-run that script before this one."
  )
}

target_ppids <- ppids_varied %>%
  filter(varied_labels == "sample_catA,sample_catB") %>%
  pull(PPID)

cat("Target PPIDs (varied_labels == 'sample_catA,sample_catB'):", length(target_ppids), "\n")

if (length(target_ppids) == 0) {
  stop("No PPIDs found matching varied_labels == 'sample_catA,sample_catB'. Check ppids_varied.txt contents.")
}

# --- Restrict sample_catB rows to just these target PPIDs ---
target_catB <- sample_catB %>%
  filter(PPID %in% target_ppids)

cat("sample_catB rows among target PPIDs:", nrow(target_catB), "\n")

if (nrow(target_catB) == 0) {
  stop("No sample_catB rows found for the target PPIDs -- check that sample_catB_PPIDs.txt matches the current pipeline run.")
}

# --- Count sample_catB occurrences per sampleID, restricted to this PPID subset ---
per_sample_counts <- target_catB %>%
  count(sampleID, name = "n_catB_occurrences") %>%
  arrange(desc(n_catB_occurrences))

cat("\nsample_catB occurrence counts per sampleID (restricted to the 248-PPID subset):\n")
print(per_sample_counts, n = Inf)

# --- Check whether any samples are ENTIRELY absent from the catB calls ---
all_samples <- unique(c(sample_catB$sampleID))  # all samples seen anywhere in sample_catB file
missing_samples <- setdiff(all_samples, per_sample_counts$sampleID)
if (length(missing_samples) > 0) {
  cat("\nSamples with ZERO sample_catB occurrences in this PPID subset:", paste(missing_samples, collapse = ", "), "\n")
}

# --- Reference-only statistical check: is the distribution across samples uniform? ---
# CAVEAT: this chi-square test assumes each of the target_catB rows is an independent
# observation, which is a simplification -- rows are PPID x sample pairs, and it's
# possible (though not yet checked) that certain PPIDs or amplicon properties make a
# given sample more or less prone to a sample_catB call for reasons unrelated to general
# sample quality (e.g. locus-specific coverage dropout). Treat this test as a rough
# screening signal, not a definitive conclusion, and always inspect the bar chart itself
# before drawing conclusions -- a statistically significant but practically small skew
# may not be worth chasing, while a non-significant but visually obvious concentration
# in 1-2 samples out of 14 is still worth a manual look.
n_total_samples <- length(all_samples)
expected_per_sample <- nrow(target_catB) / n_total_samples

full_sample_counts <- tibble(sampleID = all_samples) %>%
  left_join(per_sample_counts, by = "sampleID") %>%
  mutate(n_catB_occurrences = ifelse(is.na(n_catB_occurrences), 0, n_catB_occurrences))

chisq_result <- suppressWarnings(
  chisq.test(full_sample_counts$n_catB_occurrences)
)

cat("\n--- Reference-only chi-square goodness-of-fit test (uniform null) ---\n")
cat("Expected count per sample if evenly distributed:", round(expected_per_sample, 2), "\n")
print(chisq_result)
if (any(chisq_result$expected < 5)) {
  cat("NOTE: some expected cell counts are < 5 -- chi-square approximation may be unreliable here.\n")
  cat("Treat the p-value as a rough guide only, not a rigorous result.\n")
}

# --- Build the bar chart ---
p <- ggplot(full_sample_counts, aes(x = reorder(sampleID, -n_catB_occurrences), y = n_catB_occurrences)) +
  geom_col(fill = "steelblue", color = "black") +
  geom_hline(yintercept = expected_per_sample, linetype = "dashed", color = "red") +
  labs(
    x = "sampleID",
    y = "Number of sample_catB occurrences",
    title = paste0("sample_catB occurrences per sample, among the ", length(target_ppids),
                    " sample_catA+sample_catB varied PPIDs"),
    subtitle = paste0("Dashed red line = expected count per sample if evenly distributed (",
                       round(expected_per_sample, 2), ")")
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p

# --- Write outputs ---
write_tsv(full_sample_counts, file.path(output_dir, "varied_catA_catB_per_sample_counts.txt"))
ggsave(file.path(output_dir, "varied_catA_catB_per_sample_barplot.png"), plot = p, width = 9, height = 5.5, dpi = 300)

cat("\nOutputs written:\n")
cat("-", file.path(output_dir, "varied_catA_catB_per_sample_counts.txt"), "(per-sample sample_catB occurrence counts)\n")
cat("-", file.path(output_dir, "varied_catA_catB_per_sample_barplot.png"), "(the bar chart)\n")
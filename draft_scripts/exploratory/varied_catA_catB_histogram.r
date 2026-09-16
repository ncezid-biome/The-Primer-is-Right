# --- Script Info ---
# Purpose: for the subset of "varied" PPIDs whose sample_cat labels were EXACTLY the
# mix {sample_catA, sample_catB} (i.e. varied_labels == "sample_catA,sample_catB" from
# primer_pair_cross_sample_comp.R's output), visualize the distribution of the
# PROPORTION of that PPID's samples classified as sample_catB.
#
# Output: a histogram where the x-axis is "proportion of samples classified sample_catB"
# (n_catB / numSampleIDs, ranging 0 to 1) and the y-axis is the count of PPIDs falling
# into each bin.
#
# Inputs required:
#   - sample_catA_PPIDs.txt  (from blast_primer_pair_categories.R)
#   - sample_catB_PPIDs.txt  (from blast_primer_pair_categories.R)
#   - ppids_varied.txt       (from primer_pair_cross_sample_comp.R; must have the
#                              varied_labels column added in the current version of
#                              that script)
#
# NOTE ON DENOMINATOR: proportions are computed per-PPID using that PPID's own
# numSampleIDs (n_catA + n_catB for that PPID -- valid here since, by definition of this
# varied_labels subset, every classified sample for these PPIDs is either catA or catB,
# nothing else). This should equal 14 for every PPID unless a PPID had dropout (i.e.
# didn't appear in every sample's allele table at all). A LOW_SAMPLE_WARNING_THRESHOLD
# of 12 is applied: any PPID with numSampleIDs < 12 is flagged in a printed warning list,
# since a proportion computed from a small denominator (e.g. 1/11 vs 1/14) is less
# reliable/comparable and may be worth excluding or footnoting separately in downstream
# interpretation.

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

LOW_SAMPLE_WARNING_THRESHOLD <- 12  # flag PPIDs with numSampleIDs below this value

# --- Read per-sample category files ---
sample_catA <- read_tsv(
  file.path(output_dir, "sample_catA_PPIDs.txt"),
  col_types = cols(.default = col_character())
) %>%
  mutate(sample_category = "sample_catA")

sample_catB <- read_tsv(
  file.path(output_dir, "sample_catB_PPIDs.txt"),
  col_types = cols(.default = col_character())
) %>%
  mutate(sample_category = "sample_catB")

sample_cat_combined <- bind_rows(sample_catA, sample_catB)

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

# --- Restrict combined per-sample classifications to just these target PPIDs ---
target_classifications <- sample_cat_combined %>%
  filter(PPID %in% target_ppids)

# --- Count sample_catA / sample_catB occurrences per PPID, compute proportion ---
ppid_counts <- target_classifications %>%
  group_by(PPID) %>%
  summarise(
    n_catA = sum(sample_category == "sample_catA"),
    n_catB = sum(sample_category == "sample_catB"),
    numSampleIDs = n_catA + n_catB,
    prop_catB = n_catB / numSampleIDs,
    .groups = "drop"
  )

# --- Sanity checks ---
cat("\nPPIDs recovered from sample_catA/sample_catB files:", nrow(ppid_counts), "\n")
if (nrow(ppid_counts) != length(target_ppids)) {
  warning(
    "Mismatch: ", length(target_ppids), " target PPIDs from ppids_varied.txt, but only ",
    nrow(ppid_counts), " were found in sample_catA/sample_catB files. This means some ",
    "target PPIDs have zero rows in BOTH files, which shouldn't happen given their ",
    "varied_labels value -- investigate before trusting the histogram below."
  )
}

# --- Low-sample-count warning ---
low_sample_ppids <- ppid_counts %>% filter(numSampleIDs < LOW_SAMPLE_WARNING_THRESHOLD)

if (nrow(low_sample_ppids) > 0) {
  warning(paste0(
    nrow(low_sample_ppids), " PPID(s) have numSampleIDs below ", LOW_SAMPLE_WARNING_THRESHOLD,
    " -- proportions for these PPIDs are based on a small denominator and may be less ",
    "comparable to the rest of the distribution. Affected PPIDs: ",
    paste(low_sample_ppids$PPID, collapse = ", ")
  ))
  cat("\n*** LOW SAMPLE COUNT WARNING ***\n")
  cat(nrow(low_sample_ppids), "PPID(s) below the numSampleIDs threshold of", LOW_SAMPLE_WARNING_THRESHOLD, ":\n")
  print(low_sample_ppids, n = Inf)
} else {
  cat("\nNo PPIDs below the numSampleIDs threshold of", LOW_SAMPLE_WARNING_THRESHOLD, "-- all proportions computed from >=", LOW_SAMPLE_WARNING_THRESHOLD, "samples.\n")
}

# --- Build the histogram ---
# Bins are proportions (n_catB / numSampleIDs) ranging from 0 to 1.
# binwidth chosen at 1/14 (~0.0714) so bins roughly align with single-sample increments
# for PPIDs with the full 14 samples -- this is a reasonable default but somewhat
# arbitrary for PPIDs with fewer samples; adjust binwidth if the resulting plot looks
# too coarse or too noisy once you see real data.
BINWIDTH <- 1/14

p <- ggplot(ppid_counts, aes(x = prop_catB)) +
  geom_histogram(binwidth = BINWIDTH, boundary = 0, fill = "steelblue", color = "black") +
  scale_x_continuous(limits = c(-0.05, 1.05), breaks = seq(0, 1, 0.1)) +
  labs(
    x = "Proportion of samples classified sample_catB (n_catB / numSampleIDs)",
    y = "Number of PPIDs",
    title = "Distribution of sample_catB proportions among varied PPIDs (sample_catA + sample_catB mix only)",
    subtitle = paste0("n = ", nrow(ppid_counts), " PPIDs",
                       if (nrow(low_sample_ppids) > 0) paste0(" (", nrow(low_sample_ppids), " with numSampleIDs < ", LOW_SAMPLE_WARNING_THRESHOLD, ")") else "")
  ) +
  theme_minimal()

print(p)

# --- Also print the underlying bin counts as a table, for reference/export ---
# Bins reported here use the same breaks as the histogram, rounded to 3 decimals for
# readability.
bin_table <- ppid_counts %>%
  mutate(prop_catB_bin = floor(prop_catB / BINWIDTH) * BINWIDTH) %>%
  count(prop_catB_bin, name = "n_ppids") %>%
  arrange(prop_catB_bin)

cat("\nBin counts (proportion of samples classified sample_catB -> number of PPIDs):\n")
print(bin_table, n = Inf)

# --- Write outputs ---
write_tsv(ppid_counts, file.path(output_dir, "varied_catA_catB_ppid_counts.txt"))
write_tsv(bin_table, file.path(output_dir, "varied_catA_catB_histogram_bins.txt"))
write_tsv(low_sample_ppids, file.path(output_dir, "varied_catA_catB_low_sample_ppids.txt"))
ggsave(file.path(output_dir, "varied_catA_catB_histogram.png"), plot = p, width = 8, height = 5, dpi = 300)

cat("\nOutputs written:\n")
cat("-", file.path(output_dir, "varied_catA_catB_ppid_counts.txt"), "(per-PPID n_catA/n_catB/numSampleIDs/prop_catB)\n")
cat("-", file.path(output_dir, "varied_catA_catB_histogram_bins.txt"), "(binned counts used in the plot)\n")
cat("-", file.path(output_dir, "varied_catA_catB_low_sample_ppids.txt"), "(PPIDs below the numSampleIDs threshold, if any)\n")
cat("-", file.path(output_dir, "varied_catA_catB_histogram.png"), "(the histogram itself)\n")
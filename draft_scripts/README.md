<table border="0" style="border: none; border-collapse: collapse;">
<tr style="border: none;">
<td style="border: none;">

# The Primer is Right — Draft Scripts

</td>
<td width="20%">

<img src="../ThePrimerIsRightLogo.png" width="100%" />

</td>
</tr>
</table>

**These are the original, pre-Nextflow scripts.** For steps 2–4, they have
been **superseded** by the standardized Nextflow pipeline at the repo root
— see [`../README.md`](../README.md) for current usage and
[`../docs/DESIGN.md`](../docs/DESIGN.md) for the full rationale behind that
standardization, including exactly what changed and why.

Step 1 (`blast_batch_v2.py`) has **not** been reimplemented in Nextflow and
remains the current, active way to run the initial blast search — see usage
below.

This directory is kept so the original scripts remain available for
reference (e.g. confirming the Nextflow-standardized R scripts in `../bin/`
carry over the classification/rollup logic correctly) and so step 1 has a
home, since it's outside the scope of the Nextflow pipeline.

## A summary of scripts, inputs, outputs, and current location
| Order | Script | Inputs | Outputs | Output Dir | Status |
| ----- | ------ |------- | ------- | ---------- | ------ |
| 1 | blast_batch_v2.py | one assembly-hmas-mapping.txt, one path to assemblies | one \<sampleID\>.txt (per sample) | 20260813_outputs/blastn/ | **Active** — not yet in the Nextflow pipeline |
| 2 | blast_allele_tab_v2.r | one raw blastn .txt (per sample) | one \<sampleID\>_allele_tab.txt | From projects in the EDLB GWA, CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen | **Superseded** — see `../bin/blast_allele_tab.R` |
| 3 | blast_primer_pair_categories_v3.r | all _allele_tab.txt files | 5× sample_cat*_PPIDs.txt, 1× run_manifest.txt | From projects in the EDLB GWA, CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen | **Superseded** — see `../bin/blast_primer_pair_categories.R` |
| 4 | primer_pair_cross_sample_comp_v2.r | 5× sample_cat*_PPIDs.txt, oligo reference file | 5× ppids_consistent_cat*.txt, ppids_varied.txt, ppids_missing.txt | From projects in the EDLB GWA, CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen | **Superseded** — see `../bin/primer_pair_cross_sample_comp.R` |

**Note on step 3's original output list:** the original script already wrote
`run_manifest.txt`-equivalent information via a heavier SHA256
provenance/data-fingerprinting block, and used a dual dplyr+base-R
cross-check rather than the simplified reconciliation now used in
`../bin/blast_primer_pair_categories.R`. See `docs/DESIGN.md` §4 for the
full rationale behind that simplification.

## Running the initial blast search with blast_batch_v2.py

Step 1 is still run this way — it has not been converted to a Nextflow
process. For your convenience, the argparse block from the script:

```python
def parse_args():
    p = argparse.ArgumentParser(description="Batch blastn runner")
    p.add_argument("--tsv",         required=True, help="TSV file with assemblyID and HMASdir columns")
    p.add_argument("--assemblyDir", required=True, help="Directory containing genome assembly .fasta files")
    p.add_argument("--ampDir",      required=True, help="Directory containing HMAS subdirectories")
    p.add_argument("--outDir",      required=True, help="Directory for blastn output files")
    return p.parse_args()
```

The historical script execution:

```
python blast_batch_v2.py --tsv assembly-hmas-mapping.txt --assemblyDir /scicomp/groups-pure/EDLB/projects/validation/ONT_hybrid_assembly/20260603_PN_ONT_Salm_Esch/output/polypolish_polish --ampDir ../sm_output_v1.2.5_20260622_154742/ --outDir 20260813_outputs/blastn/
```

The HMAS data used in this analysis (14 isolates with high quality ONT assemblies) is here: `/scicomp/instruments-pure/23-7-440_Illumina-MiSeqi100-SH00687/20260605_SH00687_0016_ASC2127963-SC3/Analysis/1/Data/BCLConvert/fastq/`.

## Scripts not present in this directory

The step-5/6 exploratory and manual-review scripts referenced in
`docs/DESIGN.md` (e.g. `primer_char.R`, `catB_gapopen_breakdown.R`,
`catB_single_sample_seqid_extraction.R`, `extract_raw_alleles.py`, and
related `varied_catA_catB_*` breakdown scripts) are **not currently tracked
in this repository**. They remain out of scope for the standardized
pipeline; see `docs/DESIGN.md` §1.2. __Updated 2026-09-16:__ files can now be found in repo under draft_scripts/exploratory.

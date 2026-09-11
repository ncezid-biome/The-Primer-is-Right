<table border="0" style="border: none; border-collapse: collapse;">
<tr style="border: none;">
<td style="border: none;">

# The Primer is Right

</td>
<td width="20%">

<img src="ThePrimerIsRightLogo.png" width="100%" />

</td>
</tr>
</table>

## A summary of scripts, inputs, outputs, and current location
| Order | Script | Inputs | Outputs | Output Dir |
| ----- | ------ |------- | ------- | ---------- |
| 1 | blast_batch.py | one assembly-hmas-mapping.txt, one path to assemblies | one <sampleID>.txt (per sample) | 20260813_outputs/blastn/ |
| 2 | blast_allele_tab.R | one raw blastn .txt (per sample) | one <sampleID>_allele_tab.txt | From projects in the EDLB GWA, CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen |
| 3 | blast_primer_pair_categories.R | all _allele_tab.txt files | 5× sample_cat*_PPIDs.txt, 1× run_manifest.txt | From projects in the EDLB GWA, CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen |
| 4 | primer_pair_cross_sample_comp.R | 5× sample_cat*_PPIDs.txt, oligo reference file | 5× ppids_consistent_cat*.txt, ppids_varied.txt, ppids_missing.txt | From projects in the EDLB GWA, CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen |

## Running the initial blast search with blast_batch_v2.py
For your convenience, the argparse block from the script:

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



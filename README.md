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

## Where to find example output files
- From projects in the EDLB GWA, CIMS/HMAS_pilot/AJW/IH-ONT_comp/20260825_output_frozen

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

<br clear="right"/>


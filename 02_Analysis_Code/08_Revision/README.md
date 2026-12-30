# Revised longitudinal workflow

Run from this directory. Keep inputs and output outside the public checkout. The output includes copies of sensitive inputs and patient-level results. Use a private location and a new output directory for each run.

## Render Figures 1–4

Tested under Python 3.12. Use the supplied statistical exports for the manuscript figures.

```bash
python -m pip install -r requirements.txt
python render.py /private/study_inputs /private/new_figure_run
```

Prepare these files in the input directory with unmodified column names and one header row.

| File | Contents |
|---|---|
| samples.csv | One observed specimen per row. Sample_ID, Patient_ID, Response (Responder or Non-responder), week (0, 1, 8 or 12). Preserve the study order for plotting. |
| protein.tsv | Relative abundance with Protein.accession and one numeric column per Sample_ID. One row per accession. |
| Kcr.tsv | Delivered protein-corrected values with Protein.accession, Position and matching sample columns. One row per accession and residue. |
| limma_RNR.csv | Complete visit-specific contrast export, including nonsignificant tests. |
| limma_week.csv | Complete within-group change export, used to check the statistical families. |
| limma_interaction.csv | Complete DID and Global_interaction export, including group-specific changes and intervals. |

The statistical export keys are dataset, Feature and Contrast. Preserve log2FC, P.Value, FDR, Significant, cell counts such as n_R_W0 and paired counts such as pairs_NR_W12_vs_W0. Interaction rows also use R_change, R_low, R_high and the corresponding NR columns. Use the original CSVs, not renamed Excel columns. Output includes plot files, test summaries, labels, selection ranks and the joint screen. Assertions check the expected study totals. The labels and layout are curated for the exact study release.

## Independent model reconstruction

Install limma and statmod in R. Run once per dataset with a separate output directory. A feature TSV has a unique Feature column and one numeric column for each observed Sample_ID. Supply positive relative values, zero or NA. Kcr must already be parent-corrected. Use the sample file above.

```bash
Rscript refit.R /private/study_inputs/samples.csv /private/host_protein.tsv host_protein /private/new_host_fit
```

Dataset names are host_protein, microbiome_protein, host_Kcr and microbiome_Kcr. The script estimates within-patient correlation, fits eight group-by-visit means and tests the visit, within-group and difference-in-differences contrasts plus a joint interaction. Each required cell must have at least three observations and residual degrees of freedom must be at least two. Pair counts are separate. The reconstruction estimates correlation on features with at least two eligible cells and moderates within each contrast family. These implementation choices require comparison with the original statistical code.

Each R run produces separate contrast files and a session record. These are independent checks and do not replace the annotated CSVs for render.py. See [validation status](../../docs/ANALYSIS_CODE_STATUS.md) and [selection rules](../../docs/REVIEWER_GUIDE.md).

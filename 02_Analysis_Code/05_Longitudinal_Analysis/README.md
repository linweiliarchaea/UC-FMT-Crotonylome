> Historical material from the original submission. For the revised figures and statistics, use the [revision workflow](../08_Revision/).

# Longitudinal analysis

`longitudinal_metaproteome_Kcr_analysis.R` is the recovered manuscript-analysis script. It implements the comparisons and thresholds stated in the original manuscript and includes a paired Baseline–Week12 sensitivity analysis.

Input files are expected locally under `data/`:

- `metadata.csv`: `SampleID, PatientID, Group, Timepoint`
- `protein_abundance.csv`: `FeatureID, SampleID, Abundance`
- `kcr_abundance.csv`: `FeatureID, SampleID, Abundance, ProteinID`

These are schemas only. Do not upload patient-level input data to the public repository.

Before running, verify that the input abundance matrices represent the same normalization stage expected by the script. The script's `KCR_INPUT_IS_RAW` switch is provisional and must not be enabled until the normalization details in `04_Protein_Normalization/README.md` are resolved.

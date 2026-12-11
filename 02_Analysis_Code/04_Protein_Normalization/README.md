# Kcr-to-parent-protein normalization: implementation status

## What the manuscript currently reports

- Kcr peptide abundance was quantified from raw modified-peptide spectral intensity.
- Raw Kcr intensities were mean-centered across samples.
- The modified-peptide abundance was then normalized to the corresponding parent-protein abundance when a matched protein measurement was available.
- The metaproteome protein abundance workflow is described separately as iBAQ-based, followed by mean-centering across samples and normalization using the median of peptide-level relative intensities to account for sample loading.

## Why the final formula is not hard-coded yet

The current project materials do not establish all implementation details needed for a faithful calculation: exact MaxQuant intensity field(s), whether centering was performed on raw or log-transformed values, exact definition of the parent-protein abundance denominator, accession/protein-group mapping, treatment of shared peptides, missing parent proteins, low-intensity denominators, and imputation policy.

A previous draft used `Kcr abundance / protein abundance`. That is only a provisional ratio and must not be treated as the confirmed manuscript formula. In particular, mean-centered values can be zero or negative and must not be used as a direct denominator.

## Required input mapping before implementation

Prepare a local (not public) mapping table with columns:

- `KcrFeatureID`: unique modified peptide/site feature identifier
- `ModifiedSequence`: exact modified peptide sequence
- `ParentProteinID`: accession or protein-group identifier used in the protein matrix
- `KcrIntensityField`: original intensity field and source file
- `ProteinAbundanceField`: original protein abundance field and source file
- `SampleID`: matched biological sample identifier
- `MappingStatus`: unique / shared / ambiguous / unresolved

Then document the original transformation order and missing-value rules from the analysis records. Only after this is confirmed should the calculation be implemented and tested against the reported figures/tables.

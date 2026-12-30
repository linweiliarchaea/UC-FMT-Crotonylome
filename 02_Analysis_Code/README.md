> Historical material from the original submission. For the revised figures and statistics, use the [revision workflow](08_Revision/).

# Analysis code

This directory separates (i) analyses explicitly described in the manuscript, (ii) input/QC utilities, and (iii) reviewer-requested validation analyses.

## Important status labels

- `manuscript_reproduction`: implements the statistical tests stated in the original manuscript.
- `reviewer_validation`: additional checks/plots requested during peer review; not automatically part of the original analysis.
- `template_pending_confirmation`: intentionally does not calculate a biological result until the original data fields, matching rules, and normalization formula are confirmed.

Do not describe a template as a reproduced analysis. No patient-level data, raw mass-spectrometry files, abundance matrices, restricted NODE files, or credentials belong in this public repository.

## Original manuscript statistical methods captured in code

1. Responder vs non-responder at each time point: two-sided Wilcoxon rank-sum/Mann–Whitney test, Benjamini–Hochberg adjustment within each time point, FDR < 0.05 and absolute log2 fold change >= log2(1.5).
2. Baseline vs week 12 within each response group: the manuscript currently states Mann–Whitney U followed by BH correction and the same fold-change/FDR criteria. The existing script preserves this as the manuscript-reproduction analysis. Because observations come from repeated patients, a paired sensitivity analysis is also retained separately; do not silently replace the published test without checking the authors' original analysis records and revising Methods accordingly.
3. Baseline-altered and treatment-emergent signatures: classification follows the definitions in the manuscript.

## Kcr normalization status

The manuscript states that raw modified-peptide spectral intensities were mean-centered across samples and normalized to the corresponding parent-protein abundance. The current script's simple `Kcr / protein` operation is not sufficient documentation of that workflow. The exact intensity columns, transformation/centering order, parent-protein mapping, aggregation rules, and handling of missing/low parent-protein abundance must be confirmed from the original MaxQuant outputs and analysis records before implementing a final formula. See `04_Protein_Normalization/README.md`.

# UC-FMT Crotonylome

Longitudinal fecal metaproteomics and lysine crotonylation (Kcr) in ulcerative colitis after fecal microbiota transplantation (FMT).

**[Run the revised analysis](02_Analysis_Code/08_Revision/)** · [Figure and table guide](docs/REVIEWER_GUIDE.md) · [Validation status](docs/ANALYSIS_CODE_STATUS.md) · [Data access](01_Data_Availability/)

The study includes 87 specimens from 23 patients at baseline and weeks 1, 8 and 12. Steroid-free clinical remission at week 12 defines responders (R, 13) and non-responders (NR, 10).

## Revision

The revision separates visit-specific group differences, changes within each group and differences in change between groups. The longitudinal analysis uses patient-blocked limma models with categorical visits. Earlier scripts remain available for provenance. Use the revision workflow for Figures 1–4.

- [Protein and Kcr normalization](02_Analysis_Code/04_Protein_Normalization/) describes the laboratory procedure and the limits of accession matching.
- [Methods and parameters](03_Methods_and_Parameters/) distinguishes identification confidence from differential abundance.
- The [figure runner](02_Analysis_Code/08_Revision/render.py) starts from authorized matrices and study contrast exports. The [independent R implementation](02_Analysis_Code/08_Revision/refit.R) documents model fitting separately.

Raw spectra, patient-level data, linked clinical metadata and private outputs are excluded. Contact the corresponding author or NODE data custodian for access. Do not commit local inputs or results.

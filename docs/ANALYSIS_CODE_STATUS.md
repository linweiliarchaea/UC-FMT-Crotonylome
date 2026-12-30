# Validation status

The original submission scripts are retained for provenance. [08_Revision](../02_Analysis_Code/08_Revision/) is the current analysis entry point.

| Component | Validation boundary |
|---|---|
| Figure 1 | Recomputed detection counts and paired tests from the study matrices. The test table matched the revised export. |
| Figures 2–4 | Ran with the three study limma exports. Checked BH values, Fig. 2 and 4 counts, and Fig. 3 panel IDs, selected visits, effects and P values. |
| Rendering | All four preview PNGs matched the revised figure previews byte for byte in the test environment. Fonts and library versions can affect rendering elsewhere. |
| refit.R | Independent reconstruction tested with synthetic quantitative values and missing measurements under R 4.5.0 and limma 3.62.2. The study report specifies limma 3.64.3. Numerical equivalence to the original fitting code has not been established. |
| Supplementary tables | The guide maps S1–S5 to statistical exports. This repository does not regenerate the formatted Excel workbooks. |
| Search and normalization | Protocol documentation only. Upstream search files and protein-group assignments are needed to verify the original site denominators. |

The figure workflow depends on authorized inputs. It does not perform raw spectral searches. Fixed study annotations and panel layouts are intended for this revision only.

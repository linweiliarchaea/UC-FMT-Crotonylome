# Reviewer guide

| Reviewer topic | Repository location | Current status |
|---|---|---|
| Data availability | `01_Data_Availability/` | NODE accession and data categories documented; final file inventory pending planned NODE additions |
| Input/sample checks | `02_Analysis_Code/01_Input_QC/` | Utility script available; requires execution on authorized data |
| Longitudinal statistics | `02_Analysis_Code/05_Longitudinal_Analysis/` | Recovered manuscript-analysis draft; not yet validated against study matrices |
| Kcr normalization | `02_Analysis_Code/04_Protein_Normalization/` | Method documentation available; implementation awaits confirmation of source intensity fields and processing order |
| Patient-level trajectories | `02_Analysis_Code/07_Visualization/` | Plotting template; requires verified patient/sample/protein/peptide links |
| Taxonomic/protein assignment | `02_Analysis_Code/06_Taxonomic_Protein_Mapping/` | Audit specification; requires FASTA and identification outputs |

## Important interpretation note

The repository intentionally distinguishes manuscript-reported methods from code that has been independently executed and validated. A script's presence does not imply that its outputs have been reproduced. Validation status will be updated only after execution against authorized source data and comparison with manuscript/supplementary results.

# Analysis code provenance and status

| Component | Provenance | Status |
|---|---|---|
| Longitudinal metaproteome/Kcr statistics | Recovered R script uploaded by the author; cross-checked against current manuscript Methods | Manuscript-reproduction draft; requires execution against authorized data |
| Input validation | Newly organized utility | Structural checks only; not biological validation |
| Kcr parent-protein normalization | Manuscript Methods and reviewer-response notes | Formula implementation pending confirmation of source fields and processing order |
| Peptide/protein/taxon mapping | Reviewer comments and Methods | Audit specification; actual mapping requires search outputs and FASTA files |

## Confirmed manuscript details represented in the script

- Study cohort: 23 patients; 87 stool samples across baseline, week 1, week 8, and week 12.
- Response groups: 13 responders and 10 non-responders.
- Between-group comparisons at each time point: Mann–Whitney U/Wilcoxon rank-sum test; Benjamini–Hochberg correction; FDR < 0.05 and absolute fold change >= 1.5.
- Within-group baseline vs week 12 comparisons: the current manuscript also states Mann–Whitney U followed by BH correction and the same thresholds. The script preserves that stated method. A paired sensitivity analysis is retained separately because the cohort is longitudinal.
- Signature classes: baseline-altered and treatment-emergent, according to the manuscript definitions.

The code has not yet been run against the restricted NODE matrices in this environment. No claim of full numerical reproduction is made.

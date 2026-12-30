# Guide to revised figures and supplementary tables

| Figure | Question and calculation | Supplement |
|---|---|---|
| 1 | Per-specimen detection, pooled sets and paired baseline-to-week-12 overlap | S2 for specimen and visit mapping |
| 2 | R minus NR at each visit, on the log2 scale | S1 for all datasets, S5 for labels |
| 3 | Baseline separation and differential change at each follow-up | S1, S3, S4 and S5 |
| 4 | Week-12 change in R on x and NR on y, with equal changes on the diagonal | S3, S4 and S5 |

S1 contains 16,995 between-group tests. S2 records 87 observed and five missing visits. S3 contains 11,335 interaction tests including 2,414 joint tests. S4 contains 23,722 within-group contrasts. S5 links labels and trajectories to contrasts. These counts refer to tests, not distinct features.

## Detection and overlap

A positive matrix value defines detection. Figure 1B–C uses two-sided Mann–Whitney tests with BH adjustment across eight visit comparisons. D–G pool specimens within each visit and group. H uses 10 R and 8 NR patients with both endpoint specimens. Retention divides the intersection by baseline detections. Jaccard divides it by the union. Exact paired Wilcoxon signed-rank tests compare proteins with Kcr within each group, adjusted across both metrics and groups. Overlap does not measure biochemical turnover.

## Selection after model fitting

The exploratory screen requires nominal two-sided P < 0.05 and absolute log2 effect ≥ log2(1.5). For interactions the effect is DID, the change in R minus the change in NR. BH-adjusted P < 0.05 is indicated separately. Adjustment covers all eligible features within each dataset and contrast before display selection. The joint F test has no single direction or fold-change cutoff.

Figure 3C–G uses the largest absolute baseline effects per available dataset and direction among baseline hits with consistent signs across visits. Both groups share the NR baseline reference. H–N uses each group's own baseline. The same follow-up must meet both the between-group and DID screens. There are 120 qualifying feature-visits and 117 distinct features. Rank by largest qualifying absolute DID per feature, then prioritize all three estimable visits with at least three pairs per group per visit within each dataset and direction. Six examples were selected this way. H separately shows the BH-positive interaction. Selection can inflate apparent effects.

Figure 4 contains 2,645 tests and 157 exploratory hits (93 positive, 64 negative). The only BH-positive W12 interaction, MH0422_GL0130076, has only one R and two NR paired observations. No joint interaction passed BH correction. Individual visit associations do not establish predictive performance.

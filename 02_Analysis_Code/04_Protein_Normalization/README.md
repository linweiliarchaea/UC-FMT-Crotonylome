# Parent-protein normalization of Kcr sites

PTM BIO reports feature-wise mean scaling. For each specimen j, the protein measurement is iBAQ from MaxQuant proteinGroups.txt and the site measurement is Intensity from Crotonyl (K)Sites.txt. Each arithmetic mean uses valid measurements of that feature across specimens.

```text
P_rel(i,j) = iBAQ(i,j) / mean_valid(iBAQ(i,*))
K_rel(s,j) = Intensity(s,j) / mean_valid(Intensity(s,*))
K_norm(s,j) = K_rel(s,j) / P_rel(i,j)
```

Here i is the parent of site s in the matched unenriched acquisition. The protocol requires both values in the same sample. Missing measurements yield NA. No imputation was reported. A low denominator can increase uncertainty. Relative Kcr does not measure site occupancy.

The revision uses the supplied corrected values once. Only positive measurements enter log2 models. Do not divide the delivered Kcr matrix by protein abundance again.

## Independent check

Exact accession matching against the exported protein matrix did not recover a positive parent measurement for every positive site value. This check cannot reconstruct protein grouping, pre-export filtering or the original divisor. Reconciliation requires upstream mapping and quantification records. The code here does not infer missing parents.

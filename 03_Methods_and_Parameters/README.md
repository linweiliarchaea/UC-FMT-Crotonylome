# Methods and parameters

## Identification

The laboratory describes PRIDE Cluster, preliminary X! Tandem v2017.02.01 searching against UHGP-90 and reduced microbial search databases for proteins (262,492 entries) and Kcr (126,504 entries). The searches included UniProt human proteins (20,429 entries, accessed 20 December 2023). The initial catalogue primarily covers gut prokaryotes. Unipept v2.2.1 assigns shared peptides at the lowest common ancestor. A reported accession alone cannot prove species specificity.

MaxQuant v1.6.15.0 used Trypsin/P with up to four missed cleavages. Reported Kcr settings include variable lysine crotonylation, fixed cysteine carbamidomethylation, at least seven residues, up to five variable modifications and 20 ppm precursor and fragment tolerances. Protein and peptide–spectrum match FDR thresholds were 1%. The separate site localization threshold was probability >0.75. These are laboratory-reported settings. The original search files are needed for a full audit.

## Differential abundance

See [normalization](../02_Analysis_Code/04_Protein_Normalization/) and [model fitting](../02_Analysis_Code/08_Revision/). Differential BH-adjusted P values concern changes in abundance. They are distinct from identification q values, posterior error probabilities and localization probabilities.

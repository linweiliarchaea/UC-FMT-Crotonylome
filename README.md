# UC-FMT Crotonylome: Analysis Code and Data Availability

Analysis scripts and reproducibility documentation for the longitudinal fecal metaproteomic and lysine-crotonylation (Kcr) study in patients with ulcerative colitis (UC) undergoing fecal microbiota transplantation (FMT).

## Study overview

The study profiles fecal metaproteomes and Kcr-modified peptides at baseline and weeks 1, 8, and 12 after FMT. The manuscript reports 23 participants (13 responders and 10 non-responders) and 87 biological sample-visits.

## Data availability

Raw mass-spectrometry data and associated study data are deposited in the National Omics Data Encyclopedia (NODE), project accession **OEP00006925**.

The GitHub repository provides analysis code, data dictionaries, parameter documentation, and instructions for locating the archived data. It does **not** redistribute restricted raw files, patient-level abundance matrices, or linked clinical metadata. Access to controlled/restricted files is governed by NODE and the data owners.

## Repository contents

- [`02_Analysis_Code/`](02_Analysis_Code/): R scripts and analysis modules.
- [`01_Data_Availability/`](01_Data_Availability/): NODE accession and data-category guidance.
- [`03_Methods_and_Parameters/`](03_Methods_and_Parameters/): methods-derived search and statistical parameter records.
- [`docs/ANALYSIS_CODE_STATUS.md`](docs/ANALYSIS_CODE_STATUS.md): provenance and validation status of scripts.
- [`docs/REVIEWER_GUIDE.md`](docs/REVIEWER_GUIDE.md): navigation guide for reviewers.

## Quick start

1. Install R (version to be specified after confirmation from the original analysis environment).
2. Install the packages listed in the relevant script headers/README files.
3. Obtain authorized input data from NODE project OEP00006925.
4. Prepare the input tables according to the schemas described in `02_Analysis_Code/README.md`.
5. Run input validation before running downstream analyses.

**Important:** scripts marked as draft or template have not yet been validated against the restricted study matrices. Do not interpret them as a complete numerical reproduction until validation status is updated.

## Reproducibility and reporting

The scripts are being organized to distinguish (i) methods explicitly reported in the manuscript, (ii) recovered analysis code, and (iii) newly added reviewer-oriented utilities. Any unresolved implementation details are documented rather than guessed.

## Contact

For questions about the code or data access, contact the corresponding author or the data custodian listed in the manuscript/NODE record.

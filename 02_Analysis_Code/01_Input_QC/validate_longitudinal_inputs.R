#!/usr/bin/env Rscript
# Input validation utility for the public analysis workflow.
# Expected files under data/: metadata.csv, protein_abundance.csv, kcr_abundance.csv
# No patient-level data should be committed to the public repository.

suppressPackageStartupMessages(library(readr))

input_dir <- "data"
required_files <- c("metadata.csv", "protein_abundance.csv", "kcr_abundance.csv")
missing_files <- required_files[!file.exists(file.path(input_dir, required_files))]
if (length(missing_files)) {
  stop("Missing required input file(s): ", paste(missing_files, collapse = ", "),
       ". Place authorized local data files in ./data; do not commit restricted data.")
}

meta <- read_csv(file.path(input_dir, "metadata.csv"), show_col_types = FALSE)
protein <- read_csv(file.path(input_dir, "protein_abundance.csv"), show_col_types = FALSE)
kcr <- read_csv(file.path(input_dir, "kcr_abundance.csv"), show_col_types = FALSE)

need_meta <- c("SampleID", "PatientID", "Group", "Timepoint")
need_abund <- c("FeatureID", "SampleID", "Abundance")
check_cols <- function(x, required, label) {
  absent <- setdiff(required, names(x))
  if (length(absent)) stop(label, " is missing columns: ", paste(absent, collapse = ", "))
}
check_cols(meta, need_meta, "metadata.csv")
check_cols(protein, need_abund, "protein_abundance.csv")
check_cols(kcr, c(need_abund, "ProteinID"), "kcr_abundance.csv")

if (anyDuplicated(meta$SampleID)) stop("metadata.csv has duplicated SampleID values.")
if (anyNA(meta$SampleID) || anyNA(meta$PatientID)) stop("SampleID/PatientID contains missing values.")
if (!all(meta$Group %in% c("R", "NR", "Responder", "Non-responder")))
  stop("Unexpected Group values. Expected R/NR or Responder/Non-responder.")

valid_tp <- c("Baseline", "Week1", "Week8", "Week12", "Week 1", "Week 8", "Week 12")
if (!all(meta$Timepoint %in% valid_tp)) stop("Unexpected Timepoint values; inspect metadata labels.")
if (any(!protein$SampleID %in% meta$SampleID)) warning("Protein matrix contains SampleID absent from metadata.")
if (any(!kcr$SampleID %in% meta$SampleID)) warning("Kcr matrix contains SampleID absent from metadata.")
if (any(!is.finite(as.numeric(protein$Abundance[!is.na(protein$Abundance)]))))
  warning("Protein abundance contains non-finite values.")
if (any(!is.finite(as.numeric(kcr$Abundance[!is.na(kcr$Abundance)]))))
  warning("Kcr abundance contains non-finite values.")

cat("Input structure checks passed. This does not validate biological sample matching, quantification semantics, or normalization.\n")
cat("Metadata rows:", nrow(meta), "\n")
cat("Protein rows:", nrow(protein), "\n")
cat("Kcr rows:", nrow(kcr), "\n")

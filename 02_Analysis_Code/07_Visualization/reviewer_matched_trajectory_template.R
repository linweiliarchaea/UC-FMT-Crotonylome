#!/usr/bin/env Rscript
# Reviewer-requested matched patient-level trajectory plot.
# TEMPLATE ONLY: populate a local table after the exact feature/accession mapping
# and Kcr normalization procedure have been validated.
# Required columns:
# PatientID, SampleID, Group, Timepoint, TaxonAbundance,
# ParentProteinAbundance, RawKcrIntensity, ProteinNormalizedKcr

suppressPackageStartupMessages({library(tidyverse)})

infile <- "data/reviewer_matched_trajectory_input.csv"
outdir <- "results/reviewer_matched_trajectories"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(infile)) stop("Missing local template input: ", infile)

dat <- read_csv(infile, show_col_types = FALSE)
required <- c("PatientID", "SampleID", "Group", "Timepoint", "TaxonAbundance",
              "ParentProteinAbundance", "RawKcrIntensity", "ProteinNormalizedKcr")
missing <- setdiff(required, names(dat))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
if (anyDuplicated(dat[c("PatientID", "Timepoint")]))
  stop("More than one row per PatientID-Timepoint. Resolve feature/sample matching before plotting.")

order_tp <- c("Baseline", "Week1", "Week8", "Week12")
dat <- dat %>% mutate(Timepoint = factor(Timepoint, levels = order_tp))
write_csv(dat %>% count(Group, Timepoint, name = "n_patients"),
          file.path(outdir, "observation_counts.csv"))

for (v in c("TaxonAbundance", "ParentProteinAbundance", "RawKcrIntensity", "ProteinNormalizedKcr")) {
  p <- ggplot(dat, aes(Timepoint, .data[[v]], group = PatientID, color = Group)) +
    geom_line(alpha = 0.35, na.rm = TRUE) +
    geom_point(size = 1.8, na.rm = TRUE) +
    facet_wrap(~Group, scales = "free_y") +
    theme_bw() + labs(title = v, x = NULL, y = v, color = NULL)
  ggsave(file.path(outdir, paste0(v, "_patient_trajectories.pdf")),
         p, width = 7, height = 4.5)
}

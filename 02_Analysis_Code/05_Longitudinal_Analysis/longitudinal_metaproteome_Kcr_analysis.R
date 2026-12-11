# Longitudinal metaproteome / meta-crotonylome analysis
# Inputs:
# data/metadata.csv: SampleID,PatientID,Group (R/NR),Timepoint
# data/protein_abundance.csv: FeatureID,SampleID,Abundance
# data/kcr_abundance.csv: FeatureID,SampleID,Abundance,ProteinID
# Optional data/feature_annotation.csv: FeatureID plus annotation columns
#
# Manuscript statistics:
# Between groups at each time point: Mann-Whitney U (Wilcoxon rank-sum),
# BH correction, FDR < 0.05 and |log2FC| >= log2(1.5).
# Within each response group: Baseline vs Week12, Mann-Whitney U,
# BH correction and the same FC/FDR thresholds.
# Kcr normalization must follow the confirmed processing record. The draft
# ratio operation has deliberately been disabled pending field/mapping audit.

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
})

# ---------------- Configuration ----------------
input_dir <- "data"
out_dir <- "results"
dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)
for (d in c("between_group","within_group","signatures","figures"))
  dir.create(file.path(out_dir,d), showWarnings=FALSE, recursive=TRUE)

timepoints <- c("Baseline","Week1","Week8","Week12")
post_tp <- c("Week1","Week8","Week12")
fdr_cut <- 0.05
lfc_cut <- log2(1.5)
KCR_INPUT_IS_RAW <- FALSE  # Do not change to TRUE: implementation is pending audit.

# ---------------- Import and harmonize metadata ----------------
meta <- read_csv(file.path(input_dir,"metadata.csv"), show_col_types=FALSE) %>%
  mutate(
    Group = recode(as.character(Group),
      "Responder"="R","Non-responder"="NR", .default=as.character(Group)),
    Timepoint = recode(as.character(Timepoint),
      "Week 1"="Week1","Week 8"="Week8","Week 12"="Week12",
      "Post-FMT Week 1"="Week1","Post-FMT Week 8"="Week8",
      "Post-FMT Week 12"="Week12", .default=as.character(Timepoint))
  ) %>% filter(Group %in% c("R","NR"), Timepoint %in% timepoints)

stopifnot(!anyDuplicated(meta$SampleID))
stopifnot(all(c("SampleID","PatientID","Group","Timepoint") %in% names(meta)))

protein <- read_csv(file.path(input_dir,"protein_abundance.csv"),
                    show_col_types=FALSE) %>%
  inner_join(meta, by="SampleID") %>%
  mutate(Abundance=as.numeric(Abundance))

kcr <- read_csv(file.path(input_dir,"kcr_abundance.csv"),
                show_col_types=FALSE) %>%
  inner_join(meta, by="SampleID") %>%
  mutate(Abundance=as.numeric(Abundance))

stopifnot(all(c("FeatureID","SampleID","Abundance") %in% names(protein)))
stopifnot(all(c("FeatureID","SampleID","Abundance","ProteinID") %in% names(kcr)))

# ---------------- Optional Kcr / protein abundance normalization ----------------
# The Methods state that Kcr peptide levels were normalized to the
# corresponding protein abundance. Only do this if input Kcr values are raw.
if (KCR_INPUT_IS_RAW) {
  stop("Kcr normalization is intentionally disabled in this draft. Confirm the original intensity fields, centering/transformation order, parent-protein mapping, and missing/low-denominator rules before implementing the formula. See 04_Protein_Normalization/README.md.")
}

# ---------------- QC ----------------
qc <- meta %>%
  left_join(protein %>% filter(Abundance>0) %>% count(SampleID,name="n_proteins"),
            by="SampleID") %>%
  left_join(kcr %>% filter(Abundance>0) %>% count(SampleID,name="n_Kcr_sites"),
            by="SampleID") %>%
  mutate(across(c(n_proteins,n_Kcr_sites), ~replace_na(.x,0L)))
write_csv(qc,file.path(out_dir,"feature_detection_per_sample.csv"))
write_csv(count(meta,Timepoint,Group,name="n_samples"),
          file.path(out_dir,"sample_counts.csv"))

p_qc <- qc %>% pivot_longer(c(n_proteins,n_Kcr_sites),
                            names_to="FeatureType",values_to="Count") %>%
  ggplot(aes(Timepoint,Count,fill=Group)) +
  geom_boxplot(outlier.shape=NA,position=position_dodge(.8)) +
  geom_jitter(aes(color=Group),
    position=position_jitterdodge(jitter.width=.12,dodge.width=.8),alpha=.6) +
  facet_wrap(~FeatureType,scales="free_y") + theme_bw() +
  labs(x=NULL,y="Detected features")
ggsave(file.path(out_dir,"figures","feature_detection.pdf"),p_qc,
       width=8,height=4.5)

# ---------------- Statistical helper functions ----------------
safe_wilcox <- function(x,y,paired=FALSE) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  if(length(x)<2 || length(y)<2) return(NA_real_)
  tryCatch(wilcox.test(x,y,paired=paired,exact=FALSE)$p.value,
           error=function(e) NA_real_)
}
log2fc_mean <- function(x,y) {
  x <- x[is.finite(x)&x>0]; y <- y[is.finite(y)&y>0]
  if(!length(x)||!length(y)) return(NA_real_)
  log2(mean(x)/mean(y))
}
is_sig <- function(fdr,lfc) !is.na(fdr) & fdr<fdr_cut &
  !is.na(lfc) & abs(lfc)>=lfc_cut

# ---------------- Between-group comparisons: R vs NR per time point ----------------
between_test <- function(dat, label) {
  ans <- map_dfr(timepoints,function(tp) {
    z <- filter(dat,Timepoint==tp)
    map_dfr(unique(z$FeatureID),function(id) {
      a <- filter(z,FeatureID==id,Group=="R") %>% pull(Abundance)
      b <- filter(z,FeatureID==id,Group=="NR") %>% pull(Abundance)
      al <- log2(a[a>0 & is.finite(a)])
      bl <- log2(b[b>0 & is.finite(b)])
      tibble(FeatureID=id,Timepoint=tp,
             n_R=length(al),n_NR=length(bl),
             log2FC=log2fc_mean(a,b),
             pvalue=safe_wilcox(al,bl))
    })
  })
  ans %>% group_by(Timepoint) %>%
    mutate(FDR=p.adjust(pvalue,method="BH")) %>% ungroup() %>%
    mutate(Regulation=case_when(
      is_sig(FDR,log2FC) & log2FC>0 ~ "Up_in_R",
      is_sig(FDR,log2FC) & log2FC<0 ~ "Down_in_R",
      TRUE ~ "Not_significant"),
      FeatureType=label)
}
protein_between <- between_test(protein,"Protein")
kcr_between <- between_test(kcr,"Kcr")
write_csv(protein_between,file.path(out_dir,"between_group","protein_all.csv"))
write_csv(kcr_between,file.path(out_dir,"between_group","Kcr_all.csv"))
write_csv(filter(protein_between,Regulation!="Not_significant"),
          file.path(out_dir,"between_group","protein_significant.csv"))
write_csv(filter(kcr_between,Regulation!="Not_significant"),
          file.path(out_dir,"between_group","Kcr_significant.csv"))

# Volcano plots. Significance uses BH-FDR and the stated FC threshold.
volcano <- function(res,label) {
  for(tp in timepoints) {
    z <- filter(res,Timepoint==tp) %>%
      mutate(y=-log10(pmax(FDR,1e-300)))
    p <- ggplot(z,aes(log2FC,y,color=Regulation)) +
      geom_point(alpha=.75,size=1.5) +
      geom_vline(xintercept=c(-lfc_cut,lfc_cut),linetype=2) +
      geom_hline(yintercept=-log10(fdr_cut),linetype=2) +
      scale_color_manual(values=c(Up_in_R="#D9534F",
        Down_in_R="#2878B5",Not_significant="grey75")) +
      theme_bw() + labs(title=paste(label,"R vs NR:",tp),
        x="log2FC (Responder / Non-responder)",y="-log10(BH FDR)",color=NULL)
    ggsave(file.path(out_dir,"figures",paste0("volcano_",label,"_",tp,".pdf")),
           p,width=5.5,height=4.5)
  }
}
volcano(protein_between,"Protein")
volcano(kcr_between,"Kcr")

# ---------------- Temporal signature classification ----------------
# Baseline-altered: significant at baseline and same direction at W1/W8/W12.
# Treatment-emergent: not significant at baseline, significant at >=1 post-FMT time.
temporal_class <- function(res) {
  w <- res %>% select(FeatureID,Timepoint,log2FC,FDR) %>%
    pivot_wider(names_from=Timepoint,values_from=c(log2FC,FDR),
                names_sep="__")
  for(tp in timepoints) {
    for(v in c("log2FC","FDR")) {
      nm <- paste(v,tp,sep="__")
      if(!nm %in% names(w)) w[[nm]] <- NA_real_
    }
  }
  w %>% mutate(
    base_sig=is_sig(FDR__Baseline,log2FC__Baseline),
    same_direction=sign(log2FC__Baseline)==sign(log2FC__Week1) &
      sign(log2FC__Baseline)==sign(log2FC__Week8) &
      sign(log2FC__Baseline)==sign(log2FC__Week12),
    post_sig=is_sig(FDR__Week1,log2FC__Week1) |
      is_sig(FDR__Week8,log2FC__Week8) |
      is_sig(FDR__Week12,log2FC__Week12),
    SignatureClass=case_when(
      base_sig & same_direction ~ "Baseline_altered",
      !base_sig & post_sig ~ "Treatment_emergent",
      TRUE ~ "Other"))
}
protein_temporal <- temporal_class(protein_between)
kcr_temporal <- temporal_class(kcr_between)
write_csv(protein_temporal,file.path(out_dir,"signatures","protein_temporal.csv"))
write_csv(kcr_temporal,file.path(out_dir,"signatures","Kcr_temporal.csv"))

# ---------------- Within-group Baseline vs Week12 ----------------
# The manuscript reports Mann-Whitney U for this comparison.
# This unpaired test reproduces the written Methods.
within_test <- function(dat,label) {
  map_dfr(c("R","NR"),function(gr) {
    z <- filter(dat,Group==gr,Timepoint %in% c("Baseline","Week12"))
    map_dfr(unique(z$FeatureID),function(id) {
      a <- filter(z,FeatureID==id,Timepoint=="Week12") %>% pull(Abundance)
      b <- filter(z,FeatureID==id,Timepoint=="Baseline") %>% pull(Abundance)
      al <- log2(a[a>0 & is.finite(a)])
      bl <- log2(b[b>0 & is.finite(b)])
      tibble(FeatureID=id,Group=gr,n_Baseline=length(bl),
        n_Week12=length(al),log2FC=log2fc_mean(a,b),
        pvalue=safe_wilcox(al,bl))
    }) %>% mutate(FDR=p.adjust(pvalue,method="BH"))
  }) %>% mutate(Regulation=case_when(
    is_sig(FDR,log2FC)&log2FC>0 ~ "Up_at_Week12",
    is_sig(FDR,log2FC)&log2FC<0 ~ "Down_at_Week12",
    TRUE ~ "Not_significant"),FeatureType=label)
}
protein_within <- within_test(protein,"Protein")
kcr_within <- within_test(kcr,"Kcr")
write_csv(protein_within,file.path(out_dir,"within_group","protein_unpaired.csv"))
write_csv(kcr_within,file.path(out_dir,"within_group","Kcr_unpaired.csv"))

# Optional paired sensitivity analysis by PatientID (not the primary
# method stated in the paper). This is useful because the design is longitudinal.
within_paired <- function(dat,label) {
  map_dfr(c("R","NR"),function(gr) {
    z <- filter(dat,Group==gr,Timepoint %in% c("Baseline","Week12"))
    map_dfr(unique(z$FeatureID),function(id) {
      w <- filter(z,FeatureID==id) %>%
        select(PatientID,Timepoint,Abundance) %>%
        pivot_wider(names_from=Timepoint,values_from=Abundance) %>%
        filter(is.finite(Baseline),Baseline>0,is.finite(Week12),Week12>0)
      p <- if(nrow(w)>=2) safe_wilcox(log2(w$Week12),log2(w$Baseline),TRUE) else NA_real_
      tibble(FeatureID=id,Group=gr,n_pairs=nrow(w),
             log2FC=log2fc_mean(w$Week12,w$Baseline),pvalue=p)
    }) %>% mutate(FDR=p.adjust(pvalue,method="BH"))
  }) %>% mutate(FeatureType=label)
}
write_csv(within_paired(protein,"Protein"),
          file.path(out_dir,"within_group","protein_paired_sensitivity.csv"))
write_csv(within_paired(kcr,"Kcr"),
          file.path(out_dir,"within_group","Kcr_paired_sensitivity.csv"))

# ---------------- Response-specific and opposite regulation ----------------
# R-only significant = responder-specific; NR-only = non-responder-specific;
# both significant with opposite directions = oppositely regulated.
group_signature <- function(w,label) {
  z <- w %>% select(FeatureID,Group,log2FC,FDR) %>%
    pivot_wider(names_from=Group,values_from=c(log2FC,FDR),names_sep="__")
  z %>% mutate(
    R_sig=is_sig(FDR__R,log2FC__R),
    NR_sig=is_sig(FDR__NR,log2FC__NR),
    SignatureClass=case_when(
      R_sig & !NR_sig ~ "Responder_specific",
      !R_sig & NR_sig ~ "Non_responder_specific",
      R_sig & NR_sig & sign(log2FC__R)!=sign(log2FC__NR) ~ "Oppositely_regulated",
      R_sig & NR_sig ~ "Shared_same_direction",
      TRUE ~ "Not_significant"),
    FeatureType=label)
}
protein_groupsig <- group_signature(protein_within,"Protein")
kcr_groupsig <- group_signature(kcr_within,"Kcr")
write_csv(protein_groupsig,file.path(out_dir,"signatures","protein_response_signatures.csv"))
write_csv(kcr_groupsig,file.path(out_dir,"signatures","Kcr_response_signatures.csv"))

# Figure-4-like scatter: R and NR log2FC (Week12 vs Baseline).
plot_group_signature <- function(z,label) {
  p <- ggplot(z,aes(log2FC__R,log2FC__NR,color=SignatureClass)) +
    geom_point(alpha=.75,size=1.6) +
    geom_vline(xintercept=c(-lfc_cut,lfc_cut),linetype=2) +
    geom_hline(yintercept=c(-lfc_cut,lfc_cut),linetype=2) +
    scale_color_manual(values=c(Responder_specific="#D9534F",
      Non_responder_specific="#2878B5",Oppositely_regulated="#2CA25F",
      Shared_same_direction="#8C6BB1",Not_significant="grey80")) +
    theme_bw() + labs(title=paste(label,"group-specific regulation"),
      x="log2FC (Week12 vs Baseline), responders",
      y="log2FC (Week12 vs Baseline), non-responders",color=NULL)
  ggsave(file.path(out_dir,"figures",paste0("response_scatter_",label,".pdf")),
         p,width=6.5,height=5.5)
}
plot_group_signature(protein_groupsig,"Protein")
plot_group_signature(kcr_groupsig,"Kcr")

# ---------------- Trajectory plots for temporal signatures ----------------
plot_trajectories <- function(dat,cl,label,class_name,top_n=20) {
  ids <- cl %>% filter(SignatureClass==class_name) %>%
    pull(FeatureID) %>% head(top_n)
  if(!length(ids)) return(invisible(NULL))
  z <- dat %>% filter(FeatureID %in% ids,Abundance>0) %>%
    mutate(log2Abundance=log2(Abundance)) %>%
    group_by(FeatureID,Group,Timepoint) %>%
    summarise(mean=mean(log2Abundance,na.rm=TRUE),
      se=sd(log2Abundance,na.rm=TRUE)/sqrt(sum(is.finite(log2Abundance))),
      .groups="drop")
  p <- ggplot(z,aes(Timepoint,mean,color=Group,group=Group)) +
    geom_line() + geom_point() +
    geom_errorbar(aes(ymin=mean-se,ymax=mean+se),width=.12) +
    facet_wrap(~FeatureID,scales="free_y") + theme_bw() +
    labs(title=paste(label,class_name),x=NULL,y="Mean log2 abundance")
  ggsave(file.path(out_dir,"figures",
    paste0("trajectory_",label,"_",class_name,".pdf")),p,width=10,height=7)
}
plot_trajectories(protein,protein_temporal,"Protein","Baseline_altered")
plot_trajectories(protein,protein_temporal,"Protein","Treatment_emergent")
plot_trajectories(kcr,kcr_temporal,"Kcr","Baseline_altered")
plot_trajectories(kcr,kcr_temporal,"Kcr","Treatment_emergent")

# ---------------- Heatmaps (visualization only; row-wise Z score) ----------------
heatmap_features <- function(dat,res,file_name,n=50) {
  ids <- res %>% filter(!is.na(FDR)) %>% arrange(FDR) %>%
    distinct(FeatureID) %>% slice_head(n=n) %>% pull(FeatureID)
  m <- dat %>% filter(FeatureID %in% ids,Abundance>0) %>%
    mutate(value=log2(Abundance)) %>%
    select(FeatureID,SampleID,value) %>%
    pivot_wider(names_from=SampleID,values_from=value) %>%
    column_to_rownames("FeatureID") %>% as.matrix()
  if(nrow(m)<2 || ncol(m)<2) return(invisible(NULL))
  m <- t(scale(t(m))); m[!is.finite(m)] <- 0
  ann <- meta %>% select(SampleID,Group,Timepoint) %>% distinct() %>%
    column_to_rownames("SampleID")
  ann <- ann[colnames(m),,drop=FALSE]
  pdf(file.path(out_dir,"figures",file_name),width=10,height=8)
  pheatmap(m,annotation_col=ann,show_colnames=FALSE,
           main="Selected features (row Z-score)")
  dev.off()
}
heatmap_features(protein,protein_between,"protein_heatmap.pdf")
heatmap_features(kcr,kcr_between,"Kcr_heatmap.pdf")

# ---------------- Annotation joins and summary ----------------
ann_file <- file.path(input_dir,"feature_annotation.csv")
if(file.exists(ann_file)) {
  ann <- read_csv(ann_file,show_col_types=FALSE)
  write_csv(left_join(protein_between,ann,by="FeatureID"),
    file.path(out_dir,"between_group","protein_results_annotated.csv"))
  write_csv(left_join(kcr_between,ann,by="FeatureID"),
    file.path(out_dir,"between_group","Kcr_results_annotated.csv"))
  write_csv(left_join(protein_groupsig,ann,by="FeatureID"),
    file.path(out_dir,"signatures","protein_signatures_annotated.csv"))
  write_csv(left_join(kcr_groupsig,ann,by="FeatureID"),
    file.path(out_dir,"signatures","Kcr_signatures_annotated.csv"))
}

summary <- bind_rows(
  protein_between %>% count(Timepoint,Regulation) %>% mutate(FeatureType="Protein"),
  kcr_between %>% count(Timepoint,Regulation) %>% mutate(FeatureType="Kcr")
) %>% select(FeatureType,Timepoint,Regulation,n)
write_csv(summary,file.path(out_dir,"analysis_summary.csv"))
capture.output(sessionInfo(),file=file.path(out_dir,"R_sessionInfo.txt"))

message("Completed. Results saved in: ",normalizePath(out_dir))

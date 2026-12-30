# Independent reconstruction of the revised model, one dataset per run.
# Rscript refit.R samples.csv feature_matrix.tsv dataset new_output_directory
suppressPackageStartupMessages(library(limma))
args <- commandArgs(TRUE)
stopifnot(length(args)==4)
m <- read.csv(args[1], stringsAsFactors=FALSE)
a <- read.delim(args[2], check.names=FALSE, quote="", stringsAsFactors=FALSE)
ds <- args[3]
stopifnot(ds %in% c("host_Kcr","microbiome_Kcr","host_protein","microbiome_protein"),
          !anyDuplicated(m$Sample_ID), !anyDuplicated(m[c("Patient_ID","week")]),
          !anyNA(m[c("Patient_ID","Sample_ID","Response","week")]),
          all(m$Response %in% c("Responder","Non-responder")),
          all(m$week %in% c(0,1,8,12)), all(m$Sample_ID %in% names(a)),
          "Feature" %in% names(a), !anyDuplicated(a$Feature), !anyNA(a$Feature))
id <- m$Patient_ID
stopifnot(all(tapply(m$Response,id,function(x) length(unique(x)))==1))
cell <- paste0(ifelse(m$Response=="Responder","R","NR"),"_W",m$week)
lev <- paste0(rep(c("R","NR"),each=4),"_W",c(0,1,8,12))
X <- model.matrix(~0+factor(cell,levels=lev))
colnames(X) <- lev
stopifnot(all(colSums(X)>=3))
y <- as.matrix(a[,m$Sample_ID])
rownames(y) <- a$Feature
stopifnot(is.numeric(y), all(is.na(y) | (is.finite(y) & y>=0)))
y[y==0] <- NA
y <- log2(y)
counts <- (!is.na(y)) %*% X
df <- rowSums(counts)-rowSums(counts>0)
keep <- df>=2 & rowSums(counts>=3)>=2
y <- y[keep,,drop=FALSE]
counts <- counts[keep,,drop=FALSE]
colnames(counts) <- paste0("n_",lev)
rho <- duplicateCorrelation(y,X,block=id)$consensus.correlation
stopifnot(is.finite(rho),dir.create(args[4],recursive=TRUE))
fit <- lmFit(y,X,block=id,correlation=rho)
B <- diag(8)
colnames(B) <- lev
L <- list()
for (w in c(0,1,8,12)) {
    getCell <- function(g,t) B[,paste0(g,"_W",t)]
    L[[paste0("R_vs_NR_W",w)]] <- getCell("R",w)-getCell("NR",w)
    if (w==0) next
    delta <- function(g) getCell(g,w)-getCell(g,0)
    for (g in c("R","NR")) {
        L[[paste0(g,"_W",w,"_vs_W0")]] <- delta(g)
        pre <- which(cell==paste0(g,"_W0"))
        post <- which(cell==paste0(g,"_W",w))
        shared <- intersect(id[pre],id[post])
        i <- pre[match(shared,id[pre])]
        j <- post[match(shared,id[post])]
        pairs <- rowSums(!is.na(y[,i,drop=FALSE]) & !is.na(y[,j,drop=FALSE]))
        counts <- cbind(counts,pairs)
        colnames(counts)[ncol(counts)] <- paste0("pairs_",g,"_W",w,"_vs_W0")
    }
    L[[paste0("DID_W",w,"_vs_W0")]] <- delta("R")-delta("NR")
}
L <- do.call(cbind,L)
rownames(L) <- lev
export <- function(key,C) {
    need <- rowSums(abs(C))>0
    ok <- rowSums(counts[,which(need),drop=FALSE]<3)==0 & fit$df.residual>=2
    if (!any(ok)) return(NULL)
    # With disjoint group-by-visit cells, estimate each eligible contrast family.
    z <- eBayes(contrasts.fit(fit[ok,],C))
    tab <- topTable(z,coef=seq_len(ncol(C)),number=Inf,sort.by="none",
                    confint=ncol(C)==1,adjust.method="BH")
    stopifnot(identical(rownames(tab),rownames(counts)[ok]))
    data.frame(dataset=ds,Contrast=key,Feature=rownames(tab),tab,
               counts[ok,,drop=FALSE],check.names=FALSE)
}
for (key in colnames(L)) {
    tab <- export(key,L[,key,drop=FALSE])
    if (!is.null(tab)) write.csv(tab,file.path(args[4],paste0(key,".csv")),row.names=FALSE)
}
joint <- export("Global_interaction",L[,startsWith(colnames(L),"DID_"),drop=FALSE])
if (!is.null(joint)) write.csv(joint,file.path(args[4],"Global_interaction.csv"),row.names=FALSE)
capture.output(rho,sessionInfo(),file=file.path(args[4],"session.txt"))

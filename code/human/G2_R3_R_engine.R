#!/usr/bin/env Rscript
# Frozen by G2_R3 Python launcher. R version, edgeR, limma and statmod recorded.
# No package installation, network requests, implicit resampling, or sample deletion.
options(stringsAsFactors=FALSE)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 1L) stop("REFUSE_R_MODE_MISSING")
mode <- args[[1]]
for (pkg in c("edgeR", "limma", "statmod")) {
  if (!requireNamespace(pkg, quietly=TRUE)) stop(paste0("HOLD_R_PACKAGE_MISSING:", pkg))
}
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(limma))

run_ql <- function(mat, synthetic=FALSE) {
  stopifnot(is.matrix(mat), ncol(mat)==6L, !anyNA(mat), all(mat>=0))
  group <- factor(c(rep("CTRL",3L),rep("ETOH",3L)),levels=c("CTRL","ETOH"))
  design <- model.matrix(~ group)
  stopifnot(identical(colnames(design),c("(Intercept)","groupETOH")),qr(design)$rank==2L)
  y <- edgeR::DGEList(counts=mat,group=group)
  keep <- edgeR::filterByExpr(y,design=design,min.count=10,min.total.count=15)
  minimum <- if (synthetic) 100L else 2000L
  if (sum(keep)<minimum) stop(paste0("HOLD_TOO_FEW_GENES_AFTER_FILTER:",sum(keep)))
  y <- y[keep,,keep.lib.sizes=FALSE]
  y <- edgeR::calcNormFactors(y,method="TMM")
  if (packageVersion("edgeR")>=package_version("4.0.0")) {
    fit <- edgeR::glmQLFit(y,design,robust=TRUE,legacy=FALSE)
    branch <- "EDGER4_ADJUSTED_QL_ROBUST"
  } else {
    y <- edgeR::estimateDisp(y,design,robust=TRUE)
    fit <- edgeR::glmQLFit(y,design,robust=TRUE)
    branch <- "EDGER3_LEGACY_QL_ROBUST"
  }
  qlf <- edgeR::glmQLFTest(fit,coef="groupETOH")
  required <- c("logFC","logCPM","F","PValue")
  if (!all(required %in% colnames(qlf$table))) stop("REFUSE_EDGER_REQUIRED_COLUMNS")
  if (anyNA(qlf$table[,required]) || any(!is.finite(as.matrix(qlf$table[,required]))))
    stop("REFUSE_NONFINITE_EDGER_RESULTS")
  if (any(qlf$table$PValue<0 | qlf$table$PValue>1)) stop("REFUSE_PVALUE_RANGE")
  allres <- data.frame(ensembl_gene_id=rownames(qlf$table),
                       logFC=as.numeric(qlf$table$logFC),
                       logCPM=as.numeric(qlf$table$logCPM),
                       QL_F=as.numeric(qlf$table$F),
                       PValue=as.numeric(qlf$table$PValue),
                       genomewide_BH_FDR=stats::p.adjust(qlf$table$PValue,"BH"),
                       stringsAsFactors=FALSE,check.names=FALSE)
  if (anyDuplicated(allres$ensembl_gene_id)) stop("REFUSE_DUPLICATE_TESTED_IDS")
  if (length(unique(rownames(mat)))!=nrow(mat)) stop("REFUSE_DUPLICATE_MATRIX_IDS")
  return(list(results=allres,keep=keep,y=y,design=design,branch=branch,
              group=group,fit=fit))
}

if (mode=="selftest") {
  set.seed(713)
  sim <- matrix(stats::rnbinom(600L*6L,mu=35,size=12),nrow=600L,ncol=6L)
  rownames(sim) <- sprintf("GENE%05d",seq_len(nrow(sim)))
  colnames(sim) <- c("Ctrl1","Ctrl2","Ctrl3","E17_1","E17_2","E17_3")
  sim[1:30,4:6] <- sim[1:30,4:6]+50L
  res <- run_ql(sim,synthetic=TRUE)
  stopifnot(nrow(res$results)>100L,all(res$results$genomewide_BH_FDR>=0),
            all(res$results$genomewide_BH_FDR<=1),
            ncol(res$design)==2L,length(res$keep)==600L)
  cat("R_ENGINE_SELFTEST=PASS\n")
  cat("EDGER_VERSION=",as.character(packageVersion("edgeR")),"\n",sep="")
  cat("EDGER_BRANCH=",res$branch,"\n",sep="")
  quit(save="no",status=0L)
}

if (mode!="execute" || length(args)!=4L) stop("REFUSE_R_ENGINE_ARGS")
count_file <- args[[2]]
g1_target_file <- args[[3]]
out <- args[[4]]
if (!dir.exists(out)) stop("REFUSE_R_STAGING_MISSING")
con <- gzfile(count_file,open="rt")
dat <- read.csv(con,header=TRUE,check.names=FALSE,
                colClasses=c("character",rep("integer",6L)),
                na.strings=character(0),stringsAsFactors=FALSE)
close(con)
expected_header <- c("gene_id","Ctrl1","Ctrl2","Ctrl3","E17_1","E17_2","E17_3")
if (!identical(names(dat),expected_header) || nrow(dat)!=58735L)
  stop("REFUSE_R_SOURCE_MATRIX_HEADER_OR_ROWS")
mat <- as.matrix(dat[,2:7,drop=FALSE])
if (anyNA(mat) || any(mat<0)) stop("REFUSE_MATRIX_MISSING_OR_NEGATIVE")
stable_ids <- sub("\\.[0-9]+$","",dat$gene_id)
if (anyDuplicated(stable_ids)) stop("REFUSE_STABLE_ID_DUPLICATES")
rownames(mat) <- stable_ids
colnames(mat) <- expected_header[-1L]
expected_libs <- c(18753247,17560864,18579208,17331532,19266076,17727912)
if (!identical(as.numeric(colSums(mat)),as.numeric(expected_libs)))
  stop("REFUSE_R_LIBRARY_TOTAL_MISMATCH_G2_R1")

res <- run_ql(mat)
allres <- res$results
if (!identical(colnames(res$y$counts),expected_header[-1L]))
  stop("REFUSE_R_GROUP_ORDER")

# Full genome-wide p-value family includes every retained and tested gene.
genome_out <- gzfile(file.path(out,"G2_R3_genomewide_edgeR_QL.tsv.gz"),open="wt")
write.table(allres,genome_out,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
close(genome_out)

panel <- read.delim(g1_target_file,sep="\t",header=TRUE,quote="",
                    stringsAsFactors=FALSE,check.names=FALSE)
needed_panel <- c("module","gene","mapping_status","matched_gene_id","total_raw_counts")
if (nrow(panel)!=22L || !all(needed_panel %in% names(panel)) ||
    !all(panel$mapping_status=="MAPPED_EXACT_SINGLE_GENE"))
  stop("REFUSE_R_G1_PANEL_SCHEMA_OR_STATUS")
if (anyDuplicated(panel$matched_gene_id)) stop("REFUSE_R_DUPLICATE_PANEL_ID")
if (!all(panel$matched_gene_id %in% rownames(mat))) stop("REFUSE_R_PANEL_ID_ABSENT")
selected <- match(panel$matched_gene_id,allres$ensembl_gene_id)
pass <- !is.na(selected)
if (sum(pass)<8L || !isTRUE(pass[panel$gene=="CAMK2D"]))
  stop("HOLD_CORE_TARGETS_INSUFFICIENT_AFTER_FILTER")
output_panel <- data.frame(module=panel$module,gene=panel$gene,
                           ensembl_gene_id=panel$matched_gene_id,
                           total_raw_counts=panel$total_raw_counts,
                           tested_after_filter=pass,
                           model_logFC=rep(NA_real_,nrow(panel)),
                           model_logCPM=rep(NA_real_,nrow(panel)),
                           QL_F=rep(NA_real_,nrow(panel)),
                           PValue=rep(NA_real_,nrow(panel)),
                           genomewide_BH_FDR=rep(NA_real_,nrow(panel)),
                           target_family_BH_FDR=rep(NA_real_,nrow(panel)))
for (col in c("model_logFC","model_logCPM","QL_F","PValue","genomewide_BH_FDR")) {
  src <- switch(col, model_logFC="logFC",model_logCPM="logCPM",
                QL_F="QL_F",PValue="PValue",genomewide_BH_FDR="genomewide_BH_FDR")
  output_panel[pass,col] <- allres[selected[pass],src]
}
# Secondary adjustment across the prespecified *testable* targets only.
# This is NOT interchangeable with genome-wide FDR.
output_panel$target_family_BH_FDR[pass] <- stats::p.adjust(output_panel$PValue[pass],"BH")
write.table(output_panel,file.path(out,"G2_R3_22_target_edgeR_QL.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE,na="NA")

normalization <- data.frame(sample=expected_header[-1],
   condition=as.character(res$group),
   full_matrix_library_total=expected_libs,
   filtered_library_total=as.numeric(res$y$samples$lib.size),
   TMM_normalization_factor=as.numeric(res$y$samples$norm.factors),
   effective_filtered_library_size=as.numeric(res$y$samples$lib.size * res$y$samples$norm.factors))
write.table(normalization,file.path(out,"G2_R3_TMM_normalization.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
designtab <- data.frame(sample=expected_header[-1],condition=as.character(res$group),
                        intercept=as.numeric(res$design[,1]),ethanol_effect=as.numeric(res$design[,2]))
write.table(designtab,file.path(out,"G2_R3_design_matrix.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)

summary <- data.frame(metric=c(
   "source","source_samples","control_n","ethanol_n","original_gene_rows",
   "filtered_genes_tested","gene_rows_filtered_out","targets_in_panel","targets_tested",
   "targets_filtered_out","genomewide_fdr_lt_0p05_n","target_family_bh_lt_0p05_n",
   "edgeR_version","limma_version","statmod_version","R_version","edger_model_branch",
   "normalization","testing","design_coefficient","independent_unit"),
   value=c("GSE218604",6,3,3,nrow(mat),nrow(allres),nrow(mat)-nrow(allres),
     22L,sum(pass),sum(!pass),sum(allres$genomewide_BH_FDR<0.05),
     sum(output_panel$target_family_BH_FDR<0.05,na.rm=TRUE),
     as.character(packageVersion("edgeR")),as.character(packageVersion("limma")),
     as.character(packageVersion("statmod")),as.character(getRversion()),
     res$branch,"TMM","edgeR_QL_F_test_BH","groupETOH_minus_CTRL","cardiac_culture_not_donor"),
   stringsAsFactors=FALSE)
write.table(summary,file.path(out,"G2_R3_statistics.tsv"),
            sep="\t",quote=FALSE,row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,"G2_R3_R_sessionInfo.txt"))
cat("R_ENGINE_STATUS=PASS_MODEL_ESTIMATED_REQUIRES_BIOLOGICAL_REVIEW\n")
cat("R_EDGER_VERSION=",as.character(packageVersion("edgeR")),"\n",sep="")
cat("R_EDGER_BRANCH=",res$branch,"\n",sep="")
cat("R_GENES_TESTED=",nrow(allres),"\n",sep="")
cat("R_GENOMEWIDE_FDR_LT_0P05=",sum(allres$genomewide_BH_FDR<0.05),"\n",sep="")
cat("R_TARGETS_TESTED=",sum(pass),"/22\n",sep="")
for (gene in c("CAMK2D","CCL2","NPPA","NPR1","LAMP2","HSPA8")) {
  row <- output_panel[output_panel$gene==gene,,drop=FALSE]
  fm <- function(x) if (is.na(x)) "NA" else formatC(x,digits=7,format="g")
  cat(paste0("TARGET=",gene,";TESTED=",row$tested_after_filter,
    ";MODELED_LOGFC=",fm(row$model_logFC),
    ";PVALUE=",fm(row$PValue),
    ";GENOMEWIDE_FDR=",fm(row$genomewide_BH_FDR),
    ";TARGET_FAMILY_FDR=",fm(row$target_family_BH_FDR),"\n"))
}

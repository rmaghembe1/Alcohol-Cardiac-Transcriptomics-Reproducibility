# R10_R8_R1_P2: protocol v2; run only through verified, explicitly authorized launcher.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L, identical(args[3], 'C1_C2_S1_ONLY'))
out <- normalizePath(args[1], mustWork=TRUE)
root <- normalizePath(args[2], mustWork=TRUE)
inside <- function(p) startsWith(normalizePath(p,mustWork=TRUE),paste0(root,'/'))
stopifnot(as.character(getRversion())=='4.4.3', inside(R.home()), all(vapply(.libPaths(),inside,logical(1))))
suppressPackageStartupMessages(library(DESeq2))
for (p in c('DESeq2','ggplot2','GenomeInfoDbData')) stopifnot(inside(find.package(p)))
stopifnot(as.character(packageVersion('DESeq2'))=='1.46.0',
          as.character(packageVersion('ggplot2'))=='4.0.3',
          as.character(packageVersion('GenomeInfoDbData'))=='1.2.13')
options(warn=1, digits=16, stringsAsFactors=FALSE)
write_tsv <- function(x,f) write.table(x,file=file.path(out,f),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo_start.txt'))
meta <- read.delim(file.path(out,'design.tsv'),check.names=FALSE,quote='',comment.char='')
raw <- read.delim(file.path(out,'counts.tsv'),check.names=FALSE,quote='',comment.char='',na.strings=character(),colClasses=c('character',rep('integer',14)))
stopifnot(nrow(raw)==23930L,ncol(raw)==15L,nrow(meta)==14L,
          identical(names(raw)[-1],meta$sample_id),!anyDuplicated(raw$Gene),!anyNA(raw),
          all(nzchar(raw$Gene)),all(meta$primary_include==1L))
counts <- as.matrix(raw[,-1]); rownames(counts)<-raw$Gene
stopifnot(is.integer(counts),all(counts>=0L),!anyDuplicated(meta$sample_id))
rownames(meta)<-meta$sample_id
ids1 <- meta$sample_id[meta$primary_stratum=='C1']
ids2 <- meta$sample_id[meta$primary_stratum=='C2']
idsS <- meta$sample_id[meta$same_chip_C1_include==1L]
stopifnot(length(ids1)==7L,length(ids2)==7L,length(idsS)==6L,
          setequal(setdiff(ids1,idsS),'ConSal2'),all(meta[idsS,'chip']=='S5X-312'),
          all(meta[ids2,'chip']=='S5X-313'),sum(meta[ids1,'ethanol'])==4L,
          sum(meta[ids2,'ethanol'])==4L,sum(meta[idsS,'ethanol'])==4L)
panel <- strsplit('Camk2d Ryr2 Atp2a2 Pln Calm1 Calm2 Calm3 Nppa Npr1 Prkg1 Rgs2 Nppb Ccl2 Ccr2 Nfkbia Il6 Tnf Il1b Nlrp3 Lamp2 Hspa8 Stub1',' ')[[1]]
stopifnot(length(panel)==22L,setequal(setdiff(panel,rownames(counts)),c('Calm3','Hspa8')))
write_tsv(data.frame(sample_id=colnames(counts),chip=meta[colnames(counts),'chip'],assigned_count_sum=colSums(counts),genes_gt0=colSums(counts>0L),genes_ge10=colSums(counts>=10L),zero_fraction=colMeans(counts==0L)),'sample_raw_qc.tsv')
keep1 <- rowSums(counts[,ids1,drop=FALSE]>=10L)>=3L
keep2 <- rowSums(counts[,ids2,drop=FALSE]>=10L)>=3L
write_tsv(data.frame(gene=rownames(counts),C1_prefilter=keep1,C2_prefilter=keep2,S1_prefilter=keep1),'frozen_prefilter_universes.tsv')
fit_one <- function(tag,ids,keep) {
  message('BEGIN_CONTRAST=',tag)
  cts <- counts[keep,ids,drop=FALSE]
  m <- meta[ids,,drop=FALSE]
  m$ethanol <- factor(ifelse(m$ethanol==1L,'ethanol','saline'),levels=c('saline','ethanol'))
  mm <- model.matrix(~ethanol,data=m)
  stopifnot(qr(mm)$rank==2L,identical(rownames(m),colnames(cts)),sum(keep)>1L)
  dds <- DESeqDataSetFromMatrix(countData=cts,colData=m,design=~ethanol)
  # The standard ratio normalization is mandatory. No poscounts fallback.
  dds <- estimateSizeFactors(dds,type='ratio')
  stopifnot(all(is.finite(sizeFactors(dds))),all(sizeFactors(dds)>0))
  dds <- DESeq(dds,test='Wald',fitType='parametric',sfType='ratio',betaPrior=FALSE,
               minReplicatesForReplace=Inf,parallel=FALSE,quiet=FALSE)
  stopifnot('ethanol_ethanol_vs_saline' %in% resultsNames(dds))
  con <- c('ethanol','ethanol','saline')
  res <- results(dds,contrast=con,alpha=0.05,independentFiltering=TRUE)
  # This alternate extraction is used ONLY to distinguish Cook-masked P values.
  # Its alternative P values are never reported or included in any testing family.
  unmasked <- results(dds,contrast=con,alpha=0.05,independentFiltering=FALSE,cooksCutoff=FALSE)
  stopifnot(identical(rownames(res),rownames(cts)),identical(rownames(unmasked),rownames(cts)))
  g <- as.data.frame(res)
  status <- ifelse(rowSums(cts)==0L,'ALL_ZERO',
                   ifelse(is.na(g$pvalue)&!is.na(unmasked$pvalue),'COOKS_MASKED',
                          ifelse(is.na(g$pvalue),'RAW_P_NA_OTHER',
                                 ifelse(is.na(g$padj),'INDEPENDENT_FILTERED','BH_AVAILABLE'))))
  stopifnot(all(is.na(g$pvalue)|is.finite(g$pvalue)),all(is.na(g$padj)|is.finite(g$padj)))
  f <- data.frame(gene=rownames(counts),prefilter_keep=keep,status=rep('PREFILTERED',nrow(counts)),
                  baseMean=NA_real_,log2FC=NA_real_,SE=NA_real_,Wald_stat=NA_real_,raw_P=NA_real_,GW_BH=NA_real_,
                  Wald95_lower=NA_real_,Wald95_upper=NA_real_,panel_BH=NA_real_,primary_joint_rawP_BH=NA_real_)
  f$status[keep] <- status
  f[keep,c('baseMean','log2FC','SE','Wald_stat','raw_P','GW_BH')] <- g[,c('baseMean','log2FoldChange','lfcSE','stat','pvalue','padj')]
  # Interval is model-based, not a simultaneous or multiplicity-adjusted interval.
  f$Wald95_lower <- f$log2FC-qnorm(0.975)*f$SE
  f$Wald95_upper <- f$log2FC+qnorm(0.975)*f$SE
  ti <- which(f$gene %in% panel & !is.na(f$raw_P))
  f$panel_BH[ti] <- p.adjust(f$raw_P[ti],method='BH')
  md <- S4Vectors::metadata(res)
  threshold <- if(length(md$filterThreshold)) as.numeric(md$filterThreshold)[1] else NA_real_
  rawm <- sum(!is.na(f$raw_P)); adjm <- sum(!is.na(f$GW_BH))
  stopifnot(rawm>0L)
  threshold_m <- if(is.finite(threshold)) sum(!is.na(f$raw_P)&!is.na(f$baseMean)&f$baseMean>=threshold) else NA_integer_
  realized_fit <- attr(dispersionFunction(dds),'fitType')
  stopifnot(length(realized_fit)==1L)
  family <- data.frame(contrast=tag,samples=length(ids),saline=sum(m$ethanol=='saline'),ethanol=sum(m$ethanol=='ethanol'),
                       prefilter_genes=sum(keep),raw_P_available=rawm,GW_BH_available=adjm,
                       independent_filter_threshold=threshold,raw_P_at_or_above_filter_threshold=threshold_m,independent_filtered=sum(f$status=='INDEPENDENT_FILTERED'),
                       cooks_masked=sum(f$status=='COOKS_MASKED'),raw_P_NA_other=sum(f$status=='RAW_P_NA_OTHER'),
                       all_zero=sum(f$status=='ALL_ZERO'),panel_m=length(ti),
                       realized_dispersion_fit=as.character(realized_fit),
                       GW_FDR_lt_0_05=sum(f$GW_BH<0.05,na.rm=TRUE),panel_FDR_lt_0_05=sum(f$panel_BH<0.05,na.rm=TRUE))
  write_tsv(f,paste0(tag,'_model_results_before_combined_BH.tsv'))
  write_tsv(family,paste0(tag,'_family_summary.tsv'))
  write_tsv(data.frame(sample_id=ids,chip=m$chip,ethanol=m$ethanol,size_factor=sizeFactors(dds)),paste0(tag,'_size_factors.tsv'))
  mc <- as.data.frame(S4Vectors::mcols(dds))
  v <- function(n) if(n %in% names(mc)) mc[[n]] else rep(NA,nrow(cts))
  write_tsv(data.frame(gene=rownames(cts),dispersion=dispersions(dds),disp_gene_est=v('dispGeneEst'),disp_fit=v('dispFit'),disp_MAP=v('dispMAP'),disp_outlier=v('dispOutlier'),max_cooks=v('maxCooks'),beta_conv=v('betaConv')),paste0(tag,'_dispersion_cooks_diagnostics.tsv'))
  write_tsv(data.frame(gene=rownames(cts),as.data.frame(DESeq2::counts(dds,normalized=TRUE),check.names=FALSE),check.names=FALSE),paste0(tag,'_normalized_counts.tsv'))
  if (!is.null(md$filterNumRej)) write_tsv(as.data.frame(md$filterNumRej),paste0(tag,'_independent_filter_curve.tsv'))
  # Diagnostic VST is design-aware (blind=FALSE); PCA on up to 500 variable genes.
  # Never use these diagnostics for outcome-driven deletion.
  vv <- assay(varianceStabilizingTransformation(dds,blind=FALSE))
  vari <- apply(vv,1,var)
  ix <- head(order(vari,decreasing=TRUE),500L)
  stopifnot(all(is.finite(vv)),length(ix)>=2L)
  pc <- prcomp(t(vv[ix,,drop=FALSE]),center=TRUE,scale.=FALSE)
  pct <- 100*pc$sdev^2/sum(pc$sdev^2)
  stopifnot(all(is.finite(pct)),ncol(pc$x)>=2L)
  write_tsv(data.frame(sample_id=ids,chip=m$chip,ethanol=m$ethanol,PC1=pc$x[ids,1],PC2=pc$x[ids,2]),paste0(tag,'_VST_PCA.tsv'))
  write_tsv(data.frame(PC=seq_along(pct),percent_variance=pct),paste0(tag,'_PCA_variance.tsv'))
  write_tsv(data.frame(gene=rownames(vv)[ix],variance=vari[ix]),paste0(tag,'_PCA_genes.tsv'))
  d <- as.matrix(dist(t(vv)))
  write_tsv(data.frame(sample_id=rownames(d),as.data.frame(d,check.names=FALSE),check.names=FALSE),paste0(tag,'_VST_sample_distances.tsv'))
  grDevices::pdf(file.path(out,paste0(tag,'_diagnostics.pdf')),width=7,height=6)
  plotDispEsts(dds)
  plot(pc$x[,1],pc$x[,2],xlab=sprintf('PC1 (%.1f%%)',pct[1]),ylab=sprintf('PC2 (%.1f%%)',pct[2]),pch=ifelse(m$ethanol=='ethanol',17,19),col=ifelse(m$chip=='S5X-334','#B45309',ifelse(m$chip=='S5X-313','#0F766E','#475569')),main=paste(tag,'VST-PCA (diagnostic)'))
  text(pc$x[,1],pc$x[,2],labels=ids,pos=3,cex=.72)
  grDevices::dev.off()
  message('COMPLETED_CONTRAST=',tag)
  list(full=f, family=family)
}
c1 <- fit_one('C1',ids1,keep1)
c2 <- fit_one('C2',ids2,keep2)
s1 <- fit_one('S1',idsS,keep1)
# Additional multiplicity summary only: no combined model or pooled effect.
p1 <- which(!is.na(c1$full$raw_P)); p2 <- which(!is.na(c2$full$raw_P))
q <- p.adjust(c(c1$full$raw_P[p1],c2$full$raw_P[p2]),method='BH')
c1$full$primary_joint_rawP_BH[p1] <- head(q,length(p1))
c2$full$primary_joint_rawP_BH[p2] <- tail(q,length(p2))
write_tsv(data.frame(family='C1_and_C2_nonmissing_raw_P',C1_m=length(p1),C2_m=length(p2),m=length(q),BH_lt_0_05=sum(q<.05)),'primary_combined_BH_summary.tsv')
make_panel <- function(x,tag) {
  ix <- match(panel,x$gene)
  z <- x[ix,,drop=FALSE]; z$gene<-panel; z$status[is.na(ix)]<-'EXACT_SYMBOL_UNAVAILABLE'
  z$contrast <- tag
  z[,c('contrast',setdiff(names(z),'contrast'))]
}
for (tag in c('C1','C2','S1')) { a<-get(tolower(tag));write_tsv(a$full,paste0(tag,'_full_results.tsv')) }
pt <- rbind(make_panel(c1$full,'C1'),make_panel(c2$full,'C2'),make_panel(s1$full,'S1'))
stopifnot(nrow(pt)==66L)
write_tsv(pt,'target22_all_contrasts.tsv')
comp <- merge(c1$full[,c('gene','status','log2FC','SE','Wald95_lower','Wald95_upper','raw_P','GW_BH','panel_BH')],s1$full[,c('gene','status','log2FC','SE','Wald95_lower','Wald95_upper','raw_P','GW_BH','panel_BH')],by='gene',suffixes=c('_C1','_S1'),sort=FALSE)
comp$S1_minus_C1_log2FC <- comp$log2FC_S1-comp$log2FC_C1
comp$direction_agreement <- ifelse(is.finite(comp$log2FC_C1)&is.finite(comp$log2FC_S1),sign(comp$log2FC_C1)==sign(comp$log2FC_S1),NA)
write_tsv(comp,'C1_S1_sensitivity_influence.tsv')
write_tsv(rbind(c1$family,c2$family,s1$family),'contrast_family_summary.tsv')
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo_end.txt'))
cat('FIT_SCOPE=C1,C2,S1\nJOINT_FACTORIAL_FIT=NO\nAUTOMATIC_SAMPLE_REMOVAL=NO\nFINAL_R_STATUS=PASS_C1_C2_S1_MODEL_OUTPUTS_CREATED_PENDING_QA\n')

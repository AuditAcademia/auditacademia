# Inspect both zero-count genes against the same GRCh37 reference as the regressions.
.libPaths(c("Rlibs",.libPaths()))
suppressPackageStartupMessages(library(GenomicRanges))
data("refcds_hg19",package="dndscv")
x <- read.delim("PANCAN.tsv")
x <- x[complete.cases(x) & x$ref!=x$alt, ]
for (u in RefCDS) if(u$gene_name %in% c("MUC19","TDRD15")) {
  g <- gr_genes[gr_genes$names==u$gene_name]
  d <- x[x$chr==u$chr,]
  len <- nchar(d$ref)
  a <- d$pos + (substr(d$ref,1,1)==substr(d$alt,1,1) & len>nchar(d$alt))
  b <- d$pos + len - 1L
  ol <- overlapsAny(IRanges(a,b),ranges(g))
  print(data.frame(gene=u$gene_name,protein=u$protein_id,chr=u$chr,
    start=min(u$intervals_cds),end=max(u$intervals_cds),hits=sum(ol)))
}
d <- readRDS("PANCAN.rds")
for (fit in list(d$original,d$alternative)) {
  a <- fit$sel
  print(a[a$qglobalneg_cv<.05,c("gene_name","n_syn","n_mis","n_non","n_spl","n_ind","qglobalneg_cv")])
  tested <- rowSums(a[,2:6])>0
  print(c(genes_with_no_events=sum(!tested),
          hits_with_events=sum(p.adjust(a$pglobalneg_cv[tested],"BH")<.05)))
}

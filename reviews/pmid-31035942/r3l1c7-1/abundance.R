# Aggregate statistical checks of public sample counts. No external downloads.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
d <- read.delim(file.path(args[1], "12885_2019_5571_MOESM5_ESM.txt"), check.names=FALSE,quote="",row.names=1,stringsAsFactors=FALSE,na.strings="")
# File 3 in sequence ID order. Check the five exclusions and sample totals independently.
tag <- c(136:145,146:155,158:167,168:177)
allids <- paste0("MQ171106-",tag)
counts <- as.matrix(d[,allids])
labs <- rep(c("T","N","A","D"),each=10)
ok <- colSums(counts)>max(colSums(d[,paste0("MQ171106-",c(156,179))]))
stopifnot(identical(tag[!ok], as.integer(c(152:155,160))), sum(counts[,ok])==566527)
genus <- d$Genus
known <- !is.na(genus) & !genus %in% c("g__","g__uncultured")
genus[!known] <- paste0("unassigned_", rownames(d)[!known])
g <- rowsum(counts,genus)
stopifnot(nrow(g)>0)
lab <- data.frame(tissue=factor(labs),pair=factor(rep(1:10,4)),row.names=allids)
targets <- paste0("g__", c("Acinetobacter","Prevotella 9","Streptococcus","Fusobacterium","Bacteroides"))
cat("DESeq2",as.character(packageVersion("DESeq2")),"R",as.character(getRversion()),"\n")
cat("OTUs, after combining named genera, number positive across all 35 before and after grouping\n")
print(c(nrow(d),nrow(g),sum(rowSums(counts[,ok]==0)==0),sum(rowSums(g[,ok]==0)==0)))
fit <- function(title,mat,idx,mode="poscounts",matched=FALSE){
  col <- droplevels(lab[idx,])
  mat <- mat[,idx]
  stopifnot(identical(colnames(mat),rownames(col)))
  mat <- mat[rowSums(mat)>0,,drop=FALSE]
  design <- if(matched) ~pair+tissue else ~tissue
  set <- DESeqDataSetFromMatrix(mat,col,design)
  if(mode=="total"){
    sizeFactors(set) <- colSums(counts[,idx])/exp(mean(log(colSums(counts[,idx]))))
  }
  # Use local dispersion fitting consistently. No independent filtering or outlier substitutions.
  set <- DESeq(set,fitType="local",sfType="poscounts",minReplicatesForReplace=Inf,quiet=TRUE)
  sf <- sizeFactors(set)
  cat("\n",title," groups ",paste(levels(col$tissue),collapse="/")," features ",nrow(mat)," scale range ",paste(format(range(sf),digits=5),collapse=" to "),"\n",sep="")
  cmp <- if(length(levels(col$tissue))==2)list(c("T","N")) else list(c("T","N"),c("T","A"),c("T","D"),c("A","D"))
  for (cc in cmp) {
    re <- results(set,contrast=c("tissue",cc),alpha=0.01,independentFiltering=FALSE,cooksCutoff=FALSE)
    # Leave all features in the adjustment. Only print the five rows discussed in the text.
    cat(cc[1],"vs",cc[2]," tested ",sum(!is.na(re$pvalue))," BH under 0.01 ",sum(re$padj<.01,na.rm=TRUE),"\n")
    report <- as.data.frame(re)[targets,c("log2FoldChange","pvalue","padj")]
    rownames(report) <- targets
    print(signif(report,6))
  }
}
fit("All retained specimens, positive-count size factors",g,ok)
fit("All retained specimens, library-total size factors",g,ok,"total")
fit("Same six pairs without patient term",g,ok & tag%in%c(136:141,146:151))
fit("Matched patients, positive-count size factors",g,ok & tag%in%c(136:141,146:151),matched=TRUE)
fit("Exclude OTUs seen in either negative control",rowsum(counts[rowSums(d[,paste0("MQ171106-",c(156,179))])==0,],genus[rowSums(d[,paste0("MQ171106-",c(156,179))])==0]),ok)

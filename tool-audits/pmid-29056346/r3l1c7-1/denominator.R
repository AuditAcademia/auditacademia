# Stop before high-burden filtering. No identifiers are exported.
.libPaths(c("Rlibs",.libPaths()))
suppressPackageStartupMessages(library(dndscv))
src <- readLines("dndscv.R")
end <- grep("nsampl = sort(table(mutations$sampleID))",src,fixed=TRUE)
stopifnot(length(end)==1)
env <- new.env(parent=asNamespace("dndscv"))
eval(parse(text=c(src[1:end],
 "c(after_mapping=length(nsampl),high_burden=sum(nsampl>max_coding_muts_per_sample),left=sum(nsampl<=max_coding_muts_per_sample))","}")),env)
x <- read.delim("PANCAN.tsv")
n <- function(y) length(unique(y$sampleID))
y <- x[complete.cases(x) & x$ref!=x$alt,]
print(c(input=n(x),NA_rows=sum(!complete.cases(x)),after_cleaning=n(y),env$dndscv(x)))

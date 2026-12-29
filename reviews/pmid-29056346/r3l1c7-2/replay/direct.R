# Paired audit of 2017 source. Point data() at original .rda files.
.libPaths(c("Rlibs",.libPaths()))
suppressPackageStartupMessages({ library(MASS);library(Biostrings);library(GenomicRanges);library(seqinr) })
src <- readLines("oldpkg/R/dndscv.R")
stopifnot(grepl("offset(log(exp_syn)) + .",src[363],fixed=TRUE),
          grepl("offset(log(exp_unif)) + .",src[477],fixed=TRUE))
data <- function(...,list=NULL,package=NULL) {
  nm <- c(...,list)
  stopifnot(length(nm)==1,package=="dndscv")
  load(file.path("oldpkg/data",paste0(nm,".rda")),envir=parent.frame())
}
# Execute the whole original function, then name PC1 through PC20 explicitly.
x <- read.delim("KICH.tsv",na.strings=character(),colClasses=c("character","character","integer","character","character"))
d <- readRDS("arch/KICH.rds")
for(k in c("a","b")){
  v <- src
  if (k=="b") v[c(363,477)] <- sub("+ . ",paste0("+ ",paste0("PC",1:20,collapse=" + ")," "),v[c(363,477)],fixed=TRUE)
  eval(parse(text=v))
  y <- dndscv(x)
  s <- y$sel_cv
  delta <- max(abs(s$qglobal_cv-d[[k]]$qglobal_cv[match(s$gene_name,d[[k]]$gene_name)]))
  print(c(k,nrow(s),delta))
  stopifnot(delta<1e-12,identical(y$globaldnds,d$global))
  print(colnames(model.matrix(y$nbreg)))
  print(subset(s,gene_name=="TTN")[,c("n_syn","n_mis","n_non","n_spl","n_ind","wmis_cv","qglobal_cv")])
  rm(y)
  invisible(gc())
}

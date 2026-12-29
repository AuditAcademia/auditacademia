# Run two complete, default (onesided=FALSE) analyses, without the replay wrapper.
.libPaths(c("Rlibs",.libPaths()))
suppressPackageStartupMessages(library(dndscv))
src <- readLines("dndscv.R")
terms <- paste0("PC",1:20,collapse=" + ")
at <- grep("offset[(]log[(]exp_(syn|unif)[)][)] [+] [.] ",src)
stopifnot(identical(at,c(618L,779L)))
src[at] <- sub("+ . ",paste0("+ ",terms," "),src[at],fixed=TRUE)
e <- new.env(parent=asNamespace("dndscv"))
eval(parse(text=src),e)
nm <- commandArgs(TRUE)[1]
d <- readRDS(paste0(nm,".rds"))
x <- read.delim(paste0(nm,".tsv"))
for (key in c("original","alternative")) {
  f <- if (key=="original") dndscv::dndscv else e$dndscv
  z <- f(x)
  a <- d[[key]]$sel
  p <- 1-pchisq(-2*(log(a$pallsubs_cv)+log(a$pindpos_cv)),df=4)
  stopifnot(identical(z$globaldnds,d$global))
  delta <- max(abs(p.adjust(p,"BH") -
                z$sel_cv$qglobal_cv[match(a$gene_name,z$sel_cv$gene_name)]))
  print(c(key,nrow(a),delta))
  stopifnot(delta<1e-12)
  rm(z)
  invisible(gc())
}

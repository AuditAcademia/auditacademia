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
out <- Sys.getenv("OUT","/out")
kp <- Sys.getenv("MASK","")
mask <- if(nzchar(kp)) readLines(kp) else "cgc81"
doit <- function(unit) {
  message(format(Sys.time())," start ",unit)
  x <- read.delim(paste0(unit,".tsv"),stringsAsFactors=FALSE,na.strings=character(),colClasses=c("character","character","integer","character","character"))
  stopifnot(!anyNA(x),ncol(x)==5)
  z <- dndscv(x,kc=mask)
  stopifnot(nrow(z$a)==20090,nrow(z$b)==20090)
  z$n <- length(unique(x[[1]]))
  saveRDS(z,file.path(out,paste0(unit,".rds")),compress=FALSE)
  message(format(Sys.time())," finished ",unit)
  TRUE
}
# Share steps 1-4. Run both versions of step 5 in separate scopes.
first <- grep("^    ## 5[.]",src)
last <- grep("^    dndscvout =",src)-1
one <- src[first:last]
two <- one
for (line in c(363,477)) {
  term <- if (line==363) "exp_syn" else "exp_unif"
  i <- line-first+1L
  two[i] <- sub("+ . ",paste0("+ . - ",term," "),one[i],fixed=TRUE)
}
stopifnot(sum(one!=two)==2)
wrap <- function(lines) c("(function(){", lines,
  "ans <- sel_cv[order(sel_cv$gene_name),]",
  "attr(ans,'coeff') <- c(length(coef(nbreg)),length(coef(nbregind)))","ans })()")
run <- c(src[1:(first-1)],"a <- ",wrap(one),"b <- ",wrap(two),
  "list(a=a,b=b,covered=length(nsampl),excluded=length(exclsamples),under500=sum(nsampl<500),used=length(unique(annot$sampleID)),global=globaldnds)","}")
if (Sys.getenv("CACHE")=="yes") {
  data("refcds_hg19",package="dndscv")
  i <- grep("# Expanding the reference",run)
  endRef <- grep("## 2. Mutation annotation",run)-1L
  eval(parse(text=run[i:endRef]))
  run[i:endRef] <- ""
  run[46] <- "RefCDS <- ref0; gr_genes <- gr0"
  ref0 <- RefCDS
  gr0 <- gr_genes
  rm(gr_genes,RefCDS)
  invisible(gc())
}
eval(parse(text=run))
args <- commandArgs(TRUE)
ok <- parallel::mclapply(args,doit,mc.cores=as.integer(Sys.getenv("WORKERS","1")),mc.preschedule=FALSE)
stopifnot(all(vapply(ok,isTRUE,logical(1))))

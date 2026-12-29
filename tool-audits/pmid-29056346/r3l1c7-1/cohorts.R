# Paired replay of the final dNdScv step in independent local scopes.
.libPaths(c("Rlibs", .libPaths()))
suppressPackageStartupMessages(library(dndscv))
src <- readLines("dndscv.R")
ix <- grep("^  ## 5[.] dNdScv:",src)
end <- grep("^  if \\(!any\\(!is.na\\(wrong_ref",src)
stopifnot(length(ix)==1, length(end)==1)
orig <- src[ix:(end-1)]
patch <- function(lines, syn=TRUE, ind=TRUE) {
  for (term in c(if (syn) "exp_syn", if (ind) "exp_unif")) {
    old <- sprintf("offset(log(%s)) + . ",term)
    stopifnot(sum(grepl(old, lines, fixed=TRUE))==1)
    lines <- sub(old,paste0(old,"- ",term," "),lines,fixed=TRUE)
  }
  lines
}
pack <- function(m) {
  if (is.null(m)) return(NULL)
  list(coef=coef(m),theta=m$theta,rank=m$rank, columns=colnames(model.matrix(m)))
}
mk <- function(lines, side=TRUE) {
  c("(function() {",paste0("onesided <- ",side),
    sub("warning = function(w){", "warning = function(w){ message('FALLBACK warning: ',conditionMessage(w))",
        sub("error = function(e){","error = function(e){ message('FALLBACK error: ',conditionMessage(e))",lines,fixed=TRUE),fixed=TRUE),
    "list(sel=sel_cv,g=genemuts,i=geneindels,sub=pack(nbreg),ind=pack(nbregind),syn=syncv) })()")
}
# Do not disturb reference expansion, sample filters or annotation.
E <- new.env(parent=asNamespace("dndscv"))
E$pack <- pack
eval(parse(text=src),E)
stopifnot(identical(body(E$dndscv),body(dndscv::dndscv)))
run <- c(src[seq_len(ix-1)],
         "message('as distributed')", "a <- ",mk(orig),
         "message('offset only for both expected counts')", "b <- ",mk(patch(orig)),
         "list(original=a, alternative=b, excluded=length(exclsamples),",
         "    included=length(unique(annot$sampleID)), global=globaldnds)","}")
if (Sys.getenv("CACHE","no") == "yes") {
  data("refcds_hg19", package="dndscv")
  first <- grep("^  # Expanding the reference",run)
  last <- grep("^  # \\[Input\\] Site-level",run)-1
  stopifnot(length(first)==1,length(last)==1)
  eval(parse(text=run[first:last]))
  E$cacheGenes <- gr_genes
  E$cacheCDS <- RefCDS
  rm(RefCDS,gr_genes)
  run[first:last] <- ""
  run <- sub('data("refcds_hg19", package="dndscv")',
             'RefCDS <- cacheCDS; gr_genes <- cacheGenes',run,fixed=TRUE)
  invisible(gc())
}
eval(parse(text=run),E)
args <- commandArgs(TRUE)
out <- Sys.getenv("OUT","/out")
go <- function(cohort) {
  message(format(Sys.time())," start ",cohort)
  x <- read.delim(paste0(cohort,".tsv"),stringsAsFactors=FALSE)
  n <- length(unique(x$sampleID))
  ans <- E$dndscv(x,onesided=TRUE)
  ans$patients <- n
  ans$mutations <- nrow(x)
  saveRDS(ans,file.path(out,paste0(cohort,".rds")),compress=FALSE)
  message(format(Sys.time())," finished ",cohort)
  TRUE
}
if (length(args)>0) {
  workers <- as.integer(Sys.getenv("WORKERS","1"))
  ok <- parallel::mclapply(args,go,mc.cores=workers,mc.preschedule=FALSE)
  stopifnot(all(vapply(ok,isTRUE,logical(1))))
}

# Compare candidate fits with public Table S2. Input directories contain .rds files.
args <- commandArgs(TRUE)
out <- Sys.getenv("OUT","/out")
write <- function(t,n) write.table(t,file=file.path(out,paste0(n,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
s <- read.delim("table.tsv",check.names=FALSE,stringsAsFactors=FALSE)
excluded <- readLines("excluded.txt")
stopifnot(nrow(s)==221,length(excluded)==49)
tests <- names(s)[2:31]
nm <- function(f) sub("[.]rds$","",basename(f))
files <- unlist(lapply(args,function(j)list.files(j,pattern="[.]rds$",full.names=TRUE)))
names(files) <- vapply(files,nm,character(1))
stopifnot(!anyDuplicated(names(files)),length(files)>0)
rows <- details <- pv <- list()
for(k in names(files)) {
  group <- sub("_.*","",k)
  z <- readRDS(files[[k]])
  a <- z$a
  b <- z$b
  stopifnot(identical(a$gene_name,b$gene_name),nrow(a)==20090,!anyNA(a$qglobal_cv),!anyNA(b$qglobal_cv))
  stopifnot(max(abs(a$qglobal_cv-p.adjust(a$pglobal_cv,"BH")))<1e-12,
            max(abs(b$qglobal_cv-p.adjust(b$pglobal_cv,"BH")))<1e-12)
  pa <- a$gene_name[a$qglobal_cv<.05]
  pb <- b$gene_name[b$qglobal_cv<.05]
  ps <- s$gene[s[[group]]<.05]
  ix <- match(s$gene,a$gene_name)
  stopifnot(!anyNA(ix))
  eq <- abs(a$qglobal_cv[ix]-s[[group]])<1e-12
  info <- function(v) paste(sort(v),collapse=",")
  nums <- function(v) paste(attr(v,"coeff"),collapse="/")
  rows[[k]] <- data.frame(dataset=k,input=z$n,overlap=z$covered,excluded=z$excluded,
    retained=z$used,under500=z$under500,reported=length(ps),original=length(pa),alternative=length(pb),
    overlap_published_original=length(intersect(ps,pa)),
    shared=length(intersect(pa,pb)),lost=length(setdiff(pa,pb)),gained=length(setdiff(pb,pa)),
    coeff_original=nums(a),coeff_alternative=nums(b),
    interior_published=sum(s[[group]]>0 & s[[group]]<1),
    matched_interior=sum(eq & s[[group]]>0 & s[[group]]<1))
  genes <- sort(unique(c(pa,pb,ps)))
  if(length(genes)) details[[k]] <- data.frame(dataset=k,gene=genes,
    published=s[[group]][match(genes,s$gene)],
    original=a$qglobal_cv[match(genes,a$gene_name)],alternative=b$qglobal_cv[match(genes,b$gene_name)])
  pv[[k]] <- data.frame(dataset=k,gene=a$gene_name,p0=a$pglobal_cv,p1=b$pglobal_cv)
}
write(do.call(rbind,rows),"samples")
write(do.call(rbind,details),"tissue")
if(setequal(tests,names(files))) {
  # Joint correction on raw probabilities, not on local adjusted q values.
  p <- do.call(rbind,pv[tests])
  stopifnot(nrow(p)==602700)
  p$q0 <- p.adjust(p$p0,method="BH")
  p$q1 <- p.adjust(p$p1,method="BH")
  write(p,"matrix")
  print(c(sum(p$q0<.05),sum(p$q1<.05)))
  best <- function(z) tapply(z,p$gene,min)
  q0 <- best(p$q0)
  q1 <- best(p$q1)
  gene <- names(q0)
  res <- data.frame(gene=gene,original=as.numeric(q0),alternative=as.numeric(q1),
    listed_for_exclusion=gene %in% excluded, published=gene %in% s$gene[s$Combined<.05])
  write(subset(res,published|original<.05|alternative<.05),"joint")
  write(p[p$q0<.05 | p$q1<.05,],"pairs")
  for (y in list(res,subset(res,!listed_for_exclusion))) {
    u <- y$original<.05
    v <- y$alternative<.05
    print(c(original=sum(u),alternative=sum(v),retained=sum(u&v),lost=sum(u&!v),gained=sum(!u&v),
            old_overlap=sum(u&y$published),new_overlap=sum(v&y$published)))
    print(y$gene[u&!v]);print(y$gene[!u&v])
  }
}

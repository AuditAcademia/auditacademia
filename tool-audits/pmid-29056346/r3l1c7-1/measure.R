# Summarize aggregate paired outputs, without reading any patient identifiers.
args <- commandArgs(TRUE)
files <- list.files(args[1], pattern="^(PANCAN|TCGA-[A-Z]+)[.]rds$",full.names=TRUE)
stopifnot(length(files)>0)
out <- args[2]
write <- function(x,f) write.table(x,file.path(out,paste0(f,".tsv")),quote=FALSE,
                                  sep="\t",row.names=FALSE,na="")
combine <- function(x,y) {
  # Survival probability of chi-square(4) at -2 log(x*y).
  p <- x*y
  ifelse(p==0,0,p*(1-log(p)))
}
adjust <- function(x) p.adjust(x,"BH")
crossings <- function(x,y) which((x < .05)!=(y < .05))
prep <- function(f) {
  a <- f$sel[order(f$sel$gene_name),]
  a$pglobal_cv <- 1-pchisq(-2*(log(a$pallsubs_cv)+log(a$pindpos_cv)),df=4)
  a$qglobal_cv <- adjust(a$pglobal_cv)
  stable <- adjust(combine(a$pallsubs_cv,a$pindpos_cv))
  stopifnot(length(crossings(stable,a$qglobal_cv))==0)
  a$qmisLower <- adjust(ifelse(a$wmis_cv<1,a$pmis_cv/2,1-a$pmis_cv/2))
  a$qsyn <- f$syn$qsyn[match(a$gene_name,f$syn$gene_name)]
  a
}
summaryRows <- auditRows <- details <- global <- slopes <- list()
results <- list()
for (file in files) {
  nm <- sub("[.]rds$","",basename(file))
  d <- readRDS(file)
  A <- d$original
  B <- d$alternative
  a <- prep(A)
  b <- prep(B)
  stopifnot(identical(a$gene_name,b$gene_name),identical(A$i$excl,B$i$excl))
  stopifnot(identical(A$g[,1:9],B$g[,1:9]),identical(A$i[,1:7],B$i[,1:7]))
  keys <- c("qglobal_cv","qallsubs_cv","qmis_cv","qtrunc_cv","qindpos_cv",
            "qsubpos_cv","qglobalpos_cv","qsubneg_cv","qindneg_cv","qglobalneg_cv","qsyn")
  for (key in keys) {
    x <- a[[key]]
    y <- b[[key]]
    ii <- crossings(x,y)
    k <- paste(nm,key)
    summaryRows[[k]] <- data.frame(dataset=nm,test=key,genes=length(x),
      original=sum(x<.05,na.rm=T),alternative=sum(y<.05,na.rm=T),
      gained=sum(y[ii]<.05),lost=sum(x[ii]<.05),missing=sum(is.na(x)|is.na(y)))
    if(length(ii)) auditRows[[k]] <- data.frame(dataset=nm,test=key,gene=a$gene_name[ii],
        original=x[ii],alternative=y[ii])
  }
  results[[nm]] <- data.frame(dataset=nm,gene=a$gene_name,p0=a$pglobal_cv,p1=b$pglobal_cv)
  audit <- crossings(a$qglobal_cv,b$qglobal_cv)
  gs <- unique(c(a$gene_name[audit],if (nm %in% c("TCGA-SKCM","PANCAN","TCGA-CHOL"))
     c("TTN","MUC16","OBSCN","SYNE1","RYR2","CSMD1","USH2A","HMCN1","NEB","DST","MACF1","KMT2D","TP53","MUC19","TDRD15")))
  if(length(gs)) {
    # Swap only the relevant input p vector. Recompute BH over the entire family.
    sx <- adjust(combine(b$pallsubs_cv,a$pindpos_cv))
    ix <- adjust(combine(a$pallsubs_cv,b$pindpos_cv))
    h <- match(gs,a$gene_name)
    f <- match(gs,A$g$gene_name)
    u <- match(gs,A$i$gene_name)
    stopifnot(!anyNA(h),!anyNA(f),!anyNA(u))
    details[[nm]] <- data.frame(dataset=nm,gene=gs,
       a[h,c("n_syn","n_mis","n_non","n_spl","n_ind")],
       base_syn=A$g$exp_syn[f],syn0=A$g$exp_syn_cv[f],syn1=B$g$exp_syn_cv[f],
       base_ind=A$i$exp_unif[u],ind0=A$i$exp_indcv[u],ind1=B$i$exp_indcv[u],
       wmis0=a$wmis_cv[h],wmis1=b$wmis_cv[h],wnon0=a$wnon_cv[h],wnon1=b$wnon_cv[h],
       q0=a$qglobal_cv[h],only_sub=sx[h],only_ind=ix[h],q1=b$qglobal_cv[h],
       positive0=a$qglobalpos_cv[h],positive1=b$qglobalpos_cv[h],
       subneg0=a$qsubneg_cv[h],subneg1=b$qsubneg_cv[h],
       globalneg0=a$qglobalneg_cv[h],globalneg1=b$qglobalneg_cv[h],
       qmisLower0=a$qmisLower[h],qmisLower1=b$qmisLower[h])
  }
  global[[nm]] <- data.frame(dataset=nm,d$global)
  slopes[[nm]] <- data.frame(dataset=nm,patients=d$patients,variants=d$mutations,
    high_burden=d$excluded,with_annotation=d$included,
    sub0=length(A$sub$coef),sub1=length(B$sub$coef),ind0=length(A$ind$coef),ind1=length(B$ind$coef),
    beta_syn=unname(A$sub$coef["exp_syn"]),beta_ind=unname(A$ind$coef["exp_unif"]),
    theta_sub0=A$sub$theta,theta_sub1=B$sub$theta,theta_ind0=A$ind$theta,theta_ind1=B$ind$theta,
    lower10_0=sum(a$qmisLower<.1,na.rm=TRUE),lower10_1=sum(b$qmisLower<.1,na.rm=TRUE))
}
for (key in c("summaryRows","auditRows","details","global","slopes")) write(do.call(rbind,get(key)),key)
if(length(results)==34) {
  d <- do.call(rbind,results)
  d$q0 <- adjust(d$p0)
  d$q1 <- adjust(d$p1)
  ii <- crossings(d$q0,d$q1)
  print(c(nrow(d),sum(d$q0<.05),sum(d$q1<.05),length(ii)))
  write(d[ii,],"across34")
  print(c(unique0=length(unique(d$gene[d$q0<.05])),unique1=length(unique(d$gene[d$q1<.05]))))
  print(setdiff(d$gene[d$q0<.05],d$gene[d$q1<.05]))
  print(setdiff(d$gene[d$q1<.05],d$gene[d$q0<.05]))
}

# Use only the named statistical functions, from the pinned sources checked by prepare.py.
# See README for the isolated run. Arguments are orig or test, followed by draw count.
args=commandArgs(trailingOnly=TRUE)
prefix=args[1]
stopifnot(prefix %in% c("orig","test"))
cat("Version",prefix,"\n")
load_pure <- function(path,allowed) {
    for (e in parse(path)) if(is.call(e) && as.character(e[[1]]) %in% c("<-","=") &&
             as.character(e[[2]])[1] %in% allowed && is.call(e[[3]]) &&
             as.character(e[[3]][[1]])=="function") eval(e,envir=.GlobalEnv)
    stopifnot(all(vapply(allowed,exists,logical(1),mode="function")))
}
load_pure(paste0(prefix,"MutationRelation.pm.R"),c("seq.vjoint","matrix.sample.v1"))
load_pure(paste0(prefix,"Smg.pm.R"),c("mut_class_test","gethist","binit","convolute_b"))
skip_low_mr_genes=1
example_ct <- function(n,p,v) {
    k=length(v)
    x=data.frame(Class=c("Overall","Indels",paste0("class",2:k)),n=c(k*n,rep(n,k)),
                 x=c(sum(v),v),e=rep(p,k+1))
    print(head(mut_class_test(x)$x[,9:12],1),digits=10)
}
print(R.version.string)
example_ct(2,.3333,rep(1,7))
for(j in 5:6) example_ct(2,.3333,c(rep(1,j),rep(0,7-j)))
# All 29 vectors with at least five ones and remaining counts zero.
choices = as.matrix(expand.grid(rep(list(0:1),7)))
choices = choices[rowSums(choices)>=5,]
vals = apply(choices,1,function(v) {
    xx=data.frame(Class=c("Overall","Indels",paste0("class",2:7)),n=c(14,rep(2,7)),
                  x=c(sum(v),v),e=rep(.3333,8))
    mut_class_test(xx)$x[1,11]
})
print(range(vals),digits=10)
stopifnot(nrow(choices)==29,if(prefix=="orig") all(vals<.01) else all(vals>.56 & vals<.67))
print(sum(apply(choices,1,function(v)prod(dbinom(v,2,.3333)))),digits=10)
if(prefix=="orig")example_ct(1000000,.9999e-6,rep(1,7))
example_ct(1000000,5e-6,rep(1,7))
set.seed(22759861)
small=rbind(c(1,1,0),c(1,0,1),c(1,0,0))
colnames(small)=c("A","B","C")
print(small)
accepted=function(input) {
    repeat {
        zz=matrix.sample.v1(input)
        if(max(zz)==1)return(zz)
    }
}
bad=0
for(i in 1:1000) {
    m=accepted(small)
    if(sum(m)!=5) {
        if(bad==0)print(m)
        bad=bad+1
    }
}
cat("Small input, changed total per 1000",bad,"\n")
stopifnot(if(prefix=="test") bad==0 else bad>0)
x=as.matrix(read.csv("figure3.csv",row.names=1))
x=x[rowSums(x)>0,]
set.seed(20120831)
expected=sort(rowSums(x))
check=function(iteration) {
    z=accepted(x)
    gc=colSums(z)
    rc=sort(rowSums(z))
    stopifnot(max(z)==1,all(gc[names(gc)!="TP53"]==colSums(x)[names(gc)[names(gc)!="TP53"]]))
    c(missed=299-gc[["TP53"]],sample_distribution_changed=any(rc!=expected),
      xor=sum(z[,"RB1"]!=z[,"TP53"]),and=sum(z[,"EMR3"] & z[,"FAT3"]))
}
out=t(vapply(1:as.integer(args[2]),check,numeric(4)))
cat("TP53 marks missing by sample histogram changed (0/1)\n")
print(table(out[,1],out[,2]))
cat("Draws with changes, RB1/TP53 XOR >=297, EMR3/FAT3 AND >=2\n")
if(prefix=="test")stopifnot(all(out[,1:2]==0))
print(colSums(cbind(out[,1]>0,out[,3]>=297,out[,4]>=2)))
print(colMeans(cbind(out[,1]>0,out[,3]>=297,out[,4]>=2)))

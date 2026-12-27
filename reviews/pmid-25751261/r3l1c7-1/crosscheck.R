# Independent base R check reading the paper's original S1 table afresh.
# Run Rscript --vanilla crosscheck.R b20/pone.0119462.s001.docx
f <- commandArgs(TRUE)[1]
z <- unz(f,"word/document.xml",open="rb")
txt <- rawToChar(readBin(z,"raw",n=1e7))
close(z)
tags <- function(t,key) {
 p <- paste0("(?s)<w:",key,"(?: [^>]*)?>.*?</w:",key,">")
 regmatches(t,gregexpr(p,t,perl=TRUE))[[1]]
}
mat <- function(tbl) {
 lines <- tags(tbl,"tr")
 h <- lapply(lines,function(x) trimws(gsub("<[^>]+>","",tags(x,"tc"))))
 stopifnot(length(h)==135,length(unique(lengths(h)))==1)
 do.call(rbind,h)[-1,,drop=FALSE]
}
sources <- lapply(tags(txt,"tbl"),mat)
a <- sources[[1]]
b <- sources[[2]]
stopifnot(all(a[,1]==b[,1]),ncol(a)==13,ncol(b)==14)
num <- function(x) as.numeric(ifelse(x=="NA",NA,x))
s <- data.frame(tissue=a[,4],id=a[,5],fresh=a[,2]=="FF",age=num(a[,6]),eth=a[,7],bmi=num(a[,10]),stage=a[,11],msi=b[,2],sex=a[,9],infl=b[,6],et=num(b[,7]),fb=num(b[,11]),limit=num(b[,12]))
tum <- subset(s,tissue=="T")
adj <- subset(s,tissue=="N")
ft <- subset(tum,fresh)
fn <- subset(adj,fresh)
showp <- function(key,p) cat(key,format(p,digits=9),"\n")
cat("Rows, unique patient labels, recorded BMI, MA age over 70:\n")
print(c(nrow(s),length(unique(s$id)),sum(!is.na(ft$bmi)),sum(tum$eth=="MA" & tum$age>70,na.rm=TRUE)))
paired <- merge(ft,fn,by="id",suffixes=c("T","N"))
stopifnot(nrow(paired)==55)
print(with(paired,table(etT>0,etN>0)))
print(with(paired,table(stageT,etT>0)))
d <- subset(paired,stageT!="NA")
showp("Global T",fisher.test(with(d,table(stageT,etT>0)))$p.value)
showp("Global N",fisher.test(with(d,table(stageT,etN>0)))$p.value)
for (k in c("III","IV")) {
 r <- subset(d,stageT%in%c("II",k))
 showp(paste("II vs",k),fisher.test(with(r,table(stageT,etT>0)))$p.value)
}
w <- subset(paired,complete.cases(fbT,fbN) & (fbT>0 | fbN>0))
showp("Fresh log pairs",wilcox.test(log2(pmax(1,w$fbT)),log2(pmax(1,w$fbN)),paired=TRUE,exact=FALSE)$p.value)
x <- subset(ft,complete.cases(age,fb))
cut <- quantile(log2(s$fb[s$fb>1]),.75,na.rm=TRUE)
x$grp <- with(x,ifelse(fb<=1,1,ifelse(log2(pmax(1,fb))>cut,3,2)))
print(with(x,table(age<60,grp)))
print(lapply(split(x$age,x$grp),fivenum))
showp("Age by class",kruskal.test(age~grp,data=x)$p.value)
showp("Class 3 by age",fisher.test(with(x,table(age<60,grp==3)))$p.value)
showp("Load across age bands",kruskal.test(fb~I(age<60),data=x)$p.value)
for (u in list(ft,tum)) {
 y <- subset(u,msi!="NA" & !is.na(fb))
 print(with(y,table(msi,fresh)))
 showp("MSI",kruskal.test(fb~I(msi=="MSI-H"),data=y)$p.value)
 low <- within(y,fb[fb<limit]<-0)
 showp("MSI zero sensitivity",kruskal.test(fb~I(msi=="MSI-H"),data=low)$p.value)
}
showp("Adjacent sex",kruskal.test(fb~sex,data=subset(adj,sex!="NA"))$p.value)
showp("Adjacent inflammation",kruskal.test(fb~infl,data=subset(adj,infl!="NA"))$p.value)

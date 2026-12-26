# Run Rscript --vanilla crosscheck.R hpplus
# Independent reading of this particular workbook from the shared string table.
# Use the Gene.ID prefix (column D) in place of column C throughout.
infile <- file.path(commandArgs(trailingOnly = TRUE)[1], "CAM4-10-2461-s001.xlsx")
Sys.setlocale("LC_COLLATE","C")
getxml <- function(f){
 h <- unz(infile,f,open="rb")
 on.exit(close(h))
 rawToChar(readBin(h,"raw",n=10000000L))
}
allmatches <- function(txt,pat)regmatches(txt,gregexpr(pat,txt,perl=TRUE))[[1L]]
dict <- gsub("<[^>]+>","",allmatches(getxml("xl/sharedStrings.xml"),"<si>.*?</si>"))
stopifnot(length(dict)==36208L)
sheet <- getxml("xl/worksheets/sheet1.xml")
getcol <- function(x){
  raw <- allmatches(sheet,paste0('<c r="',x,'[0-9]+"[^>]* t="s"><v>[0-9]+</v>'))
  stopifnot(length(raw)==11033L)
  dict[as.integer(sub(".*<v>([0-9]+)</v>","\\1",raw[-1]))+1]
}
id <- getcol("A")
who <- getcol("B")
gene <- sub(":.*","",getcol("D"))
carriers <- unique(data.frame(id,who,gene))
z <- table(carriers$gene,carriers$who)
stopifnot(nrow(z)==404L, length(unique(id))==1525L)
fish <- function(a,n,b,m)fisher.test(matrix(c(a,n-a,b,m-b),nrow=2))$p.value
for(y in c("GS","ebv_pos","rest")){
  a <- z[,"heli_pos"]
  b <- if(y=="rest") rowSums(z[,c("CIN","MSI","GS")]) else z[,y]
  m <- switch(y,GS=1017,ebv_pos=47,rest=1456)
  raw <- mapply(fish,a,200,b,m)
  for(cut in c(10L,11L,0L)){
    ix <- a+b >= cut
    q <- p.adjust(raw[ix],"BH")
    keep <- names(q)[q<.2]
    cat(paste(y,cut,sum(ix),"tests, minimum BH",min(q)),"\n",sep="")
    for(g in sort(keep))cat(paste(g, a[g],b[g],"P", raw[g],"q",q[g]),"\n",sep="")
  }
}
# Numeric columns in the DOCX, Tables S1 and S2, split by comparator and assay.
tab <- list(
 e_mut=list(c(10,17,5,94),c(20,22,5,11),47,11),
 e_gain=list(17,0,47,9),
 s_mut=list(c(17,0,94,1,2,7,5,5,6),c(163,23,559,29,38,6,5,6,10),1017,154),
 s_gain=list(c(7,18,29,11),c(6,43,94,24),1017,29))
for(name in names(tab)){
  v <- tab[[name]]
  pv <- mapply(fish,v[[1]],200,v[[2]],v[[3]])
  cat(name,"P then BH with all unlisted P set to one\n")
  print(pv)
  print(p.adjust(pv, "BH", n=v[[4]]))
}
vals <- sapply(0:10,function(i)fish(93+i,210,892-i,1493))
print(range(vals))
print(fish(10,200,59,1456))
print(chisq.test(cbind(c(36,143,41,278,666),c(11,57,18,102,351)))$p.value)
print(fish(93,150,881,1330))
print(fish(93,150,554,895))

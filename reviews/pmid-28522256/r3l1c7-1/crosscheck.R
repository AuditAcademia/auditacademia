# Separate implementation in base R, using aggregate counts exported by audit.py.
options(digits=8, width=145)
ll <- readLines(commandArgs(TRUE)[1], warn=FALSE)
d <- read.table(text=paste(grep("^CELL ", ll, value=TRUE), collapse="\n"), stringsAsFactors=FALSE)
cells <- function(a,n,b,m) matrix(c(a,n-a,b,m-b), nrow=2, byrow=TRUE)
ft <- function(a,n,b,m) fisher.test(cells(a,n,b,m))$p.value
ch <- function(a,n,b,m) suppressWarnings(chisq.test(cells(a,n,b,m), correct=FALSE)$p.value)
exact <- mapply(ft, d$V3,d$V4,d$V5,d$V6)
pc <- mapply(ch, d$V3,d$V4,d$V5,d$V6)
more <- mapply(ft, d$V9,d$V10,d$V5,d$V6)
print(data.frame(gene=d$V2,pearson=pc,exact=exact,holm=p.adjust(exact,"holm"),BH=p.adjust(exact,"BH"),added=more))
stopifnot(sum(p.adjust(exact,"holm")<.05)==1, sum(p.adjust(pc,"BH")<.05)==1)
compare <- function(a,b,c,d) {
 tab <- array(c(cells(a,59,b,34), cells(c,50,d,81)),c(2,2,2))
 print(c(mhOR=unname(mantelhaen.test(tab,correct=FALSE)$estimate), conditional=mantelhaen.test(tab,exact=TRUE)$p.value))
}
compare(31,4,15,16)
compare(8,1,0,0)
compare(6,7,4,15)
print(c(S3=ft(7,47,0,33), S6=ft(7,47,1,33), Fig6B=ft(2,61,0,157),S4=ch(58,109,37,115)))
print(c(direct6B=choose(61,2)/choose(218,2), zero29=binom.test(0,29)$conf.int[2]))
print(power.prop.test(p1=.28,p2=.44,power=.8)$n)
for(m in c(109,115)) {
 total <- 0
 for(a in 0:109) {
  b <- 0:m
  pp <- (a+b)/(109+m)
  hit <- (a/109-b/m)^2>qchisq(.95,1)*pp*(1-pp)*(1/109+1/m)
  total <- total+dbinom(a,109,.28)*sum(dbinom(b[hit],m,.44))
 }
 print(c(m,total))
}
ns <- which(sapply(0:46,function(i)ft(i,53,46-i,56)>=.05))-1
print(range(ns))
print(range(ns/53-(46-ns)/56))

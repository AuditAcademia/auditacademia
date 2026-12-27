# Independent arithmetic based on NCBI and ENA metadata and manual transcription.
# Rscript --vanilla crosscheck.R PATH-TO-STUDY-DIRECTORY
p <- commandArgs(TRUE)[1]
stopifnot(!is.na(p))
b <- paste(readLines(file.path(p, "sampleinfo.xml"), warn=FALSE), collapse="")
pattern <- 'attribute_name="collection_date"[^>]*>[0-9-]{10}'
dates <- as.Date(sub("^.*>", "", regmatches(b, gregexpr(pattern, b))[[1]]))
a <- read.delim(file.path(p, "extra-run.tsv"), stringsAsFactors=FALSE)
s <- read.csv(file.path(p, "runinfo.csv"), stringsAsFactors=FALSE)
stopifnot(length(dates)==85, nrow(a)==85, length(unique(a$sample_accession))==85,
          setequal(a$sample_accession,s$BioSample),
          all(sort(dates)==sort(as.Date(a$collection_date))))
cross <- table(substr(a$sample_alias,1,2),cut(as.Date(a$collection_date),
   as.Date(c("2017-04-01","2018-08-01","2019-09-01","2019-10-01")), right=FALSE,
   labels=c("before","inside","after")))
print(cross)
n <- sum(dates>=as.Date("2018-08-01") & dates<as.Date("2019-09-01"))
print(c(in_window=n, short_cancer=51-n,short_total=57-n))
stopifnot(n==31, sum(s$bases==602*s$spots)==84)
# Manual table checks. The test data have the stated mean and sample SD by construction.
pair <- function(n, mu, sigma) mu + sigma*as.numeric(scale(seq_len(n)))
age <- function(n,x,y,z,w){
 a <- pair(n,x,y)
 b <- pair(51-n,z,w)
 c(mean=mean(c(a,b)),sd=sd(c(a,b)),t_p=t.test(a,b,var.equal=TRUE)$p.value,
   welch_p=t.test(a,b)$p.value)
}
print(rbind(S3=age(19,57.58,10.91,60.22,7.72),
            S6=age(26,60.15,10.14,58.28,7.78),
            S9=age(25,50.80,9.93,60.61,8.01),
            S9_example=age(25,1445/25,9.93,1576/26,8.01),
            BMI3=age(19,21.41,2.99,21.99,2.48),
            BMI6=age(26,21.31,2.46,22.25,2.81),
            BMI9=age(25,21.67,2.48,21.99,2.87)))
ex <- function(a,b){
 tab <- rbind(a,b)
 c(unadjusted=suppressWarnings(chisq.test(tab,correct=FALSE)$p.value),Fisher=fisher.test(tab)$p.value)
}
print(rbind(sex3=ex(c(10,9),c(13,19)),sex6=ex(c(13,13),c(11,14)),
 sex9=ex(c(14,11),c(10,16)),stage3=ex(c(1,0,3,12),c(6,4,3,17)),
 stage6=ex(c(2,3,3,16),c(5,1,3,13)),stage9=ex(c(2,2,4,14),c(5,2,2,15)),
 drugs3=ex(c(7,12),c(10,22)),drugs6=ex(c(10,16),c(7,18)),drugs9=ex(c(11,14),c(6,20))))
# P values from Results, rows by marker and columns in Chao1, Shannon, Simpson, Bray, UniFrac order.
pvals <- rbind(CRP=c(.463,.043,.046,.112,.009),NLR=c(.273,.011,.004,.273,.040),PLR=c(.701,.084,.095,.209,.023))
print(pvals)
print(apply(pvals,2,p.adjust,method="holm"))
print(matrix(p.adjust(c(pvals),method="holm"),3))
print(p.adjust(c(pvals[,1:3]),method="holm"))
rho <- c(.170,.333,.350,.223,.324,.301,.354,.433,.260,.303,.316,.347,.103,.128,.138)
pub <- c(.232,.037,.027,.116,.036,.046,.017,.003,.066,.044,.029,.049,.472,.369,.334)
f <- function(r) 2*pt(-r*sqrt(49/(1-r*r)),49)
match51 <- f(rho+.0005)<pub+.0005 & f(rho-.0005)>pub-.0005
# Same n, no ties. Use R's AS 89 approximation at nearest admissible sum of squared rank differences.
near <- function(r){
  n <- 51L
  rankdiff <- 2*round((1-r)*n*(n*n-1)/12)
  2*.Call(stats:::C_pRho, as.double(rankdiff+2), n, TRUE)
}
print(cbind(rho,pub,ordinary=f(rho),AS89=vapply(rho,near,numeric(1)),match51,Holm=p.adjust(pub,"holm")))
stopifnot(all(match51==(pub>=.05)))
print(c(holms5=32*.005,holms8=25*.007,holms11=31*.003))
# Digitized positions in the embedded raster, independent eye readings of outline centers.
print(c(S2=(904-677)*2000/(904-352), Fig3high=(462-369)*2500/(462-106),
        Fig3low=(462-321)*2500/(462-106)))
print(c(CRP=(731.2*19+903.7*32)/51, NLR=(476.2*26+522.6*25)/51))
print(c((3886+1325+1587),(3604+1412+1782),(3518+1378+1902)))
p2 <- function(u,n,m) min(1,2*pwilcox(min(u,n*m-u),n,m))
# Test every unordered split of 51 patients independently.
test <- c(.701,.084,.095)
whichfit <- function(n, tr=FALSE){
 m <- 51-n
 p <- 2*pwilcox(0:floor(n*m/2),n,m)
 all(test %in% (if(tr) floor(p*1000)/1000 else round(p,3)))
}
print(which(sapply(1:25,whichfit)))
print(which(sapply(1:25,whichfit, tr=TRUE)))
stopifnot(identical(which(sapply(1:25,whichfit)),24L))
for(u in c(303,232,235)){
 print(c(u=u,p=p2(u,24,27),range(sapply(1:51, function(r) p2(u+r-25,25,26)))))
}
print(sapply(c(304,233,236),p2,n=25,m=26))
print(sapply(c(75,76,100),p2,n=6,m=51))
print(sapply(c(266,191,174),p2,n=25,m=26))

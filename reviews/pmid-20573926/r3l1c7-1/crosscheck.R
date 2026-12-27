# Independent transcription of NEJ002 Table 3, 2010 pp. 2384-87.
# Columns are grades 1,2,3,4 in each arm. A fatality is included as in the table.
options(digits=9)
grade <- rbind(
  diarrhea=c(32,6,1,0,7,0,0,0), appetite=c(7,4,6,0,39,18,7,0),
  fatigue=c(8,1,3,0,19,11,1,0), rash=c(38,37,6,0,8,14,3,0),
  sensory=c(0,1,0,0,28,27,7,0), arthralgia=c(1,2,1,0,25,21,8,0),
  pneumonitis=c(3,0,2,1,0,0,0,0), enzymes=c(20,13,29,1,31,5,0,1),
  neutropenia=c(5,1,0,1,4,9,37,37), anemia=c(19,2,0,0,35,32,6,0),
  platelets=c(8,0,0,0,25,3,3,1), any=c(17,44,43,4,4,25,41,40))
n <- c(114,113)
compare <- function(z) {
    a <- rep(0:4, c(114-sum(z[1:4]),z[1:4]))
    b <- rep(0:4, c(113-sum(z[5:8]),z[5:8]))
    u <- rank(c(a,b))
    d <- abs(sum(u[1:114])-114*mean(u))
    s <- (d-0.5)/sqrt(var(u)*prod(n)/sum(n))
    count <- c(sum(a>=3),sum(b>=3))
    c(all_t=2*pt(-s,226),severe_exact=fisher.test(cbind(count,n-count))$p.value,
      all_diff=mean(a>0)-mean(b>0),severe_diff=mean(a>=3)-mean(b>=3))
}
out <- t(apply(grade,1,compare))
print(out)
stopifnot(sum(out[,2]<.05)==6)
print(p.adjust(out[1:11,2],"holm"))
# Check the response and extreme missing-outcome readings.
f <- function(x,y,n) fisher.test(rbind(c(x,n-x),c(y,n-y)))$p.value
print(c(primary_response=f(84,35,114),worst=f(84,43,115)))
# Enumerate all month-12 event totals compatible with the survival inequalities.
bound <- function(E,n,p){
  d <- 0:E
  v <- d[(E-d)/E<=(p+.05)/100 & (n-d)/n>=(p-.05)/100]
  c(min(E-v),max(115-v))
}
print(rbind(g09=bound(87,114,42.1),c09=bound(100,110,3.2),
            g10=bound(98,114,43.8),c10=bound(101,110,4.2)))

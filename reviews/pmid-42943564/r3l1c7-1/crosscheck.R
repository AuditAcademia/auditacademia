# Separate computation from the printed cross-tabulations in Giang 2026.
# Marker order F. nucleatum, A. muciniphila, ETBF, eae+ E. coli.
z <- expand.grid(F=0:1,A=0:1,E=0:1,C=0:1)
L <- as.matrix(z)
M <- outer(1:16,1:16,Vectorize(function(i,j) as.numeric(all(L[i,]<=L[j,]))))
# Empty set, F, A, FA, E, FE, AE, FAE, C, FC, AC, FAC, EC, FEC, AEC, FAEC.
cancer <- c(149,102,88,74,106,86,74,64,69,52,52,43,59,43,42,36)
polyp <- c(109,51,53,27,34,22,23,13,12,7,6,2,7,3,4,0)
inv <- solve(M)
histogram <- function(x) as.numeric(tapply(x,rowSums(L),sum))
bad <- drop(inv%*%cancer)
y <- drop(inv%*%polyp)
stopifnot(bad[9]==-2,min(y)>=0)
print(rbind(crc=histogram(bad),polyps=histogram(y)))
target <- c(19,15,31,48,36)
p <- which(rowSums(L)==2)
repair <- list()
for (i in p) for (v in 0:149) {
  temp <- cancer
  temp[i] <- v
  x <- drop(inv%*%temp)
  if (min(x)>=0 && all(histogram(x)==target)) {
    repair[[length(repair)+1]] <- c(i,v)
  }
}
print(repair)
stopifnot(length(repair)==1,all(repair[[1]]==c(13,53)))
v <- cancer
v[13] <- 53
x <- drop(inv%*%v)
print(cbind(z,crc=x,polyp=y))
print(coef(summary(glm(cbind(x,y)~F+A+E+C,family=binomial(),data=z))))
print(exp(coef(glm(cbind(x,y)~F+A+E+C,family=binomial(),data=z))))
print(exp(coef(glm(cbind(x,y)~rowSums(L),family=binomial()))))
net <- function(x) {
  rows <- z[rep(1:16,x),]
  R <- cor(rows)
  p <- pchisq(sum(x)*R[lower.tri(R)]^2,df=1,lower.tail=FALSE)
  print(R)
  print(p.adjust(p,'BH'))
  p.adjust(p,'BH')
}
q1 <- net(x)
q0 <- net(y)
stopifnot(sum(q1<.05)==4,sum(q0<.05)==2)
# Direct conditional comparison for F and A between the two groups.
w <- dhyper(0:88,102,47,88)*dhyper(101-(0:88),51,58,53)
print(sum(w[w<=w[75]])/sum(w))
print(c(ETBF_Ecoli_before=(59/90)/(7/102),
        ETBF_Ecoli_after=(53/96)/(7/102),Am_Ecoli=(52/97)/(6/103)))
ci <- rbind(T=c(.59,2.92,.53,2.16,.65,2.64,.57,2.08),
            N=c(.62,2.10,.57,1.82,.40,1.17,.53,1.54))
se <- log((ci[,2*(1:4)]+.005)/(ci[,2*(1:4)-1]-.005))/(2*qnorm(.975))
print(se)
lower <- 2*sqrt(1/c(10,15)+1/c(139,134))
print(lower)
stopifnot(all(se<lower))
print(c(KRAS=log(1.665/.695)/(2*qnorm(.975)),best=4/sqrt(149)))
print(p.adjust(c(.037,.660,.834,.486,.253,.584,.104,.902,.616,.616,.279,.198),"BH"))

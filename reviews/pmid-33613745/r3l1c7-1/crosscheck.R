# Independent arithmetic from study cells. R 4.6.1, stats only.
options(digits=9)
checkMH <- function(a,n,c,m){
 y<-array(0,dim=c(2,2,length(a)))
 for(j in seq_along(a))y[,,j]<-matrix(c(a[j],n[j]-a[j],c[j],m[j]-c[j]),2)
 test<-mantelhaen.test(y,correct=FALSE)
 lim<-as.numeric(test$conf.int)
 logse<-diff(log(lim))/(2*qnorm(.975))
 est<-as.numeric(test$estimate)
 # RevMan Wald P differs from the built-in CMH association test P
 c(estimate=est,lo=lim[1],hi=lim[2],Wald=2*pnorm(-abs(log(est)/logse)),CMH=test$p.value)
}
randomOR<-function(a,n,c,m){
 yi<-qlogis(a/n)-qlogis(c/m)
 w<-1/(1/a+1/(n-a)+1/c+1/(m-c))
 theta<-log(checkMH(a,n,c,m)[1])
 Q<-sum(w*(yi-theta)^2)
 k<-length(a)
 tau2<-max(0,(Q-k+1)/(sum(w)-sum(w^2)/sum(w)))
 w2<-1/(1/w+tau2)
 M<-weighted.mean(yi,w2)
 c(exp(M+qnorm(c(.5,.025,.975))/sqrt(sum(w2))),Q=unname(Q),I2=unname(100*max(0,1-(k-1)/Q)))
}
# KRAS refs 7 11 12 13 14 17
calc<-function(chen=25,oh=204,sel=1:6){
 a<-c(24,14,17,14,67,25)
 n<-c(62,chen,35,44,oh,49)
 c<-c(370+29,36,30,143,102,13)
 m<-c(499+29+370+29,66,87,467,388,48)
 checkMH(a[sel],n[sel],c[sel],m[sel])
}
print(rbind(forest=calc(24,207),Chen=calc(25,207),Oh=calc(24,204),both=calc(),qPCR=calc(sel=1:5)))
stopifnot(abs(calc()[1]-1.27495102)<1e-7)
print(t(sapply(1:6,function(j)calc(sel=(1:6)[-j]))))
# Mima alone high vs low and negative, colon / rectum. Also verify the reciprocal.
print(c(printed=(776*7)/(59*224),byColorectalSite=(59*224)/(776*7)))
# Right or proximal contrast, references 7,11,12,13,14,17,19,21
a<-c(20+27,2+3,22,19,69,21,39,10)
n<-c(20+27+12+7,25,61,44,204,50,61,18)
c0<-c(145+13+296+23,13+12,39,152,115,14,16,21+7)
m<-c(477+287+12+205+19,66,129,467,389,50,37,117+17)
right<-randomOR(a,n,c0,m)
print(right)
stopifnot(abs(right[1]-1.670924)<1e-6)
iv<-function(x,se){
 wt<-se^-2
 loghr<-sum(x*wt)/sum(wt)
 c(exp(loghr+qnorm(c(.5,.025,.975))/sqrt(sum(wt))),Q=sum(wt*(x-loghr)^2))
}
# Use Figure 2 in reverse study order.
x<-c(.68199271,.38335926,.61371483,.52550842,.25586514,.3120042,.458458,.30133511,1.22190377)
s<-c(.35193364,.47957915,.45678529,.51422424,.10475193,.24269476,.68874618,.20895092,.56666349)
print(rbind(OS=iv(x,s),qPCR6=iv(x[-c(1,2,7)],s[-c(1,2,7)]),omitMima=iv(x[-5],s[-5]),
CSS=iv(c(.56631507,.69445424,1.10416759),c(.22308474,.23259936,.60791142)),
DFS=iv(c(.5791616,.5923085,.44188758,-.11274384,.61581798),c(.3089332,.20959878,.27310947,.98622414,.68423434))))
print(c(weight=(1/s[5]^2)/sum(s^-2),minSE=sqrt(1/35+1/543)))
stopifnot(abs(iv(x,s)[1]-1.395427)<1e-6)

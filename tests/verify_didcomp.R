# Read the exports beside this script, whether launched from tests/ or the root.
script <- grep("^--file=", commandArgs(FALSE), value=TRUE)
if (length(script)) setwd(dirname(sub("^--file=", "", script[1])))
options(digits=16)
# Differentiate the full refitted estimator by cluster weights.
differentiate <- function(fun,n) {
  h <- 1e-4
  jac <- sapply(seq_len(n),function(k) {
    e <- h*(seq_len(n)==k)
    (fun(1+e)-fun(1-e))/(2*h)
  })
  c(fun(rep(1,n)),sqrt(rowSums(jac^2)*n/(n-1)))
}
i <- 1:480
j <- ceiling(i/4)
d <- as.numeric((i-1)%%4<2)
p <- i%%2
x <- sin(j*.19)+cos(j*.41+d+.7*p)+.17*d*p
y <- 2*d*p+d+.7*p+x+.15*x^2+sin(j*.3+d-p)
X <- cbind(1,x)
I <- cbind(d*p,d*(1-p),(1-d)*p,(1-d)*(1-p))
s <- c(1,-1,-1,1)
native <- function(W,ref=1) {
  w <- W[ceiling(j/3)]
  # Fit four categories by Newton iterations with cell 11 as base.
  b <- matrix(0,2,3)
  for(iter in 1:50) {
    a <- cbind(1,exp(X%*%b))
    prob <- a/rowSums(a)
    grad <- crossprod(X,(I-prob)[,2:4]*w)
    if(max(abs(grad))<1e-11) break
    info <- do.call(rbind,lapply(2:4,function(h)do.call(cbind,lapply(2:4,function(k)
      crossprod(X,X*(w*prob[,h]*((h==k)-prob[,k])))))))
    b <- b+matrix(solve(info,as.vector(grad)),2)
  }
  stopifnot(iter<50)
  mu <- sapply(1:4,function(k) X%*%lm.wfit(X,y,w*I[,k])$coefficients)
  avg <- function(tgt,weights) {
    weighted.mean(as.vector(mu%*%s),w*tgt)+sum(s*sapply(1:4,function(k)
      weighted.mean(y-mu[,k],w*weights[,k])))
  }
  pr <- prob[,1]+prob[,2]
  st <- avg(d,I*cbind(1,1,pr/(1-pr),pr/(1-pr)))
  cc <- avg(I[,ref],I*prob[,ref]/prob)
  c(st,cc,cc-st)
}
a <- differentiate(native,40)
ab <- differentiate(function(W) native(W,2),40)
tinyref <- rbind(a,ab)[,c(1:6,2,5)]
tinyobs <- as.matrix(read.csv("tinyfits.csv"))
stopifnot(identical(dim(tinyobs),dim(tinyref)),all(is.finite(tinyobs)))
tiny_err <- max(abs(tinyobs-tinyref))
cat(sprintf("Native tiny responses in both reference populations, rescaled error %.12g\n",tiny_err))
stopifnot(tiny_err<1e-10)
i <- 1:720
j <- ceiling(i/12)
g <- ifelse((i-1)%%3==0,0,1+(i-1)%%3)
t <- 1+floor((i-1)/3)%%4
x <- as.numeric(j<=15+5*t+2*(g==3))
y <- g+t+x+(g>0 & t>=g)*(x+t)+sin(j+g*t)
event <- function(W) {
  w <- W[ceiling(j/2)]
  cell <- function(a,b,ref) {
    sum(sapply(0:1,function(l) {
      f <- function(G,T) {
        z <- g==G & t==T & x==l
        weighted.mean(y[z],w[z])
      }
      (f(a,b)-f(a,a-1)-f(0,b)+f(0,a-1))*sum(w[g==a & t==ref & x==l])
    }))
  }
  c((cell(2,2,2)+cell(3,3,3))/sum(w[g==t]),cell(2,4,1)/sum(w[g==2 & t==1]))
}
b <- differentiate(event,30)
ref <- c(a[c(1,2,4,5,6)],b[c(1,3,2,4)])
actual <- unlist(read.csv("stata.csv"),use.names=FALSE)
stopifnot(length(ref)==length(actual),all(is.finite(c(ref,actual))))
err <- abs(ref-actual)
print(data.frame(R=ref,Stata=actual,abs_error=err))
# Fourth-order differences of complete weighted refits, by row and by cluster.
jacobian <- function(f,n,h=0.001) {
  sapply(seq_len(n),function(k) {
    e <- h*(seq_len(n)==k)
    (8*(f(1+e)-f(1-e))-(f(1+2*e)-f(1-2*e)))/(12*h)
  })
}
se <- function(J) sqrt(rowSums(J^2)*ncol(J)/(ncol(J)-1))
strat <- function(w,shift=0) {
  i <- 1:80
  cell <- ceiling(i/20)
  x <- (i-1)%%20 < c(4,16,10,10)[cell]
  v <- c(1,1,-1,-1,rep(0,76))+shift*x*(cell==1)
  contrasts <- sapply(c(FALSE,TRUE),function(l)
    sum(c(1,-1,-1,1)*sapply(1:4,function(k) {
      sel <- cell==k & x==l
      weighted.mean(v[sel],w[sel])
    })))
  avg <- function(sel) weighted.mean(contrasts[x[sel]+1],w[sel])
  st <- avg(cell<=2)
  cc <- avg(cell==1)
  c(st,cc,cc-st)
}
iid <- se(jacobian(strat,80))
clu <- se(jacobian(function(w) strat(rep(w,each=2)),40))
# Drop different sets of respondents at each date in both adoption cohorts.
keep <- g==0 | j<=60-(3*g+5*t)%%14
base <- function(W) {
  w <- W[ceiling(j/2)]*keep
  vapply(0:2,function(k) {
    cohorts <- (2:3)[2:3+k<=4]
    num <- den <- 0
    for (G in cohorts) for (l in 0:1) {
      mu <- function(a,b) {
        sel <- g==a & t==b & x==l
        weighted.mean(y[sel],w[sel])
      }
      mass <- sum(w[g==G & t==G-1 & x==l])
      num <- num+mass*(mu(G,G+k)-mu(G,G-1)-mu(0,G+k)+mu(0,G-1))
      den <- den+mass
    }
    num/den
  },numeric(1))
}
J <- jacobian(base,30)
est <- base(rep(1,30))
sdev <- se(J)
print(rbind(iid,clu,est,sdev))
# Hold the random variates fixed. The studentized process uses the numerical
# Jacobian of the three separately refitted reference-population estimates.
draws <- as.matrix(read.csv("draws.csv"))
stopifnot(identical(dim(draws),c(30L,199L)))
sup <- apply(abs((J%*%draws)*sqrt(30/29)/sdev),2,max)
crit <- unname(quantile(sup,.95,type=1))
audit <- c(iid,clu,as.vector(rbind(est,sdev,est-crit*sdev,est+crit*sdev)),crit)
obs <- unlist(read.csv("derivatives.csv"),use.names=FALSE)
stopifnot(length(audit)==length(obs),all(is.finite(c(audit,obs))))
delta <- abs(audit-obs)
print(data.frame(R=audit,Stata=obs,abs_error=delta))
cat(sprintf("Strata iid and cluster SE maximum absolute error %.12g\n",max(delta[1:6])))
cat(sprintf("Baseline events and simultaneous bands maximum absolute error %.12g\n",max(delta[-(1:6)])))
# Single-event inference in the original units, compared to rescaled Stata runs.
model <- function(w) strat(w,shift=.2)
rowJ <- jacobian(model,80)
clusterJ <- jacobian(function(w) model(rep(w,each=2)),40)
point <- model(rep(1,80))
sim <- as.matrix(read.csv("scale_draws.csv"))
tab <- as.matrix(read.csv("scale.csv"))
stopifnot(identical(dim(sim),c(40L,99L)),identical(dim(tab),c(5L,8L)),
          all(is.finite(tab)),all(tab[,1]==c(1,1e-15,1e-8,1e8,1e15)))
pert <- clusterJ%*%sim*sqrt(40/39)
p_iid <- 2*pnorm(-abs(point[3])/sqrt(sum(rowJ[3,]^2)))
p_mult <- (1+sum(abs(pert[3,])>=abs(point[3])))/100
cv <- unname(quantile(abs(pert[2,])/se(clusterJ)[2],.95,type=1))
target <- c(p_iid,p_mult,se(clusterJ)[3],cv,se(clusterJ)[2],
            point[2]+c(-1,1)*cv*se(clusterJ)[2])
unit_err <- max(abs(sweep(tab[,-1],2,target)))
spread <- max(abs(sweep(tab[,-1],2,tab[1,-1])))
cat(sprintf("Scale invariance maximum absolute difference %.12g, independent R error %.12g\n",spread,unit_err))
stopifnot(spread<1e-12,unit_err<1e-10)
# The exactly representable shift fixture is 5 * 2^-21 times the base design.
# Its additional early control enters no comparison and receives zero weight.
shift <- as.matrix(read.csv("shift.csv"))
factor_y <- 5*2^(-21)
shift_ref <- c(p_iid,p_mult,se(clusterJ)[3]*factor_y,cv,
               c(point[2],se(clusterJ)[2],target[6:7])*factor_y)
stopifnot(identical(dim(shift),c(3L,8L)),all(is.finite(shift)))
translation <- max(abs(sweep(shift,2,shift[1,])))
shift_err <- max(abs(sweep(shift,2,shift_ref)))
cat(sprintf("Translation and inactive row difference %.12g, independent R error %.12g\n",translation,shift_err))
stopifnot(translation<1e-12,shift_err<1e-10)
cat(sprintf("maximum absolute error %.12g\n",max(err,delta,unit_err,tiny_err,shift_err)))
stopifnot(max(err)<1e-10,max(delta)<1e-10)
cat("PASS independent R comparison\n")

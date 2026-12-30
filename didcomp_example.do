version 16.0
clear
set obs 480
gen long j=ceil(_n/4)
gen byte d=mod(_n-1,4)<2
gen byte p=mod(_n,2)
gen double x=sin(j*.19)+cos(j*.41+d+.7*p)+.17*d*p
gen double y=2*d*p+d+.7*p+x+.15*x^2+sin(j*.3+d-p)
gen int cl=ceil(j/3)
didcomp y, group(d) post(p) covs(x) cluster(cl)
clear
set obs 720
gen int j=ceil(_n/12)
gen int g=cond(mod(_n-1,3)==0,0,2+mod(_n-1,3)-1)
gen int t=1+mod(floor((_n-1)/3),4)
gen byte x=j<=15+5*t+2*(g==3)
gen double y=g+t+x+(g>0 & t>=g)*(g+x+t-g)+sin(j+g*t)
gen int cl=ceil(j/2)
didcompgt y, gvar(g) time(t) strata(x) cluster(cl) event

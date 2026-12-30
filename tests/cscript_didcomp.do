version 16.0
clear all
capture confirm file "tests/cscript_didcomp.do"
if !_rc cd tests
if c(MP) set processors 2
set more off
set graphics off
adopath ++ ".."
cscript didcomp certification adofiles didcomp didcompgt
log using certification.log, text replace name(cert)
di "Stata " c(stata_version) " MP=" c(MP)
tempfile rendered
translate "../didcompgt.sthlp" "`rendered'", translator(smcl2log) replace
confirm file "`rendered'"
di "PASS didcompgt SMCL translation"
translate "../didcomp.sthlp" "`rendered'", translator(smcl2log) replace
confirm file "`rendered'"
di "PASS didcomp SMCL translation"
local old `c(varabbrev)'
foreach setting in off on {
    set varabbrev `setting'
    di "Testing varabbrev `setting'"
    clear
clear
set obs 480
gen long j=ceil(_n/4)
gen byte d=mod(_n-1,4)<2
gen byte p=mod(_n,2)
gen double x=sin(j*.19)+cos(j*.41+d+.7*p)+.17*d*p
gen double y=2*d*p+d+.7*p+x+.15*x^2+sin(j*.3+d-p)
gen int cl=ceil(j/3)
datasignature
local sig "`r(datasignature)'"
local state `c(rngstate)'
didcomp y, group(d) post(p) covs(x) cluster(cl) reps(59)
matrix M=r(results)
assert r(N)==480
assert r(clusters)==40
assert r(trimmed)==0
assert !missing(r(min_gps)) & r(min_gps)>0 & r(min_gps)<.25
assert abs(r(difference)-r(att)+r(stationary))<1e-12
assert abs(r(att)-2)<.25
assert inrange(r(p),0,1)
assert !missing(M[3,2]) & M[3,2]>0
assert abs(M[1,2]-2.021976401010082)<1e-7
assert abs(M[4,2]-.107260481490339)<1e-7
assert !missing(M[4,3]) & M[4,3]>0
assert "`state'"=="`c(rngstate)'"
datasignature
assert "`r(datasignature)'"=="`sig'"
quietly didcomp y, g(d) p(p) covs(x) cl(cl) reps(59) influence(is ic)
assert reldif(r(results)[3,2],M[3,2])<1e-12
quietly summarize ic
assert abs(r(mean))<1e-9
assert abs(r(sd)/sqrt(r(N))-M[2,2])<1e-9
quietly didcomp y, g(d) p(p) covs(x) trim(.20)
assert !missing(r(trimmed),r(N)) & r(trimmed)>0 & r(N)>4
* Prior estimates survive native fits and a rank failure after mlogit.
gen double constant=7
gen double zero=0
gen double tiny=1e-15*y
gen double singular=cond(d & p,0,x)
gen byte g=2*d
gen byte t=1+p
foreach mode in empty prior {
    ereturn clear
    if "`mode'"=="prior" {
        quietly regress y x if j<100
        matrix savedB=e(b)
        matrix savedV=e(V)
    }
    datasignature
    local before "`r(datasignature)'"
    local oldrng `c(rngstate)'
    foreach cmd in didcomp didcompgt {
        local opt g(d) p(p)
        if "`cmd'"=="didcompgt" local opt g(g) t(t) e
        foreach v in x singular {
            capture quietly `cmd' y, `opt' covs(`v') cl(cl) re(19)
            local status=_rc
            assert `status'==cond("`v'"=="singular",459,0)
            if "`mode'"=="prior" {
                assert "`e(cmd)'"=="regress" & "`e(depvar)'"=="y" & e(N)==396
                assert e(sample)==(j<100)
                assert mreldif(e(b),savedB)==0 & mreldif(e(V),savedV)==0
            }
            else assert "`e(cmd)'"==""
            assert "`c(rngstate)'"=="`oldrng'"
            datasignature
            assert "`r(datasignature)'"=="`before'"
        }
    }
}
di "PASS both commands restore prior and empty e(), data and RNG on success and 459"
ereturn clear
matrix TinyFits=J(2,8,.)
local rr 0
foreach ref in current baseline {
    local ++rr
    foreach v in constant zero {
        capture noisily didcomp `v', g(d) p(p) covs(x) ref(`ref') cl(cl) re(19)
        assert _rc==0
        matrix Flat=r(results)
        assert missing(r(p)) & missing(r(p_iid))
        forvalues k=1/3 {
            assert Flat[1,`k']==0 & Flat[2,`k']==0 & Flat[3,`k']==0 & Flat[4,`k']==0
        }
        capture noisily didcompgt `v', g(g) t(t) covs(x) ref(`ref') e cl(cl) re(19)
        assert _rc==0
        assert r(critical)==0
        matrix FlatBand=r(event)
        assert FlatBand[1,2]==0 & FlatBand[1,3]==0 & FlatBand[1,4]==0 & FlatBand[1,5]==0
    }
    quietly didcomp y, g(d) p(p) covs(x) ref(`ref') cl(cl) re(59)
    matrix Native=r(results)
    matrix P0=(r(p_iid),r(p))
    capture noisily didcomp tiny, g(d) p(p) covs(x) ref(`ref') cl(cl) re(59)
    assert _rc==0
    matrix Small=r(results)*1e15
    assert mreldif(Native,Small)<1e-11
    assert abs(P0[1,1]-r(p_iid))<1e-11 & abs(P0[1,2]-r(p))<1e-12
    assert !missing(Small[4,2]) & Small[4,2]>0
    quietly didcompgt y, g(g) t(t) covs(x) ref(`ref') e cl(cl) re(59)
    matrix NativeGT=r(event)
    scalar cvnative=r(critical)
    capture noisily didcompgt tiny, g(g) t(t) covs(x) ref(`ref') e cl(cl) re(59)
    assert _rc==0
    matrix SmallGT=r(event)
    assert abs(cvnative-r(critical))<1e-12
    forvalues k=2/5 {
        assert abs(NativeGT[1,`k']-1e15*SmallGT[1,`k'])<1e-11
    }
    assert abs(SmallGT[1,2]*1e15-Small[1,2])<1e-11
    assert abs(SmallGT[1,3]*1e15-Small[4,2])<1e-11
    matrix TinyFits[`rr',1]=(Small[1,1..3],Small[4,1..3],1e15*SmallGT[1,2],1e15*SmallGT[1,3])
    di "PASS covs() zero, constant and tiny outcomes: `ref'"
}
preserve
clear
svmat double TinyFits
format TinyFits* %24.17g
export delimited using tinyfits.csv, replace datafmt
restore
drop g t zero constant tiny singular
gen double exact=1+2*d+p+3*d*p
quietly didcomp exact, g(d) p(p)
assert abs(r(att)-3)<1e-12
assert abs(r(stationary)-3)<1e-12
assert r(results)[2,2]<1e-12
* External fitted values are fixed. Four constant cell outcomes have zero SE.
forvalues k=1/4 {
    gen double gp`k'=.25
    gen double mu`k'=0
}
quietly didcomp exact, g(d) p(p) gps(gp1 gp2 gp3 gp4) mu(mu1 mu2 mu3 mu4) cl(cl) influence(fs fc)
matrix Fixed=r(results)
assert abs(r(att)-3)<1e-12 & abs(r(stationary)-3)<1e-12
assert abs(fs)<1e-12 & abs(fc)<1e-12
forvalues k=1/3 {
    assert abs(Fixed[2,`k'])<1e-12
    assert abs(Fixed[3,`k'])<1e-12
    assert abs(Fixed[4,`k'])<1e-12
}
di "PASS external normalized denominators: constant cell outcomes"
preserve
clear
set obs 80
gen byte d=_n<=40
gen byte p=mod(_n-1,40)<20
gen byte x=mod(_n-1,20)<cond(d,cond(p,4,16),10)
gen double y=(_n<=2)-inrange(_n,3,4)
gen byte cl=ceil(_n/2)
didcomp y, g(d) p(p) strata(x) cluster(cl) influence(st cc)
matrix Sat=r(results)
assert abs(st-10*y)<1e-12 & abs(cc-4*y)<1e-12
assert abs(Sat[2,1]-.251577302713292)<1e-10
assert abs(Sat[2,2]-.100630921085318)<1e-10
assert abs(Sat[2,3]-.150946381627974)<1e-10
assert abs(Sat[4,1]-.358057437019611)<1e-10
assert abs(Sat[4,2]-.143222974807876)<1e-10
assert abs(Sat[4,3]-.214834462211735)<1e-10
di "PASS saturated first stages: iid and cluster derivatives"
* One event with no dispersion must have a finite singleton band.
gen byte g=2*d
gen byte t=p+1
gen double exact=1+2*d+p+3*d*p
gen double zero=0
foreach outcome in exact zero {
    local truth=cond("`outcome'"=="exact",3,0)
    quietly didcomp `outcome', g(d) p(p) re(19)
    matrix Deg=r(results)
    assert r(att)==`truth' & missing(r(p)) & missing(r(p_iid))
    forvalues k=1/3 {
        assert Deg[2,`k']==0 & Deg[3,`k']==0 & Deg[4,`k']==0
    }
    didcompgt `outcome', g(g) t(t) event re(19)
    matrix Band=r(event)
    assert r(critical)==0 & rowsof(Band)==1
    assert Band[1,2]==`truth' & Band[1,3]==0
    assert Band[1,4]==`truth' & Band[1,5]==`truth'
}
di "PASS single zero-variance event: [3,3] and [0,0]"
replace y=y+.2*x*d*p
matrix Scale=J(5,8,.)
local row 0
foreach s in 1 1e-15 1e-8 1e8 1e15 {
    local ++row
    gen double z=y*`s'
    quietly didcomp z, g(d) p(p) str(x) cl(cl) re(99)
    assert !missing(r(p_iid),r(p),r(results)[4,3]) & r(results)[4,3]>0
    matrix Scale[`row',1]=(`s',r(p_iid),r(p),r(results)[4,3]/`s')
    quietly didcompgt z, g(g) t(t) str(x) cl(cl) event re(99) l(95)
    matrix Band=r(event)
    assert !missing(r(critical),Band[1,3]) & r(critical)>0 & Band[1,3]>0
    assert !missing(Band[1,4],Band[1,5]) & Band[1,4]<Band[1,5]
    matrix Scale[`row',5]=(r(critical),Band[1,3]/`s',Band[1,4]/`s',Band[1,5]/`s')
    forvalues k=2/8 {
        assert abs(Scale[`row',`k']-Scale[1,`k'])<1e-12
    }
    drop z
}
matrix colnames Scale=scale p_iid p se_diff critical se_event lower upper
matlist Scale, format(%15.10g)
* Dyadic increments make the 1e6 translation exactly representable in doubles.
gen double u=(5*((_n<=2)-inrange(_n,3,4))+x*d*p)*2^(-21)
gen double v=u+1e6
assert v-1e6==u
matrix Shift=J(3,8,.)
local k 0
foreach outcome in u v unrelated {
    local ++k
    if "`outcome'"=="unrelated" {
        set obs 81
        replace g=0 in 81
        replace t=0 in 81
        replace x=0 in 81
        replace cl=41 in 81
        gen double unrelated=cond(_n==81,1e13,u)
    }
    quietly didcomp `outcome' if t>=1, g(d) p(p) str(x) cl(cl) re(99)
    matrix Shift[`k',1]=(r(p_iid),r(p),r(results)[4,3])
    quietly didcompgt `outcome', g(g) t(t) str(x) cl(cl) e re(99)
    matrix Bounds=r(event)
    matrix Shift[`k',4]=(r(critical),Bounds[1,2..5])
    assert !missing(r(critical),Bounds[1,3]) & r(critical)>0 & Bounds[1,3]>0
    forvalues h=1/8 {
        assert abs(Shift[`k',`h']-Shift[1,`h'])<1e-12
    }
}
matrix colnames Shift=p_iid p se_diff critical att se_event lower upper
matlist Shift, format(%15.9g)
di "PASS centered threshold: outcome +1e6 and inactive 1e13 row"
clear
svmat double Shift, names(col)
format _all %24.17g
export delimited using shift.csv, replace datafmt
di "PASS unit invariance at 1e-15, 1e-8, 1e8 and 1e15 with l(95)"
clear
svmat double Scale, names(col)
format _all %24.17g
export delimited using scale.csv, replace datafmt
clear
set seed 12345
mata: W=J(40,0,.)
forvalues b=1/99 {
    mata: W=(W,rnormal(1,40,0,1)')
}
mata: st_matrix("W",W)
svmat double W
format W* %24.17g
export delimited using scale_draws.csv, replace datafmt
restore
capture didcomp y, g(d) p(p) covs(x) strata(j)
assert _rc==198
capture didcomp y, g(d) p(p) trim(.25)
assert _rc==198
capture didcomp y, g(d) p(p) paperfits
assert _rc==198
capture didcomp y if d, g(d) p(p)
assert _rc==459
capture didcomp y if 0, g(d) p(p)
assert _rc==2000
replace x=. in 1
capture didcomp y, g(d) p(p) covs(x)
assert _rc==459
replace d=2 in 1
capture didcomp y, g(d) p(p)
assert _rc==459
clear
set obs 720
gen int j=ceil(_n/12)
gen int g=cond(mod(_n-1,3)==0,0,2+mod(_n-1,3)-1)
gen int t=1+mod(floor((_n-1)/3),4)
gen byte x=j<=15+5*t+2*(g==3)
gen double y=g+t+x+(g>0 & t>=g)*(g+x+t-g)+sin(j+g*t)
gen int cl=ceil(j/2)
datasignature
local sig "`r(datasignature)'"
didcompgt y, g(g) t(t) strata(x) cl(cl) event reps(79)
matrix E=r(event)
matrix C=r(cells)
assert rowsof(C)==5
assert rowsof(E)==3
assert E[1,6]==120
assert E[3,6]==60
assert abs(E[1,2]-(C[1,7]+C[4,7])/2)<1e-10
assert abs(E[3,2]-C[3,7])<1e-10
assert abs(E[3,3]-C[3,9])<1e-10
assert abs(E[2,5]-E[2,2]-r(critical)*E[2,3])<1e-10
assert !missing(r(critical)) & r(critical)>0
datasignature
assert "`sig'"=="`r(datasignature)'"
quietly didcompgt y, g(g) t(t) strata(x) cl(cl) event refpop(baseline) reps(79)
matrix F=r(event)
assert !missing(F[3,2],E[3,2]) & abs(F[3,2]-E[3,2])>.1
assert abs(F[3,3]-.125975747310777)<1e-7
assert "`r(refpop)'"=="baseline"
capture didcompgt y if g>0, g(g) t(t) event
assert _rc==459
capture didcompgt y, g(g) t(t) refpop(other)
assert _rc==198
* Unequal cohort-date counts identify the reference-share derivative.
drop if g>0 & j>60-mod(3*g+5*t,14)
didcompgt y, g(g) t(t) strata(x) cl(cl) event refpop(baseline) reps(199) seed(1729)
matrix U=r(event)
scalar supcrit=r(critical)
assert U[1,6]==104 & U[2,6]==104 & U[3,6]==49
assert abs(U[1,3]-.165523003168031)<1e-10
assert abs(U[2,3]-.139219247815716)<1e-10
assert abs(U[3,3]-.153796163257871)<1e-10
assert !missing(supcrit) & supcrit>0
assert abs(supcrit-2.477724569181089)<1e-8
forvalues k=1/3 {
    assert abs(U[`k',4]-U[`k',2]+supcrit*U[`k',3])<1e-10
    assert abs(U[`k',5]-U[`k',2]-supcrit*U[`k',3])<1e-10
}
di "PASS unequal cohort counts: baseline events 0/1/2 and bands"
clear
set seed 1729
mata: W=J(30,0,.)
forvalues b=1/199 {
    mata: W=(W,rnormal(1,30,0,1)')
}
mata: st_matrix("W",W)
svmat double W
format W* %24.17g
export delimited using draws.csv, replace datafmt
clear
matrix Audit=(Sat[2,1..3],Sat[4,1..3],U[1,2..5],U[2,2..5],U[3,2..5],supcrit)
svmat double Audit
format Audit* %24.17g
export delimited using derivatives.csv, replace datafmt
clear
matrix O=(M[1,1],M[1,2],M[4,1],M[4,2],M[4,3],E[1,2],E[1,3],F[3,2],F[3,3])
svmat double O
format O* %24.17g
export delimited using stata.csv, replace datafmt
    capture confirm file "../../../checks/seq_reference.csv"
    local check_rc = _rc
    if `check_rc' == 601 {
        display as text "SKIP Table 4: external project benchmarks unavailable (../../../checks/seq_reference.csv)"
    }
    else {
        if `check_rc' exit `check_rc'
        local root "../../../checks"
        import delimited using "`root'/seq_reference.csv", clear asdouble
        mkmat sz dr szse drse p, matrix(Gold)
        forvalues h=1/4 {
            import delimited using "`root'/score`h'.csv", clear asdouble
            mkmat hs4 ifs ifc gap, matrix(Score)
            import delimited using "`root'/seq`h'.csv", clear asdouble
            quietly didcomp y, group(d) post(post) gps(p11 p10 p01 p00) mu(mu11 mu10 mu01 mu00) paperfits influence(st cc)
            matrix R=r(results)
            assert abs(r(p_iid)-Gold[`h',5])<1e-8
            assert abs(R[1,1]-Gold[`h',1])<1e-8
            assert abs(R[1,2]-Gold[`h',2])<1e-8
            assert abs(R[2,1]-Gold[`h',3])<1e-8
            assert abs(R[2,2]-Gold[`h',4])<1e-8
            assert _N==rowsof(Score)
            assert hs4==Score[_n,1]
            assert abs(st-Score[_n,2])<1e-8
            assert abs(cc-Score[_n,3])<1e-8
            assert abs(R[1,3]-Score[_n,4])<1e-8
            di "PASS Table 4 outcome `h' and row influence functions"
        }
    }

    di "PASS didcomp numerical and boundary checks varabbrev `setting'"
}
set varabbrev `old'
local source = substr("`c(pwd)'",1,strlen("`c(pwd)'")-6)
local oldplus "`c(sysdir_plus)'"
capture mkdir "plus"
capture mkdir "download"
sysdir set PLUS "`c(pwd)'/plus/"
adopath - ".."
net set ado PLUS
net set other "`c(pwd)'/download"
net install didcomp, from("`source'") replace
discard
foreach cmd in didcomp didcompgt {
    which `cmd'
    findfile `cmd'.ado
    assert !missing("`r(fn)'") & strpos(subinstr("`r(fn)'","\","/",.),"/plus/")>0
    findfile `cmd'.sthlp
    assert !missing("`r(fn)'") & strpos(subinstr("`r(fn)'","\","/",.),"/plus/")>0
}
net get didcomp, from("`source'") replace
confirm file "download/didcomp_example.do"
do "download/didcomp_example.do"
ado uninstall didcomp
discard
foreach cmd in didcomp didcompgt {
    capture confirm file "plus/d/`cmd'.ado"
    assert _rc==601
}
sysdir set PLUS "`oldplus'"
di "PASS isolated PLUS install / which / findfile / net get / example / uninstall"
di "didcomp CERTIFICATION COMPLETE"
log close cert

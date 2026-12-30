*! didcomp 1.0.0 30dec2026 Chenzhao Li and Weihao Chi
* Copyright (c) 2026 Chenzhao Li. MIT License.
program define didcomp, rclass sortpreserve
    version 16.0
    syntax varname(numeric) [if] [in], Group(varname numeric) Post(varname numeric) ///
        [STRata(varlist numeric) COVs(varlist numeric) GPS(varlist numeric min=4 max=4) ///
        MU(varlist numeric min=4 max=4) PAPERfits INFluence(namelist min=2 max=2) ///
        CLuster(varname) REps(integer 199) SEed(integer 12345) TRim(real 0) REFpop(string)]
    if "`refpop'"=="" local refpop current
    if !inlist("`refpop'","current","baseline") | `reps'<2 | !inrange(`seed',0,2147483647) | `trim'<0 | `trim'>=.25 exit 198
    if ("`gps'"=="")!=("`mu'"=="") | ("`gps'"!="")+("`strata'"!="")+("`covs'"!="")>1 exit 198
    if "`paperfits'"!="" & ("`gps'"=="" | `trim'>0 | "`refpop'"!="current") exit 198
    if "`influence'"!="" {
        confirm new variable `influence'
        local names : list uniq influence
        if `: word count `names''!=2 exit 198
    }
    local y `varlist'
    marksample use, novarlist
    tempname prior
    _estimates hold `prior', restore nullok
    quietly count if `use'
    local initial=r(N)
    if !`initial' exit 2000
    markout `use' `y' `group' `post' `gps' `mu' `strata' `covs' `cluster', strok
    quietly count if `use' & inlist(`group',0,1) & inlist(`post',0,1)
    if r(N)!=`initial' exit 459
    local saturated=("`covs'`gps'"=="")
    tempvar cell id row s
    quietly gen long `row'=_n
    quietly gen byte `cell'=1+2*(1-`group')+(1-`post') if `use'
    forvalues i=1/4 {
        quietly count if `use' & `cell'==`i'
        if !r(N) exit 459
    }
    if "`cluster'"=="" local id `row'
    else quietly egen long `id'=group(`cluster') if `use'
    // Work in deviations before estimating cell means or OLS response surfaces.
    // Subtracting a common observed origin preserves all four-cell contrasts.
    if "`gps'"=="" {
        tempvar centered
        quietly summarize `row' if `use', meanonly
        local first=r(min)
        quietly generate double `centered'=`y'-`y'[`first'] if `use'
        local y `centered'
    }
    if "`covs'"!="" {
        local scaled
        foreach v of local covs {
            tempvar x
            quietly summarize `v' if `use'
            if missing(r(sd)) | r(sd)<=0 exit 459
            quietly generate double `x'=(`v'-r(mean))/r(sd) if `use'
            local scaled `scaled' `x'
        }
        local covs `scaled'
        quietly mlogit `cell' `covs' if `use', baseoutcome(4) nolog tolerance(1e-10) nrtolerance(1e-10)
        if !e(converged) | e(N)!=`initial' exit 430
        forvalues i=1/4 {
            tempvar p
            quietly predict double `p' if `use', outcome(`i') pr
            local gps `gps' `p'
        }
    }
    else if "`gps'"=="" {
        if "`strata'"=="" quietly gen byte `s'=1 if `use'
        else quietly egen long `s'=group(`strata') if `use'
        forvalues i=1/4 {
            tempvar p f
            quietly bysort `s': egen double `p'=mean(`cell'==`i') if `use'
            quietly by `s': egen double `f'=mean(cond(`cell'==`i',`y',.)) if `use'
            quietly count if `use' & (`p'==0 | missing(`f'))
            if r(N) exit 459
            local gps `gps' `p'
            local mu `mu' `f'
        }
        quietly sort `row'
    }
    tempvar least total
    quietly egen double `least'=rowmin(`gps') if `use'
    quietly egen double `total'=rowtotal(`gps') if `use'
    quietly count if `use' & (`least'<=0 | missing(`least') | (abs(`total'-1)>1e-6 & "`paperfits'"==""))
    if r(N) exit 459
    quietly replace `use'=0 if `least'<`trim'
    quietly count if `use'
    local n=r(N)
    if `n'<4 exit 459
    if "`covs'"!="" {
        if `n'<`initial' {
            quietly mlogit `cell' `covs' if `use', baseoutcome(4) nolog tolerance(1e-10) nrtolerance(1e-10)
            if !e(converged) | e(N)!=`n' exit 430
            local gps
            forvalues i=1/4 {
                tempvar p
                quietly predict double `p' if `use', outcome(`i') pr
                local gps `gps' `p'
            }
        }
        forvalues i=1/4 {
            tempvar f
            // OLS residual df count independent design columns even for constant y.
            quietly regress `y' `covs' if `use' & `cell'==`i'
            if e(N)-e(df_r)!=1+`: word count `covs'' exit 459
            quietly predict double `f' if `use', xb
            local mu `mu' `f'
        }
    }
    local paper=("`paperfits'"!="")
    local ref=1+("`refpop'"=="baseline")
    tempname R C V
    local state `c(rngstate)'
    set seed `seed'
    capture noisily mata: _dcp_fit("`y' `group' `post' `gps' `mu' `id' `covs'","`use'",`paper',`saturated',`ref',`reps',"`R'","`C'","`V'","`influence'")
    local rc=_rc
    quietly set rngstate `state'
    if `rc' exit `rc'
    matrix colnames `R'=stationary composition difference
    matrix rownames `R'=ATT iid_SE multiplier_SE cluster_SE
    matrix colnames `C'=count max_normalized_weight
    matrix rownames `C'=treated_post treated_pre control_post control_pre
    di as txt "Repeated cross-sections, `refpop' target. Difference = composition - stationary"
    matlist `R', format(%12.7g)
    di "Paired multiplier p = " %7.4f `V'[1,2] "   min GPS = " %9.5g `V'[1,4]
    return scalar N=`n'
    return scalar trimmed=`initial'-`n'
    return scalar stationary=`R'[1,1]
    return scalar att=`R'[1,2]
    return scalar difference=`R'[1,3]
    return scalar p_iid=`V'[1,1]
    return scalar p=`V'[1,2]
    return scalar clusters=`V'[1,3]
    return scalar min_gps=`V'[1,4]
    return local refpop `refpop'
    return matrix cells=`C'
    return matrix results=`R'
end

mata:
void _dcp_fit(string scalar v,string scalar use,real scalar paper,real scalar saturated,real scalar ref,
    real scalar B,string scalar out,string scalar cells,string scalar sv,string scalar influence)
{
    real matrix A,G,M,I,W,C,S,R,X,H,U,P,L,D
    real colvector y,d,t,pr,target,psi,sg,z,e,h,id,o,mass
    real scalar i,j,k,l,n,den,b,pv,r,pboot,tol
    real rowvector adj
    A=st_data(.,tokens(v),use); n=rows(A)
    y=A[,1]; d=A[,2]; t=A[,3]; id=A[,12]
    G=A[,4..7]; M=A[,8..11]
    I=(d:*t,d:*(1:-t),(1:-d):*t,(1:-d):*(1:-t))
    if (hasmissing(A) | min(G)<=0 | max(G)>=1 | min(colsum(I))<1) _error(459)
    pr=G[,1]+G[,2]
    if (paper) pr=rowmin((rowmax((pr,J(n,1,.005))),J(n,1,.995)))
    if (min(pr)<=0 | max(pr)>=1) _error(459)
    sg=(1\-1\-1\1)
    S=J(n,3,0); R=J(4,3,.); C=J(4,2,.)
    // Multinomial scores and information for the first three logits.
    k=cols(A)-12
    if (k) {
        X=(J(n,1,1),A[,13..cols(A)]); k=cols(X)
        H=J(3*k,3*k,0); U=J(n,0,.)
        for (i=1;i<=3;i++) {
            U=(U,X:*(I[,i]-G[,i]))
            for (l=1;l<=3;l++) H[|(i-1)*k+1,(l-1)*k+1\i*k,l*k|]=quadcross(X,G[,i]:*((i==l):-G[,l]),X)
        }
        if (rank(H)<3*k) _error(459)
        U=U*invsym(H)
    }
    for (j=1;j<=2;j++) {
        W=I
        if (j==1) {
            target=d
            for (i=3;i<=4;i++) W[,i]=I[,i]:*pr:/(1:-pr)
        }
        else {
            target=I[,ref]
            for (i=1;i<=4;i++) W[,i]=I[,i]:*G[,ref]:/G[,i]
        }
        if (saturated) {
            // Within-stratum residual sums vanish at every empirical weight.
            // Differentiate stratum mass and the four fitted cell means directly.
            mass=(j==1 ? pr : G[,ref])/mean(target)
            target=target/mean(target)
            R[1,j]=mean(target:*(M*sg))
            S[,j]=target:*(M*sg:-R[1,j])
            for (i=1;i<=4;i++) {
                z=I[,i]:*mass:/G[,i]
                S[,j]=S[,j]+sg[i]*z:*(y-M[,i])
                if (j==2) C[i,.]=(sum(I[,i]),max(z)/n)
            }
            continue
        }
        target=target/mean(target)
        psi=target:*(M*sg)
        for (i=1;i<=4;i++) {
            z=W[,i]/mean(W[,i])
            e=y-M[,i]
            psi=psi+sg[i]*z:*e
            if (j==2) C[i,.]=(sum(I[,i]),max(z)/n)
        }
        R[1,j]=mean(psi)
        S[,j]=psi-target*R[1,j]
        // The historical Table 4 score uses its original centering convention.
        if (!paper) {
            for (i=1;i<=4;i++) {
                z=W[,i]/mean(W[,i]); e=y-M[,i]
                S[,j]=S[,j]+sg[i]*(target-z)*mean(z:*e)
                if (!k) continue
                // Additional derivatives for estimated logit and OLS coefficients.
                adj=quadcross(target-z,X)*invsym(quadcross(X,I[,i],X))
                S[,j]=S[,j]+sg[i]*(X*adj'):*I[,i]:*e
                for (l=1;l<=3;l++) {
                    if (j==1) h=(i>2)*G[,l]:*((l<=2):-pr):/(pr:*(1:-pr))
                    else h=J(n,1,(ref==l)-(i==l))
                    S[,j]=S[,j]+sg[i]*U[,((l-1)*k+1)..(l*k)]*quadcross(X,z:*h:*(e:-mean(z:*e)))
                }
            }
        }
    }
    R[1,3]=R[1,2]-R[1,1]; S[,3]=S[,2]-S[,1]
    R[2,.]=sqrt(diagonal(variance(S))'/n)
    // Express the tolerance and both paired test denominators in outcome units.
    tol=1e-12*max(abs(y:-mean(y)))
    den=sqrt(quadcross(S[,3],S[,3]))/n
    pv=(den>tol & den<.) ? chi2tail(1,(R[1,3]/den)^2) : .
    o=order(id,1); P=panelsetup(id[o],1); r=rows(P)
    if (r<2 | hasmissing(S)) _error(459)
    L=panelsum(S[o,.],P)/n
    R[4,.]=sqrt(colsum(L:^2)*r/(r-1))
    D=J(B,3,.)
    for (b=1;b<=B;b++) D[b,.]=rnormal(1,r,0,1)*L*sqrt(r/(r-1))
    R[3,.]=sqrt(diagonal(variance(D)))'
    pboot=(R[4,3]>tol & R[4,3]<.) ? (1+sum(abs(D[,3]):>=abs(R[1,3])))/(B+1) : .
    if (influence!="") st_store(.,st_addvar("double",tokens(influence)),use,S[,1..2])
    st_matrix(out,R); st_matrix(cells,C); st_matrix(sv,(pv,pboot,r,min(G)))
}
end

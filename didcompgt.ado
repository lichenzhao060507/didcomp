*! didcompgt 1.0.0 30dec2026 Chenzhao Li and Weihao Chi
* Copyright (c) 2026 Chenzhao Li. MIT License.
program define didcompgt, rclass sortpreserve
    version 16.0
    syntax varname(numeric) [if] [in], Gvar(varname numeric) Time(varname numeric) ///
        [STRata(varlist numeric) COVs(varlist numeric) CLuster(varname) REps(integer 199) ///
        SEed(integer 12345) Event REFpop(string) Level(cilevel)]
    if "`refpop'"=="" local refpop current
    if !inlist("`refpop'","current","baseline") | `reps'<2 | !inrange(`seed',0,2147483647) exit 198
    if "`strata'"!="" & "`covs'"!="" exit 198
    marksample use, novarlist
    tempname prior
    _estimates hold `prior', restore nullok
    quietly count if `use'
    local n=r(N)
    if !`n' exit 2000
    markout `use' `varlist' `gvar' `time' `strata' `covs' `cluster', strok
    quietly count if `use' & `gvar'>=0 & `gvar'==floor(`gvar') & `time'==floor(`time')
    if r(N)!=`n' exit 459
    quietly count if `use' & `gvar'==0
    if !r(N) exit 459
    quietly levelsof `gvar' if `use' & `gvar'>0, local(groups)
    if "`groups'"=="" exit 459
    quietly levelsof `time' if `use', local(times)
    tempname tab ev cv
    tempvar d post id
    quietly gen byte `d'=.
    quietly gen byte `post'=.
    if "`cluster'"!="" quietly egen long `id'=group(`cluster') if `use'
    else quietly gen long `id'=_n
    if "`strata'"!="" local opt strata(`strata')
    if "`covs'"!="" local opt covs(`covs')
    foreach g of local groups {
        local base=`g'-1
        quietly count if `use' & `time'==`g' & `gvar'==`g'
        if !r(N) exit 459
        quietly replace `d'=(`gvar'==`g')
        foreach t of local times {
            if `t'<`g' continue
            quietly replace `post'=(`time'==`t')
            tempvar s c w
            quietly didcomp `varlist' if `use' & inlist(`gvar',0,`g') & inlist(`time',`base',`t'), ///
                group(`d') post(`post') `opt' cluster(`id') reps(`reps') seed(`seed') ///
                refpop(`refpop') influence(`s' `c')
            local m=r(N)
            matrix `tab'=nullmat(`tab') \ (`g',`t',`t'-`g',`base',`m',r(stationary),r(att),r(difference),r(results)[4,2],r(cells)[1+("`refpop'"=="baseline"),1])
            // Keep missing values as the exact membership mask until aggregation.
            quietly replace `c'=`c'/`m' if `use' & !missing(`c')
            local targetdate=cond("`refpop'"=="current",`t',`base')
            quietly gen byte `w'=`d' & `time'==`targetdate' if `use'
            local scores `scores' `c'
            local weights `weights' `w'
            drop `s'
        }
    }
    matrix colnames `tab'=g t event base rows stationary composition difference se mass
    di as txt "Repeated cross-sections, `refpop' population"
    matlist `tab', format(%10.5g)
    if "`event'"!="" {
        local state `c(rngstate)'
        set seed `seed'
        capture noisily mata: _dcgt_event("`tab'","`scores'","`weights'","`id'","`use'","`varlist'",`reps',`level',"`ev'","`cv'")
        local rc=_rc
        quietly set rngstate `state'
        if `rc' exit `rc'
        matrix colnames `ev'=event att se lower upper mass
        matlist `ev', format(%11.6g)
        return scalar critical=`cv'
        return matrix event=`ev'
    }
    return local refpop `refpop'
    return scalar N=`n'
    return matrix cells=`tab'
end

mata:
void _dcgt_event(string scalar tab,string scalar scores,string scalar weights,
    string scalar id,string scalar use,string scalar y,real scalar B,real scalar level,
    string scalar out,string scalar cv)
{
    real matrix T,S,W,E,A,P,L,active
    real colvector z,o,u,j,mx,ix,outcome,v,tol
    real rowvector groups
    real scalar i,r,n,h,b,c
    T=st_matrix(tab); z=st_data(.,id,use); n=rows(z)
    S=st_data(.,tokens(scores),use); W=st_data(.,tokens(weights),use)
    u=uniqrows(sort(T[,3],1)); E=J(rows(u),6,.); A=J(n,rows(u),.)
    outcome=st_data(.,y,use)
    active=J(n,rows(u),0); tol=J(rows(u),1,0)
    for (i=1;i<=rows(u);i++) {
        j=selectindex(T[,3]:==u[i]); h=sum(T[j,10])
        active[,i]=rowsum(S[,j]:<.):>0
        v=select(outcome,active[,i])
        v=v:-v[1]
        tol[i]=1e-12*max(abs(v:-mean(v)))
        S[,j]=editmissing(S[,j],0)
        E[i,1]=u[i]; E[i,6]=h; E[i,2]=quadcross(T[j,10],T[j,7])/h
        A[,i]=(S[,j]*T[j,10]+W[,j]*(T[j,7]:-E[i,2]))/h
    }
    // Draw only for the union of participating clusters. Each event has its
    // own finite-sample correction, including clusters with exactly zero score.
    ix=selectindex(rowsum(active):>0)
    o=ix[order(z[ix],1)]
    P=panelsetup(z[o],1); r=rows(P)
    groups=colsum(panelsum(active[o,.],P):>0)
    if (min(groups)<2) _error(459)
    L=panelsum(A[o,.],P):*sqrt(groups:/(groups:-1))
    E[,3]=sqrt(colsum(L:^2))'
    if (hasmissing(E[,3])) _error(459)
    E[,3]=E[,3]:*(E[,3]:>tol)
    ix=selectindex(E[,3]:>0); c=0
    if (length(ix)) {
        mx=J(B,1,.)
        for (b=1;b<=B;b++) mx[b]=max(abs((rnormal(1,r,0,1)*L[,ix]):/E[ix,3]'))
        mx=sort(mx,1); c=mx[ceil(level*B/100)]
    }
    E[,4]=E[,2]-c*E[,3]; E[,5]=E[,2]+c*E[,3]
    st_matrix(out,E); st_numscalar(cv,c)
}
end

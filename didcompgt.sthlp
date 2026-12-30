{smcl}
{* *! version 1.0.0 30dec2026}{...}
{title:didcompgt — Group-time DID and event-time aggregation for repeated cross-sections}

{title:Syntax}

{p 8 12 2}{cmd:didcompgt} {it:depvar} {ifin}, {opt g:var(varname)} {opt t:ime(varname)} [{opt str:ata(varlist)} {opt cov:s(varlist)} {opt cl:uster(varname)} {opt e:vent} {opt ref:pop(string)} {opt l:evel(#)} {opt re:ps(#)} {opt se:ed(#)}]{p_end}

{title:Description and options}

{pstd}Use integer dates and first-treatment cohorts with zero for never treated. Each cohort must be represented at adoption and have base date g-1. For every observed t at or after g, {help didcomp} compares cohort g with never-treated controls at g-1 and t. Include complete observations. Choose saturated {cmd:strata()}, parametric {cmd:covs()} or unconditional fits. The identification and overlap requirements apply in every cell.{p_end}

{pstd}{cmd:event} aggregates composition-adjusted estimates for equal t-g. {cmd:refpop(current)} targets each cohort's current covariate distribution and uses current treated counts as weights. {cmd:refpop(baseline)} fixes each cohort's covariate distribution and weight at g-1 under transportability of conditional effects across periods.{p_end}

{pstd}Influence functions are mapped to the original rows with zeros outside each two-period sample. The aggregate includes variation in cohort shares. Each share derivative uses only cohort rows dated t for current targets or g-1 for baseline targets. {cmd:cluster()} sums contributions over sampling clusters (default rows). The pointwise SE uses a cluster sandwich with G/(G-1), counting the distinct clusters participating in each event. Draws cover the union of those clusters. A common Gaussian multiplier draw across events yields the maximum absolute studentized statistic. The empirical quantile at {cmd:level()} (default Stata confidence level) defines simultaneous intervals. Events with SE at or below 1e-12 times the largest absolute deviation from the mean outcome among rows entering that event receive zero width. When all events have zero width, the critical value is zero. {cmd:reps()} defaults to 199, minimum 2. {cmd:seed()} defaults to 12345.{p_end}

{title:Examples}

{phang2}{cmd:. didcompgt y, gvar(g) time(t) strata(x) cluster(cl) event}{p_end}
{phang2}{cmd:. didcompgt y, gvar(g) time(t) covs(x) refpop(baseline) event level(90)}{p_end}

{title:Stored results}

{pstd}{cmd:r(cells)} contains g, t, event, base, rows, stationary, composition, difference, composition SE and target count.{p_end}

{pstd}{cmd:r(N)} and {cmd:r(refpop)} record the selected rows and target.{p_end}

{pstd}{cmd:event} adds {cmd:r(event)} with event, ATT, SE, simultaneous lower and upper limits and mass. {cmd:r(critical)} stores the sup-t critical value.{p_end}

{title:References}

{pstd}Sant’Anna, P. H. C. and Q. Xu (2026). Difference-in-Differences with compositional changes. Journal of Econometrics 253, 106147. https://psantanna.com/files/DiD_CC.pdf{p_end}

{title:Authors}

{pstd}Chenzhao Li, Zhejiang University of Technology, {browse "mailto:lichenzhao@zjut.edu.cn":lichenzhao@zjut.edu.cn}{p_end}
{pstd}Weihao Chi, Zhejiang University of Technology{p_end}

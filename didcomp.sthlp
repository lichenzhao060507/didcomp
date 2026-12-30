{smcl}
{* *! version 1.0.0 30dec2026}{...}
{title:didcomp — Repeated cross-section DID with compositional changes}

{title:Syntax}

{p 8 12 2}{cmd:didcomp} {it:depvar} {ifin}, {opt g:roup(varname)} {opt p:ost(varname)} [{opt str:ata(varlist)} {opt cov:s(varlist)} {opt gps(varlist)} {opt mu(varlist)} {opt paper:fits} {opt tr:im(#)} {opt ref:pop(string)} {opt inf:luence(newvar1 newvar2)} {opt cl:uster(varname)} {opt re:ps(#)} {opt se:ed(#)}]{p_end}

{title:Description and options}

{pstd}Group and post are binary. Observations are repeated cross-sections. Use a complete sample with overlap in all four cells. Cell order is 11, 10, 01, 00 (group first). The two estimates require conditional parallel trends, no anticipation and overlap. The stationary specification additionally imposes stability of group and covariate composition across time.{p_end}

{pstd}Choose one nuisance model. The default uses unconditional cell means and shares. {cmd:strata()} fits saturated shares and means within each joint discrete stratum. {cmd:covs()} uses official multinomial logit and four separate OLS regressions with intercepts. Supply numeric regressors, creating indicators and interactions beforehand. Models require full rank and finite interior fitted probabilities. {cmd:gps()} and {cmd:mu()} supply four probabilities and four predictions in cell order. Probabilities must sum to one within 1e-6.{p_end}

{pstd}{cmd:trim()} removes observations whose smallest pilot cell probability falls below the cutoff in [0,.25), default 0. Parametric models refit once on the retained sample, and reported inference conditions on that sample. {cmd:paperfits} replays the archived Table 4 predictions with original non-normalized GPS and pooled propensity bounded at .005 and .995; it requires supplied fits, current population and zero trimming.{p_end}

{pstd}For each specification, average the signed fitted contrast (+,-,-,+) in the target population and add signed normalized cell residual means. The stationary target pools treated rows and weights control residuals by pooled treatment odds. Composition adjustment transports each cell via target-cell GPS divided by source-cell GPS. {cmd:refpop(current)} targets treated post rows. {cmd:refpop(baseline)} standardizes to treated pre covariates and requires transportability of conditional effects.{p_end}

{pstd}{cmd:influence()} writes two new double variables, stationary then composition, missing outside the estimation sample. Native parametric scores differentiate normalized averages, multinomial logits and OLS fits. Saturated estimates differentiate target stratum shares and all four within-stratum means. For ordinary supplied predictions, the fits are held fixed and each residual mean includes its own denominator derivative. {cmd:paperfits} uses archived score centering for Table 4. The paired test evaluates composition minus stationary.{p_end}

{pstd}{cmd:cluster()} specifies independent sampling clusters, default observations. Gaussian multiplier draws share weights across both estimators. The cluster sandwich uses G/(G-1). {cmd:reps()} defaults to 199 (minimum 2) and {cmd:seed()} to 12345. The IID and cluster tests compare their respective difference SEs with 1e-12 times the largest absolute deviation from the retained outcome mean. A numerically zero difference SE gives a missing test p-value.{p_end}

{title:Examples}

{phang2}{cmd:. didcomp y, group(d) post(p) covs(x) cluster(cl)}{p_end}
{phang2}{cmd:. didcomp y, group(d) post(p) strata(region) influence(st cc)}{p_end}
{phang2}{cmd:. didcomp y, group(d) post(p) gps(p11 p10 p01 p00) mu(m11 m10 m01 m00)}{p_end}

{title:Stored results}

{pstd}{cmd:r(results)} has columns stationary, composition and difference. Rows give ATT, independent-row SE, multiplier SE and analytic cluster SE.{p_end}

{pstd}{cmd:r(cells)} reports counts and largest normalized composition weights. {cmd:r(N)}, {cmd:r(trimmed)}, {cmd:r(min_gps)}, {cmd:r(clusters)} and {cmd:r(refpop)} describe the sample.{p_end}

{pstd}{cmd:r(stationary)}, {cmd:r(att)}, {cmd:r(difference)} are the point estimates. {cmd:r(p)} is the two-sided multiplier p-value with plus-one correction. {cmd:r(p_iid)} uses the paired score second moment and chi-squared reference for replication.{p_end}

{pstd}See also {help didcompgt}.{p_end}

{title:References}

{pstd}Sant’Anna, P. H. C. and Q. Xu (2026). Difference-in-Differences with compositional changes. Journal of Econometrics 253, 106147. https://psantanna.com/files/DiD_CC.pdf{p_end}

{title:Authors}

{pstd}Chenzhao Li, Zhejiang University of Technology, {browse "mailto:lichenzhao@zjut.edu.cn":lichenzhao@zjut.edu.cn}{p_end}
{pstd}Weihao Chi, Zhejiang University of Technology{p_end}

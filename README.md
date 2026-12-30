# didcomp 1.0.0

Estimates stationary and composition-adjusted effects in repeated cross-sections. The companion command didcompgt aggregates staggered effects by event time.

Stata 16.0 or later. Official Stata and Mata only. Authors: Chenzhao Li (lichenzhao@zjut.edu.cn) and Weihao Chi, Zhejiang University of Technology. MIT license (Copyright (c) 2026 Chenzhao Li).

## Installation

```stata
net install didcomp, from("https://raw.githubusercontent.com/lichenzhao060507/didcomp/main") replace
net get didcomp, from("https://raw.githubusercontent.com/lichenzhao060507/didcomp/main")
```

Replace `/main` with `/v1.0.0` in both URLs to pin the release. Once the package is available on SSC, use `ssc install didcomp`.

For offline installation, open Stata in the cloned directory containing [stata.toc](stata.toc) and [didcomp.pkg](didcomp.pkg).

```stata
net install didcomp, from("`c(pwd)'") replace
```

Use `help didcomp` and `help didcompgt` for all options and saved results. The included [example](didcomp_example.do) creates synthetic data and clears the active dataset. Run it in a fresh session.

## Usage

Adapt the variable names to your data.

```stata
didcomp y, group(d) post(p) covs(x) cluster(cl)
didcomp y, group(d) post(p) strata(region) influence(st cc)
didcomp y, group(d) post(p) gps(p11 p10 p01 p00) mu(m11 m10 m01 m00)
didcompgt y, gvar(g) time(t) strata(x) cluster(cl) event
didcompgt y, gvar(g) time(t) covs(x) refpop(baseline) event level(90)
```

## Interpretation

Cell order is 11, 10, 01, 00. The signed conditional means and normalized residual means form two scores. The stationary estimator targets all treated rows. The composition estimator uses treated post rows by default. With covs(), multinomial logit scores and four OLS contributions enter the derivative of each normalized estimator. Trimming uses a pilot cutoff, one refit and inference conditional on selection. The saturated estimator differentiates the target shares and four stratum-specific means. Fixed external predictions retain the derivative of every normalized residual denominator. The paperfits flag reproduces the archived Table 4 conventions.

For each adoption cohort, didcompgt compares g−1 with t using never-treated controls. The current and baseline targets differ in both covariate distributions and aggregation weights. All cell contributions map to original observation indices. Event-time SEs include estimated cohort shares, and one Gaussian draw per cluster feeds the joint sup-t statistic. Baseline transport requires comparable conditional effects.

## Numerical checks

From the repository root, run [the Stata tests](tests/cscript_didcomp.do) in a fresh session with `do tests/cscript_didcomp.do`. The tests clear memory, cover both variable abbreviation settings and install, run and uninstall a local copy. Then run [the base R checks](tests/verify_didcomp.R) from the same root with `Rscript --vanilla tests/verify_didcomp.R`. The maximum absolute error must be below 1e-10.

The R script fits the multinomial model with a different base category and computes cluster derivatives by symmetric perturbations and full refits. It also differentiates the saturated estimator by row and cluster and checks the three baseline events in an unbalanced design, including their joint critical value and confidence limits. The Gaussian draws in `tests/draws.csv` hold simulation noise fixed. Stata exports `tests/derivatives.csv` with the Stata benchmarks. The suite also tests estimation-state restoration and tiny responses under both reference populations. Each event uses its participating clusters for the finite-sample correction and its participating outcomes for the centered dispersion threshold. The translation fixture uses exactly representable increments so that adding one million preserves the input contrasts.

When `../../../checks/seq_reference.csv` exists relative to `tests/`, Stata also checks all four Table 4 outcomes and every archived row score against the nine project files. A standalone clone skips only this comparison.

## References

Sant’Anna, P. H. C. and Q. Xu (2026). Difference-in-Differences with compositional changes. Journal of Econometrics 253, 106147. https://psantanna.com/files/DiD_CC.pdf

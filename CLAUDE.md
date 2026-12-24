# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## Package Overview

`maskedhaz` provides likelihood-based inference for series systems with
masked component cause of failure, using arbitrary dynamic failure rate
(DFR) component distributions. Given series system data where the
causing component is uncertain (masked), it computes log-likelihood,
score, Hessian, and MLE for the component parameters.

The package decouples from closed-form assumptions: any `dfr_dist`
component distribution works, with numerical integration for censored
observations. The score, Hessian and solver are the defaults of
`likelihood.model`.

## Development Commands

``` r
devtools::document()      # Update NAMESPACE and .Rd files from roxygen2
devtools::test()          # Run all tests
devtools::test(filter = "loglik")   # Run specific test file
devtools::check()         # Run R CMD check
devtools::install()       # Install locally
covr::package_coverage()  # Check test coverage (target >= 97%)
```

Always run
[`devtools::document()`](https://devtools.r-lib.org/reference/document.html)
after modifying roxygen2 comments. NAMESPACE is auto-generated — never
edit manually.

## Dependencies

**Required (Imports):** - `serieshaz` — Series system distributions
(Phase 1) - `flexhaz` — DFR component distributions and constructors -
`algebraic.dist` — Distribution interface generics - `likelihood.model`
(\>= 1.1.0): likelihood model interface, default
[`score()`](https://queelius.github.io/likelihood.model/reference/score.html),
[`hess_loglik()`](https://queelius.github.io/likelihood.model/reference/hess_loglik.html)
and [`fit()`](https://generics.r-lib.org/reference/fit.html),
`fisher_mle` class - `generics` — Generic function infrastructure
(`fit`) - `maskedcauses`: owns the `cause_probability` and
`conditional_cause_probability` generics; also used for cross-validation
against closed forms - `stats`: `integrate`, `runif`

**Optional (Suggests):** - `algebraic.mle`, `hypothesize`: used in
vignettes - `testthat`, `knitr`, `rmarkdown`

## Architecture

### The `dfr_series_md` Object

Constructor in `R/dfr_series_md.R`:

``` r
dfr_series_md(series = NULL, components = NULL,
              par = NULL, n_par = NULL,
              lifetime = "t", lifetime_upper = "t_upper",
              omega = "omega", candset = "x")
```

Class hierarchy: `c("dfr_series_md", "series_md", "likelihood_model")`

Stores a `dfr_dist_series` object (from Phase 1) plus column name
configuration for data frames.

### Data Convention

Uses `omega` column (string), NOT numeric `delta`:

| `omega` value | Meaning                        | Columns used             |
|---------------|--------------------------------|--------------------------|
| `"exact"`     | Failed at time t, cause masked | `t`, `x1..xm`            |
| `"right"`     | Right-censored at t            | `t`                      |
| `"left"`      | Left-censored: failed before t | `t`, `x1..xm`            |
| `"interval"`  | Failed in (t, t_upper)         | `t`, `t_upper`, `x1..xm` |

Candidate sets: Boolean columns `x1, x2, ..., xm` (TRUE = component j is
a candidate cause).

### Closure-Returning Pattern

All methods follow the two-step pattern from `flexhaz`: 1. Call method
on model → returns closure 2. Call closure with data and parameters

``` r
model <- dfr_series_md(components = list(dfr_exponential(), dfr_exponential()))
ll_fn <- loglik(model)         # returns closure
ll_fn(df, par = c(0.1, 0.2))  # evaluates log-likelihood
```

### Log-Likelihood Computation

**Exact + right-censored** (fast path): Direct hazard/cum_haz calls, no
integration. - Exact: `log(sum_{j in C_i} h_j(t_i)) - H_sys(t_i)` -
Right: `-H_sys(t_i)`

**Left + interval-censored** (integration path): Uses
[`stats::integrate()`](https://rdrr.io/r/stats/integrate.html) per
observation. - Integrates `[sum_{j in C_i} h_j(t)] * S_sys(t)` over the
relevant interval.

### Score, Hessian and MLE Fitting

There are no methods here. `dfr_series_md` inherits
`score.likelihood_model`, `hess_loglik.likelihood_model` and
`fit.likelihood_model` from `likelihood.model`. Do not add local copies:
the ones removed in 0.2.0 used fixed or badly scaled steps, and
[`fit()`](https://generics.r-lib.org/reference/fit.html) reported
convergence short of the maximum in large units. If a fit is wrong,
repair `likelihood.model`.

## Source File Organization

- `R/dfr_series_md.R` — Constructor, type predicate, print method
- `R/loglik.R` — `loglik.dfr_series_md` + `censored_loglik` helper (left
  and interval rows)
- `R/rdata.R` — `rdata.dfr_series_md` (data generation)
- `R/methods.R` — `assumptions`, `ncomponents`, `component_hazard`,
  `conditional_cause_probability`, `cause_probability`
- `R/utils.R` — `decode_candidate_matrix`, `extract_md_data`,
  `generate_masked_series_data`
- `R/reexports.R` — Re-exports from dependency packages

## Testing

Tests in `tests/testthat/` (10 files): - `helper-fixtures.R` — Shared
helpers (`make_exp_model`, `make_weibull_model`,
`exp_series_loglik_analytical`) - `test-constructor.R` — Class
hierarchy, validation, print - `test-loglik.R` — Finite values,
analytical match, monotonicity - `test-score-hess.R` — Dimensions,
near-zero at MLE, negative definite Hessian - `test-fit.R` — Parameter
recovery, convergence, fisher_mle methods - `test-rdata.R` — Data
structure, censoring, masking, custom columns - `test-censoring.R` —
Left/interval/right contributions, analytical match -
`test-cross-validate.R`: likelihood, estimates and standard errors
against `maskedcauses`, in several units of time - `test-methods.R` —
assumptions, ncomponents, conditional/marginal cause probabilities -
`test-utils.R` — decode_candidate_matrix, extract_md_data,
generate_masked_series_data

### Key Identifiability Constraint

For exponential components the failure times carry information about the
sum of the rates only. Individual rates are identified through the
candidate sets, so not with full masking or only right-censored rows.
Tests with heavy masking therefore check `sum(coef(result))`.

## Masking Conditions (C1-C2-C3)

- **C1**: The failed component is always in the candidate set
- **C2**: Candidate sets are generated uniformly given the failed
  component
- **C3**: Masking probabilities are independent of system parameters

These conditions come from the foundational paper at
`~/github/archived/masked/masked-causes-in-series-systems/paper.tex`
(Theorem 7).

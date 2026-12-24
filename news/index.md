# Changelog

## maskedhaz 0.2.0

### Corrected results

- **[`fit()`](https://generics.r-lib.org/reference/fit.html) could stop
  short of the maximum and report convergence.** This happened when the
  time unit made the scales very large or very small. In one test,
  Weibull and exponential fits to the same data in units a million times
  larger or smaller stopped up to 9 log-likelihood units short, with
  scales off by up to 50% and `converged = TRUE`. Fits with scales near
  1 were right. The package now uses the solver in `likelihood.model`
  1.1.0, which gives the same answer in any unit and reports convergence
  only after checking that the estimate is close to a maximum. Refit if
  your times or scales were in the hundreds or more, or well below 1.
- **Standard errors could be `NaN` or wrong for the same reason.**
  [`score()`](https://queelius.github.io/likelihood.model/reference/score.html)
  and
  [`hess_loglik()`](https://queelius.github.io/likelihood.model/reference/hess_loglik.html)
  used a fixed step that was too coarse for scales below about 2e-5.
  They are now the `likelihood.model` defaults, whose steps follow the
  size of each parameter.
- **[`fit()`](https://generics.r-lib.org/reference/fit.html) ignored
  `lower` and `upper` without a warning**, so an estimate could lie
  outside the bounds given with `method = "L-BFGS-B"`. Bounds are now
  kept.
- **Rows inspected long after the failure were scored wrongly.** For
  `"left"` and `"interval"` rows the numerical integral could step over
  its narrow peak. With component scales near 1, a left-censored row
  inspected at 10,000 added -138 to the log-likelihood instead of about
  0, and one at a million added `-Inf`. Refit if some rows were
  inspected thousands of component lifetimes after the start. These
  integrals are also more accurate on ordinary data.
- [`loglik()`](https://queelius.github.io/likelihood.model/reference/loglik.html)
  stopped with “missing value where TRUE/FALSE needed” when a trial
  value made the hazard of a component outside the candidate set
  overflow. A fit with `method = "BFGS"` could stop there. The value is
  now `-Inf`.
- [`rdata()`](https://queelius.github.io/likelihood.model/reference/rdata.html)
  ignored the `observe` argument that the `maskedcauses` models accept,
  and returned exact data without a warning. It now stops with an error.
  If you passed `observe` to a `maskedhaz` model, your simulated data
  did not follow the scheme you asked for; repeat that simulation.
- [`loglik()`](https://queelius.github.io/likelihood.model/reference/loglik.html),
  and so
  [`score()`](https://queelius.github.io/likelihood.model/reference/score.html),
  [`hess_loglik()`](https://queelius.github.io/likelihood.model/reference/hess_loglik.html)
  and [`fit()`](https://generics.r-lib.org/reference/fit.html), ignored
  candidate set columns beyond the number of components in the model.
  Data with a column `x4` and a three-component model gave an
  ordinary-looking answer that left out the fourth suspect. The
  candidate columns must now be numbered 1 to the number of components.
  Refit if your data had more candidate columns than components.

### Documentation

- The help page for
  [`dfr_series_md()`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  now says that all parameters must be positive. A custom hazard with a
  signed parameter, such as a log-rate, gives a fit that stops near
  zero. Such a fit used to report convergence and now reports
  `converged = FALSE`.
- The `hypothesis-tests` vignette combined two tests from the same fit
  with Fisher’s method, which needs independent tests. It now uses a
  joint Wald test for one data set and keeps Fisher’s method for two
  separate batches. The score test there used 4 degrees of freedom and
  now uses 2, the number of shapes it tests. No conclusion in the
  vignette changed.
- Two vignette examples showed fits that had run out of steps before
  reaching the maximum. The fit in `custom-components` now uses
  `method = "BFGS"` and reaches it. The one in `maskedhaz` also has a
  longer follow-up, because its Gompertz growth rate was estimated at
  zero. Several sentences in both that did not match the numbers shown
  were corrected.
- The `custom-components` vignette said that only the sum of exponential
  rates can ever be estimated. With exact failure times and partly
  masked causes the separate rates can be estimated too.

## maskedhaz 0.1.0

CRAN release: 2026-04-21

Initial CRAN release.

### Features

- [`dfr_series_md()`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  constructor builds a masked-cause likelihood model for a series system
  whose components are arbitrary `dfr_dist` objects from the `flexhaz`
  and `serieshaz` packages. The resulting model implements the
  `series_md` protocol defined in `maskedcauses`.
- Full support for four observation types via the `omega` column:
  `"exact"`, `"right"`, `"left"`, `"interval"`. Left- and
  interval-censored contributions use
  [`stats::integrate()`](https://rdrr.io/r/stats/integrate.html); exact
  and right-censored rows use vectorised closed-form expressions.
- [`loglik()`](https://queelius.github.io/likelihood.model/reference/loglik.html),
  [`score()`](https://queelius.github.io/likelihood.model/reference/score.html),
  [`hess_loglik()`](https://queelius.github.io/likelihood.model/reference/hess_loglik.html),
  [`fit()`](https://generics.r-lib.org/reference/fit.html), and
  [`rdata()`](https://queelius.github.io/likelihood.model/reference/rdata.html)
  methods that dispatch through the `likelihood.model` generics.
  [`fit()`](https://generics.r-lib.org/reference/fit.html) returns a
  `fisher_mle` object, which realises the `mle_fit` and `algebraic.dist`
  interfaces, so standard MLE diagnostics (`coef`, `vcov`, `confint`,
  `se`, `bias`, `observed_fim`, `as_dist`, `sampler`, `expectation`) all
  work uniformly.
- Methods for the `maskedcauses` domain generics
  [`conditional_cause_probability()`](https://queelius.github.io/maskedcauses/reference/conditional_cause_probability.html)
  and
  [`cause_probability()`](https://queelius.github.io/maskedcauses/reference/cause_probability.html).
- Cross-validated against the closed-form exponential-series likelihood
  from `maskedcauses` to confirm the numerical integration path matches
  analytical results to integrator tolerance.

### Vignettes

- `maskedhaz` (overview): protocol, component, and MLE-result stacks;
  quick tour from construction to diagnostics.
- `custom-components`: mixed-distribution series with Weibull,
  exponential, Gompertz, and log-logistic components.
- `censoring-and-masking`: the four observation types with worked
  examples and cross-validation against `maskedcauses`.

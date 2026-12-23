# maskedhaz (development version)

* `rdata()` ignored the `observe` argument that the `maskedcauses` models
  accept, and returned exact data without a warning. It now stops with an
  error. If you passed `observe` to a `maskedhaz` model, your simulated data
  did not follow the scheme you asked for; repeat that simulation.
* `loglik()`, and so `score()`, `hess_loglik()` and `fit()`, ignored candidate
  set columns beyond the number of components in the model. Data with a column
  `x4` and a three-component model gave an ordinary-looking answer that left
  out the fourth suspect. The candidate columns must now be numbered 1 to the
  number of components. Refit if your data had more candidate columns than
  components.
* The help page for `dfr_series_md()` now says that all parameters must be
  positive. A custom hazard with a signed parameter, such as a log-rate, can
  otherwise give a fit that stops near zero and reports convergence.

# maskedhaz 0.1.0

Initial CRAN release.

## Features

* `dfr_series_md()` constructor builds a masked-cause likelihood model for a
  series system whose components are arbitrary `dfr_dist` objects from the
  `flexhaz` and `serieshaz` packages. The resulting model implements the
  `series_md` protocol defined in `maskedcauses`.
* Full support for four observation types via the `omega` column:
  `"exact"`, `"right"`, `"left"`, `"interval"`. Left- and interval-censored
  contributions use `stats::integrate()`; exact and right-censored rows use
  vectorised closed-form expressions.
* `loglik()`, `score()`, `hess_loglik()`, `fit()`, and `rdata()` methods
  that dispatch through the `likelihood.model` generics. `fit()` returns a
  `fisher_mle` object, which realises the `mle_fit` and `algebraic.dist`
  interfaces, so standard MLE diagnostics (`coef`, `vcov`, `confint`, `se`,
  `bias`, `observed_fim`, `as_dist`, `sampler`, `expectation`) all work
  uniformly.
* Methods for the `maskedcauses` domain generics
  `conditional_cause_probability()` and `cause_probability()`.
* Cross-validated against the closed-form exponential-series likelihood
  from `maskedcauses` to confirm the numerical integration path matches
  analytical results to integrator tolerance.

## Vignettes

* `maskedhaz` (overview): protocol, component, and MLE-result stacks;
  quick tour from construction to diagnostics.
* `custom-components`: mixed-distribution series with Weibull, exponential,
  Gompertz, and log-logistic components.
* `censoring-and-masking`: the four observation types with worked examples
  and cross-validation against `maskedcauses`.

# Log-likelihood for masked-cause DFR series systems

Returns a log-likelihood function for a series system with masked
component cause of failure. Supports four observation types: exact
failures, right-censored, left-censored, and interval-censored.

## Usage

``` r
# S3 method for class 'dfr_series_md'
loglik(model, ...)
```

## Arguments

- model:

  A
  [`dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  object.

- ...:

  Additional arguments (currently unused).

## Value

A function with signature `function(df, par, ...)` that computes the
log-likelihood.

## Details

Log-likelihood contributions by observation type:

- Exact (\\\omega = \\ "exact"):

  \\\log L_i = \log(\sum\_{j \in C_i} h_j(t_i)) - H\_{sys}(t_i)\\

- Right-censored (\\\omega = \\ "right"):

  \\\log L_i = -H\_{sys}(t_i)\\

- Left-censored (\\\omega = \\ "left"):

  \\\log L_i = \log \int_0^{t_i} \[\sum\_{j \in C_i} h_j(u)\]
  S\_{sys}(u) \\ du\\

- Interval-censored (\\\omega = \\ "interval"):

  \\\log L_i = \log \int\_{t_i}^{t\_{upper,i}} \[\sum\_{j \in C_i}
  h_j(u)\] S\_{sys}(u) \\ du\\

The exact and right-censored paths use vectorized hazard / cumulative
hazard calls. Left and interval censoring require per-row numerical
integration via [`integrate`](https://rdrr.io/r/stats/integrate.html).

The returned closure caches validated and decoded masked-data extracted
from the data frame across repeated calls with the same `df`, so that
the O(n) validation cost is paid only once per fit or numerical
derivative. The cache is per-closure, kept in the closure's enclosing
environment. This is safe for sequential use; if you share the same
closure object across forked workers (e.g.
[`parallel::mcparallel`](https://rdrr.io/r/parallel/mcparallel.html)),
concurrent writes to the cache are possible but only affect performance,
not correctness.

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2)
))
set.seed(1)
df <- rdata(model)(theta = c(0.1, 0.2), n = 50, tau = 10, p = 0.3)
ll_fn <- loglik(model)
ll_fn(df, par = c(0.1, 0.2))
#> [1] -129.2142
```

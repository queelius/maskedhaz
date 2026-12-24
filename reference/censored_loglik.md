# Log-likelihood of one left- or interval-censored row

The probability is the integral of `[sum_{j in C_i} h_j(t)] * S_sys(t)`
over `(lower, upper)`. Two steps keep it accurate when the inspection
comes long after the failures the parameters predict, where the
integrand is a narrow peak near `lower` that
[`integrate`](https://rdrr.io/r/stats/integrate.html) would otherwise
step over. The part of the interval in which survival has fallen below
exp(-750) is cut off, and the integral is taken over log time. Survival
to `lower` is factored out so that it cannot underflow.

## Usage

``` r
censored_loglik(h_fns, H_fns, par_by_comp, C_i, lower, upper, m)
```

## Arguments

- h_fns:

  list of hazard closures

- H_fns:

  list of cumulative hazard closures

- par_by_comp:

  list of per-component parameter subvectors

- C_i:

  logical vector of candidate components

- lower:

  lower integration bound

- upper:

  upper integration bound

- m:

  number of components

## Value

The log probability, or `-Inf` when the integral is zero or
[`integrate`](https://rdrr.io/r/stats/integrate.html) does not converge,
so that an optimizer moves away.

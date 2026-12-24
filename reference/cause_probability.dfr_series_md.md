# Marginal cause-of-failure probability for DFR series systems

Method for
[`cause_probability`](https://queelius.github.io/maskedcauses/reference/cause_probability.html)
that returns a closure computing \\P(K=j \mid \theta)\\ for each
component, marginalized over the system failure time T via Monte Carlo
integration. By Theorem 5, this equals \\E_T\[P(K=j \mid T, \theta)\]\\.

## Usage

``` r
# S3 method for class 'dfr_series_md'
cause_probability(model, ...)
```

## Arguments

- model:

  A
  [`dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  object.

- ...:

  Additional arguments passed to the returned closure.

## Value

A function with signature `function(par, ...)` returning an m-vector
where element j gives P(K=j \| theta).

## Examples

``` r
# \donttest{
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2), dfr_exponential(0.3)
))
cp_fn <- cause_probability(model)
set.seed(1)
cp_fn(par = c(0.1, 0.2, 0.3), n_mc = 2000)
#> [1] 0.1666667 0.3333333 0.5000000
# }
```

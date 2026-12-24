# Conditional cause-of-failure probability for DFR series systems

Method for
[`conditional_cause_probability`](https://queelius.github.io/maskedcauses/reference/conditional_cause_probability.html)
that returns a closure computing \\P(K=j \mid T=t, \theta)\\ for each
component. By Theorem 6 of the foundational paper, this equals \\h_j(t;
\theta) / \sum_l h_l(t; \theta)\\.

## Usage

``` r
# S3 method for class 'dfr_series_md'
conditional_cause_probability(model, ...)
```

## Arguments

- model:

  A
  [`dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  object.

- ...:

  Additional arguments passed to the returned closure.

## Value

A function with signature `function(t, par, ...)` returning an n x m
matrix where column j gives P(K=j \| T=t, theta).

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2), dfr_exponential(0.3)
))
ccp_fn <- conditional_cause_probability(model)
ccp_fn(t = c(1, 5, 10), par = c(0.1, 0.2, 0.3))
#>           [,1]      [,2] [,3]
#> [1,] 0.1666667 0.3333333  0.5
#> [2,] 0.1666667 0.3333333  0.5
#> [3,] 0.1666667 0.3333333  0.5
```

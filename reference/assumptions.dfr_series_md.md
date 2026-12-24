# Assumptions for masked-cause DFR series systems

Assumptions for masked-cause DFR series systems

## Usage

``` r
# S3 method for class 'dfr_series_md'
assumptions(model, ...)
```

## Arguments

- model:

  A
  [`dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  object.

- ...:

  Additional arguments (unused).

## Value

Character vector of model assumptions.

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2)
))
assumptions(model)
#> [1] "iid observations"                                                
#> [2] "series system configuration"                                     
#> [3] "component independence: component lifetimes are independent"     
#> [4] "non-negative hazard: h_j(t) >= 0 for all j, t > 0"               
#> [5] "C1: failed component is in candidate set with probability 1"     
#> [6] "C2: uniform probability for candidate sets given component cause"
#> [7] "C3: masking probabilities independent of system parameters"      
```

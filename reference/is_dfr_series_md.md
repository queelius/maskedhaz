# Test whether an object is a dfr_series_md

Test whether an object is a dfr_series_md

## Usage

``` r
is_dfr_series_md(x)
```

## Arguments

- x:

  Object to test.

## Value

Logical scalar.

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2)
))
is_dfr_series_md(model)    # TRUE
#> [1] TRUE
is_dfr_series_md(42)       # FALSE
#> [1] FALSE
```

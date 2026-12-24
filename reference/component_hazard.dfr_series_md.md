# Component hazard for a masked-cause DFR series system

Component hazard for a masked-cause DFR series system

## Usage

``` r
# S3 method for class 'dfr_series_md'
component_hazard(x, j, ...)
```

## Arguments

- x:

  A
  [`dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  object.

- j:

  Component index.

- ...:

  Additional arguments passed to the closure.

## Value

A closure computing component j's hazard.

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2)
))
h1 <- component_hazard(model, 1)
h1(t = 5, par = 0.1)   # 0.1 (constant exponential hazard)
#> [1] 0.1
```

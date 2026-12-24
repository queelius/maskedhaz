# Number of components in a masked-cause DFR series system

Number of components in a masked-cause DFR series system

## Usage

``` r
# S3 method for class 'dfr_series_md'
ncomponents(x, ...)
```

## Arguments

- x:

  A
  [`dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  object.

- ...:

  Additional arguments (unused).

## Value

Integer, the number of components.

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2), dfr_exponential(0.3)
))
ncomponents(model)   # 3
#> [1] 3
```

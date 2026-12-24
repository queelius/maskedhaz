# Print method for dfr_series_md

Print method for dfr_series_md

## Usage

``` r
# S3 method for class 'dfr_series_md'
print(x, ...)
```

## Arguments

- x:

  A `dfr_series_md` object.

- ...:

  Additional arguments (unused).

## Value

Invisibly returns `x`.

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_weibull(shape = 2, scale = 100),
  dfr_exponential(0.05)
))
print(model)
#> Masked-cause likelihood model (2-component series)
#>   Component 1: 2 param(s) [  2, 100]
#>   Component 2: 1 param(s) [0.05]
#> Data columns: t (lifetime), omega (type), x * (candidates)
```

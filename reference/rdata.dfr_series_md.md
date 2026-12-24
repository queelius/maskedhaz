# Random data generation for masked-cause DFR series systems

Returns a function that generates random masked series system data from
the model's data-generating process (DGP). Uses
[`sample_components`](https://queelius.github.io/serieshaz/reference/sample_components.html)
for component lifetimes and applies right-censoring and masking
satisfying C1-C2-C3.

## Usage

``` r
# S3 method for class 'dfr_series_md'
rdata(model, ...)
```

## Arguments

- model:

  A
  [`dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)
  object.

- ...:

  Additional arguments (currently unused).

## Value

A function with signature `function(theta, n, tau = Inf, p = 0)` that
returns a data frame with columns for lifetime, observation type, and
candidate sets. All rows are `"exact"` or `"right"`: unlike the `rdata`
methods in maskedcauses, this one has no `observe` argument, and
supplying one is an error.

## Examples

``` r
model <- dfr_series_md(components = list(
  dfr_exponential(0.1), dfr_exponential(0.2)
))
set.seed(1)
df <- rdata(model)(theta = c(0.1, 0.2), n = 20, tau = 10, p = 0.3)
head(df)
#>           t omega    x1    x2
#> 1 3.0857708 exact  TRUE FALSE
#> 2 1.1921904 exact FALSE  TRUE
#> 3 5.2730789 exact FALSE  TRUE
#> 4 0.6708299 exact FALSE  TRUE
#> 5 1.5545534 exact FALSE  TRUE
#> 6 2.4397309 exact FALSE  TRUE
```

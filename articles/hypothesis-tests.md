# Hypothesis Testing on Fitted Models

## Why a Separate Vignette?

[`vignette("maskedhaz")`](https://queelius.github.io/maskedhaz/articles/maskedhaz.md)
establishes that `fit(model)(df, par)` returns a `fisher_mle` object,
which realises both the `mle_fit` concept (from `algebraic.mle`) and the
`algebraic.dist` distribution interface. That gives us `coef`, `vcov`,
`confint`, `se`, `bias`, `observed_fim`, `score_val`, and a `logLik`
method, all through generics the `maskedhaz` package itself never
implemented.

This vignette takes the next step: **everything `hypothesize` does works
on these fits directly.** No bridge code, no wrappers, just generics
flowing through generics. We’ll work through six questions a
statistician would actually ask about a real analysis, using a different
test machinery for each.

``` r
library(maskedhaz)
library(hypothesize)
library(algebraic.mle)
```

## The Scenario

We generate data from a 2-component Weibull series system (true shapes
are 2, not 1) and pretend we don’t know the true family. We’ll fit both
an exponential-series model (simpler, 2 params) and a Weibull-series
model (fuller, 4 params) to the same data, then use hypothesis tests to
decide which is justified.

``` r
set.seed(42)

true_model <- dfr_series_md(components = list(
  dfr_weibull(shape = 2, scale = 5),
  dfr_weibull(shape = 2, scale = 8)
))
df <- rdata(true_model)(theta = c(2, 5, 2, 8), n = 300, tau = 10, p = 0.3)
table(df$omega)
#> 
#> exact 
#>   300
```

``` r
null_model <- dfr_series_md(
  components = list(dfr_exponential(), dfr_exponential()),
  n_par = c(1L, 1L)
)
alt_model <- dfr_series_md(
  components = list(dfr_weibull(), dfr_weibull()),
  n_par = c(2L, 2L)
)

fit_null <- suppressWarnings(fit(null_model)(df, par = c(0.1, 0.1)))
fit_alt  <- suppressWarnings(fit(alt_model)(df, par = c(1.5, 4, 1.5, 6)))

coef(fit_null)
#> [1] 0.17853850 0.09337168
coef(fit_alt)
#> [1] 1.798337 5.115741 2.306984 6.855044
```

## Question 1: Is the Exponential Family Adequate?

The exponential-series model is nested inside the Weibull-series model
(it’s the boundary case where all shapes equal 1). A likelihood ratio
test compares the two.

``` r
# lrt() accepts logLik objects directly and derives the dof difference
# from the `df` attribute attached by likelihood.model::logLik.fisher_mle
lrt_result <- lrt(logLik(fit_null), logLik(fit_alt))
lrt_result
#> Hypothesis test (likelihood_ratio_test)
#> -----------------------------
#> Test statistic: 157.553371486683
#> P-value: 6.13366537340657e-35
#> Degrees of freedom: 2
#> Significant at 5% level: TRUE
```

The test statistic is
$2\left( \ell_{\text{alt}} - \ell_{\text{null}} \right)$, asymptotically
$\chi^{2}$ with dof equal to the parameter-count difference (here, 2
extra Weibull shape parameters). The p-value is vanishingly small — the
exponential family is rejected decisively.

Notice that we never wrote any maskedhaz-specific glue code.
[`logLik()`](https://rdrr.io/r/stats/logLik.html) is a standard R
generic,
[`hypothesize::lrt()`](https://queelius.github.io/hypothesize/reference/lrt.html)
consumes its output. The `maskedhaz` package didn’t have to know
anything about `hypothesize`, and vice versa.

## Question 2: Is Each Individual Shape Significantly Different from 1?

The LRT rejects the global hypothesis “both shapes equal 1
simultaneously,” but says nothing about each shape separately. For that
we use Wald tests — one per shape parameter — feeding them the estimate
and standard error directly.

``` r
est <- coef(fit_alt)
se_vec <- se(fit_alt)         # from algebraic.mle

# Parameter layout: (shape1, scale1, shape2, scale2) = positions 1, 2, 3, 4
w_shape1 <- wald_test(est[1], se = se_vec[1], null_value = 1)
w_shape2 <- wald_test(est[3], se = se_vec[3], null_value = 1)

c(shape1_pval = pval(w_shape1),
  shape2_pval = pval(w_shape2))
#>  shape1_pval  shape2_pval 
#> 2.932091e-12 7.594996e-09
```

Both individual tests reject `shape = 1` at any conventional level. The
MLEs are about 1.8 and 2.3, the standard errors are small enough to
distinguish both from 1 cleanly.

## Question 3: Controlling Family-Wise Error

If we plan to report these two tests as a family (making decisions only
when the family-wise error rate is bounded), we should adjust.
[`adjust_pval()`](https://queelius.github.io/hypothesize/reference/adjust_pval.html)
accepts a list of tests and returns a list of tests with the corrected
p-values stored.

``` r
adjusted <- adjust_pval(list(w_shape1, w_shape2), method = "bonferroni")
c(shape1_adj = pval(adjusted[[1]]),
  shape2_adj = pval(adjusted[[2]]))
#>   shape1_adj   shape2_adj 
#> 5.864183e-12 1.518999e-08
```

With only two tests, Bonferroni simply doubles each p-value; both remain
far below 0.05. The point is that
[`adjust_pval()`](https://queelius.github.io/hypothesize/reference/adjust_pval.html)
returns `hypothesis_test` objects — they continue to compose with the
rest of the algebra. You could hand these adjusted tests into
[`is_significant_at()`](https://queelius.github.io/hypothesize/reference/is_significant_at.html),
[`invert_test()`](https://queelius.github.io/hypothesize/reference/invert_test.html),
or anything else that expects a test.

## Question 4: Testing Both Shapes Together

The LRT in Question 1 tested both shapes at once. The Wald version of
that joint test needs the covariance matrix of the two shape estimates,
not only their standard errors, because the estimates come from the same
data and are correlated:

``` r
shapes <- c(1, 3)
cov2cor(vcov(fit_alt))[1, 3]
#> [1] -0.2555733

w_joint <- wald_test(est[shapes], vcov = vcov(fit_alt)[shapes, shapes],
                     null_value = c(1, 1))
w_joint
#> Hypothesis test (wald_test)
#> -----------------------------
#> Test statistic: 109.903019842186
#> P-value: 1.36415107319739e-24
#> Degrees of freedom: 2
#> Significant at 5% level: TRUE
```

This has 2 degrees of freedom, like the LRT, and rejects just as
clearly.

It is tempting to combine the two p-values from Question 2 instead. What
that does depends on the rule.

**The larger p-value.**
[`intersection_test()`](https://queelius.github.io/hypothesize/reference/intersection_test.html)
takes the maximum. It rejects only if both tests reject, so it answers a
different question: do *both* shapes differ from 1? Its null hypothesis
is that at least one of them equals 1. The tests need not be
independent.

``` r
pval(intersection_test(w_shape1, w_shape2))
#> [1] 7.594996e-09
```

**Fisher’s method.**
[`fisher_combine()`](https://queelius.github.io/hypothesize/reference/fisher_combine.html)
refers $- 2\sum\log p_{i}$ to $\chi_{2k}^{2}$, which is correct only for
independent p-values. Tests from one fit are not independent, so do not
use it for `w_shape1` and `w_shape2`. It is the right tool for separate
data sets. Suppose a second, independent batch of 100 systems comes in:

``` r
set.seed(43)
df2 <- rdata(true_model)(theta = c(2, 5, 2, 8), n = 100, tau = 10, p = 0.3)

lrt_batch2 <- lrt(
  logLik(suppressWarnings(fit(null_model)(df2, par = c(0.1, 0.1)))),
  logLik(suppressWarnings(fit(alt_model)(df2, par = c(1.5, 4, 1.5, 6))))
)

fisher_combine(lrt_result, lrt_batch2)
#> Hypothesis test (fisher_combined_test)
#> -----------------------------
#> Test statistic: 213.605341520041
#> P-value: 4.45470507582509e-45
#> Degrees of freedom: 4
#> Significant at 5% level: TRUE
```

The null hypothesis here is that the exponential family is adequate for
both batches. The parameters of the two batches need not be equal.

## Question 5: A Score Test Without Refitting

The LRT and Wald tests both required fitting the full Weibull model. A
**score test** needs only the null fit, plus the score and Hessian of
the full model at that point. This is useful when the full model is
expensive to fit.

The null hypothesis is again that both shapes equal 1. The scales are
free, and the null fit supplies them. We evaluate the score and observed
Fisher information of the Weibull-series model at the null estimate.

``` r
# Map the exp-series MLE into the Weibull parameter space:
# (shape = 1, scale = 1/rate) for each component
null_in_alt <- c(1, 1/coef(fit_null)[1],
                 1, 1/coef(fit_null)[2])

# Score and observed Fisher info of the ALT model at the null point
s_at_null <- score(alt_model)(df, par = null_in_alt)
I_at_null <- -hess_loglik(alt_model)(df, par = null_in_alt)

s_at_null
#> [1] 124.464507370  -0.003883585  74.107341877   0.002026159

# The hypothesis restricts the two shapes only. The scales were estimated, so
# the information about the shapes is what is left after allowing for them.
I_shapes <- solve(solve(I_at_null)[shapes, shapes])
sc <- score_test(s_at_null[shapes], I_shapes, null_value = c(1, 1))
sc
#> Hypothesis test (score_test)
#> -----------------------------
#> Test statistic: 107.445879638071
#> P-value: 4.66040527304926e-24
#> Degrees of freedom: 2
#> Significant at 5% level: TRUE
```

The null is rejected strongly, in agreement with the LRT and the joint
Wald test. Look at the score vector: the shape entries (positions 1 and
3) are far from zero, and the scale entries (2 and 4) are close to zero.
The scale entries have to be close to zero, because the exponential
model was maximised over them.

That is also why the test has 2 degrees of freedom and not 4. Two
parameters are restricted by the hypothesis, and the other two were
estimated. Passing the whole score vector and the whole information
matrix to
[`score_test()`](https://queelius.github.io/hypothesize/reference/score_test.html)
gives nearly the same statistic here, but compares it with
$\chi_{4}^{2}$, which makes the p-value too large.

## Question 6: Confidence Intervals by Test Inversion

A $100(1 - \alpha)\%$ confidence set for a parameter is, by definition,
the set of null values the test *fails* to reject at level $\alpha$.
[`invert_test()`](https://queelius.github.io/hypothesize/reference/invert_test.html)
automates this inversion over a user-supplied grid.

``` r
# Build a Wald test parameterised by shape1's null value
wald_for_shape1 <- function(theta0) {
  wald_test(est[1], se = se_vec[1], null_value = theta0)
}

ci_shape1 <- invert_test(wald_for_shape1, grid = seq(1.0, 3.0, by = 0.01), alpha = 0.05)
c(lower = lower(ci_shape1), upper = upper(ci_shape1))
#> lower.lower upper.upper 
#>        1.58        2.02
```

Compare with the direct Wald CI:

``` r
confint(wald_test(est[1], se = se_vec[1], null_value = est[1]))
#>    lower    upper 
#> 1.574197 2.022478
```

They agree to within the grid resolution. For a Wald test this
redundancy is by design (the two are algebraically identical). The real
power of
[`invert_test()`](https://queelius.github.io/hypothesize/reference/invert_test.html)
shows when you plug in a *different* test-fn — e.g., a likelihood-ratio
test with a profile likelihood — to get a **non-Wald** confidence region
whose shape is driven by the actual likelihood surface rather than the
quadratic approximation. That’s expensive (requires refitting under each
grid point) but fully composable: the test-fn just has to return a
`hypothesis_test`.

## Cross-Implementation Check

Because `maskedhaz` and `maskedcauses` both implement the `series_md`
protocol and both return `fisher_mle` objects, the hypothesis-testing
code is literally *identical* across them. We can verify by fitting the
same data with `maskedcauses`’ closed-form exponential-series likelihood
and running the same LRT.

``` r
library(maskedcauses)
#> 
#> Attaching package: 'maskedcauses'
#> The following objects are masked from 'package:maskedhaz':
#> 
#>     component_hazard, ncomponents

fit_null_mc <- suppressWarnings(
  likelihood.model::fit(exp_series_md_c1_c2_c3())(df, par = c(0.1, 0.1))
)

# LRT using maskedcauses null fit + maskedhaz alt fit, across two packages
lrt_cross <- lrt(logLik(fit_null_mc), logLik(fit_alt))
c(
  lrt_same_package = pval(lrt_result),
  lrt_cross_package = pval(lrt_cross)
)
#>  lrt_same_package lrt_cross_package 
#>      6.133665e-35      6.133665e-35
```

The p-values agree. The test statistic, dof, and conclusion are the same
because both packages compute the same likelihood (just via different
numerical strategies). `hypothesize` doesn’t know or care which package
the logLik came from — it only needs the `logLik` generic with the `df`
attribute. That’s the protocol in action.

## Summary

We asked six questions, each with a different test:

| Question                                         | Test               | `hypothesize` function                                                                           | Input from `maskedhaz` fit                                                                                                                                                                                      |
|--------------------------------------------------|--------------------|--------------------------------------------------------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Is the simpler model enough?                     | LRT                | [`lrt()`](https://queelius.github.io/hypothesize/reference/lrt.html)                             | `logLik(fit_null)`, `logLik(fit_alt)`                                                                                                                                                                           |
| Is each parameter different from the null value? | Wald               | [`wald_test()`](https://queelius.github.io/hypothesize/reference/wald_test.html)                 | `coef(fit)`, `se(fit)`                                                                                                                                                                                          |
| Family-wise error control                        | Multiple testing   | [`adjust_pval()`](https://queelius.github.io/hypothesize/reference/adjust_pval.html)             | list of Wald tests                                                                                                                                                                                              |
| Are both shapes 1?                               | Joint Wald         | [`wald_test()`](https://queelius.github.io/hypothesize/reference/wald_test.html) with `vcov`     | `coef(fit)`, `vcov(fit)`                                                                                                                                                                                        |
| Do both shapes differ from 1?                    | Intersection-union | [`intersection_test()`](https://queelius.github.io/hypothesize/reference/intersection_test.html) | individual tests                                                                                                                                                                                                |
| What do separate data sets say together?         | Fisher’s method    | [`fisher_combine()`](https://queelius.github.io/hypothesize/reference/fisher_combine.html)       | one test per data set                                                                                                                                                                                           |
| Can we reject without fitting the full model?    | Score              | [`score_test()`](https://queelius.github.io/hypothesize/reference/score_test.html)               | [`score()`](https://queelius.github.io/likelihood.model/reference/score.html), [`hess_loglik()`](https://queelius.github.io/likelihood.model/reference/hess_loglik.html) of the full model at the null estimate |
| Confidence interval as rejection set             | Test inversion     | [`invert_test()`](https://queelius.github.io/hypothesize/reference/invert_test.html)             | a test-fn parameterised by the null value                                                                                                                                                                       |

None of this is `maskedhaz`-specific. Everything works through the
`logLik` / `coef` / `vcov` / `se` / `score_val` / `observed_fim`
generics that `algebraic.mle` and `likelihood.model` wired up long
before `hypothesize` existed. The layered design lets each package do
its one job well; capabilities compose transparently.

# maskedhaz: Masked-Cause Likelihood for General Series Systems

## The Problem

A series system with $m$ components fails when *any* component fails. We
observe the system failure time
$T_{i} = \min\left( T_{i1},\ldots,T_{im} \right)$, but the component
that caused the failure is often **masked** — diagnostics only narrow it
to a set of candidates $C_{i} \subseteq \{ 1,\ldots,m\}$.

Given observations $\{\left( t_{i},C_{i} \right)\}$ from $n$ systems, we
want to recover the component-level parameters
$\theta = \left( \theta_{1},\ldots,\theta_{m} \right)$ from system-level
data. This is the **masked-cause likelihood problem**, and under masking
conditions C1, C2, and C3 it has a clean likelihood form:

$$L(\theta) = \prod\limits_{i = 1}^{n}S_{\text{sys}}\left( t_{i};\theta \right) \cdot \sum\limits_{j \in C_{i}}h_{j}\left( t_{i};\theta_{j} \right)$$

where $h_{j}$ is component $j$’s hazard and
$S_{\text{sys}}(t) = \exp\left( - \sum_{j}H_{j}(t) \right)$ is the
system survival.

## The `series_md` Protocol and This Implementation

The masked-cause likelihood problem has a protocol package:
[`maskedcauses`](https://github.com/queelius/maskedcauses). It
specialises the general
[`likelihood.model`](https://github.com/queelius/likelihood.model)
framework for the masked-series-system setting — adding the `series_md`
S3 class (which inherits from `likelihood_model`), the C1–C2–C3 data
schema, and domain-specific generics such as
`conditional_cause_probability`, `cause_probability`,
`component_hazard`, and `ncomponents`. It also ships reference
implementations for exponential and Weibull component families as
illustrations of the protocol in use; other implementations can be
written against the same generics.

`maskedhaz` is such an implementation, for **arbitrary** component
hazard functions. The model class `dfr_series_md` inherits from
`series_md` — and therefore also from `likelihood_model` — and wraps a
`dfr_dist_series` from
[`serieshaz`](https://github.com/queelius/serieshaz), which in turn is
built from `dfr_dist` components in
[`flexhaz`](https://github.com/queelius/flexhaz). Components can be
anything: Gompertz aging, log-logistic mid-life peaks, user-defined
bathtub curves, or a heterogeneous mixture of all of the above.

Because `dfr_series_md` implements the `likelihood_model` / `series_md`
generics, every workflow written against those protocols — loglik
evaluation, MLE fitting, diagnostics, simulation, cross-package
comparison — works without modification. The implementation choices that
distinguish `maskedhaz` from the closed-form reference implementations:

- **Log-likelihood**: closed-form for exact and right-censored rows;
  numerical integration
  ([`stats::integrate`](https://rdrr.io/r/stats/integrate.html)) for
  left and interval censoring
- **Score, Hessian and fitting**: the defaults of `likelihood.model`,
  which differentiate the log-likelihood numerically with steps suited
  to each parameter
- **No family restrictions**: any `dfr_dist` component plugs in — no
  closed-form assumption anywhere

Fitting a model with `fit(model)(df, par)` returns a `fisher_mle` object
from `likelihood.model`, which realises the `mle_fit` concept from
[`algebraic.mle`](https://github.com/queelius/algebraic.mle). That’s
what lets the downstream diagnostics — standard errors, bias, FIM,
delta-method confidence intervals, MSE — work uniformly across
maskedhaz, maskedcauses, and any other likelihood implementation in this
ecosystem.

## Quick Tour

``` r
library(maskedhaz)
#> Registered S3 method overwritten by 'dist.structure':
#>   method          from        
#>   mean.exp_series maskedcauses

# A three-component series system with a mixed-distribution setup
model <- dfr_series_md(components = list(
  dfr_weibull(shape = 2, scale = 100),   # wear-out
  dfr_gompertz(a = 0.001, b = 0.02),     # aging
  dfr_exponential(0.005)                 # random failure
))

model
#> Masked-cause likelihood model (3-component series)
#>   Component 1: 2 param(s) [  2, 100]
#>   Component 2: 2 param(s) [0.001, 0.020]
#>   Component 3: 1 param(s) [0.005]
#> Data columns: t (lifetime), omega (type), x * (candidates)
```

The model knows the parameter layout, the column conventions, and the
full series system distribution. Every generic in the likelihood
ecosystem dispatches through this one object.

### Step 1: generate data

``` r
set.seed(42)
rdata_fn <- rdata(model)
df <- rdata_fn(
  theta = c(2, 100, 0.001, 0.02, 0.005),  # matches the parameter layout
  n = 300,
  tau = 100,      # right-censoring time
  p = 0.4         # masking probability for non-failed components
)
head(df, 3)
#>           t omega    x1    x2    x3
#> 1 100.00000 right FALSE FALSE FALSE
#> 2  66.47013 exact  TRUE FALSE  TRUE
#> 3  40.45117 exact FALSE  TRUE  TRUE
table(df$omega)
#> 
#> exact right 
#>   247    53
```

A few things to notice in the output. Row 1 is right-censored
(`omega = "right"`) at exactly `t = tau = 100`. For right-censored rows
`t` is the censoring time, and the candidate columns `x1, x2, x3` are
all `FALSE`, because the system had not failed and there is no cause to
narrow down. Rows 2 and 3 are exact failures, each with two candidates.
In row 2 the cause was component 1 or 3, and in row 3 it was component 2
or 3. The true cause is always in the set, and each other component
joins it with probability `p = 0.4`. If all three columns are `TRUE`,
the diagnostic said nothing about the cause. If only one is `TRUE`, the
cause is known.

Candidate sets in general are encoded as Boolean columns (`x1`, `x2`, …,
`xm`). The C1 condition guarantees the true failed component is always
`TRUE`; the additional masking depends on the diagnostic procedure
(under C1–C2 with uniform masking, `p` is the per-non-failed inclusion
probability).

### Step 2: evaluate the log-likelihood

``` r
ll_fn <- loglik(model)
true_par <- c(2, 100, 0.001, 0.02, 0.005)
ll_fn(df, par = true_par)
#> [1] -1408.825
```

[`loglik()`](https://queelius.github.io/likelihood.model/reference/loglik.html)
is the core generic from the `likelihood.model` package — `maskedhaz`
just provides the method for the `dfr_series_md` class. The generic
returns a *closure*, not a value: `loglik(model)` gives you a function
of `(df, par)` that computes the log-likelihood for that model. This
two-step pattern is shared by `score(model)`, `hess_loglik(model)`,
`fit(model)`, and `rdata(model)`; once you learn it for one, you have it
for all.

The value here (about $- 1409$ on 300 observations, or $- 4.7$ per
system) says nothing by itself about whether the fit is good. What
matters is comparing log-likelihoods *at different parameter values*:
the MLE should give a larger loglik than any nearby point, and the
curvature around the MLE feeds the asymptotic variance.

### Step 3: fit via MLE

``` r
solver <- fit(model)
result <- solver(df, par = c(1.5, 120, 0.0005, 0.015, 0.01), method = "BFGS")
result$converged
#> [1] TRUE
```

[`fit()`](https://generics.r-lib.org/reference/fit.html) is the generic
from `generics`, and the method is the default of `likelihood.model`
(`?fit.likelihood_model`). It returns a `fisher_mle` object. Always look
at `converged`. The default method, Nelder-Mead, often runs out of steps
with five or more parameters, and `converged` is then `FALSE`;
`method = "BFGS"` or a larger `control = list(maxit = )` helps. Let’s
put the estimate next to the truth:

``` r
rbind(truth = true_par, estimate = round(coef(result), 4))
#>           [,1]     [,2]   [,3]  [,4]   [,5]
#> truth    2.000 100.0000 0.0010 0.020 0.0050
#> estimate 1.995 106.9539 0.0016 0.016 0.0044
```

Each parameter is recovered to within about one standard error, as the
intervals below show. Standard coefficient / variance methods all
dispatch through the usual `stats` generics:

``` r
# 95% Wald confidence intervals
confint(result)
#>              2.5%        97.5%
#> [1,] 1.579418e+00 2.410548e+00
#> [2,] 9.394186e+01 1.199659e+02
#> [3,] 4.995377e-04 2.738675e-03
#> [4,] 3.465637e-03 2.855386e-02
#> [5,] 3.094097e-03 5.689614e-03
```

### Step 4: the fit is a distribution

A `fisher_mle` also realises the `mle_fit` concept from
[`algebraic.mle`](https://github.com/queelius/algebraic.mle), which in
turn is an `algebraic.dist` distribution (under the standard MLE
asymptotic normal approximation). That means you get a second layer of
generics “for free” — they weren’t implemented by `maskedhaz`, but they
work because the class inheritance wires them up. Attach those two
packages to bring their generics onto the search path:

``` r
library(algebraic.mle)   # se(), bias(), observed_fim(), mse(), ...
library(algebraic.dist)  # as_dist(), sampler(), expectation(), cdf(), ...
```

MLE-algebra generics work directly on the fit:

``` r
se(result)             # standard errors (from algebraic.mle)
#> [1] 0.2120268529 6.6389195103 0.0005712191 0.0064001741 0.0006621339
bias(result)           # first-order asymptotic bias — zero for Fisherian MLEs
#> [1] 0 0 0 0 0
observed_fim(result)   # observed Fisher information — the negative Hessian
#>               [,1]          [,2]          [,3]          [,4]          [,5]
#> [1,]    28.9924580    0.37668927    -2010.5253      3.601283   -2128.74562
#> [2,]     0.3766893    0.02985976     -146.3432    -13.895501     -67.02673
#> [3,] -2010.5252826 -146.34317722 12719163.5572 982119.661089 1448591.98127
#> [4,]     3.6012829  -13.89550142   982119.6611 102004.833183  102699.62719
#> [5,] -2128.7456155  -67.02672501  1448591.9813 102699.627190 2602804.90862
```

Because the MLE *is* a distribution (asymptotically multivariate Normal
with mean $\theta_{0}$ and covariance
$I\left( \theta_{0} \right)^{- 1}$), the `algebraic.dist` generics also
apply:

``` r
# Convert to an explicit algebraic.dist object
mle_dist <- as_dist(result)   # from algebraic.dist
class(mle_dist)
#> [1] "mvn"               "multivariate_dist" "continuous_dist"  
#> [4] "dist"

# The expected value of the sampling distribution is the MLE itself
expectation(mle_dist)         # from algebraic.dist
#> [1] 1.997127e+00 1.068882e+02 1.627210e-03 1.594672e-02 4.382832e-03

# Draw 5 samples from the MLE's sampling distribution
set.seed(7)
samp <- sampler(mle_dist)     # from algebraic.dist
round(samp(5), 4)
#>        [,1]     [,2]   [,3]   [,4]   [,5]
#> [1,] 2.5403  98.8234 0.0019 0.0098 0.0040
#> [2,] 1.7489 111.9975 0.0013 0.0190 0.0057
#> [3,] 1.8450 124.9604 0.0020 0.0198 0.0058
#> [4,] 2.1591 100.9827 0.0016 0.0146 0.0050
#> [5,] 2.1043 111.5667 0.0027 0.0068 0.0053
```

Every row above is a plausible “alternative MLE” under the asymptotic
approximation. The approximation is symmetric around the MLE, while the
parameters must be positive. With less data, samples and intervals for a
small parameter such as the Gompertz growth rate (column 4) can fall
below zero. A log-reparametrisation or a profile likelihood is then the
better choice.

The punchline: none of this `algebraic.mle` / `algebraic.dist` machinery
knows or cares that `result` came from a masked-cause series-system
model. It just sees an `mle_fit`. That’s what the layered design buys —
each layer provides capabilities that compose uniformly with everything
below it.

### Step 5: diagnostics

Once fit, you can ask domain-specific cause-of-failure questions.
`conditional_cause_probability` is a `maskedcauses` generic (part of the
`series_md` protocol) — `maskedhaz` provides the method for
`dfr_series_md`:

``` r
ccp_fn <- conditional_cause_probability(model)
ccp_fn(t = c(25, 50), par = coef(result))
#>           [,1]      [,2]      [,3]
#> [1,] 0.3921424 0.2157197 0.3921379
#> [2,] 0.5225762 0.2152284 0.2621954
```

At $t = 25$, components 1 (the Weibull) and 3 (the exponential) are
equally likely causes, at about 0.39 each. By $t = 50$ the Weibull
hazard has doubled, because it grows in proportion to $t$, and its
probability rises to about 0.52. The exponential hazard is constant, so
its share falls to about 0.26. The Gompertz (component 2) stays near
0.22 at both times.

The marginal version averages over the system failure time distribution:

``` r
cp_fn <- cause_probability(model)
set.seed(1)
cp_fn(par = coef(result), n_mc = 5000)
#> [1] 0.4779161 0.2449140 0.2771699
```

Roughly: over the population of failed systems, about 48% are caused by
the Weibull component, 28% by the exponential, and 24% by the Gompertz.
These are simulation averages at the estimated parameters.

## The Ecosystem

`maskedhaz` sits at the intersection of three stacks — a **protocol
stack** defining what a masked-cause likelihood model is, a **component
stack** providing the hazard functions inside a series system, and an
**MLE result stack** defining what the fit object looks like.

### Protocol stack (model classes)

    likelihood.model::likelihood_model
            ▲
            │ (specialises)
    maskedcauses::series_md
            ▲
            │ (specialises)
    maskedhaz::dfr_series_md

- **[`likelihood.model`](https://github.com/queelius/likelihood.model)**
  defines the general Fisherian likelihood framework: the
  `likelihood_model` class and the core generics (`loglik`, `score`,
  `hess_loglik`, `fim`, `rdata`, `fit`, `assumptions`).
- **[`maskedcauses`](https://github.com/queelius/maskedcauses)**
  specialises that framework for masked-series-system problems: the
  `series_md` subclass, C1–C2–C3 validation, and domain generics
  (`conditional_cause_probability`, `cause_probability`,
  `component_hazard`, `ncomponents`). Its exp/Weibull likelihoods are
  reference implementations; other implementations plug into the same
  generics.
- **`maskedhaz`** provides `dfr_series_md`, the `series_md`
  implementation for systems whose components are arbitrary `dfr_dist`
  objects.

### Component stack (what goes inside a series system)

    flexhaz::dfr_dist          (hazard-first component distributions)
            │
            ▼  (composed into)
    serieshaz::dfr_dist_series  (system = sum of component hazards)
            │
            ▼  (wrapped by)
    maskedhaz::dfr_series_md    (masked-cause likelihood over that system)

- **[`flexhaz`](https://github.com/queelius/flexhaz)** provides the
  `dfr_dist` abstraction: define $h(t;\theta)$ and get $S$, $F$, $f$,
  quantiles, and sampling automatically.
- **[`serieshaz`](https://github.com/queelius/serieshaz)** composes
  `dfr_dist` components into a series system where
  $h_{\text{sys}}(t) = \sum_{j}h_{j}(t)$.

### MLE result stack

    algebraic.dist::dist        (probability distribution algebra)
            ▲
            │ (an MLE IS a distribution, via asymptotic normality)
    algebraic.mle::mle_fit       (MLE concept: coefs, vcov, CIs, delta-method)
            ▲
            │ (realised by)
    likelihood.model::fisher_mle  (Fisherian MLE with observed FIM, score at MLE)

A call to `fit(model)(df, par)` produces a `fisher_mle`. Because it
inherits `mle_fit`, standard MLE diagnostics —
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`confint()`](https://rdrr.io/r/stats/confint.html),
[`se()`](https://queelius.github.io/algebraic.mle/reference/se.html),
[`bias()`](https://queelius.github.io/algebraic.mle/reference/bias.html),
[`observed_fim()`](https://queelius.github.io/algebraic.mle/reference/observed_fim.html),
[`mse()`](https://queelius.github.io/algebraic.mle/reference/mse.html) —
dispatch through the `algebraic.mle` algebra. Because `mle_fit` in turn
realises [`algebraic.dist`](https://github.com/queelius/algebraic.dist)
(an MLE is a sampling distribution, approximately multivariate Normal
under standard theory), you can also
[`density()`](https://rdrr.io/r/stats/density.html),
[`cdf()`](https://queelius.github.io/algebraic.dist/reference/cdf.html),
[`expectation()`](https://queelius.github.io/algebraic.dist/reference/expectation.html),
and sample from a fitted model — composing it with other distributions,
propagating uncertainty, and so on. The same `fisher_mle` returned by
`maskedhaz`, `maskedcauses`, or any other implementation plugs into all
of this uniformly.

## Where to Go Next

- **[`vignette("custom-components", package = "maskedhaz")`](https://queelius.github.io/maskedhaz/articles/custom-components.md)**
  — a worked example with components that have no closed-form
  likelihood: Gompertz aging, log-logistic early failure, and how the
  numerical-integration path handles them transparently.
- **[`vignette("censoring-and-masking", package = "maskedhaz")`](https://queelius.github.io/maskedhaz/articles/censoring-and-masking.md)**
  — all four observation types (`exact`, `right`, `left`, `interval`)
  with realistic examples, plus a cross-validation check against
  `maskedcauses` for the exponential case.
- **[`?dfr_series_md`](https://queelius.github.io/maskedhaz/reference/dfr_series_md.md)**
  — constructor reference, including the data-column naming conventions.

## Assumptions

`maskedhaz` inherits the classical C1-C2-C3 assumptions from the
foundational masked-cause literature:

``` r
assumptions(model)
#> [1] "iid observations"                                                
#> [2] "series system configuration"                                     
#> [3] "component independence: component lifetimes are independent"     
#> [4] "non-negative hazard: h_j(t) >= 0 for all j, t > 0"               
#> [5] "C1: failed component is in candidate set with probability 1"     
#> [6] "C2: uniform probability for candidate sets given component cause"
#> [7] "C3: masking probabilities independent of system parameters"
```

These hold in most practical reliability scenarios where candidate sets
come from unbiased diagnostic procedures. If your data-generating
process violates them (e.g., mechanics preferentially blame the cheapest
component), you need relaxed-masking extensions — see
[`mdrelax`](https://github.com/queelius/mdrelax).

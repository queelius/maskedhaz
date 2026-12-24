# Mixed-Distribution Series Systems

## The Motivation

Classical reliability texts assume all components in a series system
share the same lifetime distribution: all exponential, all Weibull, or
(in the homogeneous case) all Weibull with a shared shape. This
simplification enables closed-form likelihood analysis — which is why
the reference implementations shipped with
[`maskedcauses`](https://github.com/queelius/maskedcauses) cover these
specific families.

Real systems rarely cooperate. A server’s failure modes include:

- **Mechanical disk wear** — failure rate rises with a power-law shape
  (Weibull with shape $> 1$)
- **Software defects and bit-flips** — memoryless, constant hazard
  (exponential)
- **Thermal aging of capacitors** — failure rate grows exponentially in
  time (Gompertz)
- **Sensor drift** — hump-shaped hazard that peaks in mid-life
  (log-logistic)

When you fit a single-family model to such a system, you’re forced to
average over regimes that behave qualitatively differently. `maskedhaz`
lets each component carry its own distribution.

## A Worked Example: Medical Device with Four Failure Modes

Consider an implantable medical device with four independently-failing
components:

| Component   | Distribution |                        Parameters | Failure physics                                |
|-------------|--------------|----------------------------------:|------------------------------------------------|
| Battery     | Weibull      | shape $= 3$, scale $= 10$ (years) | Wear-out at end of rated life                  |
| Electronics | Exponential  |                     rate $= 0.02$ | Random bit-flips / latch-ups                   |
| Lead wire   | Gompertz     |             $a = 0.02$, $b = 0.3$ | Fatigue cycling, accelerating                  |
| Sensor      | Log-logistic |         $\alpha = 8$, $\beta = 2$ | Hump-shaped: peaks in mid-life, declines after |

``` r
library(maskedhaz)
#> Registered S3 method overwritten by 'dist.structure':
#>   method          from        
#>   mean.exp_series maskedcauses

device <- dfr_series_md(components = list(
  battery    = dfr_weibull(shape = 3, scale = 10),
  electronics = dfr_exponential(0.02),
  lead_wire  = dfr_gompertz(a = 0.02, b = 0.3),
  sensor     = dfr_loglogistic(alpha = 8, beta = 2)
))
device
#> Masked-cause likelihood model (4-component series)
#>   Component 1: 2 param(s) [ 3, 10]
#>   Component 2: 1 param(s) [0.02]
#>   Component 3: 2 param(s) [0.02, 0.30]
#>   Component 4: 2 param(s) [8, 2]
#> Data columns: t (lifetime), omega (type), x * (candidates)
```

The total parameter count is $2 + 1 + 2 + 2 = 7$.
[`param_layout()`](https://queelius.github.io/serieshaz/reference/param_layout.html)
shows which components own which positions:

``` r
param_layout(device$series)
#> [[1]]
#> [1] 1 2
#> 
#> [[2]]
#> [1] 3
#> 
#> [[3]]
#> [1] 4 5
#> 
#> [[4]]
#> [1] 6 7
```

## Simulating Field Data

We simulate 500 devices observed for 8 years (right-censoring at
`tau = 8`). Masking probability `p = 0.3` means diagnostics include each
non-failing component in the candidate set with 30% probability.

``` r
true_par <- c(3, 10,        # battery: shape, scale
              0.02,         # electronics: rate
              0.02, 0.3,    # lead wire: a, b
              8, 2)         # sensor: alpha, beta

set.seed(2026)
rdata_fn <- rdata(device)
df <- rdata_fn(theta = true_par, n = 500, tau = 8, p = 0.3)

table(df$omega)
#> 
#> exact right 
#>   437    63
```

About 87% of devices reach failure within the 8-year observation window,
the rest are right-censored — a high exact-failure fraction because the
combined hazard becomes substantial by the end of the window.

## Fitting

The exp/Weibull reference implementations in `maskedcauses` don’t cover
this mixture — no single family-specific likelihood does. But the
**protocol** they implement (the `series_md` class, the C1–C2–C3 schema,
the `loglik`/`score`/`fit` generics) applies uniformly. `maskedhaz` is
another implementation under the same protocol: it handles arbitrary
component combinations via component-wise hazard accumulation and
numerical integration where needed (none here, since we have no left or
interval censoring).

``` r
solver <- fit(device)

# Initialize reasonably far from the truth to exercise the optimizer
init <- c(2, 8, 0.03, 0.03, 0.2, 6, 1.5)
result <- solver(df, par = init, method = "BFGS")
result$converged
#> [1] TRUE
```

Building the comparison table —
[`coef()`](https://rdrr.io/r/stats/coef.html) from `stats`,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) from `stats`, and the
`se()` diagonal computation is what
[`algebraic.mle::se()`](https://queelius.github.io/algebraic.mle/reference/se.html)
wraps:

``` r
comparison <- data.frame(
  parameter = c("battery shape", "battery scale",
                "electronics rate",
                "lead wire a", "lead wire b",
                "sensor alpha", "sensor beta"),
  truth    = true_par,
  estimate = round(coef(result), 4),
  se       = round(sqrt(diag(vcov(result))), 4)
)
comparison
#>          parameter truth estimate     se
#> 1    battery shape  3.00   3.2509 0.3673
#> 2    battery scale 10.00   9.7796 0.5729
#> 3 electronics rate  0.02   0.0265 0.0045
#> 4      lead wire a  0.02   0.0138 0.0034
#> 5      lead wire b  0.30   0.3668 0.0488
#> 6     sensor alpha  8.00   7.5815 0.4672
#> 7      sensor beta  2.00   2.1267 0.1685
```

All seven parameters are recovered within two standard errors of truth.
The fit uses `method = "BFGS"` because the default, Nelder-Mead, runs
out of steps with seven parameters and returns `converged = FALSE`. The
parameters can be told apart here because the four hazards have
different shapes over the 8-year window, and the candidate sets add
information about the cause of each failure.

## Why Identifiability Works for Mixed Families

Failure times alone do not always separate the components. The standard
example is a system of exponential components: the failure time depends
only on $\sum_{j}\lambda_{j}$, so the individual rates can be estimated
only through the candidate sets, and not at all when every set contains
every component (see
[`vignette("censoring-and-masking")`](https://queelius.github.io/maskedhaz/articles/censoring-and-masking.md)).

Components with different hazard shapes do not have this problem. If
component 1 is Weibull (power-law growth) and component 2 is exponential
(flat), the system hazard shape tells you which component dominates at
which time regime. The likelihood surface separates them cleanly.

We can visualize this by looking at conditional cause probabilities —
given a failure at time $t$, which component was most likely at fault?

``` r
ccp_fn <- conditional_cause_probability(device)
t_grid <- seq(0.5, 15, length.out = 60)
probs <- ccp_fn(t_grid, par = true_par)

matplot(t_grid, probs, type = "l", lwd = 2,
        xlab = "system failure time (years)",
        ylab = "P(component j caused failure | T = t)",
        main = "Which component fails when?")
legend("topright",
       legend = c("battery", "electronics", "lead wire", "sensor"),
       col = 1:4, lty = 1:4, lwd = 2, bty = "n")
```

![](custom-components_files/figure-html/ccp-1.png)

Three regimes are visible. In the first year the **lead wire** and the
constant-rate **electronics** are the likeliest causes, because the
other two hazards start at zero. From about year 1 to year 6 the
log-logistic **sensor** is the likeliest cause. After that the Gompertz
**lead wire** takes over again, as its hazard
$h_{3}(t) = 0.02 \cdot e^{0.3t}$ accelerates, with the Weibull
**battery** second. The **electronics** hazard stays at 0.02, so its
*share* declines as the others grow.

These differences over time are what make the individual parameters
identifiable from system-level data. Each time window gives a different
“view” of which component is contributing. Under a single-family
assumption (say, “all Weibull”), the model would be forced to absorb all
four physical modes into two aggregate parameters, losing both
interpretability and the ability to predict which component will fail
next.

## Defining Your Own Component

The `dfr_dist` abstraction from `flexhaz` lets you define a component
from nothing more than its hazard function. Suppose we want a
*bathtub-shaped* failure mode with a well-chosen hazard
$h(t) = \alpha t^{- 1/2} + \beta + \gamma t$:

``` r
library(flexhaz)

bathtub <- dfr_dist(
  rate      = function(t, par, ...) par[1]/sqrt(t) + par[2] + par[3]*t,
  cum_haz_rate = function(t, par, ...) 2*par[1]*sqrt(t) + par[2]*t + par[3]*t^2/2,
  n_par = 3L,
  par = c(0.1, 0.05, 0.01),
  par_lower = c(1e-6, 1e-6, 1e-6)
)

# Plug it into a series system like any other dfr_dist
mixed <- dfr_series_md(components = list(
  bathtub,
  dfr_exponential(0.02)
))
```

Because `maskedhaz` never assumes closed-form likelihoods, this works
exactly like the built-in families. The log-likelihood, score, Hessian,
and MLE are all computed by the same machinery — your custom hazard
doesn’t need any special integration code.

## Summary

- Mixed-family series systems are common in practice and break
  identifiability degeneracies that afflict single-family models
- `maskedhaz` supports any combination of `dfr_dist` components — no
  closed-form assumptions
- Custom user-defined distributions compose the same way built-in ones
  do
- Identifiability comes from temporal separation of component hazard
  regimes, which mixed-family systems provide naturally

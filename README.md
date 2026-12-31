# lagrangereg <img src="man/figures/logo.png" align="right" height="139" alt="lagrangereg logo" />

<!-- badges: start -->
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/evandeilton/lagrangereg/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/evandeilton/lagrangereg/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

Regression models for counts with distributions described by Consul and
Famoye (2006), [doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6).

| Function | Families | Response |
|---|---|---|
| `lkdreg()` | `"LKD"`, `"GPD"`, `"NB1"`, `"Poisson"` | counts 0, 1, 2, ... |
| `qpdreg()` | `"QBD2"`, `"QPD2"`, `"BetaBinomial"`, `"Binomial"` | `cbind(successes, failures)` |
| `lagrangereg()` | any of the above | as above |

## Installation

```r
# install.packages("remotes")
remotes::install_github("evandeilton/lagrangedist")
remotes::install_github("evandeilton/lagrangereg")
```

Installation from source requires a C++ compiler.

## Unbounded counts

The mean submodel has a log link. `formula.phi` models the dispersion and
`formula.zi` the zero-inflation probability.

```r
library(lagrangereg)

data("DoctorVisits", package = "AER")
f <- visits ~ gender + age + illness + reduced
gp <- lkdreg(f, data = DoctorVisits, family = "GPD")
zi <- lkdreg(f, formula.zi = ~ illness, data = DoctorVisits, family = "GPD")
summary(zi)
lrtest(gp, zi)
```

`lrtest()` uses a chi-square distribution or, for one parameter on the boundary
of the parameter space, a mixture. For other nonregular comparisons, such as a
zero-inflation submodel with covariates, the p-value is `NA`; see `?lrtest`.
For pairs of `lkdreg()` fits, such as the test of `beta = 0` (GPD against LKD),
`lrtest(m0, m1, reference = "bootstrap")` computes it by a parametric bootstrap
from the null fit; pairs with a chi-square reference give an error. The
asymptotic level of this test is proved for GPD against LKD without covariates,
offset or zero inflation, with `phi > 1` and both models fitted with
`regime = "full"`; in other cases the result carries a note that says which of
these conditions are not met.

The mean is `mu` and the variance is `phi * mu` when
`phi >= max(1 - beta, 1 / (1 - beta))`. Below this bound, which includes
underdispersion, the model is a truncated and renormalized distribution on a
finite support: `mu` is then not the mean and `phi * mu` is not the variance.
`fitted()` and `predict()` return the mean of the fitted distribution, and
`predict(type = "mu")` returns `mu`.

## Bounded counts

The mean is `size * p`. `formula.s` models the dispersion parameter `s`.

```r
data("rabbits", package = "aod")
m0 <- qpdreg(cbind(y, n - y) ~ group, data = rabbits, family = "Binomial")
m1 <- qpdreg(cbind(y, n - y) ~ group, data = rabbits)  # QBD-II
summary(m1)
lrtest(m0, m1)
```

## Checking a fit

Each fit reports a convergence code: 0 is an interior maximum; other codes
describe boundary or singular solutions, or a failure to converge (see
`?lagrangereg.control`).

```r
m1$convergence
m1$message
wormplot(m1)
scoring.rules(m1)$mean.log.score
```

## Documentation

The [website](https://evandeilton.github.io/lagrangereg/) has the reference pages and
three vignettes: an [introduction](https://evandeilton.github.io/lagrangereg/articles/lagrangereg.html),
[dispersion and excess zeros in count regression](https://evandeilton.github.io/lagrangereg/articles/counts.html)
and [proportions with extra-binomial variation](https://evandeilton.github.io/lagrangereg/articles/proportions.html).

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
Birkhauser, Boston.

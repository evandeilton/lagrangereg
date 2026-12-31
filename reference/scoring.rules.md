# Proper Scoring Rules for Fitted Models

Scores of the fitted predictive distributions at the counts of the fit
or of new data (Gneiting and Raftery, 2007; Czado, Gneiting and Held,
2009), negatively oriented: smaller values are better.

## Usage

``` r
scoring.rules(object, newdata = NULL, y.new = NULL, ...)

# S3 method for class 'lagrangereg'
scoring.rules(
  object,
  newdata = NULL,
  y.new = NULL,
  offset = NULL,
  size = NULL,
  ...
)
```

## Arguments

- object:

  Fitted model of class `"lagrangereg"`.

- newdata:

  Optional data frame of new observations.

- y.new:

  Observed counts of the rows of `newdata`. For
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  models, the successes or a two-column matrix of successes and
  failures. Needed when the variables of the response are not in
  `newdata`.

- ...:

  Arguments of the method, such as `offset` and `size`.

- offset, size:

  Offset and number of trials for `newdata`, as in
  [predict()](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md).

## Value

A list with one-column matrices of scores per observation and their
means: `log.score`, `rps`, `mean.log.score` and `mean.rps`, and `brier`
and `mean.brier` for
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
or `dss` and `mean.dss` for
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md).
Rows of
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
models without trials are omitted.

## Details

With \\P_i\\ the fitted mass function, truncated where the likelihood
is, \\F_i\\ its distribution function and \\y_i\\ the count:

- logarithmic score:

  \\-\log P_i(y_i)\\.

- ranked probability score:

  \\\sum_k \\F_i(k) - I(y_i \le k)\\^2\\. For bounded counts the sum is
  over \\k = 0, \ldots, n_i - 1\\. For unbounded counts it starts at 0
  and stops at the first \\k \ge y_i\\ with \\1 - F_i(k) \< 10^{-8}\\,
  and at the latest at the larger of \\y_i + 15\\ and the mean plus 8
  standard deviations.

- Brier (quadratic) score, bounded counts only:

  \\\sum\_{k=0}^{n_i} \\P_i(k) - I(y_i = k)\\^2\\.

- Dawid-Sebastiani score, unbounded counts only:

  \\\log \sigma_i^2 + (y_i - m_i)^2/\sigma_i^2\\, with \\m_i\\ and
  \\\sigma_i^2\\ the mean and variance of the fitted distribution, with
  truncation and zero inflation (see
  [lagrangereg-methods](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)).

On the data of the fit, the logarithmic scores add up to
`-logLik(object)`.

With `newdata`, the distributions are those of
[predict()](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
for the new rows and the scores are evaluated at `y.new` or, by default,
at the response of the model formula in `newdata`. Rows with missing
values, or with parameters for which the distribution is undefined, have
score `NA`, and so have the means.

## References

Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring rules,
prediction, and estimation. *Journal of the American Statistical
Association*, 102(477), 359-378.
[doi:10.1198/016214506000001437](https://doi.org/10.1198/016214506000001437)

Czado, C., Gneiting, T. and Held, L. (2009). Predictive model assessment
for count data. *Biometrics*, 65(4), 1254-1261.
[doi:10.1111/j.1541-0420.2009.01191.x](https://doi.org/10.1111/j.1541-0420.2009.01191.x)

Gange, S. J., Munoz, A., Saez, M. and Alonso, J. (1996). Use of the
beta-binomial distribution to model the effect of policy changes on
appropriateness of hospital stays. *Applied Statistics*, 45(3), 371-382.
[doi:10.2307/2986094](https://doi.org/10.2307/2986094)

## Examples

``` r
set.seed(1)
y <- rnbinom(100, mu = 3, size = 2)
fit <- lkdreg(y ~ 1, family = "GPD")
fit$convergence
#> [1] 0
sc <- scoring.rules(fit)
c(log = sc$mean.log.score, rps = sc$mean.rps, dss = sc$mean.dss)
#>      log      rps      dss 
#> 1.915683 1.023372 2.442910 
new <- data.frame(y = rnbinom(50, mu = 3, size = 2))
scoring.rules(fit, newdata = new)$mean.log.score
#> [1] 2.238466

# Inappropriate hospital days (Gange et al., 1996)
if (requireNamespace("gamlss.data", quietly = TRUE)) {
  data("aep", package = "gamlss.data")
  f <- cbind(noinap, los - noinap) ~ ward + year + loglos
  fits <- list(Binomial = qpdreg(f, data = aep, family = "Binomial"),
               BetaBinomial = qpdreg(f, data = aep, family = "BetaBinomial"),
               QBD2 = qpdreg(f, data = aep))
  print(sapply(fits, function(m) m$convergence))
  print(sapply(fits, function(m) {
    sc <- scoring.rules(m)
    c(log = sc$mean.log.score, brier = sc$mean.brier, rps = sc$mean.rps)
  }))
}
#>     Binomial BetaBinomial         QBD2 
#>            0            0            0 
#>        Binomial BetaBinomial      QBD2
#> log   3.4172112    1.6376195 1.6603718
#> brier 0.7395736    0.6148926 0.6232633
#> rps   2.1806681    1.7877551 1.7769685
```

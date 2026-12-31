# Methods for `lagrangereg` Objects

Printing, summaries, extraction, prediction and residuals for objects of
class `"lagrangereg"`, which includes the subclasses `"lkdreg"` (from
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md))
and `"qpdreg"` (from
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)).

## Usage

``` r
# S3 method for class 'lagrangereg'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'lagrangereg'
summary(object, ...)

# S3 method for class 'summary.lagrangereg'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'lagrangereg'
coef(object, what = c("all", "mean", "dispersion", "shape", "zero"), ...)

# S3 method for class 'lagrangereg'
vcov(object, type = NULL, ...)

# S3 method for class 'lagrangereg'
logLik(object, ...)

# S3 method for class 'lagrangereg'
nobs(object, ...)

# S3 method for class 'lagrangereg'
fitted(object, ...)

# S3 method for class 'lagrangereg'
predict(
  object,
  newdata = NULL,
  type = c("response", "prob", "mean", "mu", "dispersion", "shape", "zero", "link",
    "nominal"),
  offset = NULL,
  size = NULL,
  ...
)

# S3 method for class 'lagrangereg'
residuals(
  object,
  type = c("quantile", "pearson", "response"),
  seed = NULL,
  ...
)
```

## Arguments

- digits:

  Number of significant digits to print.

- ...:

  Further arguments; passed to
  [`stats::printCoefmat()`](https://rdrr.io/r/stats/printCoefmat.html)
  by the print method of the summary. The other methods accept the
  standard arguments of the methods for `lm` and `glm` objects, such as
  `complete` or, for new data in
  [`predict()`](https://rdrr.io/r/stats/predict.html), `na.action`, and
  ignore names that they do not know. A name close to one of the
  arguments of the method, such as `nwdata` for `newdata`, is an error,
  and so is a request for a result that is not available:
  `se.fit = TRUE` or `interval` in
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  `correlation = TRUE`, `dispersion` or `vcov` in
  [`summary()`](https://rdrr.io/r/base/summary.html), and `REML = TRUE`
  in [`logLik()`](https://rdrr.io/r/stats/logLik.html).
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) accept `vcov.type`,
  with the values of `type` in
  [`vcov()`](https://rdrr.io/r/stats/vcov.html).

- object, x:

  An object of class `"lagrangereg"`; for `print.summary.lagrangereg`,
  the value of [`summary()`](https://rdrr.io/r/base/summary.html).

- what:

  Component returned by [`coef()`](https://rdrr.io/r/stats/coef.html):
  `"all"` (default), `"mean"`, `"dispersion"`, `"shape"` or `"zero"`.

- type:

  For [`vcov()`](https://rdrr.io/r/stats/vcov.html), `"observed"`,
  `"expected"` or `"sandwich"`, and `NULL` (default) for the matrix
  chosen in the fit; for
  [`predict()`](https://rdrr.io/r/stats/predict.html), one of the types
  of the section Predictions (default `"response"`); for
  [`residuals()`](https://rdrr.io/r/stats/residuals.html), `"quantile"`
  (default), `"pearson"` or `"response"`.

- newdata:

  Optional data frame for predictions.

- offset:

  Numeric values, one or one per row of `newdata`, added to the linear
  predictor of the mean. Required with `newdata` when the model was
  fitted with the argument `offset`.

- size:

  Number of trials of the rows of `newdata`, one value or one per row,
  for
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  models. By default it is taken from the response of the model formula,
  when all of its variables are in `newdata`.

- seed:

  Seed of the randomized quantile residuals: `NULL` (default) continues
  the random number stream of the session; a value is passed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html), and `.Random.seed`
  is restored at the end. For the normal kind `"Box-Muller"` of
  [`RNGkind()`](https://rdrr.io/r/base/Random.html), a second value of a
  pair not yet used is lost.

## Value

[`coef()`](https://rdrr.io/r/stats/coef.html),
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`predict()`](https://rdrr.io/r/stats/predict.html) and
[`residuals()`](https://rdrr.io/r/stats/residuals.html) return numeric
vectors, [`vcov()`](https://rdrr.io/r/stats/vcov.html) a matrix,
[`logLik()`](https://rdrr.io/r/stats/logLik.html) a `"logLik"` object,
[`nobs()`](https://rdrr.io/r/stats/nobs.html) an integer,
[`summary()`](https://rdrr.io/r/base/summary.html) a list of class
`"summary.lagrangereg"`, and the print methods their argument,
invisibly.

## Extractors

[`coef()`](https://rdrr.io/r/stats/coef.html) returns a named numeric
vector; for `"qpdreg"` objects `what = "shape"` and `what = "zero"` give
`NULL`, and \\r\\ is in `object$coefficients$r`.
[`logLik()`](https://rdrr.io/r/stats/logLik.html) returns a `"logLik"`
object with attributes `df` and `nobs`, so that
[`stats::AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`stats::BIC()`](https://rdrr.io/r/stats/AIC.html) apply.
[`nobs()`](https://rdrr.io/r/stats/nobs.html) returns the number of
observations used,
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) the component
`fitted.values` (see
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
and
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)),
and
[`confint()`](https://evandeilton.github.io/lagrangereg/reference/confint.lagrangereg.md)
gives Wald intervals from [`coef()`](https://rdrr.io/r/stats/coef.html)
and [`vcov()`](https://rdrr.io/r/stats/vcov.html), or profile likelihood
intervals.

For a fit with `na.action = na.exclude`,
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) without `newdata`
have one value per row of the data after `subset`, with `NA` for the
rows removed for missing values, as in
[`stats::glm()`](https://rdrr.io/r/stats/glm.html). The components of
the fit,
[`local.influence()`](https://evandeilton.github.io/lagrangereg/reference/local.influence.md)
and
[`scoring.rules()`](https://evandeilton.github.io/lagrangereg/reference/scoring.rules.md)
have the rows used only.

[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the covariance
matrix stored in the fit, which is of the type `vcov.type` of
[`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md).
With \\A\\ the observed information, minus the Hessian of the
log-likelihood, and \\u_i\\ the score of observation \\i\\ at the
estimates, the argument `type` gives

- `"observed"`:

  \\A^{-1}\\.

- `"expected"`:

  the inverse of the expected information, for
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  only; an error for
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md).

- `"sandwich"`:

  \\A^{-1} B A^{-1}\\ with \\B = \sum_i u_i u_i^\top\\ (White, 1982),
  without a small-sample factor.

## Summary and printing

[`summary()`](https://rdrr.io/r/base/summary.html) returns a list of
class `"summary.lagrangereg"` with `call`, `family`, `zero.inflated`,
`coefficients` (a matrix of estimates, standard errors, z values and
two-sided normal p-values), `logLik`, `df`, `nobs`, `na.action`, `AIC`,
`BIC`, `iterations`, `convergence`, `message` and `cond.hess`. The print
methods return their argument invisibly.

## Predictions

[`predict()`](https://rdrr.io/r/stats/predict.html) returns one value
per observation used, or per row of `newdata`. The meaning of `type` is
the same in both cases. \\E(C)\\ is the mean of the count distribution
without zero inflation: \\\mu\\ for an observation that is not
truncated, and the sum \\\sum_y y P(y)\\ over the finite support for a
truncated one (see
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)).

|                     |                                       |            |
|---------------------|---------------------------------------|------------|
| `type`              | `"lkdreg"`                            | `"qpdreg"` |
| `"response"`        | mean of the response, \\(1-\pi)E(C)\\ | \\n p\\    |
| `"mean"`            | \\E(C)\\                              | \\n p\\    |
| `"mu"`, `"nominal"` | parameter \\\mu\\                     | \\n p\\    |
| `"link"`            | \\\log\mu\\                           | \\g(p)\\   |
| `"prob"`            | error                                 | \\p\\      |
| `"dispersion"`      | \\\phi\\                              | \\s\\      |
| `"shape"`           | \\\beta\\                             | \\r\\      |
| `"zero"`            | \\\pi\\                               | error      |

For new data:

- Each submodel is evaluated with its own formula and with the factor
  levels, contrasts and data-dependent bases of the fit. A factor may
  have only some of the levels, in any order; a new level is an error.

- Only the submodels on which `type` depends are evaluated, and
  `newdata` needs their variables only. For
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  models, `"mu"`, `"nominal"` and `"link"` use the mean submodel,
  `"dispersion"` the dispersion submodel and `"zero"` the zero-inflation
  submodel. `"shape"` uses the dispersion submodel for the NB1 and none
  for the other families. `"mean"` uses the mean submodel and, for the
  GPD, the LKD, an NB1 with `t.cap` and an NB1 at its Poisson limit (see
  below), the dispersion submodel; `"response"` uses the zero-inflation
  submodel as well. For
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  models, `"prob"`, `"link"`, `"response"`, `"mean"`, `"mu"` and
  `"nominal"` use the mean submodel, `"dispersion"` the submodel of
  \\s\\ and, with the links `"softmin"` and `"poly"`, that of the mean,
  and `"shape"` none. With every link, `"dispersion"` is 0 in rows whose
  response in `newdata` has no trials.

- With `na.action = na.omit`,
  [`predict()`](https://rdrr.io/r/stats/predict.html) leaves out the
  rows with a missing value in the model frame of a submodel that `type`
  uses, which includes the `NaN` of a transformation such as `log(x)`,
  or, where `type` depends on it, a missing number of trials. With
  `na.action = na.fail` such rows are an error. With `na.pass` or
  `na.exclude`, as by default, they are kept, with `NA` where the value
  depends on what is missing.

- [`stats::offset()`](https://rdrr.io/r/stats/offset.html) terms of the
  formula are evaluated in `newdata`. The values given to the argument
  `offset` of the fit are not known for new rows: supply them in
  `offset`, otherwise the types that depend on the mean submodel give an
  error.

- For
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  models, `"response"`, `"mean"`, `"mu"`, `"nominal"`, and
  `"dispersion"` with the links `"softmin"` and `"poly"`, depend on the
  number of trials. It is `size` or, by default, successes plus failures
  of the response in `newdata`; an error is given when neither is
  available.

- For
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  models with `regime = "full"`, rows with \\\phi(1 - \beta) \< 1\\ have
  no distribution: `"response"` and `"mean"` are `NA`, with a warning.

- For an NB1 fit without a constant in the dispersion design that is at
  its Poisson limit (`at.bound = TRUE` and \\\phi = 1\\ in every row,
  see
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)),
  the dispersion of a new row is also a limit: 1 where the predictor
  given by the returned coefficients is negative, 2 where it is 0 and
  `Inf` where it is positive. In rows of the last kind the law tends to
  a point mass at 0, whose mean is not \\\mu\\: `"response"` and
  `"mean"` are `NA`, with a warning.

## Residuals

- `"response"`:

  \\y_i - \hat y_i\\, with \\\hat y_i\\ the fitted value.

- `"pearson"`:

  \\(y_i - \hat y_i)/\sqrt{v_i}\\, with \\v_i\\ the variance of the
  fitted distribution, bounded below by 1e-12. For
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md),
  \\v = (1 - \pi)\\V(C) + \pi E(C)^2\\\\, where \\V(C)\\ is \\\phi\mu\\,
  or the variance of the truncated distribution, summed over its
  support. For
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md),
  \\v\\ is \\n p q\\ for binomial, \\n p q\\1 + (n - 1) r/(1 + r)\\\\
  for beta-binomial, and \\n p q\\1 + (n - 1) e_0\\\\ for QBD-II and
  QPD-II, where \\e\_{n-1} = 0\\ and \$\$e_j = \frac{(j + 2) s + (j + 1)
  r + (n - 2 - j) s e\_{j+1}}{1 + n s + (j + 1) r}, \quad j = n - 2,
  \ldots, 0,\$\$ with \\(s, r)\\ replaced by \\(s + r, -r)\\ for \\r \<
  0\\. This is the exact variance. The recursion is started where the
  terms left out change the factor of \\n p q\\ by less than
  \\2^{-60}\\, so that it takes at most about \\12\sqrt{n}\\ steps.

- `"quantile"`:

  randomized quantile residuals (Dunn and Smyth, 1996),
  \\\Phi^{-1}(u_i)\\ with \\u_i\\ uniform on \\(F_i(y_i - 1),
  F_i(y_i))\\ and limited to \\\[10^{-12}, 1 - 10^{-12}\]\\, where
  \\F_i\\ is the distribution function of the fitted distribution of the
  observation, truncated where the likelihood is. A row of
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  without trials gets a standard normal draw.

## Standard errors

[`vcov()`](https://rdrr.io/r/stats/vcov.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) return `NA` for every
parameter whose Wald standard error is undefined at the reported
solution (see the convergence codes in
[`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)):

- Code 4 (wall):

  the dispersion and shape parameters of
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md),
  and all parameters of
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md).
  The other parameters get their covariance along the wall.

- Codes 6 and 7 (flat direction, limit):

  the parameters that move along the flat direction or run to a limit.
  The others get the covariance of the model with those parameters
  fixed.

- Codes 1, 3 and 5:

  all parameters.

## References

Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
*Journal of Computational and Graphical Statistics*, 5(3), 236-244.
[doi:10.1080/10618600.1996.10474708](https://doi.org/10.1080/10618600.1996.10474708)

White, H. (1982). Maximum likelihood estimation of misspecified models.
*Econometrica*, 50(1), 1-25.
[doi:10.2307/1912526](https://doi.org/10.2307/1912526)

## Examples

``` r
set.seed(1)
d <- data.frame(x = rnorm(100))
d$y <- rnbinom(100, mu = exp(0.5 + 0.5 * d$x), size = 2)
fit <- lkdreg(y ~ x, data = d, family = "GPD")
fit
#> Lagrangian / Quasi-Probability Regression Model
#> Family: GPD  [regime = auto] 
#> Call:
#> lkdreg(formula = y ~ x, data = d, family = "GPD")
#> 
#> Mean coefficients:
#> (Intercept)            x  
#>      0.4248       0.3045  
#> 
#> Dispersion coefficients:
#> (Intercept)  
#>      0.6383  
#> 
#> Log-likelihood: -170.4959 on 3 df | AIC: 346.99 | BIC: 354.81
fit$convergence
#> [1] 0
coef(fit)
#>     (Intercept)               x phi:(Intercept) 
#>       0.4247506       0.3044994       0.6383136 
coef(fit, what = "dispersion")
#> (Intercept) 
#>   0.6383136 
vcov(fit)
#>                  (Intercept)            x phi:(Intercept)
#> (Intercept)      0.013298794 -0.005015815     0.007230384
#> x               -0.005015815  0.014340412    -0.002634958
#> phi:(Intercept)  0.007230384 -0.002634958     0.033846276
sqrt(diag(vcov(fit, type = "sandwich")))
#>     (Intercept)               x phi:(Intercept) 
#>       0.1106925       0.1488334       0.1724700 
confint(fit)
#>                      2.5 %    97.5 %
#> (Intercept)     0.19872674 0.6507744
#> x               0.06979081 0.5392079
#> phi:(Intercept) 0.27773205 0.9988952
logLik(fit)
#> 'log Lik.' -170.4959 (df=3)
AIC(fit)
#> [1] 346.9918
head(predict(fit, type = "dispersion"))
#> [1] 1.893285 1.893285 1.893285 1.893285 1.893285 1.893285
predict(fit, newdata = data.frame(x = 0:1))
#> [1] 1.529209 2.073525
head(residuals(fit, type = "pearson"))
#> [1] -0.8169651 -0.9242045 -0.7913573  1.6200497  0.7318841 -0.7931860
```

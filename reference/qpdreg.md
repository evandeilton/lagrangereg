# Quasi-Binomial II and Quasi-Polya II Regression for Bounded Counts

Fits regression models by maximum likelihood for counts \\Y_i \in \\0,
1, \ldots, n_i\\\\: quasi-binomial of type II (`"QBD2"`), quasi-Polya of
type II (`"QPD2"`), beta-binomial (`"BetaBinomial"`) and binomial
(`"Binomial"`), with mean \\E(Y_i) = n_i p_i\\.

## Usage

``` r
qpdreg(
  formula,
  formula.s = ~1,
  data,
  subset,
  na.action,
  offset,
  family = c("QBD2", "QPD2", "BetaBinomial", "Binomial"),
  link = c("logit", "probit", "cloglog", "cauchit"),
  link.s = c("softmin", "poly", "identity", "log"),
  link.r = c("identity", "log"),
  tau = 20,
  control = lagrangereg.control(),
  ...
)
```

## Arguments

- formula:

  Two-sided formula `cbind(successes, failures) ~ ...` of the mean
  proportion submodel. It may contain
  [`stats::offset()`](https://rdrr.io/r/stats/offset.html) terms.

- formula.s:

  One-sided formula of the submodel of \\s\\ (default `~ 1`), without
  [`stats::offset()`](https://rdrr.io/r/stats/offset.html) terms.

- data:

  Optional data frame, list or environment with the variables of both
  formulas. Variables that are not in `data` are taken from the
  environment of their formula.

- subset:

  Optional subset specification.

- na.action:

  Function applied to the model frame of both formulas when the data
  contain `NA`s. The default is the `na.action` setting of
  [`options()`](https://rdrr.io/r/base/options.html), as in
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html).

- offset:

  Optional numeric offset of the mean linear predictor.

- family:

  One of `"QBD2"` (default), `"QPD2"`, `"BetaBinomial"` or `"Binomial"`.

- link:

  Mean link function: `"logit"` (default), `"probit"`, `"cloglog"` or
  `"cauchit"`.

- link.s:

  Link of \\s\\: `"softmin"` (default), `"poly"`, `"identity"` or
  `"log"`.

- link.r:

  Link of \\r\\ in `"QPD2"`: `"identity"` (default) or `"log"`.

- tau:

  Positive sharpness parameter of the `"softmin"` link (default 20).

- control:

  Control list created by
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md),
  or a list of its arguments.

- ...:

  Arguments of
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md),
  which override those in `control`. Other arguments are an error.

## Value

An object of class `c("qpdreg", "lagrangereg")`, a list with components

- call:

  the matched call.

- family, link, link.s, link.r, tau:

  the model settings.

- model.type:

  `"bounded"`.

- coefficients:

  list of named numeric vectors `mean` (\\\beta\\), `dispersion`
  (\\\delta\\) and `r` (\\\eta_r\\, on the link scale); absent parts
  have length zero.

- par:

  all estimates in one vector, with names prefixed `s:` and `r:`.

- vcov:

  covariance matrix of the type `vcov.type` of
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md);
  `NA` where the Wald standard error is undefined.

- hessian:

  observed Hessian of the log-likelihood at `par`.

- fisher:

  expected Fisher information with `vcov.type = "expected"`, and an
  empty matrix otherwise.

- cond.hess:

  2-norm condition number of the negative Hessian.

- fitted.prob:

  fitted \\p_i\\.

- fitted.values:

  fitted means \\n_i p_i\\.

- s, r:

  fitted \\s_i\\ and \\r\\ for each row; `s` is 0 for rows without
  trials.

- linear.predictors:

  \\g(p_i)\\, including the offset.

- logLik, AIC, BIC:

  maximized log-likelihood and information criteria.

- df, nobs:

  number of parameters and of rows with trials.

- iterations:

  integer, iterations of the run that gave the solution.

- convergence, message:

  code (0 to 7) and its description; see
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md).

- wald:

  list used for the covariance matrix: `code`, logical vectors
  `affected` (parameters with undefined standard error) and `dropped`
  (parameters held fixed in the inversion), `wall.curvature` (matrix, or
  `NULL`) and `search` (the solution and its information in centered
  covariates, or `NULL`).

- y, size, X, Z.s, offset:

  successes, trials, design matrices and offset.

- terms, formula, formula.s, model:

  terms of the mean submodel, formulas, and model frame with the
  variables of both submodels.

- na.action:

  information on the rows removed for missing values, or `NULL`.

- design:

  list with the terms, factor levels and contrasts of the submodels,
  used for new data.

- control:

  the control list used.

## Details

### Distribution

With \\n\\ trials, mean proportion \\p\\, \\q = 1 - p\\ and dispersion
parameters \\s\\ and \\r\\, the quasi-Polya distribution of type II
(Consul and Famoye, 2006, Section 4.7) is, as in
[`lagrangedist::dqpd2()`](https://rdrr.io/pkg/lagrangedist/man/qpd2.html),
\$\$P(y) = {n \choose y} p^{I(y \ge 1)} q^{I(y \le n - 1)} \frac{A_y
B\_{n-y}}{\prod\_{j=1}^{n-1} (1 + n s + j r)}, \quad y = 0, \ldots,
n,\$\$ \$\$A_y = \prod\_{j=1}^{y-1} (p + y s + j r), \quad B_k =
\prod\_{j=1}^{k-1} (q + k s + j r),\$\$ with empty products equal to 1.
The mean is \\n p\\ for all admissible \\(s, r)\\.

|  |  |  |  |
|----|----|----|----|
| `family` | \\s\\ | \\r\\ | distribution |
| `"Binomial"` | 0 | 0 | binomial |
| `"BetaBinomial"` | 0 | \\e^{\eta_r} \> 0\\ | beta-binomial with shapes \\p/r\\, \\q/r\\ |
| `"QBD2"` | submodel | 0 | quasi-binomial of type II |
| `"QPD2"` | submodel | constant | quasi-Polya of type II |

Binomial is nested in the other three families, and beta-binomial and
QBD-II are nested in QPD-II.

### Admissible parameters

For \\n \ge 2\\ and \\m = \min(p, q)\\, the fit uses the parameters that
satisfy \$\$1 + n s + r \> 0, \quad 1 + n s + (n - 1) r \> 0,\$\$ and,
unless \\s \ge 0\\ and \\r \ge 0\\, \$\$m + n s + r \> 0, \quad m + n
s + (n - 1) r \> 0, \quad m + 2 s + r \> 0.\$\$ These conditions are
sufficient for all factors of the mass function to be positive. For
QBD-II they hold when \\s \> -m/n\\, a sufficient condition for a valid
mass function.

### Submodels and links

The mean proportion has \\g(p_i) = x_i^\top \beta + o_i\\ with offset
\\o_i\\ and \\g\\ given by `link` (`"cauchit"`: \\p = 1/2 +
\arctan(\eta)/\pi\\; `"cloglog"`: \\p = 1 - e^{-e^{\eta}}\\). The
predictor of \\s\\ is \\\zeta_i = z_i^\top\delta\\, from `formula.s`,
and `link.s` sets \\s_i\\ as follows, with \\q_i = 1 - p_i\\.

- `"softmin"`:

  \\s_i = (m\_\tau(p_i)/n_i)(e^{\zeta_i} - 1)\\, with the smooth minimum
  \\m\_\tau(p) = (p^{-\tau} + q^{-\tau})^{-1/\tau} \le \min(p, q)\\,
  where \\\tau\\ is `tau`. Every real \\\zeta_i\\ gives \\s_i \>
  -m\_\tau(p_i)/n_i\\.

- `"poly"`:

  \\s_i = (p_i q_i/n_i)(e^{\zeta_i} - 1)\\, the case \\\tau = 1\\ of
  `"softmin"`.

- `"identity"`:

  \\s_i = \zeta_i\\, restricted by the conditions above.

- `"log"`:

  \\s_i = e^{\zeta_i} \> 0\\.

`formula.s` needs no constant. Without one, as in `~ 0 + z`, \\\zeta_i =
0\\ where all its covariates are 0, which fixes \\s_i = 0\\ there, or
\\s_i = 1\\ with `link.s = "log"`.

In QPD-II the parameter \\r\\ is constant, \\r = \eta_r\\ with
`link.r = "identity"` and \\r = e^{\eta_r}\\ with `link.r = "log"`.
Beta-binomial always uses the log link for \\r\\, so that its
coefficient `r:(Intercept)` is \\\log r\\. `link.r`, `link.s` and
`formula.s` do not apply to it or to the binomial; a `formula.s` with
covariates is then ignored with a warning.

### Symmetry in (s, r)

The parameters \\(s, r)\\ and \\(s + r, -r)\\ give the same
distribution. With `link.r = "identity"` the solution with \\r \ge 0\\
is reported when the link of \\s\\ can represent \\s + r\\:
`link.s = "identity"` with a constant in `formula.s`, and
`link.s = "log"` with constant \\s\\ and \\s + r \> 0\\. A maximum at
the singular point of these links has \\r = 0\\ exactly. The other links
do not have this symmetry.

### Estimation

The log-likelihood is maximized by a trust-region Newton method with
analytic score and Hessian, with a logarithmic barrier for solutions on
a face of the admissible region under identity links. With
`vcov.type = "expected"` the expected Fisher information, computed
exactly over the support, gives the covariance matrix.

Every model is also started from the fits of its submodels, and the best
point found is returned. Up to 1e-8, its log-likelihood is therefore not
below that of these submodels fitted with the same data, links and
settings: Quasi-Binomial II (\\r = 0\\) and Beta-Binomial (\\s = 0\\)
within QPD-II, a constant dispersion submodel within `formula.s` (when
it contains the constant), and Binomial within all families. This does
not imply that the global maximum is found.

For some samples without one of the counts 0 and `size`, the QPD-II has
its maximum on a face of the admissible region (code 4), far from the
Quasi-Binomial II fit. When `formula.s` contains the constant, the
search also starts from the best points found next to the faces and,
with the links `"softmin"`, `"poly"` and `"log"` and
`link.r = "identity"`, from the best points with \\r \< 0\\ inside the
region.

With `link.s = "identity"` the maximum is reported with \\r \> 0\\ and
\\m + n s + r\\ at zero. The links `"softmin"`, `"poly"` and `"log"`
have \\s \> -m/n\\, so there is no bound for \\r \> 0\\: with
`link.r = "identity"` the maximum has \\r \< 0\\ and \\m + n s + (n - 1)
r\\ at zero for at least one row. It is reported with this sign, because
the parameters \\(s + r, -r)\\ of the same distribution are in general
not a member of the model. With `link.r = "log"` these three links do
not reach the faces, and their fit can be below that with
`link.r = "identity"`. With `link.s = "identity"` and `link.r = "log"`,
the solution with `link.r = "identity"` is one of the starts.

For other samples the log-likelihood increases along a face without
attaining a maximum. The fit then ends with a very large \\\|r\|\\ and
code 6 or 4, or with code 1 or 3 and its warning, and the reported
log-likelihood is slightly below the supremum. Code 3 is also used for a
point on a face where the first-order conditions of a maximum do not
hold up to the tolerance.

When `formula` and `formula.s` both contain the constant, and the link
of \\s\\ or of \\r\\ is the identity, the QPD-II with a constant mean is
solved first and its solution is one of the starts, so the fit is not
below that of its constant-mean submodel; a warning is given when that
submodel cannot be fitted.

### Limitations

The global maximum is not guaranteed, mostly for QPD-II models with
covariates in `formula.s` or with `link.r = "log"`; the argument
`nstart` of
[`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)
adds starting values. The QPD-II takes longer to fit than the other
families, because the faces of the admissible region are also searched.
Its solution is often on a face, along a flat direction or at a limit
(codes 4, 6 and 7), where some or all standard errors are `NA`. The
expected information, the quantile residuals and
[`scoring.rules()`](https://evandeilton.github.io/lagrangereg/reference/scoring.rules.md)
sum over the support of each row, so that their time grows in proportion
to the number of trials.

### Data

The response is a two-column matrix of non-negative integers, successes
and failures, up to a relative rounding error of 1e-7; other values are
an error, where [`stats::glm()`](https://rdrr.io/r/stats/glm.html) gives
a warning for non-integer counts. Proportions with weights are not
supported. Rows with zero trials have no effect on the fit and are not
counted in `nobs`, as in
[`stats::glm()`](https://rdrr.io/r/stats/glm.html).

Both submodels share one model frame, so that `subset` and `na.action`
select the same rows for them: a missing value in any variable of either
formula removes the row. With `na.action = na.exclude`,
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) return `NA` for the
removed rows. Unused factor levels are dropped. As in
[`stats::glm()`](https://rdrr.io/r/stats/glm.html), data-dependent bases
such as [`stats::poly()`](https://rdrr.io/r/stats/poly.html) and
[`splines::ns()`](https://rdrr.io/r/splines/ns.html) are computed before
`subset` is applied.

Each design matrix must be finite and of full column rank in the rows
with trials. A column that is a linear combination of others gives an
error with its name, where
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) reports an `NA`
coefficient.

In each submodel whose design contains the constant, the search centers
the covariates whose mean is more than 10 standard deviations from zero,
such as a date or a time stamp. A column that is then almost a
combination of the others is replaced in the search by its residual on
them. The coefficients, the Hessian and the covariance matrix are
returned for the covariates as given.

Predictors of \\s\\ and \\r\\ on a log-type link are restricted to
\\\[-10^5, 30\]\\. There is no zero inflation.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Paul, S. R. (1982). Analysis of proportions of affected foetuses in
teratological experiments. *Biometrics*, 38(2), 361-370.
[doi:10.2307/2530450](https://doi.org/10.2307/2530450)

Gange, S. J., Munoz, A., Saez, M. and Alonso, J. (1996). Use of the
beta-binomial distribution to model the effect of policy changes on
appropriateness of hospital stays. *Applied Statistics*, 45(3), 371-382.
[doi:10.2307/2986094](https://doi.org/10.2307/2986094)

## See also

[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
for unbounded counts;
[lagrangereg-methods](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md);
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md);
[dqbd2()](https://rdrr.io/pkg/lagrangedist/man/qbd2.html) and
[dqpd2()](https://rdrr.io/pkg/lagrangedist/man/qpd2.html) of the package
lagrangedist.

## Examples

``` r
# Simulated counts out of n trials
set.seed(1)
d <- data.frame(x = rnorm(200), n = sample(5:15, 200, replace = TRUE))
d$y <- lagrangedist::rqpd2(200, d$n, plogis(-0.5 + 0.6 * d$x), s = 0.02,
                           r = 0)
bin <- qpdreg(cbind(y, n - y) ~ x, data = d, family = "Binomial")
qbd <- qpdreg(cbind(y, n - y) ~ x, data = d)
summary(qbd)
#> Call:
#> qpdreg(formula = cbind(y, n - y) ~ x, data = d)
#> 
#> Family: QBD2  
#> 
#> Coefficients:
#>               Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   -0.49366    0.05846  -8.444  < 2e-16 ***
#> x              0.59733    0.06596   9.056  < 2e-16 ***
#> s:(Intercept)  0.56509    0.11363   4.973 6.59e-07 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: -388.2539 on 3 df (N = 200) | AIC: 782.51 | BIC: 792.40
#> Convergence: 0 (2 iterations) | Hessian cond: 3.99e+00
#> Message: interior maximum: positive definite information and negligible predicted gain 
c(Binomial = bin$convergence, QBD2 = qbd$convergence)
#> Binomial     QBD2 
#>        0        0 
lrtest(bin, qbd)
#> Likelihood Ratio Test (Binomial vs. QBD2)
#>   LRT = 22.8045, df = 1, p-value = 1.793e-06
#>   Null distribution: chi-square with 1 df 
predict(qbd, newdata = data.frame(x = c(-1, 0, 1)), type = "prob")
#> [1] 0.2514313 0.3790310 0.5258936
predict(qbd, newdata = data.frame(x = c(-1, 0, 1)), size = 10)
#> [1] 2.514313 3.790310 5.258936
head(residuals(qbd, type = "quantile", seed = 1))
#> [1] -1.5389553  1.7623509 -0.2808261  1.3308090  0.6955429  0.8810070

# Affected fetuses in litters of Dutch rabbits under four treatment groups
# (Paul, 1982)
if (requireNamespace("aod", quietly = TRUE)) {
  data("rabbits", package = "aod")
  f <- cbind(y, n - y) ~ group
  fits <- lapply(c(Binomial = "Binomial", BetaBinomial = "BetaBinomial",
                   QBD2 = "QBD2", QPD2 = "QPD2"),
                 function(fam) qpdreg(f, data = rabbits, family = fam))
  print(sapply(fits, function(m) c(logLik = m$logLik, AIC = m$AIC,
                                   code = m$convergence)))
  print(summary(fits$QBD2))
  print(lrtest(fits$Binomial, fits$BetaBinomial))
  print(lrtest(fits$Binomial, fits$QBD2))
  new <- data.frame(group = factor(levels(rabbits$group),
                                   levels(rabbits$group)))
  print(predict(fits$QBD2, newdata = new, type = "prob"))
}
#>         Binomial BetaBinomial      QBD2     QPD2
#> logLik -148.4873    -130.9857 -129.6644 -129.653
#> AIC     304.9746     271.9715  269.3288  271.306
#> code      0.0000       0.0000    0.0000    0.000
#> Call:
#> qpdreg(formula = f, data = rabbits, family = fam)
#> 
#> Family: QBD2  
#> 
#> Coefficients:
#>               Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)   -1.81794    0.27094  -6.710 1.95e-11 ***
#> groupH         0.58576    0.44039   1.330   0.1835    
#> groupL        -0.06434    0.43165  -0.149   0.8815    
#> groupM         1.18999    0.39197   3.036   0.0024 ** 
#> s:(Intercept)  1.50331    0.22375   6.719 1.83e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: -129.6644 on 5 df (N = 84) | AIC: 269.33 | BIC: 281.48
#> Convergence: 0 (3 iterations) | Hessian cond: 1.98e+01
#> Message: interior maximum: positive definite information and negligible predicted gain 
#> Likelihood Ratio Test (Binomial vs. BetaBinomial)
#>   LRT = 35.0032, df = 1, p-value = 1.646e-09
#>   Null distribution: Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) 
#>   Note: r = 0 is on the boundary of the parameter space 
#> Likelihood Ratio Test (Binomial vs. QBD2)
#>   LRT = 37.6458, df = 1, p-value = 8.483e-10
#>   Null distribution: chi-square with 1 df 
#> [1] 0.1396809 0.2258001 0.1321271 0.3479748

# Inappropriate days out of the days of hospital stays, Hospital del Mar,
# Barcelona, 1988 and 1990 (Gange et al., 1996); loglos is log(los/10)
if (requireNamespace("gamlss.data", quietly = TRUE)) {
  data("aep", package = "gamlss.data")
  f <- cbind(noinap, los - noinap) ~ ward + year + loglos
  bb <- qpdreg(f, data = aep, family = "BetaBinomial")
  qbd <- qpdreg(f, ~ year, data = aep)
  qpd <- qpdreg(f, data = aep, family = "QPD2")
  print(c(BetaBinomial = bb$logLik, QBD2 = qbd$logLik, QPD2 = qpd$logLik))
  print(c(BetaBinomial = bb$convergence, QBD2 = qbd$convergence,
          QPD2 = qpd$convergence))
  # Code 7 for QPD2: the predictor of s runs to -Inf, so that s is at the
  # lower limit -m_tau(p)/n of the softmin link. This is a supremum on the
  # edge of the parameter space, not an interior maximum, and
  # s:(Intercept) has no standard error
  print(qpd$message)
  print(summary(qpd))
  r <- residuals(qbd, type = "quantile", seed = 1)
  print(summary(r))
}
#> BetaBinomial         QBD2         QPD2 
#>    -2264.828    -2283.000    -2261.733 
#> BetaBinomial         QBD2         QPD2 
#>            0            0            7 
#> [1] "supremum approached as a parameter runs to the edge of the parameter space"
#> Call:
#> qpdreg(formula = f, data = aep, family = "QPD2")
#> 
#> Family: QPD2  
#> 
#> Coefficients:
#>                Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)    -1.18329    0.07885 -15.007  < 2e-16 ***
#> ward2          -0.26801    0.09332  -2.872  0.00408 ** 
#> ward3          -0.52643    0.31320  -1.681  0.09280 .  
#> year90          0.38341    0.09209   4.163 3.14e-05 ***
#> loglos          0.54834    0.05356  10.239  < 2e-16 ***
#> s:(Intercept) -23.60667         NA      NA       NA    
#> r:(Intercept)   0.96284    0.05226  18.424  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: -2261.7326 on 7 df (N = 1383) | AIC: 4537.47 | BIC: 4574.09
#> Convergence: 7 (28 iterations) | Hessian cond: 4.88e+12
#> Message: supremum approached as a parameter runs to the edge of the parameter space 
#> Note: Wald standard errors are undefined (NA) for parameters on a wall, at a kink,
#> at a limit or in a flat direction; see ?lagrangereg.control.
#> Note: Hessian condition number exceeds 1e8 (boundary / ridge ill-conditioning).
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> -3.112775 -0.717661  0.132061  0.002655  0.731481  3.247758 
```

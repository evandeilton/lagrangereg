# Lagrangian Katz (LKD) Regression with Optional Zero Inflation

Fits regression models for counts \\Y_i \in \\0, 1, 2, \ldots\\\\ by
maximum likelihood: Lagrangian Katz (`"LKD"`), generalized Poisson
(`"GPD"`), negative binomial of type 1 (`"NB1"`) and Poisson
(`"Poisson"`), with a submodel for the mean, a submodel for the
dispersion, an optional zero-inflation submodel and, for dispersion
below the domain on all non-negative integers, a truncated and
normalized mass function.

## Usage

``` r
lkdreg(
  formula,
  formula.phi = ~1,
  formula.zi = NULL,
  data,
  subset,
  na.action,
  offset,
  family = c("LKD", "GPD", "NB1", "Poisson"),
  regime = c("auto", "full", "truncated"),
  t.cap = NULL,
  control = lagrangereg.control(),
  ...
)
```

## Arguments

- formula:

  Two-sided formula of the log-mean submodel. It may contain
  [`stats::offset()`](https://rdrr.io/r/stats/offset.html) terms.

- formula.phi:

  One-sided formula of the dispersion submodel (default `~ 1`), without
  [`stats::offset()`](https://rdrr.io/r/stats/offset.html) terms. It
  does not apply to `"Poisson"`, which ignores it with a warning.

- formula.zi:

  Optional one-sided formula of the logit zero-inflation submodel,
  without [`stats::offset()`](https://rdrr.io/r/stats/offset.html) terms
  (default `NULL`, no zero inflation).

- data:

  Optional data frame, list or environment with the variables of all
  formulas. Variables that are not in `data` are taken from the
  environment of their formula.

- subset:

  Optional subset specification.

- na.action:

  Function applied to the model frame of all formulas when the data
  contain `NA`s. The default is the `na.action` setting of
  [`options()`](https://rdrr.io/r/base/options.html), as in
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html).

- offset:

  Optional numeric offset of the log-mean linear predictor.

- family:

  One of `"LKD"` (default), `"GPD"`, `"NB1"` or `"Poisson"`.

- regime:

  Support regime: `"auto"` (default), `"full"` or `"truncated"`; see
  Details.

- t.cap:

  Optional positive integer, an upper limit of the support; `NULL`
  (default) for none.

- control:

  Control list created by
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md),
  or a list of its arguments.

- ...:

  Arguments of
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md),
  which override those in `control`. Other arguments are an error.

## Value

An object of class `c("lkdreg", "lagrangereg")`, a list with components

- call:

  the matched call.

- family, regime:

  character, as given.

- model.type:

  `"count"`.

- t.cap:

  the truncation cap, or `NULL`.

- zero.inflated:

  logical.

- coefficients:

  list of named numeric vectors `mean` (\\\gamma\\), `dispersion`
  (\\\delta\\), `shape` (`eta.beta`, for `"LKD"`) and `zero`
  (\\\alpha\\); absent parts have length zero.

- par:

  all estimates in one vector, with names prefixed `phi:`, `shape:` and
  `zi:`.

- vcov:

  covariance matrix of the type `vcov.type` of
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md),
  with `NA` where the Wald standard error is undefined.

- hessian:

  observed Hessian of the log-likelihood at `par`.

- cond.hess:

  2-norm condition number of the negative Hessian.

- fitted.values:

  fitted means of the response: \\(1 - \pi_i)\mu_i\\, with the mean of
  the truncated distribution in place of \\\mu_i\\ for truncated
  observations.

- mu, phi, pi:

  numeric vectors of fitted \\\mu_i\\, \\\phi_i\\ and \\\pi_i\\.

- truncated:

  logical vector, `TRUE` for observations whose fitted distribution has
  a finite support.

- beta:

  fitted shape: a scalar for `"LKD"` (0 when the solution of the full
  regime is that of the GPD on the wall), a vector for `"NB1"`, 0
  otherwise.

- linear.predictors:

  \\\log \mu_i\\, including the offset.

- logLik, AIC, BIC:

  maximized log-likelihood and information criteria.

- df, nobs:

  number of parameters and of observations used.

- iterations:

  integer, iterations of the run that gave the solution.

- convergence, message:

  code (0 to 7) and its description; see
  [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md).

- at.bound:

  logical, `TRUE` when a linear predictor is held at its numerical bound
  (code 7): the fit is that of the limiting law, such as the GPD when
  `eta.beta` is at its lower bound.

- wald:

  list used for the covariance matrix: `code`, logical vectors
  `affected` (parameters with undefined standard error) and `dropped`
  (parameters held fixed in the inversion), `wall.curvature` (matrix, or
  `NULL`) and `free` (basis of the directions tangent to the active
  predictor bounds, for the zero-inflated truncated fits in centered
  covariates, or `NULL`) and `search` (the solution and its information
  in centered covariates, or `NULL`).

- y, X, Z.phi, V.zi, offset:

  response, design matrices and offset.

- terms, formula, formula.phi, formula.zi, model:

  terms of the mean submodel, formulas, and model frame with the
  variables of all submodels.

- na.action:

  information on the rows removed for missing values, or `NULL`.

- design:

  list with the terms, factor levels and contrasts of the submodels,
  used for new data.

- control:

  the control list used.

## Details

### Distribution

The Lagrangian Katz distribution (Consul and Famoye, 2006, Chapter 12)
is used with mean parameter \\\mu \> 0\\, dispersion \\\phi \> 0\\ and
shape \\\beta\\, as in
[`lagrangedist::dlkd()`](https://rdrr.io/pkg/lagrangedist/man/lkd.html).
With \$\$w = \sqrt{(1 - \beta)/\phi}, \quad a = \mu w, \quad b = 1 -
\beta - w,\$\$ the mass function is \$\$P(y) = \frac{a^{I(y \ge 1)}}{y!}
\prod\_{j=1}^{y-1} (a + b y + \beta j) \exp\\(a + b
y)\\\psi(\beta)\\,\$\$ for \\y = 0, 1, 2, \ldots\\, with \\\psi(\beta) =
\log(1 - \beta)/\beta\\, \\\psi(0) = -1\\, and empty products equal
to 1. The regression uses \\0 \le \beta \< 1\\: at fixed \\(\mu, \phi)\\
the mass function is unchanged when \\\beta\\ is replaced by
\\-\beta/(1 - \beta)\\ (Consul and Famoye, 2006, p. 241), so negative
values add no distributions.

### Mean, variance and the domain

When \$\$\phi \ge \phi\_{\min}(\beta) = \max\\1 - \beta,\\ 1/(1 -
\beta)\\,\$\$ the formula is a mass function on all non-negative
integers with \\E(Y) = \mu\\ and \\\mathrm{Var}(Y) = \phi\mu\\. Below
this bound, which includes every underdispersed case \\\phi \< 1\\, the
factors of the product are positive only up to \$\$x\_{\max} =
\max\\1,\\ \lceil (a + \beta)/(-b) \rceil - 1\\,\$\$ and the model is
the mass function restricted to \\\\0, \ldots, t\\\\ and divided by its
sum over that set, \\t = \min(x\_{\max},\\ `t.cap`\\)\\. For this
truncated distribution **\\\mu\\ is not the mean and \\\phi\mu\\ is not
the variance**; the difference is small when \\x\_{\max}\\ is far in the
upper tail and can be large for small \\\mu\\ or \\\phi\\. The component
`mu` is the parameter \\\mu_i\\; `fitted.values` and the predictions of
the response are means of the fitted distribution, summed over the
support where it is truncated.

### Families and submodels

The linear predictors are, with covariate vectors \\x_i\\, \\z_i\\,
\\v_i\\ from `formula`, `formula.phi` and `formula.zi`, and offset
\\o_i\\, \$\$\log \mu_i = x_i^\top \gamma + o_i.\$\$

|  |  |  |  |
|----|----|----|----|
| `family` | dispersion submodel | shape | distribution |
| `"Poisson"` | none, \\\phi = 1\\ | \\\beta = 0\\ | Poisson |
| `"NB1"` | \\\log(\phi_i - 1) = z_i^\top\delta\\ | \\\beta_i = 1 - 1/\phi_i\\ (\\b = 0\\) | negative binomial, type 1 |
| `"GPD"` | \\\log\phi_i = z_i^\top\delta\\ | \\\beta = 0\\ | generalized Poisson |
| `"LKD"` | \\\log\phi_i = z_i^\top\delta\\ | \\\mathrm{logit}\\\beta = \eta\_\beta\\, constant | Lagrangian Katz |

The NB1 mass function is
`dnbinom(y, size = mu/(phi - 1), prob = 1/phi)`. The generalized Poisson
has \\\theta = \mu/\sqrt{\phi}\\ and \\\lambda = 1 - 1/\sqrt{\phi}\\ in
the notation of Consul and Famoye (2006, Chapter 9). The nesting is:
Poisson within every family; GPD within LKD as \\\eta\_\beta \to
-\infty\\; and NB1 with constant dispersion within LKD as the case
\\\phi = 1/(1 - \beta)\\. An NB1 model with covariates in `formula.phi`
is not nested in an LKD model, whose shape is constant.

A submodel needs no constant. Without one, as in
`formula.phi = ~ 0 + z`, its predictor is 0 where all its covariates are
0, which fixes \\\phi = 1\\ there for `"GPD"` and `"LKD"`, \\\phi = 2\\
for `"NB1"` and \\\pi = 1/2\\ for the inflation part. A single constant
column \\c\\ gives the model of `~ 1` with the coefficient divided by
\\c\\. With `regime = "full"` and no combination of the dispersion
columns that is positive in every row, the only admissible shape is
\\\beta = 0\\ and the LKD fit is that of the GPD.

With `formula.zi` the response follows the mixture (Lambert, 1992)
\$\$P(Y_i = y) = \pi_i I(y = 0) + (1 - \pi_i) P_i(y), \quad
\mathrm{logit}(\pi_i) = v_i^\top \alpha,\$\$ where \\P_i\\ is the
(possibly truncated) count distribution.

### Regime

- `"auto"`:

  An observation is evaluated with the truncated mass function when
  \\\phi_i \< \phi\_{\min}(\beta_i)\\ or `t.cap` is given, and on all
  non-negative integers otherwise.

- `"full"`:

  The non-truncated model: the parameters of `"GPD"` and `"LKD"` are
  restricted to \\\phi_i (1 - \beta) \ge 1\\, which excludes
  underdispersion, and `t.cap` is not used.

- `"truncated"`:

  Every observation of `"GPD"` and `"LKD"` is evaluated with the
  truncated form, which coincides with the non-truncated one when
  \\\phi_i \ge \phi\_{\min}\\ and `t.cap` is `NULL`. The likelihood and
  the fitted distributions are therefore those of `"auto"`.

For `"Poisson"` and `"NB1"` the support is truncated only when `t.cap`
is given and `regime` is not `"full"`. Unless `regime = "full"`, counts
larger than `t.cap` have probability zero, so that such data give an
error.

### Estimation

The log-likelihood is maximized by a trust-region Newton method with
analytic score and Hessian. Zero-inflated models start with a few EM
iterations and continue with Newton steps on the observed-data
log-likelihood. Starting values come from a Poisson GLM, moment values
of the dispersion and the fits of submodels.

Every model is also started from the fits of its submodels, and the best
point found is returned. Up to 1e-8, its log-likelihood is therefore not
below that of these submodels fitted with the same data and settings:

- the same family with constant dispersion, with constant inflation, or
  without inflation (when the constant is in the span of the
  covariates);

- the full regime, for `regime = "auto"` or `"truncated"` without
  `t.cap`;

- GPD within LKD, NB1 within LKD with constant dispersion, and Poisson
  within GPD and LKD;

- Poisson as a limit of NB1, when some combination of the columns of the
  dispersion design is positive in every row, as with a constant in
  their span.

The Poisson is not a member of the NB1 family, which has \\\phi_i \>
1\\. It is a limit of it if and only if such a combination exists, so
that the predictor can go to \\-\infty\\ in every row. The search for it
is numerical: a combination counts as positive when its value in every
row is above the rounding error of the sum, 1e-13 of the total size of
its terms. When no NB1 law found has a larger log-likelihood than this
limit, the convergence code is 7, or 1 or 3 when it is that of the
Poisson fit, and \\\phi_i\\ is 1 in every row up to rounding: `logLik`,
the fitted means and the standard errors of the other submodels are
those of the Poisson fit, and the dispersion coefficients have no finite
estimate and no standard error. Those returned only give the direction
in which the predictor goes to \\-\infty\\. When no such combination
exists, the log-likelihood of the NB1 fit can be below that of the
Poisson fit.

In the truncated regime, support changes separate many local maxima in
small samples. For total counts up to 1000, the search continues from
the best point with starts one standard error away along the least
determined direction and, for LKD, further toward \\\beta = 1\\. For
larger totals it continues only from a maximum at a support change, for
at most twice the iterations already used. This does not imply that the
global maximum is found.

For counts up to 2 the log-likelihood of the truncated LKD can increase
all the way to \\\beta \to 1\\. With \\\varepsilon = \sqrt{1 - \beta}\\,
\\\mu = 2 u \varepsilon\\ and \\\phi = 4 \varepsilon^2 (1 + 2 k
\varepsilon)\\, the law tends to the one on \\\\0, 1, 2\\\\ with \\P(1)
/ P(0) = u\\ and \\P(2) / P(1) = \max(u + k, 0) / 2\\. The maximum of
this limit law is computed too. When it is above every maximum found at
a finite `eta.beta`, the fit has convergence code 7 with
`at.bound = TRUE`: `logLik` approaches a supremum that is not attained,
and `eta.beta`, the dispersion coefficients and the mean intercept have
no finite estimate and no standard error. The probabilities and fitted
means are those of the limit law. `logLik` is the log-likelihood at
`eta.beta = 30`, slightly below the supremum, and the coefficients
reproduce it only at full precision: rounded values of coefficients at a
bound do not define the same law.

With `t.cap` \\= c\\ the truncated LKD also has a limit as \\\beta \to
1\\ with \\\lambda_i = \mu_i \\(1 - \beta) / \phi_i\\^{1/2}\\ fixed:
\\P(y)\\ proportional to \\\Gamma(\lambda_i + y) / \\\Gamma(\lambda_i)
y!\\\\, \\y = 0, \dots, c\\. When `formula.phi` has no constant, the
maximum of this law is one of the starting points. It is a supremum that
is not attained: a fit that ends there has `eta.beta` near its bound 30
and a `logLik` slightly below it.

In a zero-inflated truncated fit a covariate can separate zeros from the
positive counts: all observations beyond the most extreme positive count
are zeros. The log-likelihood can then increase as the slope of this
covariate diverges, and its supremum is not attained. A fit that reaches
this limit is reported at the lower bound \\\log \mu = -300\\ of the
mean predictor, and some fits also reach the upper bound 30. The
convergence code is usually 7; an unfinished search has code 1 or 3,
with a warning. Its `logLik` depends on that bound and is not above the
supremum; `at.bound` is `TRUE` where it still rises across the bound.
The count distribution puts nearly all its probability on a single count
at most observations, and the coefficients and `mu` have no
interpretation as in a regular fit. The mean coefficients have no Wald
standard error; at a support change no parameter has one.

In each submodel whose design contains the constant, the search centers
the covariates whose mean is more than 10 standard deviations from zero,
such as a date or a time stamp, which are then fitted as accurately as
centered ones. In a zero-inflated GPD or LKD fit with `regime = "auto"`
or `"truncated"` and without `t.cap`, it centers every covariate of
`formula`. The coefficients, the Hessian and the covariance matrix are
returned for the covariates as given. A column that is then almost a
combination of the others, such as the interaction of a factor with a
date, is replaced in the search by its residual on them. Where the
log-likelihood has several local maxima, or the search does not finish,
the solution found can still change with the rounding of the covariates.

The predictors are restricted to \\\[-300, 30\]\\ for \\\log \mu\\ and
for the NB1 dispersion, \\\[-30, 30\]\\ for \\\log \phi\\ and
`eta.beta`, and \\\[-10^5, 10^5\]\\ for the inflation part. An NB1
predictor below about -37 gives \\\phi = 1\\ in double precision. When
the dispersion design has no constant, the largest log-likelihood can
need such values in some rows and predictors below -300 in others: the
search then goes on below -300 if the fit is at this bound or not above
the Poisson limit, or if a submodel has its maximum there.

With `regime = "auto"` an observation has the truncated distribution
exactly when \\\phi \< \phi\_{\min}(\beta)\\, and a count \\m \ge 2\\ is
in its support when \\m \le \mu\\ or \\\phi \> (1 - \beta)\[(m -
\mu)/\\\beta + (1 - \beta) m\\\]^2\\. Both comparisons are exact for the
values of the parameters in double precision. The log-likelihood is
continuous where a count enters the support, with a kink for \\\beta \>
0\\ and, at \\\beta = 0\\, for \\m = 2\\.

### Limitations

The search does not guarantee the global maximum. A higher local maximum
can be missed mostly in small samples with zero inflation and covariates
in `formula.zi`, where many solutions separate a group of zeros from the
positive counts, in the truncated regime, with `t.cap`, and in LKD and
NB1 models whose mean or dispersion submodel has no constant. In such
data the solution can also change with the order of the rows or with a
shift of a covariate. The argument `nstart` of
[`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)
adds starting values: a fit with, for example, `nstart = 50` that has
the same log-likelihood is a useful check.

In the truncated regime the log-likelihood has kinks where counts enter
the support, as described above. The standard errors come from the
smooth piece that holds the maximum. When many observations are
truncated, the log-likelihood of an LKD fit can fall much faster over a
distance of one standard error than this curvature says, mostly for
`eta.beta`, and the Wald interval can then be much too wide on that
side. The profile likelihood intervals of
[`confint(fit, type = "profile")`](https://evandeilton.github.io/lagrangereg/reference/confint.lagrangereg.md)
follow the log-likelihood across the kinks and are preferable for such
fits.

The time of an LKD fit grows with the size of the counts, and is longer
when the dispersion submodel has no constant. With counts of about 1e6
or more the log-likelihood can have very many closely spaced kinks. Most
of these fits take seconds, but some take minutes or end without
convergence (code 3). A fit ends with code 5 where the smooth piece at
the maximum has no maximum of its own, and its standard errors are `NA`.

### Data

The response must hold non-negative integers, up to a relative rounding
error of 1e-7; other values are an error, where
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) gives a warning for
non-integer counts.

All submodels share one model frame, so that `subset` and `na.action`
select the same rows for all of them: a missing value in any variable of
any formula removes the row. With `na.action = na.exclude`,
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
[`residuals()`](https://rdrr.io/r/stats/residuals.html) and
[`predict()`](https://rdrr.io/r/stats/predict.html) return `NA` for the
removed rows. Unused factor levels are dropped. As in
[`stats::glm()`](https://rdrr.io/r/stats/glm.html), data-dependent bases
such as [`stats::poly()`](https://rdrr.io/r/stats/poly.html) and
[`splines::ns()`](https://rdrr.io/r/splines/ns.html) are computed before
`subset` is applied.

Each design matrix must be finite and of full column rank in the rows
used. A column that is a linear combination of others gives an error
with its name, where [`stats::glm()`](https://rdrr.io/r/stats/glm.html)
reports an `NA` coefficient.

## References

Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability
Distributions*. Birkhauser, Boston.
[doi:10.1007/0-8176-4477-6](https://doi.org/10.1007/0-8176-4477-6)

Lambert, D. (1992). Zero-inflated Poisson regression, with an
application to defects in manufacturing. *Technometrics*, 34(1), 1-14.
[doi:10.2307/1269547](https://doi.org/10.2307/1269547)

Deb, P. and Trivedi, P. K. (1997). Demand for medical care by the
elderly: a finite mixture approach. *Journal of Applied Econometrics*,
12(3), 313-336.
[doi:10.1002/(SICI)1099-1255(199705)12:3\<313::AID-JAE440\>3.0.CO;2-G](https://doi.org/10.1002/%28SICI%291099-1255%28199705%2912%3A3%3C313%3A%3AAID-JAE440%3E3.0.CO%3B2-G)

Cameron, A. C. and Trivedi, P. K. (1986). Econometric models based on
count data: comparisons and applications of some estimators and tests.
*Journal of Applied Econometrics*, 1(1), 29-53.
[doi:10.1002/jae.3950010104](https://doi.org/10.1002/jae.3950010104)

## See also

[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
for bounded counts;
[lagrangereg-methods](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md);
[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md);
[dlkd()](https://rdrr.io/pkg/lagrangedist/man/lkd.html) and
[dzilkd()](https://rdrr.io/pkg/lagrangedist/man/zilkd.html) of the
package lagrangedist.

## Examples

``` r
# Simulated overdispersed counts with a dispersion covariate
set.seed(1)
d <- data.frame(x = rnorm(500), z = rbinom(500, 1, 0.5))
d$y <- lagrangedist::rlkd(500, mu = exp(1 + 0.4 * d$x),
                          phi = exp(1.2 + 0.6 * d$z), beta = 0.6)
gpd <- lkdreg(y ~ x, ~ z, data = d, family = "GPD")
lkd <- lkdreg(y ~ x, ~ z, data = d)
summary(lkd)
#> Call:
#> lkdreg(formula = y ~ x, formula.phi = ~z, data = d)
#> 
#> Family: LKD  
#> 
#> Coefficients:
#>                 Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)      1.07643    0.05726  18.798  < 2e-16 ***
#> x                0.33565    0.04405   7.619 2.56e-14 ***
#> phi:(Intercept)  1.33502    0.13559   9.846  < 2e-16 ***
#> phi:z            0.54118    0.16871   3.208  0.00134 ** 
#> shape:eta.beta   0.68056    0.90031   0.756  0.44970    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: -1114.1542 on 5 df (N = 500) | AIC: 2238.31 | BIC: 2259.38
#> Convergence: 0 (0 iterations) | Hessian cond: 5.72e+02
#> Message: interior maximum: positive definite information and negligible predicted gain 
c(GPD = gpd$convergence, LKD = lkd$convergence)
#> GPD LKD 
#>   0   0 
lrtest(gpd, lkd)
#> Likelihood Ratio Test (GPD vs. LKD)
#>   LRT = 0.8206, df = 1, p-value = NA
#>   Null distribution: not available 
#>   Note: beta = 0 is a fold of the LKD, where the score of beta is zero 
new <- data.frame(x = c(-1, 0, 1), z = 0)
predict(lkd, newdata = new, type = "mean")
#> [1] 2.097560 2.934171 4.104464
head(residuals(lkd, type = "quantile", seed = 1))
#> [1]  1.1558856 -1.1935981  0.3241935 -0.2176552  0.1459790  0.0626903

# Underdispersed counts: truncated model, mu is not the mean
y <- rbinom(200, 1, 0.4)
fit <- lkdreg(y ~ 1, family = "GPD", regime = "truncated")
c(mu = fit$mu[1], phi = fit$phi[1], logLik = fit$logLik,
  code = fit$convergence)
#>           mu          phi       logLik         code 
#>    0.4348965    0.5477387 -137.8183391    6.0000000 
c(model.mean = fitted(fit)[1], sample.mean = mean(y))
#>  model.mean sample.mean 
#>       0.455       0.455 

# \donttest{
# Physician office visits of persons aged 66 and over in the US National
# Medical Expenditure Survey of 1987-1988 (Deb and Trivedi, 1997)
if (requireNamespace("AER", quietly = TRUE)) {
  data("NMES1988", package = "AER")
  f <- visits ~ health + chronic + insurance
  gp <- lkdreg(f, data = NMES1988, family = "GPD")
  zigp <- lkdreg(f, formula.zi = ~ chronic + insurance, data = NMES1988,
                 family = "GPD")
  zilkd <- lkdreg(f, formula.zi = ~ chronic + insurance, data = NMES1988)
  print(summary(zigp))
  print(c(GPD = gp$logLik, ZIGPD = zigp$logLik, ZILKD = zilkd$logLik))
  # Code 7 for ZILKD means that eta.beta runs to -Inf (beta = 0): the fit is
  # the limit given by ZIGPD, and eta.beta has no standard error
  print(c(GPD = gp$convergence, ZIGPD = zigp$convergence,
          ZILKD = zilkd$convergence))
  print(zilkd$message)
  print(lrtest(gp, zigp))
  new <- data.frame(health = factor("poor", levels(NMES1988$health)),
                    chronic = 0:3,
                    insurance = factor("yes", levels(NMES1988$insurance)))
  print(predict(zigp, newdata = new, type = "zero"))
  print(predict(zigp, newdata = new, type = "response"))
}
#> Call:
#> lkdreg(formula = f, formula.zi = ~chronic + insurance, data = NMES1988, 
#>     family = "GPD")
#> 
#> Family: GPD (Zero-Inflated) 
#> 
#> Coefficients:
#>                 Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)      1.42613    0.04425  32.230  < 2e-16 ***
#> healthpoor       0.21323    0.04052   5.263 1.42e-07 ***
#> healthexcellent -0.26223    0.05857  -4.477 7.56e-06 ***
#> chronic          0.14958    0.01315  11.371  < 2e-16 ***
#> insuranceyes     0.15462    0.04046   3.822 0.000133 ***
#> phi:(Intercept)  1.75183    0.03550  49.347  < 2e-16 ***
#> zi:(Intercept)  -0.95084    0.20230  -4.700 2.60e-06 ***
#> zi:chronic      -0.55916    0.14748  -3.791 0.000150 ***
#> zi:insuranceyes -1.35783    0.20774  -6.536 6.30e-11 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Log-likelihood: -12158.9215 on 9 df (N = 4406) | AIC: 24335.84 | BIC: 24393.36
#> Convergence: 0 (0 iterations) | Hessian cond: 2.45e+03
#> Message: interior maximum: positive definite information and negligible predicted gain 
#>       GPD     ZIGPD     ZILKD 
#> -12205.81 -12158.92 -12158.92 
#>   GPD ZIGPD ZILKD 
#>     0     0     7 
#> [1] "linear predictor held at its numerical bound: the value is the log-likelihood there, at or slightly below the supremum"
#> Likelihood Ratio Test (GPD vs. GPD)
#>   LRT = 93.7693, df = 3, p-value = NA
#>   Null distribution: not available 
#>   Note: pi = 0 is on the boundary and the coefficients of the covariates are not identified under the null model 
#> [1] 0.09040679 0.05376666 0.03146244 0.01823247
#> [1] 5.469643 6.607995 7.855026 9.246972

# Doctor visits in two weeks, Australian Health Survey 1977-1978
# (Cameron and Trivedi, 1986)
if (requireNamespace("AER", quietly = TRUE)) {
  data("DoctorVisits", package = "AER")
  f <- visits ~ gender + age + illness + reduced
  pois <- lkdreg(f, data = DoctorVisits, family = "Poisson")
  gp <- lkdreg(f, data = DoctorVisits, family = "GPD")
  nb <- lkdreg(f, data = DoctorVisits, family = "NB1")
  zi <- lkdreg(f, formula.zi = ~ illness, data = DoctorVisits,
               family = "GPD")
  print(sapply(list(Poisson = pois, GPD = gp, NB1 = nb, ZIGPD = zi),
               function(m) c(logLik = m$logLik, AIC = m$AIC,
                             code = m$convergence)))
  print(lrtest(pois, gp))
  r <- residuals(zi, type = "quantile", seed = 1)
  print(summary(r))
}
#>          Poisson       GPD       NB1     ZIGPD
#> logLik -3370.752 -3239.616 -3243.237 -3204.138
#> AIC     6751.503  6491.231  6498.474  6424.275
#> code       0.000     0.000     0.000     0.000
#> Likelihood Ratio Test (Poisson vs. GPD)
#>   LRT = 262.2719, df = 1, p-value = 5.486e-59
#>   Null distribution: chi-square with 1 df 
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> -3.557296 -0.699087 -0.006836 -0.011373  0.696714  3.783087 
# }
```

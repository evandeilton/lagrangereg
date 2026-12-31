# Likelihood Ratio Test Between Two `lagrangereg` Fits

Compares a null model with a larger alternative model by twice the
difference of their log-likelihoods.

## Usage

``` r
lrtest(object, ...)

# S3 method for class 'lagrangereg'
lrtest(
  object,
  ...,
  reference = c("default", "bootstrap"),
  R = 999L,
  seed = NULL
)
```

## Arguments

- object:

  A fitted model of class `"lagrangereg"`.

- ...:

  The second fitted model, of class `"lagrangereg"`.

- reference:

  `"default"` for the distributions of the section Reference
  distribution, or `"bootstrap"` for the parametric bootstrap. This
  argument and the next two must be given by their full names.

- R:

  Number of bootstrap responses, a positive whole number (default
  `999L`). The p-value is at least `1/(R + 1)`. Used with
  `reference = "bootstrap"` only.

- seed:

  Seed of the bootstrap, used as in
  [`stats::simulate()`](https://rdrr.io/r/stats/simulate.html): `NULL`
  (default) continues the random number stream of the session; a value
  is passed to [`set.seed()`](https://rdrr.io/r/base/Random.html), and
  the state of the generator is restored at the end.

## Value

A list of class `"lrtest.lagrangereg"` with components `null.family`,
`alt.family`, `logLik.null`, `logLik.alt`, `statistic`, `df`, `p.value`
(`NA` when no reference distribution applies), `null.distribution` (the
reference distribution used) and `note` (the null value on the boundary,
the reason for `NA` or for an approximate p-value; empty in the other
cases). Its print method returns the object invisibly.

With `reference = "bootstrap"`, `p.value` is the bootstrap p-value,
`note` names the conditions of the asymptotic theory that are not met
(empty when all are), and there are two more components:

- p.mixture:

  the p-value of the mixture \\0.5\chi^2_0 + 0.5\chi^2_1\\, or `NA` when
  a condition is not met.

- bootstrap:

  a list with `R`; `statistic`, the `R` values \\\Lambda^\*\_b\\, `NA`
  for a failed refit and with values in \\\[-10^{-6}, 0)\\ set to 0;
  `failed`, the number of failed refits; `negative`, the number of
  values below -1e-6; and `seed`, the seed or the state of the generator
  before the first draw.

## Details

With log-likelihoods \\\ell_0\\ and \\\ell_1\\ and numbers of parameters
\\k_0 \< k_1\\, the statistic is \\\Lambda = \max\\0, 2(\ell_1 -
\ell_0)\\\\ on \\d = k_1 - k_0\\ degrees of freedom.

### Conditions

The two models can be given in any order; the one with fewer parameters
is the null model. An error is given when the responses differ, when the
numbers of parameters are equal, or when the models are not nested: by
family, by the column spaces of the submodels, or by link, `regime` and
`t.cap`. A warning is given when the larger model has a log-likelihood
more than 1e-6 below that of the smaller one, or when a fit did not
converge: then at least one fit is not at its maximum.

### Reference distribution

Each difference between the two models is of one kind.

|  |  |
|----|----|
| difference | kind |
| covariates added to a submodel that both models have | regular |
| Poisson, GPD (`regime` `"auto"` or `"truncated"`) | regular |
| Poisson, GPD (`regime = "full"`), constant dispersion | boundary, \\\phi = 1\\ |
| Poisson, NB1, constant dispersion | boundary, \\\phi = 1\\ |
| NB1, LKD (`regime` `"auto"` or `"truncated"`) | regular |
| NB1, LKD (`regime = "full"`) | unknown, wall of the domain |
| Poisson or GPD, LKD | unknown, \\\beta = 0\\ is a fold where the score of \\\beta\\ is zero |
| zero inflation, constant | boundary, \\\pi = 0\\ |
| zero inflation with covariates | unknown |
| Binomial, BetaBinomial | boundary, \\r = 0\\ |
| Binomial, QBD2; BetaBinomial, QPD2 | regular; with `link.s = "log"`, boundary for constant \\s\\ |
| Binomial or QBD2, QPD2 | regular; unknown when the information of \\(s, r)\\ is singular at \\r = 0\\; boundary with `link.r = "log"` |

The information of \\(s, r)\\ is singular at \\r = 0\\ when the
coefficients of \\s\\ can change every \\s_i\\ by the same amount: with
`link.s = "identity"` and a constant in `formula.s`, and with the other
links when the factor that multiplies the predictor is constant. With
`link.s = "softmin"` or `"poly"` this factor is \\m\_\tau(p_i)/n_i\\ for
a constant \\s\\ predictor. With `link.s = "log"` it is \\s_i\\, which
varies little when the covariates of `formula.s` have small effects;
without them, or with a single factor, the information is singular.
Where the factor varies little between the rows the information is
nearly singular. The p-value is then approximate: the test can reject
less often than its level, and with `link.s = "log"` more often, mostly
if `link.r = "log"` too. `note` says so whenever a p-value is given for
a test of \\r = 0\\ with these three links. Where the table gives a
boundary at \\\phi = 1\\ or \\s = 0\\, a dispersion submodel with
covariates is unknown.

The p-value is

- \\P(\chi^2_d \> \Lambda)\\ when every difference is regular;

- \\P(\chi^2_1 \> \Lambda)/2\\, and 1 for \\\Lambda = 0\\ (below 1e-6),
  when the only difference is one boundary parameter: the mixture
  \\0.5\chi^2_0 + 0.5\chi^2_1\\ of Self and Liang (1987, Case 5);

- `NA` in all other cases, with the reason in `note`: an unknown
  difference, a boundary parameter tested together with other
  parameters, or a null fit with `convergence` code 4 to 7, which is not
  an interior maximum.

### Parametric bootstrap

With `reference = "bootstrap"` the p-value comes from responses drawn
from the fitted null model. It is available for the pairs of
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
fits whose difference is unknown or a boundary, and is meant for the
test of \\\beta = 0\\, GPD against LKD. Each of the `R` responses
\\y^\*\_b\\ is drawn from the law of the null fit, with its designs,
offset and zero inflation, and both models are fitted to it with the
settings of the original fits, which gives \\\Lambda^\*\_b\\. The
p-value is \$\$p = \frac{1 + \\\\b : \Lambda^\*\_b \ge \Lambda\\}{R +
1},\$\$ where the comparison has a tolerance of 1e-6, so that \\\Lambda
= 0\\ gives \\p = 1\\. A replicate has an unknown statistic when a refit
gives an error or ends with `convergence` code 1 or 3, or when the
larger model has \\\Lambda^\*\_b \< -10^{-6}\\. It then counts as
\\\Lambda^\*\_b \ge \Lambda\\, which can only make the p-value larger.
The numbers of these replicates are returned and printed, with a warning
when they are more than 5% of `R`.

The responses are drawn under the null hypothesis because drawing them
from the larger fit is not valid: for GPD against LKD under the
conditions of the next paragraph, the probability of rejection then
tends to 0 at every level below 1/2.

The asymptotic theory covers GPD against LKD for independent and
identically distributed counts (constant submodels and offset, no zero
inflation) with \\\phi \> 1\\ and both models fitted with
`regime = "full"`, that is, over \\\phi \ge \phi\_{\min}(\beta)\\. The
shape enters the law through \\\xi = \beta^2/(1 - \beta)\\, and \\\xi =
0\\ is on the boundary of a regular model in \\(\mu, \phi, \xi)\\. The
statistic then tends to \\0.5\chi^2_0 + 0.5\chi^2_1\\ (Self and Liang,
1987, Case 5), and the bootstrap test has the nominal level, below 1/2,
as the sample size and `R` grow. The p-value of this mixture is returned
as `p.mixture`. The mixture can be a poor approximation in samples of
ordinary size when \\\phi\\ is not large, and the test based on it is
then conservative.

In all other cases the result is a parametric bootstrap whose validity
is not proved, and `note` says which conditions are not met. This
includes models with covariates, offsets or zero inflation, the regimes
`"auto"` and `"truncated"`, \\\phi \le 1\\ and hypotheses at a support
change. The conditions on \\\phi\\ are checked at the estimate. In
samples of moderate size the test can be conservative, mostly at levels
of 1% or less and for \\\phi\\ above but near 1.

The time is that of `R` fits of each model, in one thread; the regimes
`"auto"` and `"truncated"` take longer than `"full"`.

## References

Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
likelihood estimators and likelihood ratio tests under nonstandard
conditions. *Journal of the American Statistical Association*, 82(398),
605-610.
[doi:10.1080/01621459.1987.10478472](https://doi.org/10.1080/01621459.1987.10478472)

Paul, S. R. (1982). Analysis of proportions of affected foetuses in
teratological experiments. *Biometrics*, 38(2), 361-370.
[doi:10.2307/2530450](https://doi.org/10.2307/2530450)

## Examples

``` r
set.seed(1)
y <- rnbinom(200, mu = 3, size = 2)
pois <- lkdreg(y ~ 1, family = "Poisson")
gpd <- lkdreg(y ~ 1, family = "GPD")
c(Poisson = pois$convergence, GPD = gpd$convergence)
#> Poisson     GPD 
#>       0       0 
lrtest(pois, gpd)
#> Likelihood Ratio Test (Poisson vs. GPD)
#>   LRT = 66.8203, df = 1, p-value = 2.974e-16
#>   Null distribution: chi-square with 1 df 
lrtest(pois, lkdreg(y ~ 1, family = "NB1"))
#> Likelihood Ratio Test (Poisson vs. NB1)
#>   LRT = 66.3857, df = 1, p-value = 1.854e-16
#>   Null distribution: Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) 
#>   Note: phi = 1 is on the boundary of the parameter space 

# Rabbit fetus data (Paul, 1982): binomial against beta-binomial
if (requireNamespace("aod", quietly = TRUE)) {
  data("rabbits", package = "aod")
  f <- cbind(y, n - y) ~ group
  m0 <- qpdreg(f, data = rabbits, family = "Binomial")
  m1 <- qpdreg(f, data = rabbits, family = "BetaBinomial")
  print(c(m0$convergence, m1$convergence))
  test <- lrtest(m0, m1)
  print(test)
  print(test$p.value)
}
#> [1] 0 0
#> Likelihood Ratio Test (Binomial vs. BetaBinomial)
#>   LRT = 35.0032, df = 1, p-value = 1.646e-09
#>   Null distribution: Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) 
#>   Note: r = 0 is on the boundary of the parameter space 
#> [1] 1.645829e-09

# Test of beta = 0 by the bootstrap, with both fits over phi >= phi_min(beta).
# R = 999 is preferable to the small value used here.
set.seed(4)
y <- lagrangedist::rlkd(300, mu = 3, phi = 4, beta = 0.7)
gpd <- lkdreg(y ~ 1, family = "GPD", regime = "full")
lkd <- lkdreg(y ~ 1, family = "LKD", regime = "full")
# \donttest{
lrtest(gpd, lkd, reference = "bootstrap", R = 199, seed = 1)
#> Likelihood Ratio Test (GPD vs. LKD)
#>   LRT = 3.2253, df = 1, p-value = 0.05
#>   Null distribution: parametric bootstrap, 199 responses drawn from the null fit 
#>   Failed refits: 0; larger model below the smaller one: 0 (of 199)
#>   Asymptotic p-value, mixture 0.5*chi2(0) + 0.5*chi2(1): 0.03626
# }
```

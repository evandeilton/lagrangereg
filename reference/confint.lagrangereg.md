# Confidence Intervals for `lagrangereg` Fits

Wald or profile likelihood intervals for the coefficients of
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
and
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
fits.

## Usage

``` r
# S3 method for class 'lagrangereg'
confint(object, parm, level = 0.95, type = c("wald", "profile"), ...)
```

## Arguments

- object:

  A fitted model of class `"lagrangereg"`.

- parm:

  Coefficients, as names, positions in `coef(object)` or a logical
  vector; all of them by default.

- level:

  Confidence level, a number between 0 and 1.

- type:

  `"wald"` (default) or `"profile"`.

- ...:

  Not used. A name close to one of the arguments is an error.

## Value

A matrix with one row per coefficient and the lower and upper limits in
its two columns, named with their probabilities as in
[`stats::confint()`](https://rdrr.io/r/stats/confint.html).

## Details

### Wald intervals

`type = "wald"` gives the result of
[`stats::confint.default()`](https://rdrr.io/r/stats/confint.html): the
estimate plus and minus a normal quantile times the standard error from
[`vcov()`](https://rdrr.io/r/stats/vcov.html), which is of the type
chosen in the fit. A coefficient without a standard error has `NA`
limits.

### Profile likelihood intervals

The profile log-likelihood \\\ell_p(\theta)\\ of a coefficient is the
maximum of the log-likelihood over all the other coefficients of all
submodels, with this one fixed at \\\theta\\. With \\\hat\ell\\ the
log-likelihood of the fit, `type = "profile"` gives the limits of the
connected set of values around the estimate where \$\$2\\\hat\ell -
\ell_p(\theta)\\ \le \chi^2\_{1, level},\$\$ the values that a
likelihood ratio test with one degree of freedom does not reject. The
maximization has the regime, cap, links, offset and rows of the fit, and
always uses the log-likelihood of the model, whatever `vcov.type` is.

In the truncated regime of
[`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
the log-likelihood has kinks where counts enter the support. The profile
follows the log-likelihood across them, while the standard error uses
only the curvature of the smooth piece that holds the maximum. The two
types of interval can then differ much, mostly for `eta.beta`, and the
profile interval is preferable. A deviance with kinks need not be
monotone on each side of the estimate: from the estimate outward, it is
evaluated at steps of about a quarter of the distance to the limit, and
the first crossing found is located without derivatives. A region
outside the set that lies between two consecutive steps is not detected.

As in the fit, the maximization over the other coefficients can end at a
local maximum. A value of \\\ell_p\\ below the true one can only make
the interval too short. At each limit it is therefore computed from
several more starting values and from the points found for the other
coefficients, and the search goes on outward when a higher value is
found. A limit of any coefficient, the intercepts included, can still be
too close to the estimate where the profile has several local maxima:
with skewed covariates in `formula.phi`, `formula.s` or `formula.zi`,
for any number of observations, and in small samples.

### Limits that are not finite or not available

A limit is `-Inf` or `Inf` when the deviance is still below the cutoff
and has stopped growing at the end of the search, over a change of the
coefficient that moves the linear predictor of a typical observation by
at least one unit: for separated data, at the limits \\\beta = 0\\ of
the LKD and \\\phi = 1\\ of the NB1, or for a variance component that
can be zero on a log scale. It is the end of the parameter space when
the deviance is still below the cutoff there, as for \\\log\phi = 0\\ in
a GPD fit with `regime = "full"`.

The parameters \\(s, r)\\ and \\(s + r, -r)\\ of the QPD-II give the
same distribution. Where
[`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
uses this symmetry to report \\r \ge 0\\, the profiles are restricted to
\\r \ge 0\\ too, and 0 is the lower limit of \\r\\ when it is not
rejected.

A limit is `NA`, with a warning, when it depends on the numerical bounds
of the linear predictors or cannot be computed, as with a covariate
whose largest values are hundreds of times the typical ones. This is
frequent for fits with convergence code 7 whose coefficients of
`formula.phi` or `formula.s` diverge, also for the other coefficients. A
warning is also given when the fit has convergence code 1 or 3, and when
a log-likelihood above that of the fit is found: the intervals are then
those around the higher maximum, which may not contain the estimate, and
the model should be fitted again.

The chi-square reference distribution is that of a regular model. It
does not hold exactly at the edge of the parameter space, at \\\beta =
0\\, at \\r = 0\\, or for estimates at a support change.

Every limit takes some tens of constrained maximizations. The time grows
with the number of coefficients and the size of the counts, and is
longest for truncated LKD and for QPD-II fits, which take minutes when
coefficients of `formula.s` diverge. The limits of all coefficients are
computed together, so that `parm` selects rows of the result and changes
neither the limits nor the time.

## References

Venzon, D. J. and Moolgavkar, S. H. (1988). A method for computing
profile-likelihood-based confidence intervals. *Applied Statistics*,
37(1), 87-94. [doi:10.2307/2347496](https://doi.org/10.2307/2347496)

## See also

[`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md),
[lagrangereg-methods](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)

## Examples

``` r
# Underdispersed counts, with a truncated distribution in every row
set.seed(3)
d <- data.frame(x = rnorm(100))
d$y <- lagrangedist::rlkd(100, mu = exp(0.8 + 0.3 * d$x), phi = 0.5, beta = 0,
                          truncate = TRUE)
fit <- lkdreg(y ~ x, data = d, family = "GPD")
confint(fit)
#>                      2.5 %     97.5 %
#> (Intercept)      0.7067427  0.8889707
#> x                0.1534170  0.3586573
#> phi:(Intercept) -1.0109397 -0.5015026
confint(fit, type = "profile")
#>                      2.5 %     97.5 %
#> (Intercept)      0.7021564  0.8859992
#> x                0.1526320  0.3608101
#> phi:(Intercept) -0.9972009 -0.4855663

# No inflation in the data: the lower limit of its logit is -Inf
zi <- lkdreg(y ~ x, formula.zi = ~ 1, data = d, family = "Poisson")
confint(zi, "zi:(Intercept)", type = "profile")
#>                2.5 %    97.5 %
#> zi:(Intercept)  -Inf -3.617335
```

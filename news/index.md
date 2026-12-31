# Changelog

## lagrangereg (development version)

- The package has a website,
  <https://evandeilton.github.io/lagrangereg/>.
- The vignettes are complete analyses of published data, compared with
  [`glm()`](https://rdrr.io/r/stats/glm.html),
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) and
  [`aod::betabin()`](https://rdrr.io/pkg/aod/man/betabin.html):
  [`vignette("lagrangereg")`](https://evandeilton.github.io/lagrangereg/articles/lagrangereg.md)
  on recreation trips, and the new
  [`vignette("counts")`](https://evandeilton.github.io/lagrangereg/articles/counts.md)
  on doctor visits and credit reports and
  [`vignette("proportions")`](https://evandeilton.github.io/lagrangereg/articles/proportions.md)
  on litters and other clusters.

## lagrangereg 0.1.3

- ‘lagrangedist’ 0.1.3 or newer is required.

## lagrangereg 0.1.2

- [`predict()`](https://rdrr.io/r/stats/predict.html) needs in `newdata`
  only the variables of the submodels that `type` uses, and `na.action`
  considers only those. The mean of an NB1 fit without `t.cap` is no
  longer `NA` for a very large dispersion.
- [`print()`](https://rdrr.io/r/base/print.html) shows `r` for QPD2 and
  beta-binomial fits.
- [`wormplot()`](https://evandeilton.github.io/lagrangereg/reference/wormplot.md)
  and [`residuals()`](https://rdrr.io/r/stats/residuals.html) with a
  `seed` restore the state of the random number generator.
- Pearson residuals of QBD2 and QPD2 fits use a finite recursion for the
  variance and are fast for any number of trials.
- [`confint()`](https://rdrr.io/r/stats/confint.html) has
  `type = "profile"` for profile likelihood intervals, which follow the
  kinks of the log-likelihood in the truncated regime. Wald intervals
  remain the default.
- [`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
  states that the test of `r = 0` is approximate for `link.s = "log"`
  with covariates in `formula.s`.
- QPD2 fits take about half the time, and most LKD fits to counts of 1e6
  or more take seconds.
- Zero-inflated fits with two or more covariates in `formula.zi`, NB1
  fits with covariates in `formula.phi`, and LKD fits whose mean or
  dispersion has no constant use more starting values and can reach a
  higher maximum.
- [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)
  has the argument `nstart`: further starting values for a deeper
  search, from a fixed sequence that leaves `.Random.seed` as it is.
- [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  no longer stops with an error of
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html) for large counts and a
  mean without a constant.
- ‘lagrangedist’ 0.1.2 or newer is required.

## lagrangereg 0.1.1

- [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md):
  Lagrangian Katz, generalized Poisson, NB1 and Poisson regression, with
  submodels for the mean and the dispersion, zero inflation and a
  truncated form for underdispersion.
- The truncated form is used exactly when `phi < phi_min(beta)`, and a
  maximum at a support change is verified by its one-sided scores
  (convergence code 5). A log-likelihood that increases up to `beta = 1`
  gives code 7.
- Scores and Hessians of
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  keep their accuracy at large means and as `beta` approaches 0; they
  are computed by the closed forms of ‘lagrangedist’.
- `formula.phi` needs no constant: a single column that is not 1, as in
  `~ 0 + x`, has its own dispersion predictor in every family, and a
  constant column gives the model of `~ 1` with the coefficient in the
  units of that column. Without a constant the truncated LKD is also
  searched near `beta = 1`, where it is strongly overdispersed at
  `phi = 1`, and with `t.cap` from its limit law as `beta` tends to 1.
  The log-likelihood of the NB1 is not below that of the Poisson, its
  limit, when some combination of the dispersion columns is positive in
  every row, beyond rounding error; a fit that ends at this limit has
  code 7, `phi = 1` and the standard errors of the Poisson fit. With
  `regime = "full"` and no constant, the GPD and the LKD start inside
  their domain along a combination of the dispersion columns that is
  positive in every row.
- [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md):
  quasi-Polya type II, quasi-binomial type II, beta-binomial and
  binomial regression for bounded counts.
- [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  reports the QPD-II solution with `r >= 0` where the link of `s` can
  represent it, and `r = 0` exactly when the maximum is at the singular
  point.
- `qpdreg(family = "QPD2")` also searches on the faces of the admissible
  region, where the maximum lies for some samples without one of the
  counts 0 and `size`, and, for the links `"softmin"`, `"poly"` and
  `"log"` of `s` with `link.r = "identity"`, over the laws with `r < 0`.
  Maxima on a face are reported with `r > 0` for an identity link of `s`
  and with `r < 0` for these three links.
- Zero-inflated truncated fits of
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  are also started from laws that give probability one to the zeros
  beyond the most extreme positive count.
- The search of
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  and
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  centers covariates that are far from zero, such as a date or a time
  stamp, in every submodel that contains the constant, and fits them as
  accurately as centered ones. Estimates, standard errors and Hessian
  are those of the covariates as given.
- `formula.zi` with covariates is also started from an inflation
  probability that changes from zero to one at the most extreme
  covariate value with a positive count, where zeros share it. Values of
  a covariate that differ only by rounding count as one value in the
  starts of
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  and
  [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md).
- `qpdreg(link.s = "log")` accepts a `formula.s` without a constant, as
  in `~ 0 + x`.
- [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  with `link.s = "softmin"` or `"poly"`: toward the lower limit of `s`,
  where the slack `min(p, q) + size * s` is lost in the rounding of `s`,
  the log-likelihood, the score and the Hessian are computed from the
  slack itself, written as a sum of positive terms, so that rounding
  leaves no row out of the domain.
- `lkdreg(regime = "full")`: a point on the boundary
  `phi (1 - beta) = 1` is recognized up to the rounding error of the
  dispersion predictor. With a dispersion covariate far from its origin,
  such as a year or a date, solutions on this boundary are kept and have
  finite fitted means.
- The log-likelihood of the truncated LKD is not below that of the GPD,
  its submodel, where the GPD solution lies next to an edge of the
  support, when the dispersion has a constant or a combination of its
  columns is positive in every row. Solutions of submodels are evaluated
  with the covariates as given.
- [`lagrangereg()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.md):
  common entry point for both, with
  [`update()`](https://rdrr.io/r/stats/update.html) support.
- All submodels of a fit share one model frame: `subset` and
  `na.action`, including `na.exclude`, select the same rows for all of
  them.
- Standard S3 methods,
  [`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md),
  randomized quantile residuals,
  [`wormplot()`](https://evandeilton.github.io/lagrangereg/reference/wormplot.md),
  [`local.influence()`](https://evandeilton.github.io/lagrangereg/reference/local.influence.md)
  and
  [`scoring.rules()`](https://evandeilton.github.io/lagrangereg/reference/scoring.rules.md).
- `lrtest(reference = "bootstrap")` gives a p-value for the test of
  `beta = 0`, GPD against LKD, and for other nonregular pairs of
  [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  fits, by a parametric bootstrap that draws the responses from the null
  fit. Its asymptotic level is proved for constant submodels, `phi > 1`
  and `regime = "full"`; the result says which of these conditions a
  pair of fits does not meet.
- [`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
  notes that the p-value of `r = 0` in the QPD-II is approximate with
  `link.s = "softmin"` or `"poly"`, where the information can be nearly
  singular.
- [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`scoring.rules()`](https://evandeilton.github.io/lagrangereg/reference/scoring.rules.md)
  accept new data, with offsets, factor levels and number of trials
  handled as in the fit. The `na.action` of
  [`predict()`](https://rdrr.io/r/stats/predict.html) applies to rows of
  new data with a missing covariate, the `NaN` of a transformation or a
  missing number of trials: `na.omit` leaves them out, `na.fail` is an
  error, and `na.pass` and `na.exclude` keep them, with `NA` where the
  value depends on what is missing.
- The methods accept the standard arguments of the `lm` and `glm`
  methods, so that functions such as
  [`car::linearHypothesis()`](https://rdrr.io/pkg/car/man/linearHypothesis.html)
  work; a misspelled argument and an invalid control value are errors.
- The vignette `lagrangereg` fits, compares and checks models for
  unbounded and bounded counts.
- [`vcov()`](https://rdrr.io/r/stats/vcov.html) gives the observed,
  expected
  ([`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md))
  or sandwich covariance matrix.

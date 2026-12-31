# lagrangereg (development version)

* The package has a website, <https://evandeilton.github.io/lagrangereg/>.
* The vignettes are complete analyses of published data, compared with `glm()`,
  `MASS::glm.nb()` and `aod::betabin()`: `vignette("lagrangereg")` on recreation trips, and
  the new `vignette("counts")` on doctor visits and credit reports and
  `vignette("proportions")` on litters and other clusters.
* `lkdreg()` returns code 7 and an `NA` standard error for the diverging coefficient when
  `formula.zi` separates a group that has only zeros. Some of these fits, mostly generalized
  Poisson, had code 0 and a very large standard error.

# lagrangereg 0.1.3

* 'lagrangedist' 0.1.3 or newer is required.

# lagrangereg 0.1.2

* `predict()` needs in `newdata` only the variables of the submodels that `type` uses,
  and `na.action` considers only those. The mean of an NB1 fit without `t.cap` is no
  longer `NA` for a very large dispersion.
* `print()` shows `r` for QPD2 and beta-binomial fits.
* `wormplot()` and `residuals()` with a `seed` restore the state of the random number
  generator.
* Pearson residuals of QBD2 and QPD2 fits use a finite recursion for the variance and are
  fast for any number of trials.
* `confint()` has `type = "profile"` for profile likelihood intervals, which follow the
  kinks of the log-likelihood in the truncated regime. Wald intervals remain the default.
* `lrtest()` states that the test of `r = 0` is approximate for `link.s = "log"` with
  covariates in `formula.s`.
* QPD2 fits take about half the time, and most LKD fits to counts of 1e6 or more take
  seconds.
* Zero-inflated fits with two or more covariates in `formula.zi`, NB1 fits with covariates in
  `formula.phi`, and LKD fits whose mean or dispersion has no constant use more starting
  values and can reach a higher maximum.
* `lagrangereg.control()` has the argument `nstart`: further starting values for a deeper
  search, from a fixed sequence that leaves `.Random.seed` as it is.
* `lkdreg()` no longer stops with an error of `glm.fit()` for large counts and a mean without
  a constant.
* 'lagrangedist' 0.1.2 or newer is required.

# lagrangereg 0.1.1

* `lkdreg()`: Lagrangian Katz, generalized Poisson, NB1 and Poisson regression,
  with submodels for the mean and the dispersion, zero inflation and a
  truncated form for underdispersion.
* The truncated form is used exactly when `phi < phi_min(beta)`, and a maximum at
  a support change is verified by its one-sided scores (convergence code 5).
  A log-likelihood that increases up to `beta = 1` gives code 7.
* Scores and Hessians of `lkdreg()` keep their accuracy at large means and as `beta`
  approaches 0; they are computed by the closed forms of 'lagrangedist'.
* `formula.phi` needs no constant: a single column that is not 1, as in `~ 0 + x`, has its
  own dispersion predictor in every family, and a constant column gives the model of `~ 1`
  with the coefficient in the units of that column. Without a constant the truncated LKD
  is also searched near `beta = 1`, where it is strongly overdispersed at `phi = 1`, and
  with `t.cap` from its limit law as `beta` tends to 1. The log-likelihood of the NB1 is
  not below that of the Poisson, its limit, when some combination of the dispersion
  columns is positive in every row, beyond rounding error; a fit that ends at this
  limit has code 7, `phi = 1` and the standard errors of the Poisson fit.
  With `regime = "full"` and no constant, the GPD and the LKD start inside their domain
  along a combination of the dispersion columns that is positive in every row.
* `qpdreg()`: quasi-Polya type II, quasi-binomial type II, beta-binomial and
  binomial regression for bounded counts.
* `qpdreg()` reports the QPD-II solution with `r >= 0` where the link of `s` can
  represent it, and `r = 0` exactly when the maximum is at the singular point.
* `qpdreg(family = "QPD2")` also searches on the faces of the admissible region,
  where the maximum lies for some samples without one of the counts 0 and `size`,
  and, for the links `"softmin"`, `"poly"` and `"log"` of `s` with
  `link.r = "identity"`, over the laws with `r < 0`. Maxima on a face are reported
  with `r > 0` for an identity link of `s` and with `r < 0` for these three links.
* Zero-inflated truncated fits of `lkdreg()` are also started from laws that give
  probability one to the zeros beyond the most extreme positive count.
* The search of `lkdreg()` and `qpdreg()` centers covariates that are far from zero, such as a
  date or a time stamp, in every submodel that contains the constant, and fits them as
  accurately as centered ones. Estimates, standard errors and Hessian are those
  of the covariates as given.
* `formula.zi` with covariates is also started from an inflation probability that changes from zero to one at the
  most extreme covariate value with a positive count, where zeros share it. Values of a covariate that differ only
  by rounding count as one value in the starts of `lkdreg()` and `qpdreg()`.
* `qpdreg(link.s = "log")` accepts a `formula.s` without a constant, as in `~ 0 + x`.
* `qpdreg()` with `link.s = "softmin"` or `"poly"`: toward the lower limit of `s`, where the slack
  `min(p, q) + size * s` is lost in the rounding of `s`, the log-likelihood, the score and the Hessian are
  computed from the slack itself, written as a sum of positive terms, so that rounding leaves no row out of
  the domain.
* `lkdreg(regime = "full")`: a point on the boundary `phi (1 - beta) = 1` is recognized up to the rounding error of
  the dispersion predictor. With a dispersion covariate far from its origin, such as a year or a date, solutions on
  this boundary are kept and have finite fitted means.
* The log-likelihood of the truncated LKD is not below that of the GPD, its submodel, where the GPD solution lies next
  to an edge of the support, when the dispersion has a constant or a combination of its columns is positive in every
  row. Solutions of submodels are evaluated with the covariates as given.
* `lagrangereg()`: common entry point for both, with `update()` support.
* All submodels of a fit share one model frame: `subset` and `na.action`,
  including `na.exclude`, select the same rows for all of them.
* Standard S3 methods, `lrtest()`, randomized quantile residuals, `wormplot()`,
  `local.influence()` and `scoring.rules()`.
* `lrtest(reference = "bootstrap")` gives a p-value for the test of `beta = 0`, GPD
  against LKD, and for other nonregular pairs of `lkdreg()` fits, by a parametric
  bootstrap that draws the responses from the null fit. Its asymptotic level is
  proved for constant submodels, `phi > 1` and `regime = "full"`; the result says
  which of these conditions a pair of fits does not meet.
* `lrtest()` notes that the p-value of `r = 0` in the QPD-II is approximate with
  `link.s = "softmin"` or `"poly"`, where the information can be nearly singular.
* `predict()` and `scoring.rules()` accept new data, with offsets, factor levels
  and number of trials handled as in the fit. The `na.action` of `predict()` applies to
  rows of new data with a missing covariate, the `NaN` of a transformation or a missing
  number of trials: `na.omit` leaves them out, `na.fail` is an error, and `na.pass` and
  `na.exclude` keep them, with `NA` where the value depends on what is missing.
* The methods accept the standard arguments of the `lm` and `glm` methods, so that
  functions such as `car::linearHypothesis()` work; a misspelled argument and an
  invalid control value are errors.
* The vignette `lagrangereg` fits, compares and checks models for unbounded and bounded counts.
* `vcov()` gives the observed, expected (`qpdreg()`) or sandwich covariance
  matrix.

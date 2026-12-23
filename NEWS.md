# lagrangereg 0.1.0

* `lkdreg()`: Lagrangian Katz, generalized Poisson, NB1 and Poisson regression,
  with submodels for the mean and the dispersion, zero inflation and a
  truncated form for underdispersion.
* `qpdreg()`: quasi-Polya type II, quasi-binomial type II, beta-binomial and
  binomial regression for bounded counts.
* `lagrangereg()`: common entry point for both, with `update()` support.
* All submodels of a fit share one model frame: `subset` and `na.action`,
  including `na.exclude`, select the same rows for all of them.
* Standard S3 methods, `lrtest()`, randomized quantile residuals, `wormplot()`,
  `local.influence()` and `scoring.rules()`.
* `predict()` and `scoring.rules()` accept new data, with offsets, factor levels
  and number of trials handled as in the fit.
* `vcov()` gives the observed, expected (`qpdreg()`) or sandwich covariance
  matrix.

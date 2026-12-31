# Package index

## Package

Overview of the models and of the functions.

- [`lagrangereg-package`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-package.md)
  : lagrangereg: Regression Models for Counts Based on Lagrangian and
  Quasi-Probability Distributions

## Model fitting

Fit a regression model to unbounded or bounded counts and set the
optimizer.

- [`lkdreg()`](https://evandeilton.github.io/lagrangereg/reference/lkdreg.md)
  : Lagrangian Katz (LKD) Regression with Optional Zero Inflation

- [`qpdreg()`](https://evandeilton.github.io/lagrangereg/reference/qpdreg.md)
  : Quasi-Binomial II and Quasi-Polya II Regression for Bounded Counts

- [`lagrangereg()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.md)
  : Fit a Lagrangian or Quasi-Probability Regression Model

- [`lagrangereg.control()`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg.control.md)
  :

  Control Parameters of the `lagrangereg` Optimizers

## Summaries and prediction

Coefficients, standard errors, log-likelihood, fitted values,
predictions and residuals.

- [`print(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`summary(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`print(`*`<summary.lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`coef(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`vcov(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`logLik(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`nobs(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`fitted(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`predict(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  [`residuals(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/lagrangereg-methods.md)
  :

  Methods for `lagrangereg` Objects

## Inference

Confidence intervals and tests of nested models.

- [`confint(`*`<lagrangereg>`*`)`](https://evandeilton.github.io/lagrangereg/reference/confint.lagrangereg.md)
  :

  Confidence Intervals for `lagrangereg` Fits

- [`lrtest()`](https://evandeilton.github.io/lagrangereg/reference/lrtest.md)
  :

  Likelihood Ratio Test Between Two `lagrangereg` Fits

## Diagnostics and scoring

Residual plots, influential observations and the quality of the
predictive distribution.

- [`wormplot()`](https://evandeilton.github.io/lagrangereg/reference/wormplot.md)
  : Worm Plot of Randomized Quantile Residuals
- [`local.influence()`](https://evandeilton.github.io/lagrangereg/reference/local.influence.md)
  : Local Influence Diagnostics
- [`scoring.rules()`](https://evandeilton.github.io/lagrangereg/reference/scoring.rules.md)
  : Proper Scoring Rules for Fitted Models

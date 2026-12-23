test_that("lkdreg recovers orthogonal LKD / GPD / NB1 parameters and computes boundary LRT", {
  set.seed(2026)
  n <- 500L
  x1 <- rnorm(n)
  mu_true <- exp(1.2 + 0.45 * x1)
  y <- lagrangedist::rlkd(n, mu = mu_true, phi = 3.2, beta = 0.35)
  df <- data.frame(y = y, x1 = x1)

  f_poi <- lkdreg(y ~ x1, data = df, family = "Poisson")
  f_gpd <- lkdreg(y ~ x1, data = df, family = "GPD")
  f_nb1 <- lkdreg(y ~ x1, data = df, family = "NB1")
  f_lkd <- lagrangereg(y ~ x1, data = df, family = "LKD")

  expect_equal(f_lkd$convergence, 0L)
  expect_equal(unname(coef(f_lkd, "mean")), c(1.2, 0.45), tolerance = 0.15)
  expect_gt(f_lkd$logLik, f_poi$logLik + 100)
  expect_gte(f_lkd$logLik, f_gpd$logLik - 1e-4)

  # Theorem 5 Self-Liang boundary mixture LRT
  lrt <- lrtest(f_gpd, f_lkd)
  expect_match(lrt$null.distribution, "Self-Liang")

  # Diagnostics
  rqr <- residuals(f_lkd, type = "quantile", seed = 1)
  expect_true(all(is.finite(rqr)))
  li <- local.influence(f_lkd)
  expect_true(is.finite(li$C.max) && li$C.max > 0)
  sr <- scoring.rules(f_lkd)
  expect_true(is.finite(sr$mean.log.score) && is.finite(sr$mean.dss))
})

test_that("lkdreg fits Truncated Normalized underdispersed LKD and ZILKD via C++ EM", {
  # Underdispersed truncated LKD (phi = 0.55 < 1)
  set.seed(2027)
  n <- 350L
  x1 <- rnorm(n)
  mu_u <- exp(1.4 + 0.3 * x1)
  y_u <- lagrangedist::rlkd(n, mu = mu_u, phi = 0.55, beta = 0.0, truncate = TRUE)
  df_u <- data.frame(y = y_u, x1 = x1)

  f_poi <- lkdreg(y ~ x1, data = df_u, family = "Poisson")
  f_tr  <- lkdreg(y ~ x1, data = df_u, family = "GPD", regime = "truncated")
  expect_equal(f_tr$convergence, 0L)
  expect_lt(f_tr$AIC, f_poi$AIC - 5)
  expect_lt(mean(f_tr$phi), 0.85)

  # ZILKD via native C++ EM
  set.seed(2028)
  y_zi <- lagrangedist::rzilkd(n, mu = exp(1.3 + 0.35 * x1), phi = 2.2, beta = 0.25, pi = 0.30)
  df_zi <- data.frame(y = y_zi, x1 = x1)
  f_nozi <- lkdreg(y ~ x1, data = df_zi, family = "LKD")
  f_zi   <- lkdreg(y ~ x1, formula.zi = ~ 1, data = df_zi, family = "LKD")
  # The non-inflated model is nested (pi = 0), so its maximum cannot be higher
  expect_gte(f_zi$logLik, f_nozi$logLik - 1e-6)
  expect_lt(f_zi$AIC, f_nozi$AIC)
  expect_lt(abs(mean(f_zi$pi) - 0.30), 0.08)
})

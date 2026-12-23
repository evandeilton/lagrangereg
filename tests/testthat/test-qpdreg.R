test_that("qpdreg recovers underdispersed QBD-II parameters and beats Binomial/BetaBinomial", {
  set.seed(2026)
  m <- 400L
  x1 <- rnorm(m)
  sz <- rep(15L, m)
  p_true <- plogis(0.1 + 0.4 * x1)
  y <- lagrangedist::rqbd2(m, size = sz, prob = p_true, s = -0.012)
  df <- data.frame(y = y, fail = sz - y, x1 = x1)

  f_bin <- qpdreg(cbind(y, fail) ~ x1, data = df, family = "Binomial")
  f_bb  <- qpdreg(cbind(y, fail) ~ x1, data = df, family = "BetaBinomial")
  f_qbd <- qpdreg(cbind(y, fail) ~ x1, data = df, family = "QBD2", link.s = "softmin")

  expect_equal(f_qbd$convergence, 0L)
  expect_lt(f_qbd$AIC, f_bin$AIC - 5)
  expect_lt(f_qbd$AIC, f_bb$AIC - 5)
  expect_equal(unname(coef(f_qbd, "mean")), c(0.1, 0.4), tolerance = 0.12)

  # s = 0 is interior: chi-square with 1 df
  lrt <- lrtest(f_bin, f_qbd)
  expect_lt(lrt$p.value, 1e-4)

  # Diagnostics: Dunn-Smyth RQR, Cook local influence, Proper scoring rules
  rqr <- residuals(f_qbd, type = "quantile", seed = 1)
  expect_true(all(is.finite(rqr)))
  expect_lt(abs(mean(rqr)), 0.2)

  li <- local.influence(f_qbd)
  expect_true(is.finite(li$C.max) && li$C.max > 0)
  expect_equal(length(li$B.i), m)

  sr <- scoring.rules(f_qbd)
  expect_true(is.finite(sr$mean.log.score) && is.finite(sr$mean.rps))
})

test_that("qpdreg GAMLSS varying dispersion (formula.s) and QPD-II converge cleanly", {
  set.seed(2027)
  m <- 400L
  x1 <- rnorm(m)
  z1 <- rbinom(m, 1, 0.5)
  sz <- rep(20L, m)
  p_true <- plogis(-0.2 + 0.5 * x1)
  s_true <- ifelse(z1 == 1, 0.06, -0.008)
  y <- lagrangedist::rqbd2(m, size = sz, prob = p_true, s = s_true)
  df <- data.frame(y = y, fail = sz - y, x1 = x1, z1 = z1)

  f_gamlss <- lagrangereg(cbind(y, fail) ~ x1, formula.s = ~ z1, data = df,
                          family = "QBD2", link.s = "softmin")
  expect_equal(f_gamlss$convergence, 0L)
  expect_gt(coef(f_gamlss, "dispersion")["z1"], 0.5)

  f_qpd <- qpdreg(cbind(y, fail) ~ x1, data = df, family = "QPD2", link.s = "softmin", link.r = "log")
  expect_true(is.finite(f_qpd$logLik))
})

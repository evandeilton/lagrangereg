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

test_that("a log link of s needs no constant in formula.s", {
  set.seed(7)
  n <- 250L
  d <- data.frame(x = runif(n, 2, 4), v = rnorm(n), n = sample(8:14, n, replace = TRUE))
  d$y <- lagrangedist::rqbd2(n, d$n, rep(0.45, n), s = exp(-1.2 * d$x))
  loglik <- function(p) sum(suppressWarnings(
    lagrangedist::dqpd2(d$y, d$n, rep(plogis(p[1]), n), exp(p[2] * d$x), rep(0, n), log = TRUE)))
  f <- qpdreg(cbind(y, n - y) ~ 1, ~ 0 + x, data = d, link.s = "log")
  o <- optim(c(0, -1), function(p) -loglik(p), control = list(reltol = 1e-12))
  expect_identical(as.integer(f$convergence), 0L)
  expect_equal(f$logLik, loglik(f$par), tolerance = 1e-10)
  expect_equal(f$logLik, -o$value, tolerance = 1e-8)
  # More columns, and the larger family
  g <- qpdreg(cbind(y, n - y) ~ 1, ~ 0 + x + v, data = d, link.s = "log")
  expect_gte(g$logLik, f$logLik - 1e-8)
  h <- suppressWarnings(qpdreg(cbind(y, n - y) ~ 1, ~ 0 + x, data = d, link.s = "log", family = "QPD2"))
  expect_gte(h$logLik, f$logLik - 1e-8)
})

test_that("the QPD-II with a log link of s and no constant is searched over r < 0", {
  set.seed(6)
  n <- 100L
  d <- data.frame(z = rnorm(n, 1), n = sample(3:12, n, replace = TRUE))
  d$y <- lagrangedist::rqpd2(n, d$n, rep(plogis(-0.2), n), s = exp(-1.2 * pmax(d$z, 1)), r = rep(0.05, n))
  f <- suppressWarnings(qpdreg(cbind(y, n - y) ~ 1, ~ 0 + z, data = d, family = "QPD2", link.s = "log"))
  # A maximum with r > 0 has -217.7241
  loglik <- sum(lagrangedist::dqpd2(d$y, d$n, plogis(-0.1818), exp(-0.0136 * d$z), -1.09, log = TRUE))
  expect_gt(loglik, -209)
  expect_gte(f$logLik, loglik)
})

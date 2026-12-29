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

# Log-likelihood of one observation of the QBD-II for the links "softmin" (tau = 20) and "poly" (tau = 1). The slacks
# p + n s and q + n s are sums of positive terms, exact at every predictor e of s.
qbd2_scaled <- function(y, n, b, e, tau) {
  p <- plogis(b)
  q <- plogis(-b)
  low <- min(p, q)
  shrink <- -log1p(exp(-tau * abs(b))) / tau
  slack <- low * (-expm1(shrink) + exp(shrink) * exp(e))
  s <- low * exp(shrink) * expm1(e) / n
  a <- if (y == n) slack + (p - low) else p + y * s
  b <- if (y == 0) slack + (q - low) else q + (n - y) * s
  lchoose(n, y) + (if (y > 0) log(p) + (y - 1) * log(a) else 0) + (if (y < n) log(q) + (n - y - 1) * log(b) else 0) -
    (n - 1) * log(max(p, q) + slack)
}
scaled_row <- function(y, n, par, link.s, fisher = FALSE) {
  qpd2_fit_cpp(par, as.integer(y), as.integer(n), matrix(1), matrix(1), 0, 1L, 0L, link.s, 0L, 20, 0L, 1e-10, 1e-8,
               fisher, FALSE)
}

test_that("every predictor of s is inside the domain with the links softmin and poly", {
  for (ls in 0:1) for (e in c(-9.5, -12, -20, -30, -36, -37, -38, -40, -50, -300, -1000)) {
    for (p in c(0.02, 0.07, 0.11, 0.16, 0.3, 0.45, 0.5, 0.55, 0.72, 0.83, 0.9, 0.98)) for (n in c(1, 2, 3, 8)) {
      ll <- vapply(0:n, function(y) {
        f <- scaled_row(y, n, c(qlogis(p), e), ls)
        if (f$valid) f$ll else NA_real_
      }, 0.0)
      expect_true(all(is.finite(ll)))
      exact <- vapply(0:n, qbd2_scaled, 0.0, n = n, b = qlogis(p), e = e, tau = c(20, 1)[ls + 1])
      expect_equal(ll, exact, tolerance = 1e-12)
    }
  }
})

test_that("score, Hessian and expected information are exact where the slack is below the rounding error of s", {
  skip_if_not_installed("numDeriv")
  for (ls in 0:1) for (e in c(-36.5, -37.5, -40)) for (p in c(0.02, 0.15, 0.3, 0.9)) for (n in c(2, 5)) {
    par <- c(qlogis(p), e)
    info <- 0
    for (y in 0:n) {
      ll <- function(v) qbd2_scaled(y, n, v[1], v[2], c(20, 1)[ls + 1])
      f <- scaled_row(y, n, par, ls)
      expect_equal(as.vector(f$grad), numDeriv::grad(ll, par), tolerance = 1e-7)
      score <- function(v) as.vector(scaled_row(y, n, v, ls)$grad)
      expect_equal(f$hess, numDeriv::jacobian(score, par), tolerance = 1e-7)
      g <- qpd2_scores_cpp(par, y, as.integer(n), matrix(1), matrix(1), 0, 1L, 0L, ls, 0L, 20)
      expect_equal(as.vector(g), as.vector(f$grad), tolerance = 1e-12)
      info <- info + exp(f$ll) * tcrossprod(f$grad)
    }
    expect_equal(scaled_row(0, n, par, ls, TRUE)$fisher, info, tolerance = 1e-10)
  }
})

test_that("a fit with s at its lower limit does not depend on the last place of a covariate", {
  fit <- function(last) {
    d <- data.frame(x = c(1991, 1992, 2000, 1998, 1997, 2008, 2008, 1992, 2003, 2004, 1993, 1992) *
                      (1 + last * .Machine$double.eps),
                    z = c(4, 2, 5, 4, 1, 4, 0, 2, 3, 6, 7, 2) / 10, y = c(2, 0, 1, 2, 1, 0, 0, 0, 0, 1, 5, 3),
                    n = c(5, 9, 5, 10, 6, 8, 5, 2, 5, 7, 7, 10))
    suppressWarnings(qpdreg(cbind(y, n - y) ~ x, ~ z, data = d))
  }
  fits <- lapply(c(0, 1, -2), fit)
  for (f in fits) expect_equal(f$logLik, -14.14754982, tolerance = 1e-8)

  # The reported s is that of the likelihood
  f <- fits[[1]]
  k <- small_tail(f)
  expect_equal(sum(lagrangedist::dqpd2(k$y, f$size, k$prob, f$s, 0, log = TRUE)), f$logLik, tolerance = 1e-12)
  expect_identical(unname(predict(f, type = "dispersion")), unname(f$s))
  new <- expand.grid(x = 1991:2008, z = c(-50, -5, 0), n = c(2, 5, 7))
  expect_no_warning(sc <- scoring.rules(f, newdata = new, y.new = rep(0, nrow(new)), size = new$n))
  expect_true(is.finite(sc$mean.log.score))
})

test_that("the s of fitted values and predictions is inside the domain for every predictor", {
  g <- expand.grid(b = seq(-30, 30, 0.7), e = c(-37, -38, -50, -1000), n = c(2, 5, 8))
  pr <- mean_prob(g$b, "logit")
  k <- small_tail(list(linear.predictors = g$b, link = "logit", size = g$n, y = 0))
  for (ls in c("softmin", "poly")) {
    s <- dispersion_s(g$e, pr$p, pr$q, g$n, ls, 20)
    expect_true(all(is.finite(suppressWarnings(lagrangedist::dqpd2(1, g$n, k$prob, s, 0, log = TRUE)))))
    # Equal to the exact s up to rounding
    expect_equal(s, -softmin_scale(pr$p, pr$q, g$n, ls, 20), tolerance = 1e-10)
  }
})

test_that("a row with every event counts its exact log-likelihood when s goes to its lower limit", {
  d <- data.frame(z = rep(c(20, 1), c(1, 1200)), y = rep(2:1, c(1, 1200)), n = rep(c(2, 10), c(1, 1200)))
  f <- suppressWarnings(qpdreg(cbind(y, n - y) ~ 1, ~ 0 + z, data = d))
  expect_lt(20 * f$par[2], -36)
  exact <- qbd2_scaled(2, 2, f$par[1], 20 * f$par[2], 20) + 1200 * qbd2_scaled(1, 10, f$par[1], f$par[2], 20)
  expect_equal(f$logLik, unname(exact), tolerance = 1e-12)
})

test_that("the count on the side of min(p, q) has its exact log-probability, score and Hessian for every r of the QPD-II", {
  skip_if_not_installed("numDeriv")
  # The slack c = min(p, q) + n s and the products of its factors c + j r are sums of positive terms for r >= 0
  exact <- function(v, n, tau) {
    p <- plogis(-abs(v[1]))
    shrink <- -log1p(exp(-tau * abs(v[1]))) / tau
    slack <- p * (-expm1(shrink) + exp(shrink) * exp(v[2])) + seq_len(n - 1) * v[3]
    log(p) + sum(log(slack) - log(plogis(abs(v[1])) + slack))
  }
  for (ls in 0:1) for (e in c(-12, -20, -30, -35.9, -36.5, -60)) for (b in c(-1.5, 2)) for (n in c(2L, 6L)) {
    tau <- c(20, 1)[ls + 1]
    least <- exp(exact(c(b, e, 0), 2, tau) - log(plogis(-abs(b))))
    for (r in c(0, 0.3, 2, -0.5 * least / n)) {
      f <- function(v, order = "ll") {
        qpd2_fit_cpp(v, if (b < 0) n else 0L, n, matrix(1), matrix(1), 0, 3L, 0L, ls, 0L, tau, 0L, 1e-10, 1e-8, FALSE, FALSE)[[order]]
      }
      par <- c(b, e, r)
      expect_equal(f(par), exact(par, n, tau), tolerance = 1e-12)
      # Unit steps in the scale of each parameter
      d <- c(1, 1, max(abs(r), if (r == 0) least))
      along <- function(g) function(u) g(par + u * d)
      if (r != 0) {
        num <- numDeriv::grad(along(function(v) exact(v, n, tau)), c(0, 0, 0), method.args = list(eps = 1e-3))
        expect_equal(as.vector(f(par, "grad")) * d, num, tolerance = 1e-7)
        num <- numDeriv::jacobian(along(function(v) as.vector(f(v, "grad")) * d), c(0, 0, 0), method.args = list(eps = 1e-3))
        expect_equal(unname(f(par, "hess")) * outer(d, d), num, tolerance = 1e-7)
      }
    }
  }
})

test_that("the cut points of the starts of s do not depend on the last place of a covariate", {
  d <- data.frame(x = c(0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0), y = c(1, 4, 5, 5, 1, 4, 2, 4, 3, 6, 4, 6),
                  z = c(2008, 1993, 1992, 1992, 1990, 1997, 2006, 2000, 2005, 1990, 1992, 1992),
                  n = c(3, 8, 10, 6, 2, 7, 3, 5, 6, 7, 8, 10))
  ll <- vapply(list(0, c(-1, 2, 0, 1, -3, 3), c(2, -2, 1, 0, 3), c(-1, 1)), function(last) {
    d$z <- d$z * (1 + rep_len(last, 12) * .Machine$double.eps)
    suppressWarnings(qpdreg(cbind(y, n - y) ~ x, ~z, data = d, link = "cloglog", link.s = "log"))$logLik
  }, 0)
  expect_equal(ll, rep(ll[1], 4), tolerance = 1e-8)
})

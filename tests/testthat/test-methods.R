quiet <- function(expr) suppressWarnings(expr)

# Mean, variance and distribution function of each fitted count by enumeration with lagrangedist
enumerate_counts <- function(f, truncate, top = 300L) {
  beta <- rep_len(f$beta, f$nobs)
  t(vapply(seq_len(f$nobs), function(i) {
    p <- lagrangedist::dzilkd(0:top, f$mu[i], f$phi[i], beta[i], f$pi[i], truncate = truncate[i],
                              t.cap = if (truncate[i]) f$t.cap)
    m <- sum(0:top * p)
    cdf <- c(0, cumsum(p))
    c(mean = m, var = sum((0:top - m)^2 * p), low = cdf[f$y[i] + 1L], high = cdf[f$y[i] + 2L])
  }, numeric(4)))
}

# Fits with truncated, partly truncated, capped and zero-inflated distributions
count_fits <- function() {
  set.seed(11)
  n <- 120L
  d <- data.frame(x = rnorm(n), z = rep(0:1, length.out = n))
  mu <- 3 * exp(0.3 * d$x)
  sim <- function(...) lagrangedist::rzilkd(n, ..., truncate = TRUE)
  set.seed(2)
  low <- lagrangedist::rlkd(300, 0.3, 0.4, truncate = TRUE)
  set.seed(12)
  d$mixed <- sim(mu, ifelse(d$z == 1, 0.5, 2.5))
  d$capped <- sim(mu, 2, 0.5, t.cap = 7L)
  d$zi <- sim(4 * exp(0.3 * d$x), 0.6, 0, 0.3)
  d$over <- sim(mu, 2.5, 0.4)
  list(
    low = list(fit = quiet(lkdreg(low ~ 1, family = "GPD")), truncated = rep(TRUE, 300)),
    mixed = list(fit = quiet(lkdreg(mixed ~ x, ~ z, data = d, family = "GPD")), truncated = d$z == 1),
    capped = list(fit = quiet(lkdreg(capped ~ x, data = d, family = "NB1", t.cap = 7L)), truncated = rep(TRUE, n)),
    zi = list(fit = quiet(lkdreg(zi ~ x, formula.zi = ~ 1, data = d, family = "GPD")), truncated = rep(TRUE, n)),
    over = list(fit = quiet(lkdreg(over ~ x, data = d, regime = "full")), truncated = rep(FALSE, n))
  )
}
fits <- count_fits()

test_that("scores and quantile residuals use the fitted distribution of each observation", {
  for (k in names(fits)) {
    f <- fits[[k]]$fit
    expect_equal(sum(scoring.rules(f)$log.score), -f$logLik, tolerance = 1e-10, info = k)
    e <- enumerate_counts(f, fits[[k]]$truncated)
    set.seed(1)
    u <- runif(f$nobs, e[, "low"], e[, "high"])
    expect_equal(pnorm(residuals(f, seed = 1)), pmin(u, 1 - 1e-12), tolerance = 1e-10, info = k)
    expect_equal(sort(qnorm(pmin(u, 1 - 1e-12))) - qnorm(ppoints(f$nobs)),
                 wormplot(f, seed = 1, plot = FALSE)$deviation, tolerance = 1e-6, info = k)
  }
})

test_that("fitted values are means of the fitted distribution and mu is a prediction type", {
  for (k in names(fits)) {
    f <- fits[[k]]$fit
    e <- enumerate_counts(f, fits[[k]]$truncated)
    expect_equal(fitted(f), unname(e[, "mean"]), tolerance = 1e-12, info = k)
    expect_identical(fitted(f), f$fitted.values)
    expect_identical(predict(f), fitted(f))
    expect_equal(predict(f, type = "mean") * (1 - f$pi), fitted(f), tolerance = 1e-14)
    expect_identical(predict(f, type = "mu"), f$mu)
    expect_equal(f$truncated, fits[[k]]$truncated)
  }
  expect_gt(abs(fitted(fits$low$fit)[1] - fits$low$fit$mu[1]), 0.02)
})

test_that("Pearson residuals of counts use the variance of the fitted distribution", {
  for (k in names(fits)) {
    f <- fits[[k]]$fit
    e <- enumerate_counts(f, fits[[k]]$truncated)
    expect_equal(residuals(f, "pearson"), unname((f$y - e[, "mean"]) / sqrt(e[, "var"])),
                 tolerance = 1e-10, info = k)
  }
})

test_that("moments of distributions with a large support agree with enumeration", {
  mu <- c(900, 3000)
  law <- lkd_law_cpp(mu, c(0.7, 0.9), c(0, 0), c(TRUE, TRUE), -1L)
  for (i in 1:2) {
    x <- 0:min(law$last[i], 8000)
    lp <- lagrangedist::dlkd(x, mu[i], c(0.7, 0.9)[i], log = TRUE, truncate = TRUE)
    p <- exp(lp - max(lp))
    p <- p / sum(p)
    m <- sum(x * p)
    expect_equal(law$mean[i], m, tolerance = 1e-11)
    expect_equal(law$var[i], sum((x - m)^2 * p), tolerance = 1e-9)
  }
})

test_that("Pearson residuals of bounded counts use the variance of the family", {
  set.seed(4)
  m <- 120L
  d <- data.frame(x = rnorm(m), n = sample(0:12, m, TRUE))
  p <- plogis(-0.3 + 0.5 * d$x)
  d$y <- rbinom(m, d$n, rbeta(m, 4 * p, 4 * (1 - p)))
  for (fam in c("Binomial", "BetaBinomial", "QBD2", "QPD2")) {
    f <- quiet(qpdreg(cbind(y, n - y) ~ x, data = d, family = fam))
    use <- which(d$n > 0)
    e <- vapply(use, function(i) {
      k <- 0:d$n[i]
      q <- lagrangedist::dqpd2(k, d$n[i], f$fitted.prob[i], f$s[i], f$r[i])
      c(sum(k * q), sum((k - sum(k * q))^2 * q))
    }, numeric(2))
    expect_equal(fitted(f)[use], e[1, ], tolerance = 1e-12)
    expect_equal(residuals(f, "pearson")[use], (d$y[use] - e[1, ]) / sqrt(e[2, ]), tolerance = 1e-10)
    expect_equal(residuals(f, "pearson")[-use], rep(0, m - length(use)))
  }
})

test_that("every prediction type agrees between the fitted data and the same rows as new data", {
  set.seed(5)
  n <- 200L
  d <- data.frame(x = rnorm(n), g = factor(sample(c("a", "b", "c"), n, TRUE)), e = runif(n, 0.5, 2))
  d$y <- lagrangedist::rzilkd(n, 3 * d$e * exp(0.3 * d$x), 0.6, 0, 0.2, truncate = TRUE)
  f <- quiet(lkdreg(y ~ poly(x, 2) + offset(log(e)), ~ g, ~ x, data = d, family = "GPD"))
  g <- quiet(lkdreg(y ~ g, ~ x, data = d, family = "NB1"))
  rows <- c(7L, 3L, 50L)
  for (type in c("response", "mean", "mu", "nominal", "dispersion", "shape", "zero", "link")) {
    expect_equal(predict(f, d[rows, ], type = type), predict(f, type = type)[rows], tolerance = 1e-12, info = type)
    expect_equal(predict(g, d[rows, ], type = type), predict(g, type = type)[rows], tolerance = 1e-12, info = type)
  }
  expect_error(predict(f, type = "prob"), "qpdreg")

  d$n <- sample(5:12, n, TRUE)
  d$s <- rbinom(n, d$n, 0.4)
  for (link.s in c("softmin", "poly", "identity", "log")) {
    b <- quiet(qpdreg(cbind(s, n - s) ~ g, ~ x, data = d, link.s = link.s))
    for (type in c("response", "mean", "mu", "nominal", "prob", "dispersion", "shape", "link")) {
      expect_equal(predict(b, d[rows, ], type = type), predict(b, type = type)[rows], tolerance = 1e-12)
    }
  }
  new <- data.frame(g = "b", x = 0)
  expect_error(predict(b, new), "number of trials")
  expect_equal(predict(b, new, size = 7), 7 * predict(b, new, type = "prob"))
  expect_error(predict(b, type = "zero"), "lkdreg")
  # A variable of the calling environment is not used as the number of trials
  n <- 10
  expect_error(predict(b, data.frame(g = "b", x = 0, s = 1)), "number of trials")
})

test_that("offsets apply to new data", {
  set.seed(2)
  y <- rpois(60, 4)
  g <- lkdreg(y ~ 1, family = "Poisson", offset = rep(log(2), 60))
  new <- data.frame(y = 0)
  expect_error(predict(g, new), "offset")
  expect_equal(predict(g, new, offset = log(2)), fitted(g)[1], tolerance = 1e-14)
  expect_error(predict(g, offset = 1), "newdata")
  d <- data.frame(y = y, e = rep(1:3, 20))
  h <- lkdreg(y ~ offset(log(e)), data = d, family = "Poisson")
  expect_equal(predict(h, data.frame(e = 1:3)), fitted(h)[1:3], tolerance = 1e-14)
})

test_that("new data may have few or reordered factor levels, and missing values", {
  set.seed(6)
  d <- data.frame(g = factor(rep(c("a", "b", "c"), 40)), x = rnorm(120))
  d$y <- rnbinom(120, mu = c(2, 4, 8), size = 3)
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  f <- quiet(lkdreg(y ~ g, ~ g, data = d, family = "GPD"))
  options(old)
  for (type in c("response", "dispersion")) {
    at <- predict(f, type = type)
    expect_equal(predict(f, data.frame(g = "b"), type = type), at[2])
    expect_equal(predict(f, data.frame(g = factor(c("c", "a"), levels = c("c", "b", "a"))), type = type), at[c(3, 1)])
    expect_equal(predict(f, data.frame(g = c("b", NA)), type = type), c(at[2], NA))
  }
  expect_error(predict(f, data.frame(g = "z")), "new level")
})

test_that("new rows outside the full domain have no mean", {
  set.seed(7)
  d <- data.frame(x = runif(200, 1, 2))
  d$y <- lagrangedist::rlkd(200, 4, exp(0.8 * d$x))
  f <- quiet(lkdreg(y ~ 1, ~ x, data = d, family = "GPD", regime = "full"))
  expect_warning(m <- predict(f, data.frame(x = c(1.5, -5))), "domain")
  expect_equal(is.na(m), c(FALSE, TRUE))
})

test_that("the sandwich matrix is built from the scores of the observations", {
  skip_if_not_installed("numDeriv")
  set.seed(8)
  n <- 150L
  x <- rnorm(n)
  y <- rnbinom(n, mu = exp(0.8 + 0.4 * x), size = 2)
  f <- lkdreg(y ~ x, ~ x, family = "GPD")
  ll <- function(b) {
    lagrangedist::dlkd(y, exp(b[1] + b[2] * x), exp(b[3] + b[4] * x), truncate = TRUE, log = TRUE)
  }
  S <- numDeriv::jacobian(ll, f$par)
  expect_equal(unname(score_contributions(f)), S, tolerance = 1e-7)
  expect_lt(max(abs(colSums(score_contributions(f)))), 1e-6)
  A <- solve(-numDeriv::hessian(function(b) sum(ll(b)), f$par))
  V <- A %*% crossprod(S) %*% A
  expect_equal(unname(vcov(f, type = "sandwich")), V, tolerance = 1e-6)
  expect_gt(max(abs(vcov(f) / vcov(f, type = "sandwich") - 1)), 0.01)
  g <- lkdreg(y ~ x, ~ x, family = "GPD", vcov.type = "sandwich")
  expect_equal(vcov(g), vcov(f, type = "sandwich"))
  expect_equal(vcov(g, type = "observed"), vcov(f))
})

test_that("scores of zero-inflated and bounded models match numerical derivatives", {
  skip_if_not_installed("numDeriv")
  f <- fits$zi$fit
  ll <- function(b) {
    lagrangedist::dzilkd(f$y, exp(as.vector(f$X %*% b[1:2])), exp(b[3]), 0, plogis(b[4]), truncate = TRUE, log = TRUE)
  }
  expect_equal(unname(score_contributions(f)), numDeriv::jacobian(ll, f$par), tolerance = 1e-7)

  set.seed(9)
  x <- rnorm(100)
  y <- rbinom(100, 9, rbeta(100, 2, 3))
  b <- quiet(qpdreg(cbind(y, 9 - y) ~ x, family = "QPD2", link.s = "poly", link.r = "log"))
  ll <- function(v) {
    p <- plogis(v[1] + v[2] * x)
    lagrangedist::dqpd2(y, 9, p, p * (1 - p) / 9 * (exp(v[3]) - 1), exp(v[4]), log = TRUE)
  }
  expect_equal(unname(score_contributions(b)), numDeriv::jacobian(ll, b$par), tolerance = 1e-6)
})

test_that("vcov() returns the requested type or an error", {
  set.seed(3)
  y <- rbinom(150, 10, rbeta(150, 3, 7))
  e <- qpdreg(cbind(y, 10 - y) ~ 1, vcov.type = "expected")
  o <- qpdreg(cbind(y, 10 - y) ~ 1)
  expect_equal(vcov(e, type = "observed"), vcov(o))
  expect_equal(vcov(o, type = "expected"), vcov(e))
  expect_gt(abs(vcov(e)[2, 2] / vcov(o)[2, 2] - 1), 1e-4)
  p <- lkdreg(y ~ 1, family = "Poisson")
  expect_error(vcov(p, type = "expected"), "qpdreg")
  expect_error(lkdreg(y ~ 1, family = "Poisson", vcov.type = "expected"), "qpdreg")
  # Undefined standard errors stay undefined
  set.seed(1)
  u <- lagrangedist::rlkd(200, 2, 0.6, 0, truncate = TRUE)
  n <- quiet(lkdreg(u ~ 1, family = "NB1"))
  expect_equal(n$convergence, 7L)
  expect_equal(unname(is.na(diag(vcov(n, type = "sandwich")))), c(FALSE, TRUE))
})

test_that("lrtest() checks its input", {
  set.seed(5)
  x <- rnorm(100)
  y <- rnbinom(100, mu = 3, size = 4)
  p <- lkdreg(y ~ 1, family = "Poisson")
  nb <- lkdreg(y ~ 1, family = "NB1")
  gp <- lkdreg(y ~ x, family = "GPD")
  expect_equal(lrtest(nb, p), lrtest(p, nb))
  expect_equal(lrtest(nb, p)$df, 1L)
  expect_error(lrtest(nb, gp), "not nested")
  expect_error(lrtest(p, lkdreg(y ~ 0 + x, family = "GPD")), "not nested")
  expect_error(lrtest(p, p), "same number")
  expect_error(lrtest(p, lkdreg(y[-1] ~ 1, family = "GPD")), "same response")
  expect_error(lrtest(p, lkdreg(rev(y) ~ 1, family = "GPD")), "same response")
  low <- nb
  low$logLik <- p$logLik - 1
  expect_warning(expect_equal(lrtest(p, low)$statistic, 0), "not at its maximum")
})

test_that("lrtest() uses the reference distribution of each pair", {
  set.seed(5)
  x <- rnorm(150)
  y <- rnbinom(150, mu = 3, size = 4)
  half <- function(t) 0.5 * pchisq(t$statistic, 1, lower.tail = FALSE)
  fit <- function(family, ...) quiet(lkdreg(y ~ 1, family = family, ...))
  p <- fit("Poisson")
  for (alt in list(fit("NB1"), fit("GPD", regime = "full"))) {
    t <- lrtest(p, alt)
    expect_equal(t$p.value, half(t))
    expect_match(t$note, "boundary")
  }
  t <- lrtest(p, fit("GPD"))
  expect_equal(t$p.value, pchisq(t$statistic, 1, lower.tail = FALSE))
  expect_match(t$null.distribution, "chi-square with 1 df")
  t <- lrtest(fit("GPD"), quiet(lkdreg(y ~ x, ~ x, family = "GPD")))
  expect_equal(t$p.value, pchisq(t$statistic, 2, lower.tail = FALSE))
  # No reference distribution
  t <- lrtest(fit("GPD"), fit("LKD"))
  expect_true(is.na(t$p.value) && is.finite(t$statistic) && t$df == 1L)
  expect_output(print(t), "not available")
  expect_true(is.na(lrtest(p, quiet(lkdreg(y ~ 1, formula.zi = ~ x, data = data.frame(x, y), family = "GPD")))$p.value))
  expect_true(is.na(lrtest(p, quiet(lkdreg(y ~ x, family = "NB1")))$p.value))

  set.seed(3)
  z <- rpois(150, 2) * rbinom(150, 1, 0.8)
  t <- lrtest(lkdreg(z ~ 1, family = "Poisson"), lkdreg(z ~ 1, formula.zi = ~ 1, family = "Poisson"))
  expect_equal(t$p.value, half(t))
  # Underdispersed counts: the NB1 estimate is on the boundary
  u <- lagrangedist::rlkd(150, 3, 0.6, 0, truncate = TRUE)
  expect_equal(lrtest(lkdreg(u ~ 1, family = "Poisson"), quiet(lkdreg(u ~ 1, family = "NB1")))$p.value, 1)

  k <- rbinom(150, 10, rbeta(150, 6, 9))
  n <- rep(10:11, 75)
  bfit <- function(family, ...) quiet(qpdreg(cbind(k, n - k) ~ 1, family = family, ...))
  b <- bfit("Binomial")
  t <- lrtest(b, bfit("BetaBinomial"))
  expect_equal(t$p.value, half(t))
  t <- lrtest(b, bfit("QBD2"))
  expect_equal(t$p.value, pchisq(t$statistic, 1, lower.tail = FALSE))
  t <- lrtest(b, bfit("QPD2", link.s = "identity"))
  expect_true(is.na(t$p.value))
  expect_match(t$note, "singular")
  expect_true(is.na(lrtest(bfit("QBD2", link.s = "identity"), bfit("QPD2", link.s = "identity"))$p.value))
})

test_that("the note of lrtest() says when the p-value of r = 0 is approximate", {
  set.seed(77001)
  x <- rnorm(100)
  p <- plogis(-0.3 + 0.8 * x)
  d <- data.frame(x, k = rbinom(100, 10, rbeta(100, 8 * p, 8 * (1 - p))))
  fit <- function(family, ...) quiet(qpdreg(cbind(k, 10 - k) ~ x, data = d, family = family, ...))
  for (link in c("softmin", "poly")) {
    m0 <- fit("QBD2", link.s = link)
    # An interior null fit, so that the reference depends on the pair only
    m0$convergence <- 0L
    t <- lrtest(m0, fit("QPD2", link.s = link))
    expect_equal(t$p.value, pchisq(t$statistic, 1, lower.tail = FALSE))
    expect_match(t$note, "nearly singular at r = 0")
    expect_output(print(t), "Note: .*p-value is approximate")
    t <- lrtest(m0, fit("QPD2", link.s = link, link.r = "log"))
    expect_match(t$note, "r = 0 is on the boundary.*p-value is approximate")
    # With other parameters at the same time there is no p-value, and the note does not mention one
    t <- lrtest(fit("Binomial"), fit("QPD2", link.s = link, link.r = "log"))
    expect_true(is.na(t$p.value))
    expect_match(t$note, "other parameters are tested")
    expect_no_match(t$note, "approximate")
  }
  # The same with the log link and a covariate of s
  d$z <- rep(seq(-1, 1, 0.5), 20)
  logged <- function(...) quiet(qpdreg(cbind(k, 10 - k) ~ x, ~ z, data = d, link.s = "log", ...))
  m0 <- logged(family = "QBD2")
  m0$convergence <- 0L
  t <- lrtest(m0, logged(family = "QPD2"))
  expect_equal(t$p.value, pchisq(t$statistic, 1, lower.tail = FALSE))
  expect_match(t$note, "nearly singular at r = 0.*p-value is approximate")
  t <- lrtest(m0, logged(family = "QPD2", link.r = "log"))
  expect_match(t$note, "r = 0 is on the boundary.*p-value is approximate")
  t <- lrtest(fit("Binomial"), logged(family = "QPD2", link.r = "log"))
  expect_true(is.na(t$p.value))
  expect_no_match(t$note, "approximate")
  # With the log link and a constant s the information is singular; tests without r have no note
  m0 <- fit("QBD2", link.s = "log")
  m0$convergence <- 0L
  t <- lrtest(m0, fit("QPD2", link.s = "log"))
  expect_true(is.na(t$p.value))
  expect_match(t$note, "is singular at r = 0")
  expect_equal(lrtest(fit("Binomial"), fit("QBD2"))$note, "")
})

test_that("scoring rules are computed on new data", {
  set.seed(10)
  d <- data.frame(x = rnorm(200), n = sample(4:9, 200, TRUE))
  d$y <- lagrangedist::rlkd(200, exp(0.2 + 0.3 * d$x), 0.6, 0, truncate = TRUE)
  d$k <- rbinom(200, d$n, plogis(d$x))
  new <- d[151:200, ]
  f <- quiet(lkdreg(y ~ x, data = d[1:150, ], family = "GPD"))
  p <- lagrangedist::dlkd(new$y, predict(f, new, type = "mu"), f$phi[1], truncate = TRUE)
  s <- scoring.rules(f, newdata = new)
  expect_equal(s$log.score[, 1], -log(p), tolerance = 1e-10)
  expect_equal(scoring.rules(f, newdata = new["x"], y.new = new$y), s)
  expect_error(scoring.rules(f, newdata = new["x"]), "y.new")
  expect_error(scoring.rules(f, y.new = 1), "newdata")
  expect_equal(scoring.rules(f, newdata = d[1:150, ]), scoring.rules(f), tolerance = 1e-12)

  b <- quiet(qpdreg(cbind(k, n - k) ~ x, data = d[1:150, ]))
  s <- scoring.rules(b, newdata = new)
  q <- lagrangedist::dqpd2(new$k, new$n, predict(b, new, type = "prob"), predict(b, new, type = "dispersion"), 0)
  expect_equal(s$log.score[, 1], -log(q), tolerance = 1e-10)
  expect_equal(scoring.rules(b, newdata = new["x"], y.new = new$k, size = new$n), s)
  expect_equal(scoring.rules(b, newdata = new["x"], y.new = cbind(new$k, new$n - new$k)), s)
  # A missing value gives NA in its row and in the means
  new$x[2] <- NA
  m <- scoring.rules(b, newdata = new)
  expect_equal(which(is.na(m$rps[, 1])), 2L)
  expect_true(is.na(m$mean.rps))
})

test_that("local influence states that it does not apply to zero-inflated fits", {
  expect_error(local.influence(fits$zi$fit), "not available for zero-inflated")
})

test_that("scores of new data without scorable rows are NA", {
  set.seed(31)
  d <- data.frame(y = rpois(40, 2), x = rnorm(40))
  f <- lkdreg(y ~ x, data = d, family = "GPD")
  s <- scoring.rules(f, newdata = d[0, ])
  expect_identical(names(s), names(scoring.rules(f)))
  expect_identical(dim(s$log.score), c(0L, 1L))
  expect_true(is.na(s$mean.log.score))
  # Every row incomplete: one NA score per row
  s <- scoring.rules(f, newdata = data.frame(y = 1:2, x = NA_real_))
  expect_identical(dim(s$rps), c(2L, 1L))
  expect_true(all(is.na(s$rps)))
  b <- data.frame(k = rbinom(30, 5, 0.4), x = rnorm(30))
  g <- qpdreg(cbind(k, 5 - k) ~ x, data = b, family = "QBD2")
  s <- scoring.rules(g, newdata = b[0, ])
  expect_identical(names(s), names(scoring.rules(g)))
  expect_true(is.na(s$mean.brier))
})

test_that("lrtest() has a parametric bootstrap for the test of beta = 0", {
  # Counts by inversion of uniform numbers, which are the same on every platform
  set.seed(6)
  y <- lagrangedist::qlkd(runif(150), 3, 4, 0.7)
  fit <- function(family, ...) quiet(lkdreg(y ~ 1, family = family, regime = "full", ...))
  m0 <- fit("GPD")
  m1 <- fit("LKD")
  state <- .Random.seed
  t <- lrtest(m0, m1, reference = "bootstrap", R = 19, seed = 1)
  expect_identical(.Random.seed, state)
  expect_identical(lrtest(m1, m0, reference = "bootstrap", R = 19, seed = 1), t)
  star <- t$bootstrap$statistic
  expect_length(star, 19L)
  expect_true(all(star >= 0) && any(star > 0.01))
  expect_gt(t$statistic, 0.01)
  expect_equal(t$p.value, (1 + sum(star >= t$statistic - 1e-6)) / 20)
  expect_equal(t$p.mixture, 0.5 * pchisq(t$statistic, 1, lower.tail = FALSE))
  expect_equal(t$note, "")
  expect_output(print(t), "19 responses drawn from the null fit.*Failed refits: 0.*mixture")

  # Without a seed the stream of the session is used, as after set.seed()
  set.seed(1)
  u <- lrtest(m0, m1, reference = "bootstrap", R = 19)
  expect_identical(u$bootstrap$statistic, star)
  expect_false(identical(.Random.seed, state))

  # The default has the same components and no p-value
  d <- lrtest(m0, m1)
  expect_identical(names(d), c("null.family", "alt.family", "logLik.null", "logLik.alt", "statistic", "df",
                               "p.value", "null.distribution", "note"))
  expect_true(is.na(d$p.value))
  expect_identical(lrtest(m0, m1, reference = "default"), d)
  expect_identical(d$statistic, t$statistic)
})

test_that("bootstrap responses come from the null fit and are fitted with its settings", {
  # Zero-inflated counts by inversion of uniform numbers, the same on every platform
  set.seed(6)
  d <- data.frame(x = rnorm(150), e = runif(150, 1, 3), g = gl(3, 50))
  d$y <- ifelse(runif(150) < 0.2, 0, lagrangedist::qlkd(runif(150), exp(0.5 + 0.3 * d$x) * d$e, 4, 0.7))
  fit <- function(family, ...) {
    quiet(lkdreg(y ~ x + g + offset(log(e)), ~ x, formula.zi = ~ 1, data = d, family = family, ...))
  }
  m0 <- fit("GPD", regime = "full")
  m1 <- fit("LKD", regime = "full")
  # The law of the draws is that of the null fit, observation by observation
  law <- lagrangereg:::count_law(m0)
  set.seed(1)
  s <- replicate(4000, lagrangereg:::draw_response(law, NULL))
  z <- (rowMeans(s) - fitted(m0)) / sqrt(law$var / 4000)
  expect_lt(max(abs(z)), 5)
  expect_lt(abs(mean(s == 0) - mean(predict(m0, type = "zero") + (1 - predict(m0, type = "zero")) *
                                      lagrangedist::dlkd(0, m0$mu, m0$phi, 0))), 0.005)
  # The statistics are those of the draws of the null law, fitted one by one
  t <- lrtest(m0, m1, reference = "bootstrap", R = 4, seed = 3)
  set.seed(3)
  star <- replicate(4, {
    d$y <<- lagrangereg:::draw_response(law, NULL)
    max(0, 2 * (fit("LKD", regime = "full")$logLik - fit("GPD", regime = "full")$logLik))
  })
  expect_gt(max(abs(lagrangereg:::count_law(m1)$phi / law$phi - 1)), 0.1)
  expect_equal(t$bootstrap$statistic, star, tolerance = 1e-7)
  expect_true(is.na(t$p.mixture))
  expect_match(t$note, "covariates or offsets, zero inflation")
  # A refit to the same response is the original fit
  for (m in list(m0, m1, fit("NB1"), quiet(lkdreg(y ~ x, data = d, family = "Poisson", t.cap = 90)))) {
    expect_equal(lagrangereg:::refit_loglik(m, m$y), m$logLik, tolerance = 1e-10)
  }
})

test_that("bootstrap replicates without a statistic count against the null hypothesis", {
  expect_equal(lagrangereg:::bootstrap_pvalue(2, c(0, 1, 2, 3)), 3 / 5)
  expect_equal(lagrangereg:::bootstrap_pvalue(2, c(0, 1, NA, -1e-3)), 3 / 5)
  expect_equal(lagrangereg:::bootstrap_pvalue(2, c(0, -1e-9)), 1 / 3)
  expect_equal(lagrangereg:::bootstrap_pvalue(0, c(0, 1, NA)), 1)
  # Refits that fail: a missing count, and one iteration only
  set.seed(4)
  y <- lagrangedist::rlkd(100, 3, 4, 0.7)
  m0 <- lkdreg(y ~ 1, family = "GPD", regime = "full")
  m1 <- quiet(lkdreg(y ~ 1, regime = "full"))
  expect_true(is.na(lagrangereg:::refit_loglik(m0, c(NA, y[-1]))))
  short <- m1
  short$control$maxit <- 1L
  expect_warning(t <- lrtest(m0, short, reference = "bootstrap", R = 5, seed = 1), "have no statistic")
  expect_gt(t$bootstrap$failed, 0)
  expect_equal(t$bootstrap$failed, sum(is.na(t$bootstrap$statistic)))
  expect_gte(t$p.value, (1 + t$bootstrap$failed) / 6)
})

test_that("the bootstrap of lrtest() checks its input and handles a statistic of zero", {
  set.seed(1)
  y <- lagrangedist::rlkd(200, 3, 2, 0)
  fit <- function(family, regime = "full") quiet(lkdreg(y ~ 1, family = family, regime = regime))
  m0 <- fit("GPD")
  m1 <- fit("LKD")
  t <- lrtest(m0, m1, reference = "bootstrap", R = 3, seed = 1)
  expect_lt(t$statistic, 1e-6)
  expect_equal(c(t$p.value, t$p.mixture), c(1, 1))
  for (R in list(0, -1, 2.5, NA, "9", c(9, 9), Inf)) {
    expect_error(lrtest(m0, m1, reference = "bootstrap", R = R), "positive whole number")
  }
  expect_error(lrtest(m0, m1, reference = "boot.strap"), "should be one of")
  expect_error(lrtest(fit("Poisson", "auto"), fit("GPD", "auto"), reference = "bootstrap"), "chi-square")
  stuck <- m0
  stuck$convergence <- 3L
  expect_error(quiet(lrtest(stuck, m1, reference = "bootstrap")), "converged")
  k <- pmin(y, 9)
  expect_error(lrtest(qpdreg(cbind(k, 9 - k) ~ 1, family = "Binomial"),
                      qpdreg(cbind(k, 9 - k) ~ 1, family = "BetaBinomial"), reference = "bootstrap"), "lkdreg")
  # The regime "auto" is outside the theory
  t <- lrtest(fit("GPD", "auto"), fit("LKD", "auto"), reference = "bootstrap", R = 1, seed = 1)
  expect_match(t$note, "regimes other than")
  expect_true(is.na(t$p.mixture))
  # A Poisson fit has no regime, and a null dispersion at 1 is outside the theory
  expect_identical(lagrangereg:::fold_conditions(fit("Poisson", "auto"), m0),
                   "comparisons other than GPD against LKD")
  set.seed(2)
  y <- rbinom(200, 10, 0.3)
  expect_lte(max(fit("GPD")$phi), 1 + 1e-6)
  expect_identical(lagrangereg:::fold_conditions(fit("GPD"), fit("LKD")), "a null dispersion phi <= 1")
  expect_length(lagrangereg:::fold_conditions(m0, m1), 0)
})

test_that("bootstrap responses and refits keep the truncation and the cap of the fit", {
  set.seed(5)
  y <- pmin(rpois(100, 4), 7)
  g <- quiet(lkdreg(y ~ 1, family = "NB1", t.cap = 7))
  law <- lagrangereg:::count_law(g)
  expect_true(all(law$truncate))
  set.seed(6)
  s <- replicate(200, lagrangereg:::draw_response(law, g$t.cap))
  expect_identical(max(s), 7L)
  # Without the cap the same law has counts above it
  set.seed(6)
  expect_gt(max(replicate(200, lagrangereg:::draw_response(law, NULL))), 7L)
  # The refit to the same response is the original fit, which the fit without the cap is not
  expect_equal(lagrangereg:::refit_loglik(g, y), g$logLik, tolerance = 1e-10)
  free <- g
  free["t.cap"] <- list(NULL)
  expect_gt(abs(lagrangereg:::refit_loglik(free, y) - g$logLik), 1)
})

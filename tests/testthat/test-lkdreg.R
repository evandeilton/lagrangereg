test_that("lkdreg recovers LKD / GPD / NB1 parameters and computes boundary LRT", {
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

  # beta = 0 is a fold of the LKD: statistic without p-value
  lrt <- lrtest(f_gpd, f_lkd)
  expect_match(lrt$note, "fold")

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

  # Zero-inflated LKD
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

test_that("a single dispersion column has its own predictor", {
  set.seed(4)
  n <- 200L
  d <- data.frame(x = runif(n, 0.5, 1.5), two = 2, minus = -1.5)
  d$all <- lagrangedist::rlkd(n, 5, exp(d$x), 0)
  d$inflated <- d$all * rbinom(n, 1, 0.8)
  loglik <- function(p, y, x, fam, zi) {
    e <- p[2] * x
    f <- switch(fam,
      GPD = lagrangedist::dlkd(y, exp(p[1]), exp(e), 0),
      NB1 = dnbinom(y, mu = exp(p[1]), size = exp(p[1] - e)),
      LKD = lagrangedist::dlkd(y, exp(p[1]), exp(e), plogis(p[3]))
    )
    pi <- if (zi) plogis(p[length(p)]) else 0
    sum(log((y == 0) * pi + (1 - pi) * f))
  }
  for (fam in c("GPD", "NB1", "LKD")) for (zi in c(FALSE, TRUE)) {
    d$y <- if (zi) d$inflated else d$all
    zero <- if (zi) ~ 1
    f <- suppressWarnings(lkdreg(y ~ 1, ~ 0 + x, zero, data = d, family = fam, regime = "full"))
    expect_equal(f$logLik, loglik(f$par, d$y, d$x, fam, zi), tolerance = 1e-9)
    if (fam != "LKD") {
      o <- optim(c(1.6, 0.8, if (zi) -1.5), function(p) -loglik(p, d$y, d$x, fam, zi),
                 control = list(reltol = 1e-12, maxit = 2000))
      expect_equal(f$logLik, -o$value, tolerance = 1e-8)
    }
    # A constant column gives the model of `~ 1` in the units of the column
    one <- suppressWarnings(lkdreg(y ~ 1, ~ 1, zero, data = d, family = fam, regime = "full"))
    for (v in c("two", "minus")) {
      g <- suppressWarnings(lkdreg(y ~ 1, reformulate(c("0", v)), zero, data = d, family = fam, regime = "full"))
      expect_equal(g$logLik, one$logLik, tolerance = 1e-9)
      expect_equal(g$phi, one$phi, tolerance = 1e-5)
      expect_equal(sqrt(g$vcov[2, 2]) * abs(d[[v]][1]), sqrt(one$vcov[2, 2]), tolerance = 1e-4)
      expect_identical(g$convergence, one$convergence)
    }
  }
})

test_that("an NB1 dispersion submodel needs no constant", {
  set.seed(6)
  d <- data.frame(x = runif(200, 0.5, 1.5), v = rnorm(200))
  d$y <- rnbinom(200, mu = 5, size = 5 / exp(d$x + 0.4 * d$v))
  loglik <- function(p) sum(dnbinom(d$y, mu = exp(p[1]), size = exp(p[1] - p[2] * d$x - p[3] * d$v), log = TRUE))
  f <- lkdreg(y ~ 1, ~ 0 + x + v, data = d, family = "NB1")
  o <- optim(c(1.6, 1, 0), function(p) -loglik(p), control = list(reltol = 1e-12, maxit = 2000))
  expect_identical(as.integer(f$convergence), 0L)
  expect_equal(f$logLik, loglik(f$par), tolerance = 1e-10)
  expect_equal(f$logLik, -o$value, tolerance = 1e-8)
  # Two local maxima, at slopes of different size
  set.seed(108)
  z <- rnorm(30)
  y <- rnbinom(30, mu = 8, size = 8 / exp(0.3 + 1.2 * z))
  expect_gt(lkdreg(y ~ 1, ~ 0 + z + I(z^2), family = "NB1")$logLik, -78.8239)
})

test_that("the shape of a full LKD with one dispersion covariate reaches a wall near beta = 0", {
  set.seed(5179)
  z <- rexp(400) + 0.01
  y <- lagrangedist::rlkd(400, 2, pmax(2, exp(0.3 + 1.2 * z)), 0.5)
  gpd <- lkdreg(y ~ 1, ~ 0 + z, family = "GPD", regime = "full")
  f <- lkdreg(y ~ 1, ~ 0 + z, regime = "full")
  # Direct maximum over the shape, along the wall and inside
  value <- function(p) {
    phi <- exp(p[2] * z)
    beta <- plogis(p[3])
    if (min(phi) * (1 - beta) < 1) return(1e10)
    -sum(lagrangedist::dlkd(y, exp(p[1]), phi, beta, log = TRUE))
  }
  start <- c(gpd$par, log(expm1(min(log(gpd$phi)) / 2)))
  o <- optim(start, value, control = list(reltol = 1e-14, maxit = 5000))
  expect_gte(f$logLik, gpd$logLik)
  expect_gte(f$logLik, -o$value - 1e-6)
})

test_that("a truncated LKD without a constant in the dispersion reaches the maximum near beta = 1", {
  loglik <- function(p, y, z) {
    sum(lagrangedist::dlkd(y, exp(p[1]), exp(p[2] * z), plogis(p[3]), truncate = TRUE, log = TRUE))
  }
  set.seed(26)
  z <- rbinom(60, 1, 0.5)
  y <- rnbinom(60, mu = 3, size = 1)
  for (regime in c("auto", "truncated")) {
    f <- lkdreg(y ~ 1, ~ 0 + z, regime = regime)
    expect_equal(f$logLik, loglik(f$par, y, z), tolerance = 1e-10)
    expect_gte(f$logLik, loglik(c(0.7099, -0.1368, 3.899), y, z))
    expect_gt(f$logLik, lkdreg(y ~ 1, ~ 0 + z, family = "GPD")$logLik + 10)
  }
  # Two columns, one of them of both signs
  set.seed(2)
  v <- rnorm(60)
  g <- lkdreg(y ~ 1, ~ 0 + z + v)
  expect_gte(g$logLik, f$logLik - 1e-8)
  # A maximum that few iterations from each start do not rank first
  set.seed(916031)
  n <- sample(c(40, 120, 250), 1)
  v <- rnorm(n)
  z <- rgamma(n, 3, 2) + 0.1
  mu <- exp(runif(1, 0.5, 1.5))
  y <- lagrangedist::rlkd(n, mu, pmax(1.3, exp(runif(1, 0.3, 0.8) * z)), 0.2) * rbinom(n, 1, 0.75)
  f <- lkdreg(y ~ 1, ~ 0 + z + v)
  expect_gt(f$logLik, -81.5462)
  # The profile along eta.beta falls before it rises to the maximum
  set.seed(913021)
  n <- sample(c(40, 120, 250), 1)
  rnorm(n)
  z <- rbinom(n, 1, 0.6)
  mu <- exp(runif(1, 0.5, 1.5))
  y <- lagrangedist::rlkd(n, mu, pmax(1.3, exp(runif(1, 0.3, 0.8) * z)), 0.2)
  expect_gt(lkdreg(y ~ 1, ~ 0 + z)$logLik, -92.9759)
})

test_that("an NB1 with a dispersion covariate of one sign is not below the Poisson", {
  set.seed(27)
  m <- sample(c(20, 80), 1)
  x <- runif(m, 0.2, 2)
  v <- rnorm(m)
  y <- rbinom(m, 4, 0.5)
  poisson <- lkdreg(y ~ 1, family = "Poisson")$logLik
  for (phi in list(~ 0 + x, ~ 0 + I(-x), ~ 0 + x + I(x * v))) {
    expect_gte(lkdreg(y ~ 1, phi, family = "NB1")$logLik, poisson - 1e-8)
  }
})

test_that("positive_direction() finds a combination of columns that is positive in every row", {
  set.seed(1)
  x <- runif(40, 0.5, 2)
  v <- rnorm(40)
  for (Z in list(cbind(-x), cbind(v, x + 3 * v), cbind(v, v^2), cbind(1 + v, 1 - v))) {
    expect_equal(min(Z %*% lagrangereg:::positive_direction(Z)), 1, tolerance = 1e-8)
  }
  for (Z in list(cbind(v), cbind(v, rev(v)), cbind(rep(0:1, 20)), cbind(c(1, -1, 0.3), c(2, -2, 5)))) {
    expect_null(lagrangereg:::positive_direction(Z))
  }
})

test_that("values of a covariate that differ by rounding are one value", {
  tie <- lagrangereg:::value_tie
  eps <- .Machine$double.eps
  # Constant columns and ranges at the rounding level have a tie above their differences
  expect_identical(tie(c(0, 0, 0)), 0)
  expect_gt(tie(c(3, 3 * (1 + eps))), 3 * eps)
  # Two values, 0.1 and 0.1 + 1e-6, a time stamp in seconds and a cluster with an outlier stay distinct
  expect_lt(tie(c(0, 1)), 1)
  expect_lt(tie(c(0.1, 0.1 + 1e-6, 1)), 1e-6)
  expect_lt(tie(1.7e9 + 0:1), 1)
  expect_lt(tie(c(0, 1, 1e6)), 1)
  # Rounding of values far from their origin is above 1e-8 of a short range
  expect_gt(tie(1.7e9 + c(0, 0.5)), 4 * eps * 1.7e9)
})

test_that("the start of a separated inflation does not depend on the last place of a covariate", {
  x <- c(6, 5, 5, 7, 9, 7, 3, 10, 6, 8, 6, 8, 10, 3, 7, 9, 6, 4, 7, 0) / 10
  o <- c(-26, -25, 15, 19, 34, 7, -20, -20, -8, -15, 21, 45, -35, 9, 45, -47, -2, -4, 26, 23) / 100
  y <- c(0, 1, 4, 5, 4, 0, 1, 2, 2, 3, 3, 1, 0, 4, 2, 2, 1, 0, 3, 4)
  fit <- function(x) {
    suppressWarnings(lkdreg(y ~ x + offset(o), formula.zi = ~x, data = data.frame(x, y, o), family = "Poisson"))
  }
  # A zero and a positive count share the largest x: the maximum has all its inflation there
  for (last in list(0, c(-1, 2, 0, 1, -3, 3), c(2, -2, 1, 0, 3))) {
    f <- fit(x * (1 + rep_len(last, 20) * .Machine$double.eps))
    expect_equal(f$logLik, -33.8301579, tolerance = 1e-8)
    expect_lt(max(f$pi[x < 1]), 1e-6)
    expect_true(all(f$pi[x == 1] > 0.1 & f$pi[x == 1] < 0.9))
  }
  # Two values of the covariate, both with zeros and positive counts: the inflation is free in each group
  g <- rep(0:1, each = 10)
  y <- c(0, 0, 0, 3, 4, 2, 5, 3, 4, 2, 0, 0, 0, 0, 0, 0, 2, 3, 4, 3)
  f <- lkdreg(y ~ g, formula.zi = ~g, family = "Poisson")
  alone <- vapply(0:1, function(k) lkdreg(y[g == k] ~ 1, formula.zi = ~1, family = "Poisson")$logLik, 0)
  expect_equal(f$logLik, sum(alone), tolerance = 1e-8)
})

test_that("the inflation of a group with zeros only is reported as a limit", {
  # The probability of the second group tends to one: its coefficient has no finite value and no standard error
  y <- c(0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0)
  g <- rep(0:1, c(9, 6))
  f <- lkdreg(y ~ 1, formula.zi = ~g, family = "Poisson")
  expect_identical(f$convergence, 7L)
  expect_true(is.na(sqrt(diag(vcov(f)))[["zi:g"]]))
})

test_that("the full LKD is the GPD on the wall when the dispersion covariate has both signs", {
  set.seed(8)
  d <- data.frame(z = rnorm(80), x = rnorm(80))
  d$y <- lagrangedist::rlkd(80, 3 * exp(0.2 * d$x), 2, 0)
  for (phi in list(~ 0 + z, ~ 0 + z + I(z^2))) {
    f <- expect_silent(lkdreg(y ~ x, phi, data = d, regime = "full"))
    g <- lkdreg(y ~ x, phi, data = d, family = "GPD", regime = "full")
    expect_identical(as.integer(f$convergence), 4L)
    expect_equal(f$logLik, g$logLik, tolerance = 1e-9)
    # Only the mean coefficients have a standard error, that of the smaller model
    expect_equal(vcov(f)[1:2, 1:2], vcov(g)[1:2, 1:2], tolerance = 1e-6)
    expect_true(all(is.na(diag(vcov(f))[-(1:2)])))
    expect_output(print(summary(f)), "wall")
  }
  # Combinations that are positive in every row exist, but leave almost no room for beta > 0
  set.seed(24)
  z <- rnorm(100)
  y <- rnbinom(100, mu = 3, size = 2)
  expect_identical(as.integer(lkdreg(y ~ 1, ~ 0 + z + I(z^2), regime = "full")$convergence), 4L)
})

test_that("a constant dispersion column has the convergence code of the constant", {
  set.seed(604)
  d <- data.frame(y = local({
    m <- sample(c(30, 100), 1)
    rnorm(m)
    rpois(m, 2)
  }), k = -3)
  one <- lkdreg(y ~ 1, ~ 1, data = d, regime = "full")
  f <- lkdreg(y ~ 1, ~ 0 + k, data = d, regime = "full")
  expect_identical(f$convergence, one$convergence)
  expect_equal(f$logLik, one$logLik, tolerance = 1e-9)
})

test_that("the note of lrtest() counts the dispersion coefficients", {
  set.seed(9)
  d <- data.frame(x = runif(80, 0.5, 1.5), v = rnorm(80))
  d$y <- rnbinom(80, mu = 3, size = 2)
  null <- lkdreg(y ~ 1, data = d, family = "Poisson")
  note <- function(phi, family) lrtest(null, lkdreg(y ~ 1, phi, data = d, family = family, regime = "full"))$note
  expect_match(note(~ 0 + x, "GPD"), "the coefficient of a covariate")
  expect_match(note(~x, "GPD"), "several coefficients")
  expect_match(note(~x, "NB1"), "the coefficient of the covariate is")
  expect_match(note(~ x + v, "NB1"), "the coefficients of the covariates are")
})

test_that("a capped LKD without a constant in the dispersion reaches the maximum", {
  fit <- function(seed, over) {
    set.seed(7700000 + seed)
    n <- sample(c(60, 150, 300, 400), 1)
    z <- switch(1 + seed %% 4, rpois(n, 1), rbinom(n, 1, 0.5), runif(n, 0.2, 2), rnorm(n))
    y <- rnbinom(n, mu = exp(runif(1, 0.3, 1.5)), size = runif(1, 0.7, 3))
    suppressWarnings(lkdreg(y ~ 1, ~ 0 + z, t.cap = max(y) + over))
  }
  # The support ends below the cap, and the maximum is that without a cap
  f <- fit(313, 1)
  law <- lagrangedist::dlkd(f$y, exp(0.8581), exp(-0.7869 * f$Z.phi[, 1]), plogis(4.557), truncate = TRUE,
                            t.cap = 14, log = TRUE)
  expect_gte(f$logLik, sum(law))
  # The profile at the dispersion coefficients of the GPD, and the match of the mean along it
  expect_gt(fit(324, 0)$logLik, -122.2485)
  expect_gt(fit(124, 1)$logLik, -114.2573)
  # The maximum is that of the limit law as beta -> 1
  f <- fit(299, 2)
  limit <- function(p) {
    l <- exp(p[1] + p[2] * f$Z.phi[, 1])
    sum(lgamma(l + f$y) - lgamma(l) - lfactorial(f$y) - lgamma(l + f$t.cap + 1) + lgamma(l + 1) + lfactorial(f$t.cap))
  }
  o <- optim(c(0, 0), limit, control = list(fnscale = -1, reltol = 1e-12, maxit = 1000))
  expect_equal(f$logLik, o$value, tolerance = 2e-5)
  expect_identical(as.integer(f$convergence), 7L)
})

test_that("the profile near beta = 1 keeps the total of the counts under a cap", {
  # Counts at the cap: without the cap, the mean of the GPD solution is far above the total
  d <- data.frame(
    y = c(1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 2, 3, 0, 0, 1, 8, 0, 0, 11, 1, 0, 0, 2, 0, 4, 0, 4, 8, 1, 0),
    z1 = c(1.17, 0.939, 1.13, 0.536, 0.908, 1.43, 1.15, 1.48, 1.25, 1.17, 1.28, 1.48, 0.892, 0.904, 1.28, 0.883,
           0.541, 0.666, 0.793, 1.46, 1.21, 0.578, 1.41, 0.58, 1.36, 1.39, 1.12, 0.651, 1.22, 0.812),
    z2 = c(0, 0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0, 1, 1, 0, 0, 1, 1, 0, 1),
    z3 = c(0.565, -0.611, 0.599, -2.17, 1.09, 0.383, 0.644, 0.0672, 1.17, -0.275, 0.0723, 1.72, 0.0583, 0.303,
           1.02, 0.656, -0.8, 0.388, 0.914, 0.851, 1.12, -0.886, -0.998, -1.34, 0.0945, 0.896, -0.181, 0.854,
           -0.0289, 0.902)
  )
  f <- suppressWarnings(lkdreg(y ~ 1, ~ 0 + z1 + z2 + z3, data = d, t.cap = 11))
  expect_gt(f$logLik, -39.1)
})

test_that("the starts near beta = 1 of the LKD cover phi = 1 and large totals", {
  # The profile at phi = 1 in every row
  d <- data.frame(
    y = c(0, 4, 0, 2, 0, 0, 3, 2, 0, 0, 3, 10, 2, 7, 3, 0, 0, 0, 1, 1, 1, 5, 0, 2, 2),
    x = c(1.35, -1.24, 0.666, -1.26, 0.657, -0.147, -2.34, 0.157, 0.669, -1.26, -0.655, -2.22, -0.619, -0.181,
          -0.0921, 0.151, 0.513, -0.399, 1.76, 0.506, 0.135, -2.11, 1.24, 0.529, -0.678),
    off = c(0.18, 0.0896, -0.0304, -0.309, -0.21, -0.318, -0.307, -0.344, 0.307, -0.0452, 0.255, -0.014, 0.226,
            0.257, -0.213, -0.35, 0.0462, 0.476, 0.184, 0.22, 0.321, 0.0911, 0.162, 0.342, -0.27),
    z1 = c(2, 1, 0, 1, 0, 1, 1, 0, 1, 1, 0, 0, 2, 2, 3, 1, 0, 2, 2, 2, 0, 1, 1, 2, 2),
    z2 = c(1, 2, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 2, 0, 1, 3, 1, 2, 0, 2),
    z3 = c(-1.09, 0.307, 0.841, -0.107, -0.879, -0.256, -0.676, 1.07, 1.07, 0.653, 1.67, 0.0668, -0.123, 2.24, 0.626,
           0.723, 1.81, 0.328, -0.168, 1.26, -0.117, 1.77, 1.33, -1.08, -0.00131)
  )
  f <- suppressWarnings(lkdreg(y ~ x + offset(off), ~ 0 + z1 + z2 + z3, ~ 1, data = d))
  expect_gt(f$logLik, -36.75)
  # A total above 1000
  set.seed(6621257)
  n <- sample(c(100, 200, 400, 700), 1)
  z <- rpois(n, 1)
  v <- rnorm(n)
  x <- rnorm(n)
  mu <- exp(runif(1, 0.7, 2) + 0.2 * x)
  y <- rnbinom(n, mu = mu, size = runif(1, 0.7, 4))
  expect_gt(sum(y), 1000)
  expect_gt(lkdreg(y ~ x, ~ 0 + z + v)$logLik, -551.9372)
})

test_that("the Poisson start of the NB1 respects the bound of the predictor", {
  set.seed(550396)
  n <- sample(c(15, 30, 80, 250), 1)
  rnorm(n)
  z <- -exp(rnorm(n, 0, 2))
  rbinom(n, sample(c(3, 6, 20), 1), 0.4)
  x <- rnorm(n)
  y <- rpois(n, 2)
  f <- lkdreg(y ~ x, ~ 0 + z, family = "NB1")
  expect_gt(f$logLik, -51.2463)
})

test_that("the full LKD equal to the GPD has its law and its standard errors", {
  set.seed(8)
  d <- data.frame(z = rnorm(80))
  d$y <- rpois(80, 3)
  f <- lkdreg(y ~ 1, ~ 0 + z, data = d, regime = "full")
  g <- lkdreg(y ~ 1, ~ 0 + z, data = d, family = "GPD", regime = "full")
  expect_identical(f$beta, 0)
  # Only eta.beta and the dispersion leave the covariance matrix
  expect_equal(sqrt(vcov(f)[1, 1]), sqrt(vcov(g)[1, 1]), tolerance = 1e-8)
  set.seed(1)
  r <- expect_silent(residuals(f))
  set.seed(1)
  expect_identical(r, residuals(g))
  for (type in c("response", "mu", "dispersion", "shape")) {
    expect_identical(predict(f, newdata = d[1:5, ], type = type), predict(g, newdata = d[1:5, ], type = type))
  }
  expect_equal(fitted(f), fitted(g))
  expect_equal(scoring.rules(f), scoring.rules(g))
})

test_that("lrtest() says that the Poisson is not a member of the NB1 family", {
  set.seed(5)
  d <- data.frame(x = runif(60, 1, 3), z = rnorm(60), y = rpois(60, 3))
  null <- lkdreg(y ~ 1, data = d, family = "Poisson")
  expect_error(lrtest(null, lkdreg(y ~ 1, ~ 0 + x, data = d, family = "NB1")), "only a limit of it")
  expect_error(lrtest(null, lkdreg(y ~ 1, ~ 0 + z, data = d, family = "NB1")), "nor a limit of it")
})

test_that("an NB1 without a constant is the Poisson where this limit is higher", {
  set.seed(1)
  d <- data.frame(x = exp(rnorm(80, 0, 1.5)), y = rbinom(80, 6, 0.4), w = rnorm(80))
  p <- lkdreg(y ~ w, data = d, family = "Poisson")
  f <- expect_silent(lkdreg(y ~ w, ~ 0 + x, data = d, family = "NB1"))
  expect_equal(f$logLik, p$logLik, tolerance = 1e-12)
  expect_identical(as.integer(f$convergence), 7L)
  expect_true(f$at.bound)
  expect_true(all(f$phi == 1))
  # Standard errors of the Poisson, and none for the dispersion
  for (type in c("observed", "sandwich")) {
    expect_equal(vcov(f, vcov.type = type)[1:2, 1:2], vcov(p, vcov.type = type), tolerance = 1e-8)
    expect_true(all(is.na(vcov(f, vcov.type = type)[3, ])))
  }
  expect_equal(fitted(f), fitted(p))
  expect_equal(residuals(f, type = "quantile", seed = 1), residuals(p, type = "quantile", seed = 1))
  expect_equal(scoring.rules(f), scoring.rules(p))
  # The limit in new rows: phi = 1 where the predictor is negative and 2 where it is 0
  expect_identical(unname(predict(f, data.frame(x = c(1e-9, 1, 0)), type = "dispersion")), c(1, 1, 2))
  # A positive predictor leads to phi = Inf at any size, with no law in this row
  new <- data.frame(x = c(1, -1e-9, -1), w = 0)
  expect_silent(phi <- predict(f, new, type = "dispersion"))
  expect_identical(unname(phi), c(1, Inf, Inf))
  for (type in c("response", "mean")) {
    expect_warning(m <- predict(f, new, type = type), "diverges at the Poisson limit")
    expect_identical(unname(is.na(m)), c(FALSE, TRUE, TRUE))
  }
  for (type in c("mu", "nominal", "link")) expect_silent(expect_true(all(is.finite(predict(f, new, type = type)))))
  expect_match(f$message, "value is that of the Poisson limit")
  expect_warning(local.influence(f), "code 7")
  # Null fit at a limit
  g <- lkdreg(y ~ w, ~ 0 + x + I(x * w), data = d, family = "NB1")
  expect_gte(g$logLik, p$logLik - 1e-8)
  expect_match(lrtest(f, g)$note, "not an interior maximum")
  # Zero inflation and a cap of the support
  d$u <- d$y * rep(c(1, 1, 1, 0), 20)
  for (phi in list(~ 0 + x, ~ 0 + x + w)) {
    a <- lkdreg(u ~ 1, phi, ~1, data = d, family = "NB1")
    expect_gte(a$logLik, lkdreg(u ~ 1, formula.zi = ~1, data = d, family = "Poisson")$logLik - 1e-8)
    b <- lkdreg(y ~ 1, phi, data = d, family = "NB1", t.cap = 7)
    expect_gte(b$logLik, lkdreg(y ~ 1, data = d, family = "Poisson", t.cap = 7)$logLik - 1e-8)
  }
})

test_that("an NB1 without a constant is searched below the bound -300 of its predictor", {
  loglik <- function(p, y, Z) {
    f <- exp(drop(Z %*% p[-1]))
    sum(ifelse(f < 1e-10, dpois(y, exp(p[1]), log = TRUE),
               suppressWarnings(dnbinom(y, mu = exp(p[1]), size = exp(p[1]) / f, log = TRUE))))
  }
  # A finite maximum, reached with a predictor below -300 in some rows
  set.seed(169)
  x <- exp(rnorm(40, 0, 2))
  y <- rnbinom(40, mu = 3, size = 3 / pmax(1e-8, exp(-x) * 3))
  f <- lkdreg(y ~ 1, ~ 0 + x, family = "NB1")
  expect_identical(as.integer(f$convergence), 0L)
  expect_lt(min(f$par[2] * x), -300)
  expect_equal(f$logLik, loglik(f$par, y, cbind(x)), tolerance = 1e-10)
  profile <- vapply(seq(0, 5, 0.1), function(h) loglik(c(f$par[1], -exp(h)), y, cbind(x)), 0)
  expect_gte(f$logLik, max(profile))
  # It is a submodel of the zero-inflated fit
  z <- lkdreg(y ~ 1, ~ 0 + x, ~1, family = "NB1")
  expect_gte(z$logLik, f$logLik - 1e-8)
  # Without a Poisson limit: the covariate is 0 in one row
  set.seed(74)
  x <- c(0, exp(rnorm(40, 0, 2))[-1])
  y <- rnbinom(40, mu = 3, size = 3 / pmax(1e-8, exp(-x) * 3))
  expect_gt(lkdreg(y ~ 1, ~ 0 + x, family = "NB1")$logLik, -73)
})

test_that("the search of the NB1 below -300 compares the Poisson with the maxima on the way to it", {
  sample_far <- function(seed) {
    set.seed(seed)
    x <- 10^runif(12, -6, 6)
    data.frame(x = x, y = rbinom(12, 6, 0.4))
  }
  # An interior maximum below the Poisson
  d <- sample_far(156)
  f <- lkdreg(y ~ 1, ~ 0 + x, data = d, family = "NB1")
  expect_equal(f$logLik, lkdreg(y ~ 1, data = d, family = "Poisson")$logLik, tolerance = 1e-12)
  expect_true(all(f$phi == 1))
  # A maximum above the Poisson, on the ray to this limit
  d <- sample_far(338)
  f <- lkdreg(y ~ 1, ~ 0 + x, data = d, family = "NB1")
  expect_gt(f$logLik, lkdreg(y ~ 1, data = d, family = "Poisson")$logLik + 0.65)
  # A maximum along another direction in two columns
  set.seed(478)
  x <- exp(rnorm(20, 0, 2))
  w <- rnorm(20)
  y <- rbinom(20, 6, 0.4)
  expect_gt(lkdreg(y ~ 1, ~ 0 + x + w, family = "NB1")$logLik, lkdreg(y ~ 1, family = "Poisson")$logLik + 0.2)
  # A maximum reached from the other starts
  set.seed(210)
  x <- exp(rnorm(30, 0, 2))
  w <- rnorm(30)
  y <- rbinom(30, 6, 0.4)
  expect_gt(lkdreg(y ~ 1, ~ 0 + x + w, family = "NB1")$logLik, -49.0307)
})

test_that("a combination of columns positive in every row is found at any scale", {
  direction <- lagrangereg:::positive_direction
  set.seed(3)
  x <- 10^seq(-7, 6, length.out = 60)
  Z <- cbind(x, w = rnorm(60))
  expect_equal(min(Z %*% direction(Z)), 1)
  small <- cbind(1e-6 + abs(rnorm(60)), rnorm(60)) %*% matrix(c(1, 1, -1, 2), 2)
  small[1, ] <- c(1e-6, 1) %*% matrix(c(1, 1, -1, 2), 2)
  expect_equal(min(small %*% direction(small)), 1)
  expect_null(direction(rbind(Z, -Z[1, ])))
  # The Poisson is the limit in spite of the rounding of such predictors
  y <- rbinom(60, 6, 0.4)
  f <- lkdreg(y ~ 1, ~ 0 + x, family = "NB1")
  expect_gte(f$logLik, lkdreg(y ~ 1, family = "Poisson")$logLik - 1e-8)
})

test_that("an NB1 fit that stops next to its Poisson limit is this limit", {
  set.seed(1)
  x <- runif(40, 1, 3)
  y <- rbinom(40, 6, 0.4)
  f <- lkdreg(y ~ 1, ~ 0 + x, family = "NB1")
  expect_true(f$at.bound)
  expect_true(all(f$phi == 1))
  expect_identical(unname(predict(f, data.frame(x = 0.01), type = "dispersion")), 1)
})

test_that("at the Poisson limit only the dispersion coefficients have no standard error", {
  set.seed(1)
  x <- exp(rnorm(20, 0, 2))
  w <- rnorm(20)
  y <- rbinom(20, 6, 0.4)
  f <- lkdreg(y ~ 1, ~ 0 + x + w, family = "NB1")
  expect_true(all(f$phi == 1))
  expect_equal(vcov(f)[1, 1], vcov(lkdreg(y ~ 1, family = "Poisson"))[1, 1], tolerance = 1e-8)
  expect_true(all(is.na(vcov(f)[2:3, 2:3])))
})

test_that("an inflated NB1 is searched below -300 when its submodel has its maximum there", {
  set.seed(295)
  x <- exp(rnorm(20, 0, 2))
  w <- rnorm(20)
  y <- rbinom(20, 6, 0.4)
  h <- rnorm(20)
  a <- lkdreg(y ~ 1, ~ 0 + x + w, family = "NB1")
  expect_lt(min(a$Z.phi %*% a$coefficients$dispersion), -300)
  f <- suppressWarnings(lkdreg(y ~ 1, ~ 0 + x + w, ~h, family = "NB1"))
  expect_gt(f$logLik, -33)
  # The fit inside the bound is a start of the search below it
  set.seed(310)
  x <- exp(rnorm(20, 0, 2))
  w <- rnorm(20)
  y <- rbinom(20, 6, 0.4)
  h <- rnorm(20)
  expect_gt(suppressWarnings(lkdreg(y ~ 1, ~ 0 + x + w, ~h, family = "NB1"))$logLik, -27.4940)
  # The solution without inflation is far above the maxima inside the bound
  set.seed(5553933)
  n <- sample(c(12, 20, 35, 60), 1)
  Z <- cbind(10^runif(n, -6, 3), matrix(rnorm(2 * n), n))
  h <- rnorm(n)
  y <- rnbinom(n, mu = 3, size = 2)
  y[sample(n, 2)] <- 0
  a <- lkdreg(y ~ 1, ~ 0 + Z, family = "NB1")
  f <- suppressWarnings(lkdreg(y ~ 1, ~ 0 + Z, ~h, family = "NB1"))
  expect_gte(f$logLik, a$logLik - 1e-8)
})

test_that("a combination with a very small margin over the rows is found, and only a true one", {
  direction <- lagrangereg:::positive_direction
  set.seed(8)
  mix <- matrix(c(1, 1, -1, 2), 2)
  Z <- cbind(exp(rnorm(60, 0, 4)), 1e6 * rnorm(60)) %*% mix
  for (margin in 10^-(4:10)) {
    # Rows with the combination equal to `margin` or more, and the same rows with one of the other sign
    d <- cbind(margin * (1 + rexp(60)), rnorm(60))
    v <- direction(d %*% mix)
    expect_equal(min((d %*% mix) %*% v), 1, tolerance = 1e-5)
    d[1, ] <- -d[2, ]
    expect_null(direction(d %*% mix))
  }
  expect_null(direction(rbind(Z, 0)))
  y <- rbinom(60, 6, 0.4)
  d <- cbind(1e-8 * exp(rnorm(60)), rnorm(60)) %*% mix
  f <- lkdreg(y ~ 1, ~ 0 + d, family = "NB1")
  expect_gte(f$logLik, lkdreg(y ~ 1, family = "Poisson")$logLik - 1e-8)
})

test_that("runs that end at the iteration limit are kept when there is no other", {
  run <- function(par, maxit = 500L, code = 1L, ...) {
    list(valid = TRUE, convergence = code, ll = -par^2, par = par, affected = 0L, iterations = maxit)
  }
  fit <- lagrangereg:::best_fit(list(3, 2, 4, 5), list(), run, screen = 6L)
  expect_identical(c(fit$ll, fit$convergence), c(-4, 1))
  # A finished run is preferred to them
  mixed <- function(par, maxit = 500L, ...) run(par, maxit, if (par == 3) 0L else 1L)
  fit <- lagrangereg:::best_fit(list(3, 2, 4, 5), list(), mixed, screen = 6L)
  expect_identical(c(fit$ll, fit$convergence), c(-9, 0))
})

test_that("only the means of new rows outside the full domain give a warning", {
  set.seed(4)
  d <- data.frame(z = rnorm(60), y = rpois(60, 3))
  f <- lkdreg(y ~ z, ~z, data = d, family = "GPD", regime = "full")
  new <- data.frame(z = c(0, -60 * sign(f$coefficients$dispersion[2])))
  for (type in c("response", "mean")) {
    expect_warning(m <- predict(f, new, type = type), "outside the domain")
    expect_identical(unname(is.na(m)), c(FALSE, TRUE))
  }
  for (type in c("mu", "nominal", "link")) expect_silent(expect_true(all(is.finite(predict(f, new, type = type)))))
})

test_that("a design without a positive combination, or with a very small row, gives no error", {
  direction <- lagrangereg:::positive_direction
  for (s in c(283, 1630, 1967, 2792)) {
    set.seed(s)
    n <- 10 + s %% 20
    k <- 2 + s %% 3
    expect_null(direction(matrix(sample(-2:2, n * k, TRUE), n)))
  }
  # Positive only through rounding errors
  set.seed(18589)
  B <- matrix(rnorm(24), 8)
  B[, 1] <- 1e-15 * B[, 1]
  expect_null(direction(B %*% matrix(rnorm(9), 3)))
  u <- c(1e-200, 1:9)
  expect_equal(min(u * direction(cbind(u))), 1)
  expect_null(direction(cbind(c(1e-310, 1:9))))
  set.seed(1)
  y <- rbinom(10, 6, 0.4)
  expect_gte(lkdreg(y ~ 1, ~ 0 + u, family = "NB1")$logLik, lkdreg(y ~ 1, family = "Poisson")$logLik - 1e-8)
})

test_that("a Poisson limit whose own fit did not converge keeps the code of that fit", {
  set.seed(9)
  x <- rexp(40) + 0.05
  h <- rnorm(40)
  y <- rbinom(40, 7, 0.4) * rbinom(40, 1, 0.7)
  expect_warning(f <- lkdreg(y ~ h, ~ 0 + x, ~1, family = "NB1", maxit = 2), "code 1")
  expect_true(all(f$phi == 1))
  expect_false(f$at.bound)
})

test_that("an inflated NB1 is also searched from its submodels moved to the bound -300", {
  best <- function(seed, zi, last = 0) {
    set.seed(seed)
    x <- exp(rnorm(20, 0, 2)) * (1 + last * .Machine$double.eps)
    w <- rnorm(20)
    d <- data.frame(x, w, h = rnorm(20), y = rbinom(20, 6, 0.4) * rbinom(20, 1, 0.8))
    suppressWarnings(lkdreg(y ~ 1, ~ 0 + x + w, zi, data = d, family = "NB1"))$logLik
  }
  one <- best(497, ~1)
  expect_gt(one, -30.90)
  # The solution with a constant inflation is a submodel, and the starts are those of its first search
  expect_gte(best(497, ~h), one - 1e-8)
  expect_gt(best(550, ~h), -28.20)
  expect_gt(best(284, ~h), -31.02)
  # A change in the last place of the covariate does not decide whether a submodel counts as held by the bound
  for (last in c(-1, 1)) expect_gt(best(497, ~h, last), -30.90)
})

test_that("a point on the wall of the full domain is admissible for a covariate far from its origin", {
  y <- rep(c(0L, 1L, 2L, 4L, 7L), 4)
  X <- matrix(1, 20, 1)
  value <- function(origin, slope, eta.beta, slack = 0) {
    d <- c(log1p(exp(eta.beta)) - origin * slope + slack, slope)
    lagrangereg:::lkd_fit_cpp(c(1, d, eta.beta), y, X, cbind(1, origin + rep(0:1, each = 10)), rep(0, 20),
                              3L, 1L, -1L, 0L, 1e-9, 1e-8, FALSE)
  }
  for (origin in c(2020, 2e4, 1e6)) for (slope in seq(0.03, 0.9, length.out = 12)) {
    f <- value(origin, slope, 0.5)
    expect_true(f$valid)
    expect_equal(f$ll, value(0, slope, 0.5)$ll, tolerance = 1e-9)
    # A slack of half the allowance is accepted
    expect_true(value(origin, slope, 0.5, -8 * .Machine$double.eps * origin * slope)$valid)
    # The allowance is the rounding error of the predictor: a point further outside is refused
    expect_false(value(origin, slope, 0.5, -2e-12 - 1e-14 * origin * slope)$valid)
  }
  expect_false(value(0, 0.5, 0.5, -1e-11)$valid)
})

test_that("the last place of a year or a date does not change a fit on the wall of the full domain", {
  fits <- function(d, family) lapply(-2:2, function(k) {
    suppressWarnings(lkdreg(y ~ 1, ~ z, data = transform(d, z = z * (1 + k * .Machine$double.eps)), family = family,
                            regime = "full"))
  })
  ll <- function(f) vapply(f, function(g) as.numeric(g$logLik), 0)
  for (case in list(list(88, 2020:2021, "LKD"), list(255, 2020:2021, "GPD"), list(256, 20000:20006, "LKD"),
                    list(10, 20000:20001, "GPD"))) {
    set.seed(case[[1]])
    z <- sample(case[[2]], 20, TRUE)
    y <- rbinom(20, 5, 0.4) * rbinom(20, 1, plogis(2 * (z - mean(z)) / sd(z)))
    v <- ll(fits(data.frame(y, z), case[[3]]))
    expect_equal(v, rep(max(v), 5), tolerance = 1e-8)
  }
  # Two equal samples meet the wall in both groups, at an NB1 law
  set.seed(8)
  v <- rnbinom(40, mu = 4, size = 2)
  d <- data.frame(y = c(v, sample(v)), z = 1e6 + rep(0:1, each = 40))
  f <- fits(d, "LKD")
  expect_equal(ll(f), rep(as.numeric(lkdreg(y ~ 1, data = d, family = "NB1")$logLik), 5), tolerance = 1e-8)
  expect_identical(vapply(f, function(g) as.integer(g$convergence), 0L), rep(4L, 5))
})

test_that("a fit on the wall has finite means for a covariate very far from its origin", {
  set.seed(1)
  z <- 1.7e9 + sample(0:20, 80, TRUE)
  y <- ifelse(z > 1.7e9 + 10, rnbinom(80, mu = 4, size = 2), rpois(80, 4))
  f <- suppressWarnings(lkdreg(y ~ 1, ~ z, regime = "full"))
  expect_true(all(is.finite(fitted(f))))
  expect_silent(expect_true(all(is.finite(predict(f, data.frame(z))))))
  # Rows of new data beyond the wall have no mean
  low <- 1.7e9 - 1e4 * sign(f$coefficients$dispersion[2])
  expect_warning(expect_identical(unname(is.na(predict(f, data.frame(z = low)))), TRUE), "outside the domain")
})

test_that("the search of the NB1 near its Poisson limit does not depend on the last place of the covariates", {
  x <- c(0.454, 0.243, 3.08, 0.715, 2.56, 3.91, 0.295, 0.492, 1.87, 0.89, 2.62, 0.575, 1.39, 1.37, 0.513,
         5.96, 2.81, 2.82, 0.48, 0.596, 2.49, 0.671, 0.59, 5.65, 0.461, 1.64, 2.18, 1.67, 1.4, 1.75)
  z <- c(2010, 2000, 2000, 2000, 1990, 2010, 2000, 2010, 2010, 2000, 2000, 1990, 2000, 1990, 2000,
         2000, 2000, 2010, 2000, 1990, 1990, 1990, 2010, 2000, 2010, 2000, 2000, 2000, 2000, 2000)
  y <- c(2, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 1, 0, 0, 0, 2, 1, 1, 0, 0, 0)
  # The profile towards the limit is flat up to rounding, and the maximum is reached from the start of that plateau
  for (last in -3:3) {
    one <- 1 + last * .Machine$double.eps
    f <- suppressWarnings(lkdreg(y ~ x, ~ 0 + z + x, data = data.frame(x = x * one, z = z * one, y), family = "NB1"))
    expect_gt(f$logLik, -20.6093)
  }
})

test_that("the LKD is not below the GPD where the GPD ends at an edge of the support", {
  gap <- function(d, zi = NULL, cap = NULL) {
    f <- function(family) suppressWarnings(lkdreg(y ~ x, ~ z, zi, data = d, family = family, t.cap = cap))$logLik
    f("LKD") - f("GPD")
  }
  # The law of the second row is nearly degenerate at its count 3. A change in the last place of the covariates
  # decides the side of the edge after rounding, and beta at its lower bound moves the edge
  d <- data.frame(
    x = c(0.5, 0.5, 0.4, 0.6, 0.6, 0.5, 0.5, 0.7, 0.1, 0.7, 1, 0.7),
    z = c(2.98, 8.26, 1.33, 1.04, 0.84, 0.6, 0.83, 0.35, 0.91, 1.23, 1.34, 0.89),
    o = c(-0.25, 0.26, 0.04, 0.28, 0.38, 0.18, -0.02, -0.51, 0, -0.46, 0.17, -0.35),
    y = c(1, 3, 1, 0, 0, 0, 0, 0, 3, 1, 2, 0)
  )
  for (last in c(-4, 0, 12)) {
    u <- 1 + last * .Machine$double.eps
    e <- transform(d, x = x * u, z = z * u)
    f <- function(family) suppressWarnings(lkdreg(y ~ x + offset(o), ~ z, data = e, family = family, t.cap = 6))$logLik
    expect_gte(f("LKD"), f("GPD") - 1e-8)
  }
  for (s in c(4, 9, 17, 31)) {
    set.seed(s)
    n <- sample(8:16, 1)
    d <- data.frame(x = round(runif(n), 1), z = round(exp(rnorm(n)), 2), y = rpois(n, 1.2))
    if (s %% 2) d$y[which.max(d$z)] <- 3L
    cap <- max(d$y) + 3L
    expect_gte(gap(d), -1e-8)
    expect_gte(gap(d, cap = cap), -1e-8)
    expect_gte(gap(d, ~ 1, cap), -1e-8)
  }
})

test_that("an evaluation without iterations returns the point as given, on the side of the edge where it lies", {
  set.seed(1)
  n <- 12
  X <- cbind(1, runif(n))
  Z <- cbind(1, runif(n))
  y <- rep(c(0L, 1L, 3L), 4)
  sides <- c(0, 0)
  agree <- 0
  for (i in 1:200) {
    # The term w (mu - 3) + 3 of the count 3 in row 3 is zero up to rounding
    d <- c(runif(1, -6, -4), runif(1))
    g2 <- runif(1)
    g <- c(log(3 - 3 * exp(sum(Z[3, ] * d) / 2)) - X[3, 2] * g2, g2)
    f <- lagrangereg:::lkd_fit_cpp(c(g, d), y[3], X[3, , drop = FALSE], Z[3, , drop = FALSE], 0, 1L, 2L, -1L, 0L, 1e-9, 1e-8, FALSE)
    expect_identical(as.vector(f$par), c(g, d))
    ll <- lagrangedist::dlkd(3, exp(sum(X[3, ] * g)), exp(sum(Z[3, ] * d)), 0, log = TRUE, truncate = TRUE)
    agree <- agree + (f$valid == is.finite(ll))
    sides[1 + f$valid] <- sides[1 + f$valid] + 1
  }
  # The law of the predictors as given decides, up to the rounding of the term itself
  expect_gte(agree, 180)
  expect_true(all(sides > 20))
})

test_that("the inflated LKD is not below the GPD at an edge of the support for a covariate far from its origin", {
  gap <- function(x, z, y) {
    f <- function(family) suppressWarnings(lkdreg(y ~ x, ~ z, ~ 1, family = family, regime = "truncated"))
    fit <- f("LKD")
    # The point of the submodel is not a run that reached the iteration limit
    expect_false(as.integer(fit$convergence) == 1L)
    fit$logLik - f("GPD")$logLik
  }
  # Day numbers
  expect_gte(gap(c(20110, 20601, 20196, 20240, 20857, 20164, 20146, 20597, 20276, 20581, 20664),
                 c(0.15, 0.47, 29.86, 0.06, 8.07, 3.21, 0.96, 2.2, 0.27, 0.43, 0.59),
                 c(2, 0, 3, 0, 2, 0, 3, 1, 0, 0, 0)), -1e-8)
  # The rounding of the predictors is larger here
  expect_gte(gap(c(1700029, 1700046, 1700019, 1700016, 1700039, 1700011, 1700014, 1700024),
                 c(0.39, 0.85, 0.66, 0.11, 0.47, 0.17, 4.08, 0.26),
                 c(0, 1, 1, 3, 0, 0, 3, 0)), -1e-5)
})

test_that("large counts are fitted where glm.fit() diverges for a mean without a constant", {
  set.seed(3)
  x <- rnorm(50)
  y <- rpois(50, 3e4 * exp(0.3 * x))
  expect_error(suppressWarnings(glm.fit(cbind(x), y, family = poisson())))
  loglik <- function(b, off = 0) sum(dpois(y, exp(b * x + off), log = TRUE))
  best <- optimize(loglik, c(-50, 50), maximum = TRUE, tol = 1e-10)
  fit <- suppressWarnings(lkdreg(y ~ 0 + x, family = "Poisson"))
  expect_equal(fit$logLik, best$objective, tolerance = 1e-10)
  expect_equal(unname(coef(fit)), best$maximum, tolerance = 1e-6)
  # The dispersion models contain the Poisson
  for (family in c("GPD", "NB1")) {
    expect_gt(suppressWarnings(lkdreg(y ~ 0 + x, family = family))$logLik, fit$logLik)
  }
})

test_that("a group with zeros only in the inflation part has code 7 in every family", {
  y <- c(0, 0, 0, 1, 1, 2, 3, 0, 4, 6, rep(0, 10))
  k <- gl(2, 10)
  for (family in c("Poisson", "GPD", "NB1")) {
    f <- lkdreg(y ~ 1, formula.zi = ~ k, family = family)
    expect_identical(f$convergence, 7L, info = family)
    expect_true(is.na(vcov(f)["zi:k2", "zi:k2"]), info = family)
    expect_true(is.finite(vcov(f)["(Intercept)", "(Intercept)"]), info = family)
  }
})

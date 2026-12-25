# Regime decision, support ends and support-change kinks of the truncated model

engine <- function(par, y, code = 3L) {
  one <- matrix(1, 1, 1)
  lagrangereg:::lkd_fit_cpp(par, y, one, one, 0, code, 0L, -1L, 0L, 1e-10, 1e-8, FALSE)
}

test_that("the truncated regime holds for every phi below phi_min", {
  for (d in c(2^-53, 1e-15, 5e-13)) {
    phi <- 1 - d
    expect_true(lagrangereg:::uses_truncation("GPD", "auto", NULL, phi, 0))
    expect_false(lagrangereg:::uses_truncation("GPD", "auto", NULL, 1 + 2 * d, 0))
  }
  # phi_min(0.4) = 5 / 3, rounded: the regimes meet between two consecutive doubles at most
  beta <- 0.4
  phi <- 1 / (1 - beta) * (1 + (-4:4) * 2^-52)
  trunc <- lagrangereg:::uses_truncation("LKD", "auto", NULL, phi, rep(beta, 9))
  expect_identical(sort(trunc, decreasing = TRUE), trunc)
  expect_identical(trunc[c(1, 9)], c(TRUE, FALSE))
  # A law that is not truncated has no support end
  law <- lagrangereg:::count_moments("GPD", "auto", NULL, rep(3, 2), c(1 - 1e-15, 1), 0, 0)
  expect_identical(is.na(law$last), c(FALSE, TRUE))
})

test_that("the likelihood has the exact support end next to a support change", {
  # phi within a few units in the last place of the value where the count m enters the support
  P <- rbind(
    c(7.9925859392164433, -21.390697686131023, -1.62992663600163223, 2958),
    c(7.8613180685635147, -21.138937546140784, -1.75823146894593019, 2594),
    c(7.9529416252649776, -21.146309328047721, -3.37033055293771655, 2843),
    c(3.1745446530328150, -10.634008211426824, 0.14514089084097836, 23)
  )
  for (i in seq_len(nrow(P))) {
    par <- P[i, 1:3]
    ref <- lagrangedist::dlkd(P[i, 4], exp(par[1]), exp(par[2]), plogis(par[3]), log = TRUE, truncate = TRUE)
    expect_lt(ref, -50)
    expect_equal(engine(par, as.integer(P[i, 4]))$ll, ref, tolerance = 1e-9)
  }
  # At mu = 1.936, phi = 0.001023424, beta = 0 the count 2 has just entered: log p(1) = -5.346
  law <- lagrangereg:::lkd_law_cpp(1.9360180025329272, 0.001023424, 0, TRUE, -1L)
  expect_equal(law$last, 2)
  expect_equal(law$mean, 2 - exp(-5.346131168784), tolerance = 1e-6)
})

test_that("the moments of a law with a huge support are finite and prompt", {
  time <- system.time(
    law <- lagrangereg:::lkd_law_cpp(8.9881396955307907e-06, 1.8345042126062543e+09, -2.2882187363921485e+09, TRUE, 0L)
  )[["elapsed"]]
  expect_lt(time, 2)
  expect_true(is.finite(law$mean) && is.finite(law$var))
  expect_equal(law$mean, 8.9881396955307907e-06, tolerance = 1e-4)
})

test_that("score and Hessian of the truncated model are exact next to a support change", {
  skip_if_not_installed("numDeriv")
  # The last factor of the largest count is 1e-16 to 1e-14 here; Hessians from 120-digit differences
  P <- rbind(
    c(1.3115655948164386, -1.4581422243199633, 2.1972245773362196, 5),
    c(1.61022560759016597, -0.36899367268838773, 2.19722457733621956, 7),
    c(1.5502387171106922, -0.9836446110718321, 2.1972245773362196, 2),
    c(-0.45499051348290148, -0.76318564429242741, -13.81550955796377345, 0)
  )
  H <- rbind(
    c(-18.3140207513, -2.84394469492, -2.78101723574, 5.39901834218e-05, -0.393648555937, -0.324384999573),
    c(-6.1692031697140, -1.2614071768614, -1.1145749699604, -0.0577691664194, -0.2125016920080, -0.1191954013135),
    c(-4.2414307907501, 3.9648248948431, 0.8301242872884, -0.3682009174605, -0.2179248513146, -0.0931268298489),
    c(-0.843106929656, 1.07733392143, 2.57161603965e-13, 1.04599465206, 4.74784654927e-13, -1.30211737760e-13)
  )
  for (i in seq_len(nrow(P))) {
    h <- engine(P[i, 1:3], as.integer(P[i, 4]))$hess
    expect_equal(h[lower.tri(h, TRUE)], H[i, ], tolerance = 1e-9)
  }
  for (p in list(list(c(1.1, -0.4, -0.5), 2L), list(c(7.3, 0.2, 0.4), 1480L))) {
    e <- engine(p[[1]], p[[2]])
    expect_equal(as.vector(e$grad), numDeriv::grad(function(q) engine(q, p[[2]])$ll, p[[1]]), tolerance = 1e-6)
    expect_equal(e$hess, numDeriv::jacobian(function(q) engine(q, p[[2]])$grad, p[[1]]), tolerance = 1e-6)
  }
})

test_that("a maximum where the supports of two groups change together is found", {
  d <- data.frame(y = rep(rep(0:3, 2), c(22, 66, 62, 0, 2, 31, 59, 58)), g = factor(rep(1:2, each = 150)))
  f <- lkdreg(y ~ g, ~g, data = d)
  expect_equal(f$convergence, 5L)
  expect_gte(f$logLik, -320.014977 - 1e-6)
  expect_true(all(is.na(vcov(f))))
  # A count above mu enters both supports at the solution
  mu <- exp(f$linear.predictors)[c(1, 200)]
  phi <- f$phi[c(1, 200)]
  b <- f$beta[1]
  ratio <- vapply(1:2, function(i) {
    m <- 2:9
    m <- m[m > mu[i]]
    min(abs(phi[i] / ((1 - b) * ((m - mu[i]) / (b + (1 - b) * m))^2) - 1))
  }, 0)
  expect_lt(max(ratio), 1e-9)
  # No point in a neighborhood is higher
  set.seed(1)
  X <- cbind(1, d$g == 2)
  ll <- function(p) {
    lagrangereg:::lkd_fit_cpp(p, d$y, X, X, rep(0, nrow(d)), 3L, 0L, -1L, 0L, 1e-10, 1e-8, FALSE)$ll
  }
  near <- replicate(300, ll(as.vector(f$par) + 10^runif(1, -7, -1) * rnorm(5)))
  expect_lt(max(near, na.rm = TRUE), f$logLik + 1e-9)
})

test_that("fits next to support changes end at a stationary point or a verified kink", {
  d <- data.frame(y = rep(rep(0:3, 2), c(12, 75, 63, 0, 5, 29, 58, 58)), g = factor(rep(1:2, each = 150)))
  f <- lkdreg(y ~ g, ~g, data = d)
  expect_equal(f$convergence, 5L)
  expect_gte(f$logLik, -311.9153337 - 1e-6)
})

test_that("a ridge of the truncated log-likelihood has code 6, not 0", {
  # With support {0, 1, 2} the law has two free probabilities and three parameters
  y <- rep(0:2, c(32, 76, 27))
  f <- lkdreg(y ~ 1, data = data.frame(y))
  expect_equal(f$convergence, 6L)
  expect_equal(f$logLik, sum(table(y) * log(table(y) / length(y))), tolerance = 1e-8)
  # The ridge involves the three parameters: none is identified
  expect_true(all(is.na(vcov(f))))
})

# Small samples with many local maxima separated by support changes
small <- list(
  data.frame(
    y = c(1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 2, 1, 1, 0, 1,
          1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 2, 1, 2, 1, 0, 1, 0, 1, 1, 1, 0),
    x = c(0.3, 0.3, -0.8, -0.5, -1.1, -1.3, -0.2, -1.2, 1.2, 1.9, -0.3, -1.9, -1.6, 0.3, -1.1, -0.4, -0.6, -0.9,
          -2.3, -1.6, -1.1, -1.5, -0.8, 0.3, 1.1, -0.2, 1.9, -1.4, 0.6, 1.9, -0.5, -0.4, -0.1, -0.3, -1.2, 0.4,
          0.4, -0.6, 0.7, -0.8, -1.6, -0.3, -1.4, -1.7, 1.2, 0.6, -1.2, -0.6, 0.8, -0.3, -0.2, 0.4, 1.5, 1.3, 1.4,
          1, 0.3, 0.4, 0.7, -0.3, 0.6, -0.4, 1.1)
  ),
  data.frame(
    y = c(1, 0, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 0, 1, 1, 1,
          1, 1, 1, 1, 0, 0, 0, 2, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 1,
          1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 2, 1, 1, 1, 0, 1),
    x = c(-0.8, -1, 0.5, 0.4, -0.7, 0.3, 1.6, 1.4, -1.3, 0.2, 1.2, 0.8, -1.3, -0.7, -0.6, -0.2, 0.1, 0.3, -0.7,
          0.7, -0.5, 0.1, -0.5, 0.1, 1.7, -0.3, -1.3, -1, -2.3, 0.3, 0.2, 0.3, 1, -1.1, 0.4, -1, -0.9, -1.6, -0.5,
          0.8, -1.5, 1.3, -0.5, -1.1, -0.9, -1.2, -0.6, -0.5, -0.3, 0.6, 0.7, 1.1, -1.5, -1, -1.9, -1, 1.6, 0.4,
          1.2, -0.6, 0.8, 0.4, -1.3, 1.4, 0.7, -0.5, 0.4, 0.3, -1.4, -0.1, 2, -0.6, 0.4, 1, -1, 0.4, -0.6, -2.7,
          0.2, 1.2, -0.8, -0.3, 0.6, 1.1, -0.2)
  )
)

test_that("the search goes on towards beta = 1 from a maximum at a support change", {
  f <- suppressWarnings(lkdreg(y ~ x, ~x, data = small[[1]]))
  expect_gte(f$logLik, -33.63393)
  f <- suppressWarnings(lkdreg(y ~ x, ~x, data = small[[2]], regime = "truncated"))
  expect_gte(f$logLik, -46.70055)
  # Never below a submodel
  g <- suppressWarnings(lkdreg(y ~ x, ~x, data = small[[2]], family = "GPD", regime = "truncated"))
  expect_gte(f$logLik, g$logLik - 1e-9)
})

test_that("methods accept the standard arguments of their generics", {
  d <- data.frame(y = c(0, 1, 2, 3, 1, 0, 2, 5, 3, 1), x = 1:10, z = c(1, 0, 2, 1, 0, 3, 1, 2, 0, 1))
  f <- lkdreg(y ~ x + z, data = d, family = "Poisson")
  expect_identical(vcov(f, complete = FALSE), vcov(f))
  expect_identical(coef(f, complete = TRUE), coef(f))
  expect_identical(nobs(f, use.fallback = TRUE), nobs(f))
  expect_identical(logLik(f, REML = FALSE), logLik(f))
  expect_identical(summary(f, correlation = FALSE), summary(f))
  expect_identical(predict(f, se.fit = FALSE), predict(f))
  expect_identical(predict(f, newdata = d, na.action = na.pass), predict(f, newdata = d))
  expect_identical(fitted(f, foo = 1), fitted(f))
  expect_output(print(f, foo = 1), "Family")
  # Requests for results that are not available
  expect_error(predict(f, se.fit = TRUE), "not available")
  expect_error(predict(f, interval = "confidence"), "not available")
  expect_error(predict(f, newdata = rbind(d, NA), na.action = na.omit), "not available")
  expect_error(summary(f, correlation = TRUE), "not available")
  expect_error(logLik(f, REML = TRUE), "not available")
  # Names close to an argument of the method
  expect_error(predict(f, nwdata = d), "did you mean `newdata`")
  expect_error(residuals(f, sed = 1), "did you mean `seed`")
  expect_error(vcov(f, tpe = "sandwich"), "did you mean `type`")
  expect_error(coef(f, wht = "mean"), "did you mean `what`")
  expect_error(print(f, digts = 3), "did you mean `digits`")
  expect_error(wormplot(f, sed = 1, plot = FALSE), "did you mean `seed`")
  expect_error(scoring.rules(f, nwdata = d), "did you mean `newdata`")
  expect_error(local.influence(f, tpe = 1), "did you mean `type`")
  expect_identical(predict(f, typ = "link"), predict(f, type = "link"))
})

test_that("tests of car work on the fits", {
  skip_if_not_installed("car")
  set.seed(1)
  d <- data.frame(x = rnorm(80), z = rnorm(80))
  d$y <- rnbinom(80, mu = exp(1 + 0.2 * d$x), size = 3)
  f <- lkdreg(y ~ x + z, data = d, family = "GPD")
  wald <- car::linearHypothesis(f, "x = 0")
  expect_equal(wald$Chisq[2], unname(coef(f)["x"]^2 / vcov(f)["x", "x"]))
  expect_equal(car::deltaMethod(f, "x / z")$Estimate, unname(coef(f)["x"] / coef(f)["z"]))
})

test_that("lagrangereg.control checks its arguments", {
  for (v in list(NA, -1, 0, 2.5, "a", c(1, 2), 1e10, NULL)) {
    expect_error(lagrangereg.control(maxit = v), "`maxit` must be")
  }
  for (v in list(NA, -1, 0, "a", Inf)) {
    expect_error(lagrangereg.control(reltol = v), "`reltol` must be")
    expect_error(lagrangereg.control(gradtol = v), "`gradtol` must be")
  }
  expect_error(lagrangereg.control(n.threads = 0), "`n.threads` must be")
  expect_error(lagrangereg.control(trace = NA), "`trace` must be")
  expect_identical(lagrangereg.control(maxit = 20)$maxit, 20L)
})

# Truncated counts up to 2 whose log-likelihood increases as beta -> 1
limit_data <- function(which) {
  if (which == 1L) {
    d <- data.frame(
      y = c(0, 0, 1, 1, 1, 1, 0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 1,
      1, 0, 0, 1, 0, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0, 0, 1, 0, 1, 1, 1, 0, 1, 0, 1, 1, 1, 1, 0, 0,
      1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1,
      0, 0, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 0, 1),
      x = c(0.550, 1.055, 1.635, 1.031, -0.084, -0.131, -0.500, -0.162, 1.725, -1.321, 1.285, 0.486,
      0.967, 0.220, -0.033, 0.605, 1.786, 1.111, 2.025, 1.433, 0.178, -0.299, 0.039, 0.410,
      -1.185, -0.307, -0.571, 0.848, 2.356, 0.170, -0.193, 0.614, 2.303, 0.682, 0.391, -1.343,
      2.086, -0.682, 1.390, -0.309, -0.254, 2.455, -0.776, 0.558, -1.031, 1.095, -0.608, 0.701,
      -0.207, -0.659, -0.055, -0.554, 0.297, 1.090, -1.182, 0.919, 1.305, 0.313, 0.064, -1.291,
      0.352, -0.512, 0.426, -0.177, -1.008, 0.322, -0.497, 0.944, 1.024, -0.280, 0.419, 1.338,
      -1.253, 0.394, 0.129, 1.008, 0.193, -0.980, 0.294, -0.653, -1.571, 1.007, -0.177, 0.360,
      -0.565, -0.088, -1.389, -1.168, -0.047, -1.367, 1.003, 0.194, 0.229, -0.218, 0.187, 0.296,
      -0.664, 0.460, 0.736, -0.070, -0.097, 0.706, -1.545, -0.605, -0.495, -2.748, -0.810,
      0.616, 1.556, 0.349, -0.332, -1.024, -0.381, 1.254, -0.838)
    )
  } else {
    d <- data.frame(
      y = c(0, 1, 1, 1, 0, 1, 1, 1, 0, 1, 0, 0, 0, 1, 1, 2),
      x = c(-1.453, -1.967, -1.331, -0.321, 0.424, -0.970, -0.556, -1.274, 0.471, 0.454, -1.984,
      1.971, 1.293, -0.469, 1.046, 2.546)
    )
  }
  d
}

test_that("a fit on the way to beta = 1 has code 7 and the value of the limit law", {
  # Law on {0, 1, 2} with P(1) / P(0) = u and P(2) / P(1) = (u + k)+ / 2
  limit_ll <- function(q, d) {
    u <- exp(q[1] + q[2] * d$x)
    s <- pmax(u + q[3] + q[4] * d$x, 0) / 2
    sum(ifelse(d$y > 0, log(u), 0) + ifelse(d$y == 2, log(s), 0) - log(1 + u + u * s))
  }
  d <- limit_data(1L)
  f <- suppressWarnings(lkdreg(y ~ x, ~x, data = d, family = "LKD", regime = "truncated"))
  best <- -Inf
  for (k in c(0.1, 1, 3)) for (s in c(-1, 0, 1)) {
    o <- optim(c(0, 0, k, s), function(q) max(-1e10, limit_ll(q, d)), method = "Nelder-Mead",
               control = list(fnscale = -1, maxit = 20000, reltol = 1e-14))
    if (o$value > best) {
      best <- o$value
      q <- o$par
    }
  }
  expect_equal(f$logLik, best, tolerance = 1e-8)
  expect_identical(as.integer(f$convergence), 7L)
  expect_true(f$at.bound)
  se <- sqrt(diag(f$vcov))
  expect_true(all(is.na(se[c(1, 3, 4, 5)])))
  # The slope of the mean has the standard error of the limit law
  # Steps short of the kinks of the limit law, the nearest at 3e-4
  H <- numDeriv::hessian(function(p) limit_ll(p, d), q, method.args = list(d = 5e-5, eps = 5e-5))
  expect_equal(unname(se[2]), sqrt(solve(-H)[2, 2]), tolerance = 1e-3)
})

test_that("a kink at the bound of the shape predictor is a limit, not a maximum", {
  d <- limit_data(2L)
  f <- suppressWarnings(lkdreg(y ~ x, ~x, data = d, family = "LKD", regime = "truncated"))
  expect_equal(unname(f$par[5]), 30)
  expect_identical(as.integer(f$convergence), 7L)
  expect_true(f$at.bound)
  expect_true(all(is.na(f$vcov)))
})

test_that("vcov() and summary() honor vcov.type", {
  set.seed(3)
  d <- data.frame(x = rnorm(120))
  d$y <- rnbinom(120, mu = exp(0.5 + 0.3 * d$x), size = 2)
  f <- lkdreg(y ~ x, data = d, family = "GPD")
  g <- lkdreg(y ~ x, data = d, family = "GPD", control = lagrangereg.control(vcov.type = "sandwich"))
  expect_equal(vcov(f, vcov.type = "sandwich"), vcov(g))
  expect_gt(max(abs(vcov(f) / vcov(g) - 1)), 1e-3)
  expect_equal(coef(summary(f, vcov.type = "sandwich")), coef(summary(g)))
  expect_error(summary(f, vcov = vcov(g)), "vcov.type")
  expect_error(vcov(f, type = "observed", vcov.type = "sandwich"), "differ")
})

test_that("na.action in predict() concerns the predictors only", {
  set.seed(3)
  d <- data.frame(x = rnorm(60))
  d$y <- rpois(60, exp(0.5 + 0.3 * d$x))
  f <- lkdreg(y ~ x, data = d, family = "GPD")
  n <- d
  n$y[2] <- NA
  expect_equal(predict(f, newdata = n, na.action = na.omit), predict(f, newdata = d))
  n$x[3] <- NA
  expect_error(predict(f, newdata = n, na.action = na.omit))
})

test_that("the search continues from a kink for large totals", {
  d <- data.frame(
    y = c(57, 57, 87, 66, 68, 54, 82, 69, 53, 61, 59, 69, 71, 72, 87, 57, 60, 86, 85, 76, 66, 104, 89),
    x = c(0.2, 1.1, 2.4, 1, 0, 0.2, 1.4, 0.4, 0.1, 0.8, 0.2, 0.6, 0.1, 1.2, 1.5, 0.1, 0.8, 2.4, 1.1,
          1.8, 1.1, 1.4, 2.1)
  )
  f <- suppressWarnings(lkdreg(y ~ 1, ~x, data = d, family = "LKD"))
  # A lower local maximum at another support change has -90.9817
  expect_gt(f$logLik, -88.8799)
  expect_identical(as.integer(f$convergence), 5L)
})

test_that("a search that meets predictors above the range of exp() ends at a verified point", {
  set.seed(10)
  x <- rnorm(30)
  z <- rnorm(30)
  y <- rpois(30, exp(-1 + 0.4 * x))
  f <- lkdreg(y ~ x, formula.zi = ~1, family = "LKD")
  expect_equal(f$convergence, 7L)
  expect_gte(f$logLik, -17.3974551425 - 1e-6)
  expect_true(all(abs(coef(f)) <= 300))
})

test_that("a truncation point at the end of the int range does not change a fit", {
  set.seed(3)
  y <- rnbinom(40, 2, mu = 3)
  f <- lkdreg(y ~ 1, family = "GPD")
  expect_equal(f$convergence, 0L)
  g <- lkdreg(y ~ 1, family = "GPD", t.cap = .Machine$integer.max)
  expect_equal(g$convergence, 0L)
  expect_equal(g$logLik, f$logLik, tolerance = 1e-10)
  expect_equal(coef(g), coef(f), tolerance = 1e-6)
})

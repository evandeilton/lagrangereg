# Independent maximum: best of several nlminb() runs on an R-level negative log-likelihood
best_nlminb <- function(starts, nll, ...) {
  runs <- lapply(starts, function(s) {
    nlminb(s, nll, control = list(iter.max = 500, eval.max = 1000, rel.tol = 1e-13), ...)
  })
  -min(vapply(runs, `[[`, 0, "objective"))
}
finite_or <- function(v, big = 1e10) if (is.finite(v)) v else big

# Log-likelihood recomputed from the coefficients reported by the fit
loglik_at <- function(f, y, size = NULL) {
  if (inherits(f, "qpdreg")) {
    p <- plogis(drop(f$X %*% coef(f, "mean")))
    return(sum(lagrangedist::dqpd2(y, size, p, f$s, f$r, log = TRUE)))
  }
  mu <- exp(drop(f$X %*% coef(f, "mean")))
  beta <- rep_len(f$beta, length(y))
  phi <- rep_len(f$phi, length(y))
  if (is.null(f$formula.zi)) {
    trunc <- phi * (1 - beta) < 1
    return(sum(mapply(function(...) lagrangedist::dlkd(..., log = TRUE),
                      y, mu, phi, beta, truncate = trunc)))
  }
  sum(lagrangedist::dzilkd(y, mu, phi, beta, rep_len(f$pi, length(y)), log = TRUE))
}

sim_dgp2 <- function(seed) {
  set.seed(seed)
  m <- 250L
  x1 <- runif(m, -1, 1)
  x2 <- rbinom(m, 1, 0.5)
  y <- lagrangedist::rqbd2(m, 15, plogis(0.6 * x1 - 0.5 * x2), -0.012)
  data.frame(y, f = 15L - y, x1, x2)
}

sim_zilkd <- function(seed, n) {
  set.seed(seed)
  x <- rnorm(n)
  y <- lagrangedist::rzilkd(n, mu = exp(1.3 + 0.4 * x), phi = 2.5, beta = 0.3, pi = 0.3)
  data.frame(y, x)
}

test_that("QPD-II is never below its nested submodels and matches a direct maximization", {
  for (seed in 1:3) {
    d <- sim_dgp2(seed)
    q <- qpdreg(cbind(y, f) ~ x1 + x2, data = d, link.s = "identity")
    u <- qpdreg(cbind(y, f) ~ x1 + x2, data = d, family = "QPD2",
                link.s = "identity", link.r = "identity")
    b <- qpdreg(cbind(y, f) ~ x1 + x2, data = d, family = "BetaBinomial")
    expect_gte(u$logLik, q$logLik - 1e-6)
    expect_gte(u$logLik, b$logLik - 1e-6)
    nll <- function(t) {
      p <- plogis(drop(u$X %*% t[1:3]))
      finite_or(suppressWarnings(-sum(lagrangedist::dqpd2(d$y, 15L, p, t[4], t[5], log = TRUE))))
    }
    starts <- lapply(c(-0.008, 0.002, 0.008), function(e) unname(c(q$par[1:3], q$par[4] - e / 2, e)))
    # nlminb() can stop short of a wall, so the search is also started at the reported solution
    starts <- c(starts, list(unname(u$par)))
    expect_lt(abs(u$logLik - best_nlminb(starts, nll)), 1e-4)
    expect_equal(u$logLik, loglik_at(u, d$y, 15L), tolerance = 1e-10)
    expect_gte(unname(u$par[5]), 0)
  }
})

test_that("ZILKD in the full regime reaches the direct maximum of the observed likelihood", {
  for (seed in 1:3) {
    d <- sim_zilkd(seed, 1000L)
    f <- lkdreg(y ~ x, formula.zi = ~1, data = d, family = "LKD", regime = "full")
    g <- lkdreg(y ~ x, formula.zi = ~1, data = d, family = "GPD", regime = "full")
    g0 <- lkdreg(y ~ x, data = d, family = "GPD", regime = "full")
    # phi (1 - beta) = 1 + exp(p[3]) keeps the search inside the full domain
    nll <- function(p) {
      b <- plogis(p[4])
      finite_or(-sum(lagrangedist::dzilkd(d$y, exp(p[1] + p[2] * d$x), (1 + exp(p[3])) / (1 - b),
                                          b, plogis(p[5]), log = TRUE)))
    }
    ref <- best_nlminb(lapply(c(-5, -1, 0.5), function(e) c(1.3, 0.4, log(0.75), e, -0.85)), nll,
                       lower = c(-5, -5, -25, -14, -12), upper = c(5, 5, 5, 6, 6))
    expect_lt(abs(f$logLik - ref), 1e-4)
    expect_gte(f$logLik, g$logLik - 1e-6)
    expect_gte(g$logLik, g0$logLik - 1e-6)
    expect_equal(f$logLik, loglik_at(f, d$y), tolerance = 1e-9)
  }
})

test_that("LKD is never below GPD and NB1 in either regime", {
  for (seed in 1:4) {
    set.seed(seed)
    x <- rnorm(200)
    d <- data.frame(x, y = lagrangedist::rlkd(200, exp(1.2 + 0.4 * x), 0.5, 0.25, truncate = TRUE))
    f <- lkdreg(y ~ x, data = d)
    expect_gte(f$logLik, lkdreg(y ~ x, data = d, family = "GPD")$logLik - 1e-6)
    expect_gte(f$logLik, lkdreg(y ~ x, data = d, family = "NB1")$logLik - 1e-6)
    expect_equal(f$logLik, loglik_at(f, d$y), tolerance = 1e-9)
  }
})

test_that("truncated GPD with small means reaches the interior maximum", {
  set.seed(1)
  x <- rnorm(4000, -1, 0.5)
  y <- lagrangedist::rlkd(4000, mu = exp(x), phi = 0.4, beta = 0, truncate = TRUE)
  f <- lkdreg(y ~ x, family = "GPD", regime = "truncated", data = data.frame(x, y))
  expect_equal(f$convergence, 0L)
  expect_gte(f$logLik, -2775.6264)
  expect_true(all(is.finite(summary(f)$coefficients[, "Std. Error"])))
})

test_that("a maximum on the wall has code 4 and undefined standard errors for phi and beta", {
  # Overdispersed NB1 data at a large scale: the full-regime maximum has phi (1 - beta) = 1
  set.seed(1)
  x <- rnorm(200)
  y <- as.integer(100 * rnbinom(200, 2, mu = exp(1 + 0.3 * x)))
  f <- lkdreg(y ~ x, data = data.frame(x, y), regime = "full")
  expect_equal(f$convergence, 4L)
  expect_match(f$message, "wall")
  expect_equal(unname(f$phi[1] * (1 - f$beta[1])), 1, tolerance = 1e-4)
  se <- summary(f)$coefficients[, "Std. Error"]
  expect_true(all(is.finite(se[1:2])))
  expect_true(all(is.na(se[3:4])))
  expect_identical(unname(is.na(diag(vcov(f)))), c(FALSE, FALSE, TRUE, TRUE))
  expect_output(print(summary(f)), "Message: maximum on a wall")
  expect_output(print(f), "Convergence code 4")
  expect_warning(local.influence(f), "convergence code 4")
})

test_that("a maximum at a support change has code 5 and no standard errors", {
  set.seed(303)
  x <- rnorm(400)
  z <- rbinom(400, 1, 0.5)  # unused covariate; keeps the random stream of the design
  y <- lagrangedist::rlkd(400, exp(1.2 + 0.4 * x), 0.5, 0, truncate = TRUE)
  f <- lkdreg(y ~ x, data = data.frame(y, x))
  expect_gte(f$logLik, -670.2795)
  expect_equal(f$convergence, 5L)
  expect_true(all(is.na(vcov(f))))
})

test_that("QPD-II at r = 0 has the standard errors of the QBD-II fit", {
  # r is the coordinate removed, so the information left is that of the model with r = 0
  for (seed in c(1, 4, 6, 7, 8)) {
    d <- sim_dgp2(seed)
    u <- qpdreg(cbind(y, f) ~ x1 + x2, data = d, family = "QPD2",
                link.s = "identity", link.r = "identity")
    q <- qpdreg(cbind(y, f) ~ x1 + x2, data = d, family = "QBD2", link.s = "identity")
    expect_equal(u$convergence, 6L)
    expect_equal(which(u$wald$dropped), 5L)
    expect_equal(unname(sqrt(diag(vcov(u)))[1:3]), unname(sqrt(diag(vcov(q)))[1:3]),
                 tolerance = 1e-8)
  }
})

test_that("QPD-II at r = 0 with identity links has code 6", {
  codes <- integer(0)
  for (seed in 1:8) {
    d <- sim_dgp2(seed)
    u <- qpdreg(cbind(y, f) ~ x1 + x2, data = d, family = "QPD2",
                link.s = "identity", link.r = "identity")
    codes <- c(codes, u$convergence)
    if (u$convergence == 6L) {
      expect_lt(u$par[5], 1e-3)
      se <- summary(u)$coefficients[, "Std. Error"]
      expect_true(all(is.finite(se[1:3])))
      expect_true(all(is.na(se[4:5])))
    }
  }
  expect_true(6L %in% codes)
  expect_true(all(codes %in% c(4L, 6L)))
})

test_that("a shape parameter running to its limit has code 7", {
  d <- sim_zilkd(1, 1000L)
  codes <- vapply(1:6, function(seed) {
    set.seed(seed)
    d$y <- lagrangedist::rlkd(1000L, exp(1 + 0.3 * d$x), 1.6, 0)
    f <- lkdreg(y ~ x, data = d)
    g <- lkdreg(y ~ x, data = d, family = "GPD")
    expect_gte(f$logLik, g$logLik - 1e-6)
    if (f$convergence == 7L) {
      expect_true(is.na(vcov(f)[4, 4]))
      # The other standard errors are those of the limiting model
      expect_equal(unname(diag(vcov(f))[1:3]), unname(diag(vcov(g))), tolerance = 1e-3)
    }
    f$convergence
  }, 0L)
  expect_true(7L %in% codes)
  expect_true(all(codes %in% c(0L, 7L)))
})

test_that("counts scaled by 1e5 are fitted, never below NB1", {
  set.seed(1)
  x <- rnorm(200)
  y <- as.integer(1e5 * rnbinom(200, 2, mu = exp(1 + 0.3 * x)))
  d <- data.frame(x, y)
  f <- lkdreg(y ~ x, data = d)
  expect_true(f$convergence %in% c(0L, 5L))
  expect_gte(f$logLik, lkdreg(y ~ x, data = d, family = "NB1")$logLik - 1e-6)
})

test_that("inadmissible starts and iteration limits are reported", {
  d <- sim_zilkd(2, 200L)
  X <- cbind(1, d$x)
  e <- lagrangereg:::lkd_fit_cpp(c(1, 0, 40), as.integer(d$y), X, X[, 1, drop = FALSE], rep(0, 200),
                                 1L, 0L, -1L, 50L, 1e-10, 1e-8, FALSE)
  expect_false(e$valid)
  expect_equal(e$convergence, 2L)
  expect_warning(f <- lkdreg(y ~ x, data = d, family = "GPD", control = lagrangereg.control(maxit = 1L)),
                 "code 1")
  expect_equal(f$convergence, 1L)
  expect_true(all(is.na(vcov(f))))
})

test_that("engine derivatives agree with numerical differentiation", {
  skip_if_not_installed("numDeriv")
  check <- function(engine, par) {
    ll <- function(p) engine(p)$ll
    gr <- function(p) as.vector(engine(p)$grad)
    args <- list(d = 1e-3, r = 6, eps = 1e-4)
    e <- engine(par)
    H <- numDeriv::jacobian(gr, par, method.args = args)
    s <- sqrt(abs(diag(H)))
    g <- numDeriv::grad(ll, par, method.args = args)
    expect_lt(max(abs(g - e$grad) / pmax(abs(g), s)), 1e-6)
    expect_lt(max(abs(H - e$hess) / outer(s, s)), 1e-5)
  }
  set.seed(11)
  n <- 60L
  X <- cbind(1, rnorm(n))
  V <- cbind(1, rnorm(n))
  Z <- matrix(1, n, 1)
  o <- rnorm(n, 0, 0.1)
  y <- rnbinom(n, 2, mu = exp(1 + 0.3 * X[, 2]))
  y[1:12] <- 0L
  # Wall distances 0.02 (near the wall) and 0.5 for the LKD
  count <- list(list(0L, c(1, 0.3)), list(1L, c(1, 0.3, 0.6)), list(2L, c(1, 0.3, 0.5)),
                list(3L, c(1, 0.3, log1p(exp(-0.5)) + 0.02, -0.5)),
                list(3L, c(1, 0.3, log1p(exp(0.7)) + 0.5, 0.7)))
  for (m in count) {
    check(function(p) lagrangereg:::lkd_fit_cpp(p, y, X, Z, o, m[[1]], 1L, -1L, 0L, 1e-10, 1e-8, FALSE),
          m[[2]])
    k <- length(m[[2]])
    check(function(p) lagrangereg:::zilkd_fit_cpp(p[1:k], p[-(1:k)], y, X, Z, V, o, m[[1]], 1L, -1L,
                                                  0L, 1e-10, 1e-8, 0L, FALSE),
          c(m[[2]], -1, 0.4))
  }
  size <- rep(c(8L, 12L), length.out = n)
  yb <- rbinom(n, size, plogis(0.2 + 0.4 * X[, 2]))
  for (link in 0:2) {
    check(function(p) lagrangereg:::qpd2_fit_cpp(p, yb, size, X, Z, o, 3L, link, 2L, 0L, 1, 0L,
                                                 1e-10, 1e-8, FALSE, FALSE), c(0.2, 0.4, 0.01, 0.03))
  }
})

test_that("score and Hessian of the LKD keep their accuracy at large means", {
  # Rows: y; intercept, slope, eta.phi, eta.beta. Gradient and lower triangle of the Hessian from 60 digits.
  # The last two cases are truncated laws, whose moments use the quadrature.
  X <- cbind(1, c(-0.5, 0, 0.5, 1))
  cases <- list(
    list(y = c(95870L, 100420L, 105790L, 110030L), par = c(11.5, 0.1, 1.5, -5),
         grad = c(1465.0903946007624, 212.66930239787822, 10.98823112336238, -5.0010532538554491e-7),
         hess = c(-88928.252505110935, -25220.797719337241, -1468.1023564683737, 0.00011594882465284203,
                  -34918.431340351359, -212.26390191120712, 2.7573171047497957e-6, -13.052686720628718,
                  1.1052367567975806e-6, -9.951900642638425e-7)),
    list(y = c(1015L, 1068L, 1120L, 1190L), par = c(7, 0.1, 1.25, -7),
         grad = c(-30.525615256503473, -6.5736891965034125, -1.5608925475724536, -1.0746943915517819e-8),
         hess = c(-1321.454940511216, -369.70113441307957, 33.204627974778048, -3.3926604832748475e-7,
                  -514.85308216333812, 7.2628739408254032, -9.2898605533611055e-8, -0.42250993902563353,
                  4.1747849434514231e-9, -2.1479201345603881e-8)),
    list(y = c(10200L, 10320L, 10500L, 10680L), par = c(9.25, 0.03125, -0.5, -5),
         grad = c(-414.34287169730255, -111.24682014492589, -0.6738983744779249, -2.6054423392550841e-7),
         hess = c(-68930.412743684944, -17903.657510117687, 414.07963165114951, -1.8752151676016981e-5,
                  -26199.247478263019, 111.16802865138278, -4.3813509311112823e-6, -1.3127529119888107,
                  4.2651328738039006e-8, -5.1847277805172515e-7)),
    list(y = c(1030L, 1070L, 1085L, 1130L), par = c(7, 0.0625, -0.5, -4),
         grad = c(-235.19077479045793, -72.277521451941178, 1.9732632615617992, -3.6989844667875528e-6),
         hess = c(-7218.9636021855575, -1940.872296487358, 231.59306816103226, 0.00041874266325944913,
                  -2776.663754035393, 70.91282721544241, 0.00017914025324912489, -3.8458005461201401,
                  -7.6159387718999422e-6, -7.2981677145085743e-6))
  )
  for (v in cases) {
    e <- lagrangereg:::lkd_fit_cpp(v$par, v$y, X, X[, 1, drop = FALSE], numeric(4), 3L, 0L, -1L, 0L, 1e-10, 1e-8, FALSE)
    expect_lt(max(abs(as.vector(e$grad) / v$grad - 1)), 1e-11)
    expect_lt(max(abs(e$hess[lower.tri(e$hess, TRUE)] / v$hess - 1)), 1e-11)
  }
})

test_that("reference maxima are reached on published data sets", {
  skip_if_not_installed("AER")
  skip_if_not_installed("gamlss.data")
  e <- new.env()
  data("DoctorVisits", package = "AER", envir = e)
  fm <- visits ~ gender + age + income + illness + reduced + health + private + freepoor +
    freerepat + nchronic + lchronic
  fit <- function(k, zi) {
    lkdreg(fm, formula.zi = zi, data = e$DoctorVisits, family = k, regime = "full")
  }
  zi <- ~ illness + reduced + health + age
  zigp <- fit("GPD", zi)
  zilkd <- fit("LKD", zi)
  expect_gte(zilkd$logLik, -3155.05)
  expect_gte(zilkd$logLik, zigp$logLik - 1e-6)
  expect_gte(zigp$logLik, fit("GPD", NULL)$logLik - 1e-6)

  data("aep", package = "gamlss.data", envir = e)
  a <- as.data.frame(e$aep)
  a$inap <- a$y[, 1]
  a$app <- a$y[, 2]
  fa <- cbind(inap, app) ~ ward + year + loglos + sex + age
  q <- qpdreg(fa, data = a, family = "QPD2", link.r = "log")
  expect_gte(q$logLik, -2260.13)
  expect_gte(q$logLik, qpdreg(fa, data = a, family = "QBD2")$logLik - 1e-6)
  expect_gte(q$logLik, qpdreg(fa, data = a, family = "BetaBinomial")$logLik - 1e-6)
})

test_that("QPD-II with identity links reaches a maximum on a face far from the QBD-II fit", {
  # No zero among the counts: the maximum has P(0) = 0, with r about 13.5
  y <- rep(1:8, c(3, 7, 6, 4, 6, 8, 2, 4))
  d <- data.frame(y = y, f = 8 - y)
  q0 <- qpdreg(cbind(y, f) ~ 1, data = d, family = "QBD2", link.s = "identity")
  q1 <- qpdreg(cbind(y, f) ~ 1, data = d, family = "QPD2", link.s = "identity")
  expect_equal(q1$convergence, 4L)
  expect_gt(as.numeric(logLik(q1)), -82.17558)
  expect_gt(as.numeric(logLik(q1)) - as.numeric(logLik(q0)), 1.9)
  expect_equal(unname(q1$r[1]), 13.537, tolerance = 1e-3)
})

test_that("QPD-II with a term in the mean is not below its constant-mean fit", {
  # Sample without the count 0, whose maximum lies on a face of the parameter space
  y <- rep(1:8, c(3, 7, 6, 4, 6, 8, 2, 4))
  d <- data.frame(y = y, f = 8L - y, g = gl(2, 1, length(y)))
  m0 <- qpdreg(cbind(y, f) ~ 1, data = d, family = "QPD2", link.s = "identity")
  m1 <- qpdreg(cbind(y, f) ~ g, data = d, family = "QPD2", link.s = "identity")
  expect_gte(as.numeric(logLik(m1)), as.numeric(logLik(m0)) - 1e-8)
  expect_identical(m1$convergence, 4L)
})

# Counts of 0 to 17 successes in two groups, without the counts 0 and 17, and a row without trials
# whose mean design does not fit the constant of the others
two_groups <- function() {
  a <- c(0, 0, 4, 5, 15, 8, 10, 17, 16, 7, 12, 4, 9, 12, 1, 3, 2, 0)
  b <- c(0, 2, 2, 5, 4, 8, 15, 14, 16, 9, 11, 17, 8, 7, 5, 0, 2, 0)
  y <- c(rep(0:17, a), rep(0:17, b))
  d <- data.frame(y = y, f = 17 - y, k1 = rep(1:0, each = 125), k2 = rep(0:1, each = 125))
  rbind(d, data.frame(y = 0, f = 0, k1 = 0, k2 = 3))
}

test_that("the constant-mean start of the QPD-II ignores rows without trials", {
  d <- two_groups()
  m0 <- qpdreg(cbind(y, f) ~ 1, data = d, family = "QPD2", link.s = "identity")
  m1 <- qpdreg(cbind(y, f) ~ 0 + k1 + k2, data = d, family = "QPD2", link.s = "identity")
  # The solution with r = 0 has -650.98681
  expect_equal(m0$logLik, -650.71238984, tolerance = 1e-9)
  expect_gte(m1$logLik, m0$logLik - 1e-8)
})

test_that("a constant-mean submodel of the QPD-II that cannot be fitted gives a warning", {
  engine <- qpd2_fit_cpp
  local_mocked_bindings(qpd2_fit_cpp = function(par_init, y, size, X, ...) {
    if (ncol(X) == 1L) stop("no fit")
    engine(par_init, y, size, X, ...)
  }, .package = "lagrangereg")
  expect_warning(
    m <- qpdreg(cbind(y, f) ~ 0 + k1 + k2, data = two_groups(), family = "QPD2", link.s = "identity"),
    "constant mean could not be fitted (no fit)", fixed = TRUE
  )
  # Maximum on the face of the model itself
  expect_equal(m$logLik, -650.71238984, tolerance = 1e-9)
})

# Smallest slack min(p, q) + k * s + j * r, 1 <= j < k <= n, over the observations of a QPD-II fit
smallest_slack <- function(m) {
  s <- rep_len(m$s, length(m$y))
  r <- rep_len(m$r, length(m$y))
  low <- pmin(m$fitted.prob, 1 - m$fitted.prob)
  min(low + m$size * s + r, low + m$size * s + (m$size - 1) * r, low + 2 * s + r)
}

test_that("the links of s with a lower bound reach the maximum on the face with r < 0", {
  y <- rep(1:8, c(3, 7, 6, 4, 6, 8, 2, 4))
  d <- data.frame(y = y, f = 8 - y)
  for (ls in c("softmin", "poly", "log")) {
    m <- qpdreg(cbind(y, f) ~ 1, data = d, family = "QPD2", link.s = ls)
    expect_equal(m$logLik, -82.17557645111, tolerance = 1e-6 / 82, info = ls)
    expect_identical(m$convergence, 4L, info = ls)
    expect_lt(m$r[1], -13)
    expect_gt(smallest_slack(m), 0)
    law <- lagrangedist::dqpd2(m$y, m$size, m$fitted.prob, m$s, m$r, log = TRUE)
    expect_equal(sum(law), m$logLik, tolerance = 1e-11, info = ls)
  }
})

test_that("the face with r < 0 is reached with unequal sizes", {
  # In the first sample only the observations of size 8 lack the count 0
  d1 <- data.frame(y = c(0, 1, 7, 1, 2, 4, 5, 6, 7), size = rep(7:8, c(3, 6)),
                   w = c(10, 1, 9, 1, 2, 7, 3, 4, 3))
  d1 <- d1[rep(seq_len(nrow(d1)), d1$w), ]
  for (ls in c("softmin", "poly")) {
    m <- qpdreg(cbind(y, size - y) ~ 1, data = d1, family = "QPD2", link.s = ls)
    expect_equal(m$logLik, -56.941378, tolerance = 1e-7, info = ls)
    expect_lt(m$r[1], -20)
    expect_gt(smallest_slack(m), 0)
  }
  d2 <- data.frame(y = c(0:7, 1:7), size = rep(7:8, c(8, 7)),
                   w = c(1, 2, 1, 4, 5, 2, 2, 3, 2, 7, 3, 2, 2, 2, 2))
  d2 <- d2[rep(seq_len(nrow(d2)), d2$w), ]
  m <- qpdreg(cbind(y, size - y) ~ 1, data = d2, family = "QPD2", link.s = "log")
  expect_equal(m$logLik, -80.4846208, tolerance = 1e-7)
  expect_lt(m$r[1], 0)
  expect_gt(smallest_slack(m), 0)
  # An interior maximum of the same sample
  m <- qpdreg(cbind(y, size - y) ~ 1, data = d2, family = "QPD2", link.s = "softmin")
  expect_equal(m$logLik, -82.00852815, tolerance = 1e-9)
  expect_identical(m$convergence, 0L)
})

test_that("terms in the mean or in s do not lower the maximum on the face", {
  y <- rep(1:8, c(3, 7, 6, 4, 6, 8, 2, 4))
  d <- data.frame(y = y, f = 8L - y, g = gl(2, 1, length(y)))
  for (ls in c("softmin", "poly", "log")) {
    m0 <- qpdreg(cbind(y, f) ~ 1, data = d, family = "QPD2", link.s = ls)
    m1 <- qpdreg(cbind(y, f) ~ g, data = d, family = "QPD2", link.s = ls)
    m2 <- qpdreg(cbind(y, f) ~ 1, ~ g, data = d, family = "QPD2", link.s = ls)
    expect_gt(m0$logLik, -82.1755774)
    expect_gte(m1$logLik, m0$logLik - 1e-7)
    expect_gte(m2$logLik, m0$logLik - 1e-7)
  }
})

test_that("an interior maximum with r < 0 is reached by all the links of s", {
  # Both counts 0 and 10 are present; the solution with r = 0 has -445.96063
  y <- rep(0:10, c(1, 12, 17, 29, 28, 32, 28, 19, 18, 12, 4))
  for (ls in c("softmin", "poly", "log", "identity")) {
    m <- qpdreg(cbind(y, 10 - y) ~ 1, family = "QPD2", link.s = ls)
    expect_equal(m$logLik, -444.624952268, tolerance = 1e-9, info = ls)
    expect_identical(m$convergence, 0L, info = ls)
    expect_equal(abs(unname(m$r[1])), 2.144278, tolerance = 1e-5, info = ls)
  }
})

test_that("a maximum on the face with a large size is verified", {
  y <- rep(c(40:42, 46:59), c(1, 1, 3, 3, 3, 3, 2, 2, 3, 3, 1, 5, 3, 3, 1, 1, 2))
  for (ls in c("softmin", "poly", "log", "identity")) {
    expect_silent(m <- qpdreg(cbind(y, 100 - y) ~ 1, family = "QPD2", link.s = ls))
    expect_equal(m$logLik, -121.24469055, tolerance = 1e-9, info = ls)
    expect_identical(m$convergence, 4L, info = ls)
  }
})

test_that("face_solution() verifies a point only when the first-order conditions hold", {
  # -((a - 1)^2 + b^2) on a + b^2 <= 0, with its maximum at (0, 0), and with the wall on the other side
  run <- function(par, maxit) {
    list(valid = TRUE, par = par, ll = -(par[1] - 1)^2 - par[2]^2, grad = c(-2 * (par[1] - 1), -2 * par[2]),
         hess = diag(-2, 2), fisher = matrix(0, 0, 0), cond.hess = 1)
  }
  wall <- function(side) function(par) {
    list(slack = -side * (par[1] + par[2]^2), J = -side * cbind(1, 2 * par[2]), size = 1)
  }
  start <- function(par) c(run(par), list(convergence = 3L, affected = c(0L, 0L)))
  f <- face_solution(start(c(0, 0)), run, wall(1))
  expect_identical(f$convergence, 4L)
  f <- face_solution(start(c(-0.04, 0.2)), run, wall(1))
  expect_identical(f$convergence, 4L)
  expect_equal(f$par, c(0, 0), tolerance = 1e-4)
  expect_identical(face_solution(start(c(0, 0)), run, wall(-1))$convergence, 3L)
  expect_identical(face_solution(start(c(-1, 0)), run, wall(1))$convergence, 3L)
})

test_that("the gradients of the walls of the QPD-II match numerical derivatives", {
  skip_if_not_installed("numDeriv")
  X <- cbind(1, c(-0.5, 0.3, 1))
  Z <- cbind(1, c(0.2, -1, 0.4))
  for (ls in c("softmin", "poly", "log", "identity")) for (lr in c("identity", "log")) {
    walls <- function(par) qpd2_walls(par, X, Z, c(2, 5, 9), c(0, 0.1, -0.2), "probit", ls, lr, 5)
    par <- c(0.1, -0.2, 0.4, 0.3, -0.7)
    expect_equal(walls(par)$J, numDeriv::jacobian(function(v) walls(v)$slack, par), tolerance = 1e-8)
  }
})

test_that("the constant-mean solution is a start with sizes of at most two", {
  y <- c(1, 2, 1, 0, 2, 0, 2, 0, 0, 0, 1, 2, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 2, 1)
  x <- c(-1, -1.2, -1.1, 0.17, -0.92, -0.26, 1.9, -0.41, -0.1, -0.028, 0.75, -0.21, -0.83, 1.4, 1.3, 0.1,
         -0.11, -1.3, 1.2, 1.1, -0.54, 1.2, -0.00046, -0.016, 0.89)
  z <- c(1.1, 1.4, 1.7, 1.4, 0.77, 0.58, 1.1, 1, 1.1, 1.3, 1.6, 0.79, 1.6, 0.4, 0.41, 1.4, 0.77, 0.78, 0.93,
         0.44, 0.52, 0.31, 1.2, 1.3, 1.2)
  # The log-likelihood increases with the slope of z, so the fits end with a warning
  m0 <- suppressWarnings(qpdreg(cbind(y, 2 - y) ~ 1, ~ z, family = "QPD2", link.s = "log"))
  m1 <- suppressWarnings(qpdreg(cbind(y, 2 - y) ~ x, ~ z, family = "QPD2", link.s = "log"))
  expect_gte(m1$logLik, m0$logLik - 1e-8)
})

test_that("both links of r reach the maximum at p = 1/2 where two faces meet", {
  y <- rep(0:12, c(0, 2, 8, 10, 15, 20, 9, 12, 5, 13, 4, 2, 0))
  d <- data.frame(y = y, f = 12 - y)
  for (lr in c("identity", "log")) {
    m <- suppressWarnings(qpdreg(cbind(y, f) ~ 1, data = d, family = "QPD2", link.s = "identity", link.r = lr))
    expect_gte(m$logLik, -228.23956392 - 1e-6)
    expect_gt(m$r[1], 0.9)
    expect_gt(smallest_slack(m), 0)
  }
})

test_that("a QPD-II maximum on a face has no standard errors, whatever the coding of a factor", {
  set.seed(3)
  n_obs <- 60L
  size <- 8L
  d <- data.frame(y = lagrangedist::rqpd2(n_obs, rep(size, n_obs), rep(0.5, n_obs), 0.05, 0.1),
                  g = rep(0:1, each = n_obs / 2L))
  d$f <- size - d$y
  d$h <- 1 - d$g
  fit_g <- suppressWarnings(qpdreg(cbind(y, f) ~ g, ~ g, data = d, family = "QPD2", link = "probit", link.s = "log"))
  fit_h <- suppressWarnings(qpdreg(cbind(y, f) ~ h, ~ h, data = d, family = "QPD2", link = "probit", link.s = "log"))
  expect_identical(fit_g$convergence, 4L)
  expect_identical(fit_h$convergence, 4L)
  expect_equal(as.numeric(logLik(fit_g)), as.numeric(logLik(fit_h)), tolerance = 1e-6)
  # Every parameter is undefined on a face
  expect_true(all(is.na(diag(suppressWarnings(vcov(fit_g))))))
  expect_true(all(is.na(diag(suppressWarnings(vcov(fit_h))))))
})

# Zero-inflated NB1 data where a combination of two covariates separates a group of zeros
sim_zinb1 <- function(seed) {
  set.seed(seed)
  n <- sample(25:100, 1)
  x <- rnorm(n)
  w <- rnorm(n)
  z <- rbinom(n, 1, 0.5)
  y <- rnbinom(n, 2, mu = exp(runif(1, 0, 1.5) + 0.4 * x - 0.3 * z))
  y[runif(n) < plogis(runif(1, -2, 0.5) + 0.8 * w)] <- 0
  data.frame(x, w, z, y)
}

test_that("zero-inflated fits reach maxima where several covariates separate zeros", {
  best <- c("39006" = -56.0032, "18006" = -109.8712, "11006" = -48.6813)
  for (seed in names(best)) {
    d <- sim_zinb1(as.integer(seed))
    fit <- function(d) lkdreg(y ~ x + z, ~ w, ~ x + w, data = d, family = "NB1")
    f <- fit(d)
    expect_gt(f$logLik, best[[seed]] - 1e-3)
    # The order of the rows and the origin of a covariate do not matter
    expect_equal(fit(d[rev(seq_len(nrow(d))), ])$logLik, f$logLik, tolerance = 1e-7)
    expect_equal(fit(transform(d, x = x + 10))$logLik, f$logLik, tolerance = 1e-7)
  }
})

test_that("separating_directions() finds half-spaces with zeros only", {
  d <- sim_zinb1(39006)
  V <- cbind(d$x, d$w)
  mu <- rep(1, nrow(d))
  dirs <- lagrangereg:::separating_directions(d$y, V, mu)
  expect_gt(length(dirs), 1L)
  held <- vapply(dirs, function(u) {
    v <- drop(V %*% u)
    sum(v[d$y == 0] > max(v[d$y > 0]))
  }, 0)
  expect_true(all(held > 0))
  # At least as many zeros as either covariate alone separates
  one <- vapply(list(V[, 1], -V[, 1], V[, 2], -V[, 2]), function(v) sum(v[d$y == 0] > max(v[d$y > 0])), 0)
  expect_gte(max(held), max(one))
  # No zero is beyond the positive counts in any direction
  expect_length(lagrangereg:::separating_directions(c(0L, rep(1L, 8)), rbind(0, cbind(cos(1:8), sin(1:8))), rep(1, 9)), 0L)
})

test_that("nstart adds reproducible starts and keeps the random number generator", {
  d <- sim_zinb1(24006)
  set.seed(5)
  seed <- .Random.seed
  f0 <- lkdreg(y ~ x + z, ~ w, ~ x + w, data = d, family = "NB1")
  f1 <- lagrangereg(y ~ x + z, formula.phi = ~ w, formula.zi = ~ x + w, data = d, family = "NB1", nstart = 60)
  f2 <- lkdreg(y ~ x + z, ~ w, ~ x + w, data = d, family = "NB1", control = lagrangereg.control(nstart = 60))
  expect_identical(.Random.seed, seed)
  expect_identical(f1$logLik, f2$logLik)
  expect_gte(f1$logLik, f0$logLik)
  expect_identical(f1$control$nstart, 60L)
  set.seed(2)
  n <- 40L
  b <- data.frame(x = rnorm(n), z = rnorm(n))
  b$y <- rbinom(n, 8, rbeta(n, 2, 3))
  for (link in c("identity", "log")) for (fam in c("QPD2", "QBD2", "BetaBinomial")) {
    g <- function(k) qpdreg(cbind(y, 8 - y) ~ x, if (fam == "BetaBinomial") ~ 1 else ~ z, data = b, family = fam, link.r = link, nstart = k)
    expect_gte(g(5)$logLik, g(0)$logLik)
  }
  for (fam in c("LKD", "GPD", "Poisson")) {
    g <- function(k) lkdreg(y ~ x, data = b, family = fam, nstart = k)
    expect_gte(g(5)$logLik, g(0)$logLik)
  }
  expect_error(lagrangereg.control(nstart = -1), "nstart")
  expect_error(lagrangereg.control(nstart = 1.5), "nstart")
  expect_error(lagrangereg.control(nstart = NA), "nstart")
  expect_error(lagrangereg.control(nstart = "2"), "nstart")
})

test_that("search_more() leaves a maximum that no start improves and finds a higher one", {
  # Two maxima, 0 at x = 0 and 1 at x = 3; x > 5 is inadmissible
  run <- function(par, maxit = 500L, known = c(-Inf, -Inf)) {
    ok <- par <= 5
    top <- if (par > 1.5) 3 else 0
    list(valid = ok, par = if (maxit > 0L) top else par, ll = if (!ok) -Inf else as.numeric(top == 3), convergence = 0L)
  }
  low <- run(0.2)
  f <- lagrangereg:::search_more(low, run, 0, 1, identity, 30L)
  expect_identical(f$ll, 1)
  expect_identical(lagrangereg:::search_more(f, run, 0, 1, identity, 30L), f)
  p <- lagrangereg:::fill_points(50L, 3L)
  expect_identical(p[1:20, ], lagrangereg:::fill_points(20L, 3L))
  expect_true(all(p > 0 & p < 1))
  expect_lt(max(abs(colMeans(p) - 0.5)), 0.05)
})

test_that("fits to counts of 1e6 and more end with a valid code", {
  for (m in c(1e6, 3e7)) {
    # Closely spaced support changes at the maximum
    set.seed(12)
    x <- rnorm(100)
    z <- rnorm(100)
    y <- if (m == 3e7) rpois(100, m * exp(0.3 * x)) else m * rpois(100, 2 * exp(0.3 * x))
    f <- expect_no_warning(lkdreg(y ~ x))
    expect_true(f$convergence %in% c(0L, 4L, 5L, 6L, 7L))
    expect_lt(f$iterations, 100L)
    expect_gte(f$logLik, lkdreg(y ~ x, family = "GPD")$logLik - 1e-6)
  }
})

test_that("the value alone is the log-likelihood of the full evaluation", {
  set.seed(4)
  n <- 30L
  X <- cbind(1, rnorm(n))
  y <- rpois(n, 3)
  o <- rep(0, n)
  count <- function(maxit) lagrangereg:::lkd_fit_cpp(c(1, 0.1, -0.2, 0.1, -1), y, X, X, o, 3L, 0L, -1L, maxit, 1e-10, 1e-8, FALSE)
  zi <- function(maxit) lagrangereg:::zilkd_fit_cpp(c(1, 0.1, 0.2, 0.1, -1), c(-1, 0.2), y, X, X, X, o, 3L, 0L, -1L,
                                                   maxit, 1e-10, 1e-8, 0L, FALSE)
  size <- rep(12L, n)
  b <- rbinom(n, 12, 0.4)
  qpd <- function(maxit) lagrangereg:::qpd2_fit_cpp(c(0, 0.1, 0.5, 0.1, 0.02), b, size, X, X, o, 3L, 0L, 0L, 0L, 20, maxit,
                                                   1e-10, 1e-8, FALSE, FALSE)
  for (f in list(count, zi, qpd)) {
    expect_true(is.finite(f(-1L)$ll))
    expect_equal(f(-1L)$ll, f(0L)$ll, tolerance = 1e-13)
  }
  # Limit of r at which the QPD-II reaches the face, and the log-likelihood just inside it
  v <- c(0, 0.1, 0.5, 0.1)
  l <- lagrangereg:::qpd2_face_cpp(v, b, size, rep(1L, n), X, X, o, 0L, 0L, 20, 3, 0)
  at <- lagrangereg:::qpd2_fit_cpp(c(v, (1 - 2^-3) * l$r), b, size, X, X, o, 3L, 0L, 0L, 0L, 20, 0L, 1e-10, 1e-8, FALSE, FALSE)
  expect_true(l$ok)
  expect_equal(as.vector(l$ll), at$ll, tolerance = 1e-10)
})

test_that("a run that cannot end above a known maximum stops", {
  d <- sim_zinb1(18006)
  X <- cbind(1, d$x)
  o <- rep(0, nrow(d))
  run <- function(...) lagrangereg:::lkd_fit_cpp(c(0.5, 0, 0.5), d$y, X, X[, 1, drop = FALSE], o, 2L, 0L, -1L, 500L, 1e-10, 1e-8,
                                                FALSE, ...)
  f <- run()
  expect_true(f$valid)
  expect_false(run(known = f$ll)$valid)
  expect_equal(run(known = f$ll - 0.1)$ll, f$ll, tolerance = 1e-12)
})

test_that("a separated solution does not replace a higher interior maximum", {
  # Ordinary data with a total above 1000, where a combination of covariates separates few zeros
  set.seed(900005)
  n <- 500L
  x <- rnorm(n)
  w <- rnorm(n)
  z <- rnorm(n)
  y <- rbinom(n, 1, 1 - plogis(-1 + 0.6 * w + 0.3 * x)) * rnbinom(n, mu = exp(1 + 0.4 * x - 0.2 * w), size = exp(1 - 0.3 * z))
  f <- lkdreg(y ~ x + w, ~ 1, ~ w + x, family = "NB1")
  expect_identical(f$convergence, 0L)
  expect_gt(f$logLik, -945.6011 - 1e-3)
})

test_that("LKD fits without a constant in both submodels reach their overdispersed maxima", {
  best <- c("111" = -98.53403, "136" = -84.60860)
  for (seed in names(best)) {
    set.seed(as.integer(seed))
    x <- rnorm(40)
    z <- runif(40, -1, 1)
    y <- rnbinom(40, mu = exp(1 + 0.5 * x), size = 1.2)
    expect_gt(lkdreg(y ~ 0 + x, ~ 0 + z)$logLik, best[[seed]] - 1e-3)
  }
})

test_that("the LKD without a constant in a submodel reaches the overdispersed maximum of the truncated law", {
  data <- function(seed) {
    set.seed(seed)
    d <- data.frame(x = rnorm(20), z = rnorm(20))
    d$y <- rnbinom(20, mu = 4, size = 1)
    d
  }
  # Log-likelihood from the density at the estimates
  loglik <- function(fit, d, phi) {
    sum(lagrangedist::dlkd(d$y, exp(d$x * coef(fit)[[1L]]), phi, plogis(coef(fit)[[3L]]), log = TRUE, truncate = TRUE))
  }
  d <- data(23)
  fit <- suppressWarnings(lkdreg(y ~ 0 + x, ~ 0 + z, data = d))
  expect_gt(as.numeric(logLik(fit)), -50.21)
  expect_equal(loglik(fit, d, exp(d$z * coef(fit)[[2L]])), as.numeric(logLik(fit)), tolerance = 1e-8)
  d <- data(40)
  fit <- suppressWarnings(lkdreg(y ~ 0 + x, data = d))
  expect_gt(as.numeric(logLik(fit)), -53.85)
  expect_equal(loglik(fit, d, rep(exp(coef(fit)[[2L]]), 20)), as.numeric(logLik(fit)), tolerance = 1e-8)
})

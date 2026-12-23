quiet <- function(expr) suppressWarnings(expr)

test_that("a dispersion parameter at its limit does not stop the other parameters", {
  # Underdispersed data: the NB1 dispersion runs to phi = 1, the Poisson model
  set.seed(1)
  x <- rnorm(500)
  y <- lagrangedist::rlkd(500, exp(0.5 + 0.3 * x), 0.7, 0, truncate = TRUE)
  p <- lkdreg(y ~ x, family = "Poisson")
  f <- lkdreg(y ~ x, family = "NB1", formula.zi = ~1)
  expect_gte(f$logLik, p$logLik - 1e-8)
  expect_equal(f$convergence, 7L)
  expect_equal(unname(f$par[1:2]), unname(p$par), tolerance = 1e-5)
  se <- sqrt(diag(vcov(f)))
  expect_equal(unname(se[1:2]), unname(sqrt(diag(vcov(p)))), tolerance = 1e-4)
  expect_true(all(is.na(se[3:4])))
})

test_that("extreme fitted probabilities and separation are fitted without error", {
  set.seed(1)
  x <- c(rnorm(100), 40)
  y <- rbinom(101, 10, plogis(x))
  g <- quiet(glm(cbind(y, 10 - y) ~ x, family = binomial()))
  f <- quiet(qpdreg(cbind(y, 10 - y) ~ x, family = "Binomial"))
  expect_equal(f$convergence, 0L)
  expect_equal(f$logLik, as.numeric(logLik(g)), tolerance = 1e-10)
  expect_equal(unname(coef(f, "mean")), unname(coef(g)), tolerance = 1e-6)
  expect_true(all(is.finite(residuals(f, type = "quantile", seed = 1))))
  expect_true(is.finite(scoring.rules(f)$mean.log.score))

  xs <- c(-3:-1, 1:3)
  ys <- c(0, 0, 0, 5, 5, 5)
  for (link in c("logit", "probit", "cloglog", "cauchit")) {
    s <- quiet(qpdreg(cbind(ys, 5 - ys) ~ xs, family = "Binomial", link = link))
    expect_gt(s$logLik, -1e-6)
    expect_true(s$convergence %in% c(6L, 7L))
    expect_true(is.na(vcov(s)[2, 2]))
  }
})

test_that("all-zero and constant responses return quickly with a documented code", {
  time <- system.time({
    for (fam in c("Poisson", "GPD", "NB1", "LKD")) {
      for (y in list(rep(0L, 5), rep(0L, 40), rep(2L, 20))) {
        f <- quiet(lkdreg(y ~ 1, data = data.frame(y = y), family = fam))
        expect_true(f$convergence %in% c(0L, 4:7))
        if (all(y == 0L)) expect_gt(f$logLik, -1e-6)
      }
    }
  })[["elapsed"]]
  expect_lt(time, 20)
  f <- quiet(qpdreg(cbind(rep(0, 10), rep(5, 10)) ~ 1, family = "QBD2"))
  expect_true(f$convergence %in% c(6L, 7L))
  expect_true(anyNA(vcov(f)))
})

test_that("normalizers with long tails are fast", {
  # beta close to 1: the support has tens of millions of points
  one <- matrix(1, 1, 1)
  time <- system.time(
    e <- lagrangereg:::lkd_fit_cpp(c(log(0.4), 4, 30), 1L, one, one, 0, 3L, 0L, -1L, 0L, 1e-10, 1e-8, FALSE)
  )[["elapsed"]]
  expect_true(e$valid)
  expect_lt(time, 1)
})

test_that("the barrier path stays bounded with covariates in s and identity link", {
  set.seed(16)
  for (i in 1:6) {
    n <- 30L
    x <- rnorm(n)
    z <- rnorm(n)
    size <- sample(1:20, n, TRUE)
    y <- lagrangedist::rqpd2(n, size, plogis(-1 + 0.4 * x), 0.05, 0)
    d <- data.frame(y, f = size - y, x, z)
    f1 <- quiet(qpdreg(cbind(y, f) ~ x, data = d, link.s = "identity"))
    fz <- quiet(qpdreg(cbind(y, f) ~ x, ~z, data = d, link.s = "identity"))
    expect_gte(fz$logLik, f1$logLik - 1e-8)
    expect_true(fz$convergence %in% c(0L, 4L))
    expect_lt(max(abs(fz$par)), 100)
  }
})

test_that("no count model is below its submodels", {
  fit <- function(d, fam, phi = ~1, zi = NULL, regime = "auto") {
    quiet(lkdreg(y ~ x, formula.phi = phi, formula.zi = zi, data = d, family = fam, regime = regime))$logLik
  }
  worst <- -Inf
  for (seed in 1:20) {
    set.seed(seed)
    n <- c(30L, 50L)[seed %% 2L + 1L]
    x <- rnorm(n)
    z <- rnorm(n)
    mu <- exp(0.6 + 0.4 * x)
    y <- switch(seed %% 5L + 1L,
      rpois(n, exp(-1 + 0.4 * x)),
      lagrangedist::rlkd(n, mu, 0.5, 0.2, truncate = TRUE),
      rnbinom(n, 1, mu = mu),
      lagrangedist::rlkd(n, mu, 3, 0),
      lagrangedist::rzilkd(n, mu, 2.5, 0.3, 0.4)
    )
    d <- data.frame(y, x, z)
    ll <- c(
      P = fit(d, "Poisson"), G = fit(d, "GPD"), N = fit(d, "NB1"), L = fit(d, "LKD"),
      Lf = fit(d, "LKD", regime = "full"), Gz = fit(d, "GPD", ~z), Nz = fit(d, "NB1", ~z),
      Lz = fit(d, "LKD", ~z), P1 = fit(d, "Poisson", zi = ~1), G1 = fit(d, "GPD", zi = ~1),
      N1 = fit(d, "NB1", zi = ~1), L1 = fit(d, "LKD", zi = ~1), Nx = fit(d, "NB1", zi = ~x),
      Gx = fit(d, "GPD", zi = ~x)
    )
    pairs <- c("P<G", "P<N", "G<L", "N<L", "Lf<L", "N<Lf", "P<Lf", "G<Gz", "N<Nz", "L<Lz", "Gz<Lz",
               "P<P1", "G<G1", "N<N1", "L<L1", "P1<N1", "P1<G1", "G1<L1", "N1<L1", "N1<Nx", "G1<Gx")
    gap <- vapply(strsplit(pairs, "<"), function(k) ll[[k[1L]]] - ll[[k[2L]]], 0)
    worst <- max(worst, gap)
  }
  expect_lt(worst, 1e-8)
})

test_that("no bounded model is below its submodels", {
  worst <- -Inf
  for (seed in 1:15) {
    set.seed(100 + seed)
    n <- 40L
    x <- rnorm(n)
    z <- rnorm(n)
    size <- if (seed %% 3L == 0L) rep(10L, n) else sample(1:15, n, TRUE)
    p <- plogis(-0.5 + 0.5 * x)
    y <- switch(seed %% 3L + 1L,
      lagrangedist::rqpd2(n, size, p, -0.5 * pmin(p, 1 - p) / size, 0),
      lagrangedist::rqpd2(n, size, p, 0, 0.2),
      rbinom(n, size, p)
    )
    d <- data.frame(y, f = size - y, x, z)
    fit <- function(fam, s = ~1, ls = "softmin", lr = "identity") {
      quiet(qpdreg(cbind(y, f) ~ x, s, data = d, family = fam, link.s = ls, link.r = lr))$logLik
    }
    b0 <- fit("Binomial")
    bb <- fit("BetaBinomial")
    for (ls in c("softmin", "poly", "identity", "log")) {
      q <- fit("QBD2", ls = ls)
      qz <- fit("QBD2", ~z, ls = ls)
      worst <- max(worst, b0 - q, q - qz, b0 - bb)
      for (lr in c("identity", "log")) {
        u <- fit("QPD2", ls = ls, lr = lr)
        uz <- fit("QPD2", ~z, ls = ls, lr = lr)
        worst <- max(worst, q - u, bb - u, u - uz, qz - uz)
      }
    }
  }
  expect_lt(worst, 1e-8)
})

test_that("r is reported as non-negative wherever the symmetry can be represented", {
  set.seed(3)
  n <- 200L
  size <- rep(8L, n)
  y <- lagrangedist::rqpd2(n, size, rep(0.4, n), 0.05, 0.6)
  for (ls in c("identity", "log")) {
    f <- quiet(qpdreg(cbind(y, size - y) ~ 1, family = "QPD2", link.s = ls, link.r = "identity"))
    s <- f$s[1L]
    r <- f$r[1L]
    expect_gte(r, 0)
    ll <- function(s, r) sum(lagrangedist::dqpd2(y, size, f$fitted.prob, s, r, log = TRUE))
    expect_equal(ll(s, r), f$logLik, tolerance = 1e-10)
    expect_equal(ll(s + r, -r), f$logLik, tolerance = 1e-10)
  }
})

test_that("a flat direction is not reported as a support change", {
  set.seed(5)
  x <- rnorm(60)
  d <- data.frame(x, y = rbinom(60, 1, plogis(-1 + 0.5 * x)))
  f <- quiet(lkdreg(y ~ x, data = d, family = "LKD"))
  expect_true(f$convergence %in% c(0L, 4L, 6L, 7L))
  expect_false(all(is.na(vcov(f))))
})

test_that("rows without trials are ignored as in glm", {
  set.seed(6)
  x <- rnorm(50)
  size <- rep(6L, 50)
  size[c(3, 20)] <- 0L
  y <- rbinom(50, size, plogis(0.3 * x))
  keep <- size > 0L
  d <- data.frame(y, f = size - y, x)
  for (fam in c("Binomial", "QBD2", "QPD2")) {
    a <- quiet(qpdreg(cbind(y, f) ~ x, data = d, family = fam))
    b <- quiet(qpdreg(cbind(y, f) ~ x, data = d[keep, ], family = fam))
    expect_equal(a$logLik, b$logLik, tolerance = 1e-9)
    expect_equal(a$BIC, b$BIC, tolerance = 1e-9)
    expect_equal(nobs(a), 48L)
    expect_true(all(is.finite(residuals(a, seed = 1))))
    expect_equal(residuals(a, "pearson")[!keep], c(0, 0))
  }
  g <- glm(cbind(y, f) ~ x, data = d, family = binomial())
  expect_equal(nobs(g), 48L)
  expect_error(qpdreg(cbind(rep(0, 4), rep(0, 4)) ~ 1), "zero trials")
})

test_that("control arguments in ... are used and unknown arguments are errors", {
  set.seed(7)
  x <- rnorm(80)
  y <- rpois(80, exp(1 + 0.3 * x))
  expect_equal(lkdreg(y ~ x, family = "Poisson", maxit = 77L)$control$maxit, 77L)
  expect_error(lkdreg(y ~ x, family = "Poisson", max.it = 5), "Unknown argument.*max.it")
  expect_error(qpdreg(cbind(y, 5) ~ x, family = "Binomial", foo = 1), "Unknown argument.*foo")
  f <- lagrangereg(cbind(y, 5) ~ x, data = data.frame(y, x), family = "Binomial",
                   vcov.type = "expected")
  expect_equal(f$control$vcov.type, "expected")
})

test_that("the quadrature normalizer agrees with the exact sum", {
  # log-PMF without truncation, from its closed form with log-gamma functions
  lpmf <- function(x, mu, phi, beta) {
    w <- sqrt((1 - beta) / phi)
    b <- 1 - beta - w
    A <- mu * w + b * x
    out <- log(mu * w) - lgamma(x + 1) + A * log1p(-beta) / beta +
      (x - 1) * log(beta) + lgamma(A / beta + x) - lgamma(A / beta + 1)
    out[A + beta <= 0] <- -Inf
    out
  }
  one <- matrix(1, 1, 1)
  # Means on both sides of the switch at 1000, moderate and long tails
  for (mu in c(300, 900, 1100, 5000)) {
    for (beta in c(0.3, 0.9, 0.99)) {
      for (k in c(0.5, 0.95)) {
        phi <- k / (1 - beta)
        w <- sqrt((1 - beta) / phi)
        b <- 1 - beta - w
        last <- min(ceiling((mu * w + beta) / -b) - 1, 3e5)
        lp <- lpmf(seq(0, last), mu, phi, beta)
        lk <- max(lp) + log(sum(exp(lp - max(lp))))
        y <- as.integer(mu)
        e <- lagrangereg:::lkd_fit_cpp(c(log(mu), log(phi), qlogis(beta)), y, one, one, 0, 3L, 2L, -1L,
                                       0L, 1e-10, 1e-8, FALSE)
        expect_lt(abs(e$ll - (lpmf(y, mu, phi, beta) - lk)), 1e-8)
      }
    }
  }
})

test_that("a NB1 solution on the wall of the full regime is recognized as a maximum", {
  set.seed(13)
  x <- rnorm(200)
  y <- rpois(200, exp(1 + 0.3 * x))
  f <- quiet(lkdreg(y ~ x, regime = "full"))
  p <- lkdreg(y ~ x, family = "NB1")
  expect_equal(f$convergence, 4L)
  expect_equal(f$logLik, p$logLik, tolerance = 1e-10)
  se <- sqrt(diag(vcov(f)))
  expect_equal(unname(se[1:2]), unname(sqrt(diag(vcov(p)))[1:2]), tolerance = 1e-5)
  expect_true(all(is.na(se[3:4])))
})

test_that("few full-model runs are used when each evaluation is expensive", {
  # Truncated sums over a few hundred support points per observation
  set.seed(2)
  n <- 150L
  x <- rnorm(n)
  y <- lagrangedist::rlkd(n, exp(log(100) + 0.3 * x), 0.5, 0.2, truncate = TRUE)
  engine <- lkd_fit_cpp
  runs <- 0L
  local_mocked_bindings(lkd_fit_cpp = function(par_init, y, X, Z_phi, offset, model_code,
                                               regime_code, t_cap, maxit, ...) {
    if (model_code == 3L && regime_code == 0L && maxit > 0L) runs <<- runs + 1L
    engine(par_init, y, X, Z_phi, offset, model_code, regime_code, t_cap, maxit, ...)
  }, .package = "lagrangereg")
  f <- lkdreg(y ~ x)
  g <- lkdreg(y ~ x, family = "GPD")
  expect_lte(runs, 3L)
  expect_true(f$convergence %in% c(0L, 7L))
  expect_gte(f$logLik, g$logLik - 1e-8)
})

test_that("code 4 is a stationary point along the wall with covariates in phi", {
  set.seed(70005)
  n <- 800L
  invisible(runif(1))
  x <- rnorm(n)
  z <- rnorm(n)
  mu <- exp(runif(1, 0, 1.8) + 0.4 * x)
  b <- runif(1, 0.2, 0.8)
  y <- lagrangedist::rlkd(n, mu, 1 / (1 - b) + 1e-9, b)
  f <- quiet(lkdreg(y ~ x, formula.phi = ~z, data = data.frame(y, x, z), regime = "full"))
  expect_equal(f$convergence, 4L)
  # Log-likelihood on the wall: the intercept of log(phi) follows from the row that is tight.
  # The factor keeps phi inside the domain, where the PMF is not truncated.
  tight <- which.min(f$Z.phi %*% f$coefficients$dispersion)
  on_wall <- function(q) {
    a <- log1p(exp(q[4])) - q[3] * z[tight]
    sum(lagrangedist::dlkd(y, exp(q[1] + q[2] * x), exp(a + q[3] * z) * (1 + 1e-12),
                           rep(plogis(q[4]), n), log = TRUE))
  }
  score <- numDeriv::grad(on_wall, f$par[c(1, 2, 4, 5)])
  info <- -diag(numDeriv::hessian(on_wall, f$par[c(1, 2, 4, 5)]))
  expect_lt(max(abs(score) / sqrt(info)), 1e-3)
})

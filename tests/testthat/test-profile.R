quiet <- function(expr) suppressWarnings(expr)

# Profile log-likelihood of coefficient k at v from the densities of lagrangedist: best of nlminb() and Nelder-Mead runs
# from `starts` random starts around the estimate
profile_at <- function(ll, par, k, v, starts = 12, sd = 0.4) {
  nll <- function(q) {
    l <- ll(replace(replace(par, -k, q), k, v))
    if (is.finite(l)) -l else 1e10
  }
  set.seed(1)
  runs <- vapply(seq_len(starts), function(i) {
    q <- par[-k] + if (i == 1) 0 else rnorm(length(par) - 1, 0, sd)
    o <- nlminb(q, nll, control = list(iter.max = 500, eval.max = 1000))
    for (j in 1:2) o <- optim(o$par, nll, control = list(maxit = 2000, reltol = 1e-13))
    o$value
  }, 0)
  -min(runs)
}

# The deviance of the profile is below the cutoff just inside the limit and above it just outside
expect_limits <- function(fit, ll, parm, ci, ...) {
  k <- match(parm, names(coef(fit)))
  est <- coef(fit)[[k]]
  for (limit in ci[parm, ][is.finite(ci[parm, ])]) for (u in c(-1, 1) * 2e-4) {
    dev <- 2 * (fit$logLik - profile_at(ll, unname(coef(fit)), k, limit + u * (limit - est), ...))
    expect_true((dev > qchisq(0.95, 1)) == (u > 0), label = sprintf("limit %g of %s at u = %g", limit, parm, u))
  }
}

test_that("Wald intervals are those of confint.default()", {
  set.seed(1)
  d <- data.frame(x = rnorm(80), z = rnorm(80))
  d$y <- lagrangedist::rlkd(80, exp(1 + 0.3 * d$x), 2, 0.4)
  fit <- quiet(lkdreg(y ~ x, ~ z, data = d, family = "GPD"))
  expect_identical(confint(fit), confint.default(fit))
  expect_identical(confint(fit, c("x", "phi:z"), 0.9), confint.default(fit, c("x", "phi:z"), 0.9))
  expect_identical(confint(fit, 2, type = "wald"), confint.default(fit, 2))
  expect_error(confint(fit, "w", type = "profile"), "not in the model")
  expect_error(confint(fit, 9, type = "profile"), "not in the model")
  expect_error(confint(fit, level = 1, type = "profile"), "between 0 and 1")
  p <- confint(fit, c("phi:z", "x"), 0.9, "profile")
  expect_identical(dimnames(p), list(c("phi:z", "x"), c("5 %", "95 %")))
  expect_equal(p["x", ], confint(fit, "x", 0.9, "profile")["x", ])
})

test_that("profile intervals of Poisson and binomial fits are those of glm()", {
  # The profile method for glm objects is in stats from R 4.4.0 on, and interpolates the profile
  skip_if(getRversion() < "4.4.0")
  set.seed(2)
  d <- data.frame(x = rnorm(200), t = runif(200, 1, 3), n = sample(3:9, 200, TRUE))
  d$x[4] <- NA
  d$y <- rpois(200, d$t * exp(0.2 + 0.3 * ifelse(is.na(d$x), 0, d$x)))
  d$k <- rbinom(200, d$n, 0.4)
  fit <- lkdreg(y ~ x + offset(log(t)), data = d, family = "Poisson", na.action = na.exclude)
  g <- suppressMessages(confint(glm(y ~ x + offset(log(t)), poisson, d)))
  expect_equal(confint(fit, type = "profile"), g, tolerance = 1e-4)
  fit <- qpdreg(cbind(k, n - k) ~ x, data = d, family = "Binomial", link = "probit")
  g <- suppressMessages(confint(glm(cbind(k, n - k) ~ x, binomial("probit"), d)))
  expect_equal(confint(fit, type = "profile"), g, tolerance = 1e-4)
})

test_that("profile limits of truncated count models agree with the density", {
  set.seed(4)
  d <- data.frame(x = rnorm(40))
  d$y <- lagrangedist::rlkd(40, exp(0.9 + 0.3 * d$x), 0.5, 0.6, truncate = TRUE)
  ll <- function(q) {
    phi <- exp(q[3])
    beta <- if (length(q) > 3) plogis(q[4]) else 0
    sum(lagrangedist::dlkd(d$y, exp(q[1] + q[2] * d$x), phi, beta, truncate = TRUE, log = TRUE))
  }
  for (family in c("GPD", "LKD")) {
    fit <- quiet(lkdreg(y ~ x, data = d, family = family))
    ci <- confint(fit, type = "profile")
    expect_true(all(ci[, 1] <= coef(fit) & coef(fit) <= ci[, 2]))
    for (parm in names(coef(fit))) expect_limits(fit, ll, parm, ci)
  }
})

test_that("profile limits of a QPD-II fit agree with the density", {
  set.seed(6)
  d <- data.frame(x = rnorm(60), n = sample(4:9, 60, TRUE))
  d$k <- lagrangedist::rqpd2(60, d$n, plogis(-0.3 + 0.5 * d$x), 0.02, 0.1)
  fit <- quiet(qpdreg(cbind(k, n - k) ~ x, data = d, family = "QBD2", link.s = "log"))
  ll <- function(q) sum(lagrangedist::dqbd2(d$k, d$n, plogis(q[1] + q[2] * d$x), exp(q[3]), log = TRUE))
  ci <- confint(fit, type = "profile")
  for (parm in names(coef(fit))) expect_limits(fit, ll, parm, ci, starts = 6)
  fit <- quiet(qpdreg(cbind(k, n - k) ~ x, data = d, family = "QPD2", link.s = "identity"))
  ci <- confint(fit, "x", type = "profile")
  ll <- function(q) {
    if (q[4] < 0) return(-Inf)
    l <- tryCatch(suppressWarnings(sum(lagrangedist::dqpd2(d$k, d$n, plogis(q[1] + q[2] * d$x), q[3], q[4], log = TRUE))),
                  error = function(e) -Inf)
    if (is.na(l)) -Inf else l
  }
  expect_limits(fit, ll, "x", ci, starts = 20, sd = 0.1)
  # r and -r give the same laws here, and the profile is that of r >= 0
  expect_gte(confint(fit, "r:(Intercept)", type = "profile")[1], 0)
})

test_that("limits that the profile does not reach are infinite or an end of the parameter space", {
  set.seed(3)
  d <- data.frame(x = rnorm(100), g = rep(0:1, 50))
  d$y <- lagrangedist::rlkd(100, exp(0.8 + 0.3 * d$x), 0.5, 0, truncate = TRUE)
  # No inflation, separated data and the Poisson limit of NB1
  fit <- quiet(lkdreg(y ~ x, formula.zi = ~ 1, data = d, family = "Poisson"))
  ci <- confint(fit, type = "profile")
  expect_identical(ci["zi:(Intercept)", 1], -Inf)
  expect_true(all(is.finite(ci[-3])))
  d$w <- ifelse(d$g == 1, 0, d$y)
  fit <- quiet(lkdreg(w ~ g, data = d, family = "Poisson"))
  ci <- confint(fit, "g", type = "profile")
  expect_identical(ci[1], -Inf)
  # The deviance is 2 S log(1 + exp(g)), with S the sum of the counts
  expect_equal(ci[2], log(expm1(qchisq(0.95, 1) / 2 / sum(d$w))), tolerance = 1e-5)
  fit <- quiet(lkdreg(y ~ x, data = d, family = "NB1"))
  expect_identical(confint(fit, "phi:(Intercept)", type = "profile")[1], -Inf)
  # phi >= 1 in the full regime
  fit <- quiet(lkdreg(y ~ x, data = d, family = "GPD", regime = "full"))
  expect_identical(confint(fit, "phi:(Intercept)", type = "profile")[1], 0)
})

test_that("limits do not depend on the coding of a factor with a diverging group", {
  set.seed(4)
  d <- data.frame(x = rnorm(90), g = gl(3, 30, labels = c("a", "b", "c")))
  d$y <- lagrangedist::rlkd(90, exp(1 + 0.3 * d$x), 1.8, 0)
  d$k <- rbinom(90, 8, rbeta(90, 3, 4))
  # The dispersion of the last group tends to infinity
  d$y[d$g == "c"] <- 0
  d$k[d$g == "c"] <- c(0, 8)
  fits <- list(
    function(f) lkdreg(y ~ x, f, data = d, family = "GPD"),
    function(f) lkdreg(y ~ x, f, data = d, family = "GPD", regime = "full"),
    function(f) qpdreg(cbind(k, 8 - k) ~ x, f, data = d, link.s = "identity"),
    function(f) qpdreg(cbind(k, 8 - k) ~ x, f, data = d, link.s = "softmin")
  )
  for (fit in fits) {
    level <- quiet(confint(fit(~ g), 3, type = "profile"))
    group <- quiet(confint(fit(~ 0 + g), 3, type = "profile"))
    expect_true(all(is.finite(group)))
    expect_equal(as.vector(level), as.vector(group), tolerance = 1e-4)
  }
})

test_that("profile limits of a QPD-II fit without information on s are infinite", {
  set.seed(1)
  d <- data.frame(x = rnorm(60), z = runif(60))
  d$k <- rbinom(60, 1, 0.4)
  fit <- quiet(qpdreg(cbind(k, 1 - k) ~ x, ~ z, data = d, family = "QPD2", link.s = "identity"))
  expect_no_warning(ci <- confint(fit, type = "profile"))
  expect_identical(unname(ci["s:z", ]), c(-Inf, Inf))
  expect_identical(unname(ci["r:(Intercept)", ]), c(0, Inf))
})

test_that("a fit that is not at the maximum gives a warning", {
  set.seed(3)
  d <- data.frame(x = rnorm(100))
  d$y <- lagrangedist::rlkd(100, exp(1 + d$x), 3, 0.4)
  fit <- lkdreg(y ~ x, data = d, family = "NB1")
  early <- quiet(lkdreg(y ~ x, data = d, family = "NB1", maxit = 1))
  expect_lt(early$logLik, fit$logLik - 1e-4)
  early$control <- fit$control
  w <- capture_warnings(ci <- confint(early, "x", type = "profile"))
  expect_match(w, "above that of the fit", all = FALSE)
  expect_equal(ci, confint(fit, "x", type = "profile"), tolerance = 1e-4)
})

test_that("profile limits of phi with covariates in the full regime lie inside the domain", {
  # Profile deviance of the intercept of phi at v in a GPD fit: the slope b keeps v + b z >= 0 in every row
  deviance_at <- function(fit, d, v) {
    ll <- function(b) {
      phi <- pmax(exp(v + b * d$z), 1)
      -optim(coef(fit)[1:2], function(q) -sum(lagrangedist::dlkd(d$y, exp(q[1] + q[2] * d$x), phi, 0, log = TRUE)),
             control = list(reltol = 1e-13, maxit = 2000))$value
    }
    2 * (fit$logLik - optimize(ll, c(-v / max(d$z), -v / min(d$z)), maximum = TRUE, tol = 1e-8)$objective)
  }
  for (seed in c(102, 105)) {
    set.seed(seed)
    d <- data.frame(z = runif(300, -1, 1), x = rnorm(300))
    d$y <- quiet(lagrangedist::rlkd(300, exp(1 + 0.3 * d$x), 1.3, 0))
    fit <- quiet(lkdreg(y ~ x, ~ z, data = d, regime = "full", family = "GPD"))
    expect_silent(ci <- confint(fit, c("phi:(Intercept)", "phi:z"), type = "profile"))
    expect_true(all(is.finite(ci)))
    limit <- ci[1, 1]
    expect_equal(limit, if (seed == 102) 0.1279 else 0.1309, tolerance = 1e-3)
    for (u in c(-1, 1) * 1e-3) {
      dev <- deviance_at(fit, d, limit + u * (limit - coef(fit)[[3]]))
      expect_true((dev > qchisq(0.95, 1)) == (u > 0), label = paste("seed", seed, "u", u))
    }
    # The scale of the covariate does not change the limits of the intercept
    d$w <- 1000 * d$z
    big <- quiet(lkdreg(y ~ x, ~ w, data = d, regime = "full", family = "GPD"))
    expect_equal(confint(big, "phi:(Intercept)", type = "profile"), ci[1, , drop = FALSE], tolerance = 1e-5)
  }
  # With beta in the model the domain is phi (1 - beta) >= 1; a design without a constant has one bound for each group
  lkd <- quiet(lkdreg(y ~ x, ~ z, data = d, regime = "full"))
  expect_true(all(is.finite(quiet(confint(lkd, 3:4, type = "profile")))))
  d$g <- gl(3, 100)
  expect_false(anyNA(confint(quiet(lkdreg(y ~ x, ~ 0 + g, data = d, regime = "full", family = "GPD")), type = "profile")))
})

test_that("the profile is a maximum for a fit on a wall of the full regime", {
  # phi = 1 in the second group at the estimate
  set.seed(718)
  z <- runif(40, -1, 1)
  d <- data.frame(x = rnorm(40), g = gl(3, 1, 40))
  d$y <- quiet(lagrangedist::rlkd(40, exp(1 + 0.3 * d$x), 1.7, 0))
  fit <- quiet(lkdreg(y ~ x, ~ 0 + g, data = d, regime = "full", family = "GPD"))
  expect_equal(coef(fit)[["phi:g2"]], 0, tolerance = 1e-8)
  ll <- function(q, v) sum(lagrangedist::dlkd(d$y, exp(q[1] + q[2] * d$x), exp(c(v, 0, q[3])[d$g]), 0, log = TRUE))
  limit <- confint(fit, "phi:g1", type = "profile")[2]
  dev <- vapply(limit + c(-1, 1) * 1e-3, function(v) {
    2 * (fit$logLik + optim(c(1, 0, 1), function(q) -ll(q, v), control = list(reltol = 1e-13, maxit = 2000))$value)
  }, 0)
  expect_lt(dev[1], qchisq(0.95, 1))
  expect_gt(dev[2], qchisq(0.95, 1))
})

test_that("inner_points() keeps the fixed combination and enters the domain", {
  inner <- function(model, par, a) {
    forms <- lagrangereg:::wall_forms(model, par, model$middle)
    unlist(lapply(forms, lagrangereg:::inner_points, par = par, a = a), recursive = FALSE)
  }
  set.seed(1)
  Z <- cbind(1, 100 * runif(30, -1, 1))
  model <- list(walls = TRUE, blocks = list(mean = 1L, dispersion = 2:3, shape = 4L), Z = Z)
  slack <- function(q) min(Z %*% q[2:3]) - log1p(exp(q[4]))
  # The intercept 0.05 needs a smaller slope and a smaller beta
  q <- inner(model, c(1, 0.05, 0.002, 0), c(0, 1, 0, 0))
  expect_true(all(vapply(q, slack, 0) > 0))
  expect_equal(vapply(q, `[`, 0, 2), rep(0.05, length(q)))
  # No law of the domain has a negative intercept here
  expect_length(inner(model, c(1, -0.05, 0.002, 0), c(0, 1, 0, 0)), 0L)
  # s and r of the QPD-II, for a value of r and for an intercept of s below the domain of the start
  n <- rep(4:6, 10)
  model <- list(walls = FALSE, link.s = "identity", link = "logit", identity_r = TRUE, mirrored = FALSE, size = n,
                blocks = list(mean = 1L, dispersion = 2:3, shape = 4L), Z = Z, X = matrix(1, 30, 1), offset = 0)
  slack <- function(q) {
    m <- min(plogis(q[1]), plogis(-q[1]))
    s <- as.vector(Z %*% q[2:3])
    min(m + n * s + q[4], m + n * s + (n - 1) * q[4])
  }
  for (k in c(2, 4)) {
    par <- replace(c(0.3, 0.01, 0.001, 0.1), k, -0.2)
    q <- inner(model, par, replace(numeric(4), k, 1))
    expect_true(all(vapply(q, slack, 0) > 0))
    expect_equal(vapply(q, `[`, 0, k), rep(-0.2, length(q)))
    expect_true(is.finite(sum(lagrangedist::dqpd2(0 * n, n, plogis(q[[3]][1]), as.vector(Z %*% q[[3]][2:3]), q[[3]][4],
                                                  log = TRUE))))
  }
})

test_that("the profile reaches laws where one row alone keeps a finite s", {
  set.seed(22011)
  n <- sample(c(12, 25, 40, 60), 1)
  d <- data.frame(x = rnorm(n), z = runif(n, -1, 1), g = factor(rep(c("a", "b", "c"), length.out = n)),
                  n = sample(3:10, n, TRUE), o = runif(n, -0.3, 0.3))
  d$k <- rbinom(n, d$n, rbeta(n, 3 * plogis(-0.3 + 0.6 * d$x), 3 * plogis(0.3 - 0.6 * d$x)))
  fit <- quiet(qpdreg(cbind(k, n - k) ~ x, formula.s = ~ z, data = d, family = "QPD2"))
  # The coefficients of s of this law of the model take all rows but one to the lower bound of s
  p <- plogis(-0.64002 + 0.4304 * d$x)
  m <- pmin(p, 1 - p)
  s <- m * (1 + (m / (1 - m))^fit$tau)^(-1 / fit$tau) / d$n * expm1(-138.1786 - 153.591204 * d$z)
  dev <- 2 * (fit$logLik - sum(lagrangedist::dqpd2(d$k, d$n, p, s, 0.72635, log = TRUE)))
  expect_lt(dev, 2.75)
  expect_lt(quiet(confint(fit, "x", type = "profile"))[1], 0.4304)
})

test_that("the profile follows a second branch with a steep effect of a skewed covariate", {
  set.seed(440010)
  n <- 200
  h <- rlnorm(n, 0, 1.5)
  x <- rnorm(n)
  m <- sample(4:15, n, TRUE)
  d <- data.frame(h, x, y = rnbinom(n, mu = exp(1 + 0.3 * x), size = runif(1, 0.8, 6)))
  fit <- lkdreg(y ~ x, ~ h, data = d, family = "NB1")
  deviance_at <- function(q) {
    phi <- 1 + exp(q[3] + q[4] * d$h)
    mu <- exp(q[1] + q[2] * d$x)
    2 * (fit$logLik - sum(dnbinom(d$y, mu = mu, size = mu / (phi - 1), log = TRUE)))
  }
  # Maximum of the log-likelihood with the intercept of the dispersion at 0.4
  far <- optim(c(0.98, 0.28, -1.5), function(q) deviance_at(c(q[1:2], 0.4, q[3])))
  expect_lt(far$value, qchisq(0.95, 1))
  ci <- confint(fit, type = "profile")
  expect_gt(ci[3, 2], 0.4)
  # A limit does not depend on the other coefficients in `parm`
  expect_identical(confint(fit, "phi:(Intercept)", type = "profile"), ci[3, , drop = FALSE])
})

test_that("the profile of an inflated model follows a steep effect of a covariate with extreme values", {
  set.seed(990020)
  n <- sample(c(60, 120, 250), 1)
  d <- data.frame(h = c(rep(c(0, 1), length.out = n - 6), rep(1000, 6)), x = rnorm(n), w = rnorm(n))
  m <- sample(4:15, n, TRUE)
  y <- rnbinom(n, mu = exp(1 + 0.3 * d$x), size = runif(1, 0.8, 6))
  p <- plogis(-0.3 + 0.4 * d$x)
  k <- rbinom(n, m, rbeta(n, exp(1.5) * p, exp(1.5) * (1 - p)))
  d$y <- y * (runif(n) > 0.3)
  fit <- lkdreg(y ~ x, ~ 1, ~ h, data = d, family = "Poisson")
  # A law of the model with intercept -0.35 of the inflation that is not rejected
  mu <- exp(1.044 + 0.286 * d$x)
  a <- plogis(-0.35 - 0.62 * d$h)
  dev <- 2 * (fit$logLik - sum(log(a * (d$y == 0) + (1 - a) * dpois(d$y, mu))))
  expect_lt(dev, qchisq(0.95, 1))
  expect_gt(confint(fit, "zi:(Intercept)", type = "profile")[2], -0.35)
})

test_that("`parm` takes names, whole numbers and logical values only", {
  fit <- lkdreg(breaks ~ wool + tension, data = warpbreaks, family = "NB1")
  ci <- confint(fit, type = "profile")
  expect_identical(confint(fit, -1, type = "profile"), ci[-1, ])
  expect_identical(confint(fit, c(3, 2), type = "profile"), ci[c(3, 2), ])
  expect_identical(confint(fit, names(coef(fit)) == "woolB", type = "profile"), ci[2, , drop = FALSE])
  for (p in list(1.5, 0, factor("woolB"), NA, c(1, -1), 9, "z", rep(TRUE, 9), Inf)) {
    expect_error(confint(fit, p, type = "profile"), "`parm`")
  }
})

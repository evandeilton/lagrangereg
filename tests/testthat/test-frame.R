quiet <- function(expr) suppressWarnings(expr)

frame_data <- function() {
  set.seed(1)
  n <- 80L
  d <- data.frame(x = rnorm(n), z = rnorm(n), e = runif(n, 0.5, 2), g = factor(rep(c("a", "b"), 40), c("a", "b", "c")))
  d$y <- rnbinom(n, mu = exp(1 + 0.3 * d$x), size = 2)
  d$s <- rbinom(n, 8, plogis(0.3 * d$x))
  d$f <- 8 - d$s
  d
}
d <- frame_data()
same_fit <- function(f, g) {
  expect_equal(coef(f), coef(g), tolerance = 1e-12)
  expect_equal(f$logLik, g$logLik, tolerance = 1e-12)
  expect_equal(f$nobs, g$nobs)
}

test_that("submodel variables are found in the calling environment and in lists", {
  y <- d$y; x <- d$x; z <- d$z; s <- d$s; f <- d$f
  a <- lkdreg(y ~ x, ~ z, data = d, family = "GPD")
  same_fit(lkdreg(y ~ x, ~ z, family = "GPD"), a)
  same_fit(lkdreg(y ~ x, ~ z, data = as.list(d), family = "GPD"), a)
  b <- quiet(lkdreg(y ~ x, formula.zi = ~ z, data = d, family = "Poisson"))
  same_fit(quiet(lkdreg(y ~ x, formula.zi = ~ z, family = "Poisson")), b)
  q <- qpdreg(cbind(s, f) ~ x, ~ z, data = d)
  same_fit(qpdreg(cbind(s, f) ~ x, ~ z), q)
  # Each formula has its own environment, and the frame holds both variables
  phi <- local({
    z <- d$x
    ~ z
  })
  h <- lkdreg(y ~ z, phi, family = "GPD")
  expect_equal(unname(coef(h)), unname(coef(lkdreg(y ~ z, ~ x, family = "GPD"))), tolerance = 1e-12)
  expect_named(model.frame(a), c("y", "x", "z"))
})

test_that("a missing value in any submodel removes the row from all of them", {
  m <- d
  m$z[3] <- NA
  m$x[7] <- NA
  cc <- m[-c(3, 7), ]
  f <- lkdreg(y ~ x, ~ z, data = m, family = "GPD")
  same_fit(f, lkdreg(y ~ x, ~ z, data = cc, family = "GPD"))
  expect_equal(nobs(f), 78L)
  expect_equal(unclass(f$na.action), c(3L, 7L), ignore_attr = TRUE)
  expect_output(print(summary(f)), "2 observations deleted")
  same_fit(quiet(lkdreg(y ~ x, formula.zi = ~ z, data = m, family = "Poisson")),
           quiet(lkdreg(y ~ x, formula.zi = ~ z, data = cc, family = "Poisson")))
  same_fit(qpdreg(cbind(s, f) ~ x, ~ z, data = m), qpdreg(cbind(s, f) ~ x, ~ z, data = cc))
  expect_error(lkdreg(y ~ x, ~ z, data = m, na.action = na.fail), "missing values")
})

test_that("na.exclude pads fitted values, residuals and predictions", {
  m <- d
  m$z[3] <- NA
  for (fit in list(function(...) lkdreg(y ~ x, ~ z, data = m, family = "GPD", ...),
                   function(...) qpdreg(cbind(s, f) ~ x, ~ z, data = m, ...))) {
    a <- fit(na.action = na.exclude)
    b <- fit()
    pads <- function(v, w) {
      expect_length(v, 80L)
      expect_equal(which(is.na(v)), 3L)
      expect_equal(v[-3], w)
    }
    pads(fitted(a), fitted(b))
    for (type in c("quantile", "pearson", "response")) {
      pads(residuals(a, type = type, seed = 1), residuals(b, type = type, seed = 1))
    }
    for (type in c("response", "link", "dispersion")) pads(predict(a, type = type), predict(b, type = type))
    expect_equal(wormplot(a, plot = FALSE), wormplot(b, plot = FALSE))
    expect_length(predict(a, newdata = m[1:5, ], type = "link"), 5L)
  }
})

test_that("subset, offset and bases of the submodels follow the common frame", {
  f <- lkdreg(y ~ x, ~ poly(z, 2), data = d, subset = x > 0, offset = log(e), family = "GPD")
  # As in glm(), the basis is computed before the subset is taken
  expect_equal(unname(f$Z.phi[, 2:3]), unname(unclass(poly(d$z, 2))[d$x > 0, ]), ignore_attr = TRUE)
  expect_equal(f$offset, log(d$e)[d$x > 0])
  expect_equal(predict(f, d[d$x > 0, ], type = "dispersion"), f$phi, tolerance = 1e-12)
  # `.` leaves the response out of a submodel
  g <- lkdreg(y ~ x, ~ ., data = d[c("y", "x", "z")], family = "GPD")
  expect_named(coef(g, "dispersion"), c("(Intercept)", "x", "z"))
})

test_that("offsets of the mean shift the intercept and are an error elsewhere", {
  f <- lkdreg(y ~ x, ~ z, data = d, family = "GPD")
  g <- lkdreg(y ~ x + offset(rep(0.5, 80)), ~ z, data = d, family = "GPD")
  expect_equal(coef(g), coef(f) - c(0.5, 0, 0, 0), tolerance = 1e-6)
  expect_error(lkdreg(y ~ x, ~ offset(e), data = d, family = "GPD"), "mean formula only.*formula.phi")
  expect_error(lkdreg(y ~ x, formula.zi = ~ x + offset(e), data = d, family = "GPD"), "mean formula only.*formula.zi")
  expect_error(qpdreg(cbind(s, f) ~ x, ~ offset(e), data = d), "mean formula only.*formula.s")
})

test_that("lagrangereg() evaluates its arguments in the frame of the caller", {
  y <- d$y
  same_fit(lagrangereg(y ~ 1, family = "Poisson"), lkdreg(y ~ 1, family = "Poisson"))
  o <- log(d$e)
  same_fit(lagrangereg(y ~ 1, d, "Poisson", offset = o), lkdreg(y ~ 1, data = d, family = "Poisson", offset = o))
  same_fit(lagrangereg(y ~ 1, d, "Poisson", subset = x > 0), lkdreg(y ~ 1, data = d, family = "Poisson", subset = x > 0))
  same_fit(lagrangereg(cbind(s, f) ~ x, d, formula.s = ~ z), qpdreg(cbind(s, f) ~ x, ~ z, data = d))
  # Objects that exist only inside a calling function
  inner <- function(data, fam) {
    keep <- data$x > 0
    lagrangereg(y ~ x, data[keep, ], fam)
  }
  same_fit(inner(d, "GPD"), lkdreg(y ~ x, data = d[d$x > 0, ], family = "GPD"))
})

test_that("update() applies to all fits", {
  w <- lagrangereg(y ~ 1, data = d, family = "Poisson")
  expect_identical(w$call, quote(lagrangereg(formula = y ~ 1, data = d, family = "Poisson")))
  expect_equal(formula(w), y ~ 1, ignore_attr = TRUE)
  same_fit(update(w, . ~ . + x), lkdreg(y ~ x, data = d, family = "Poisson"))
  same_fit(update(w, family = "GPD", formula.phi = ~ z), lkdreg(y ~ 1, ~ z, data = d, family = "GPD"))
  g <- lkdreg(y ~ x, data = d, family = "GPD")
  same_fit(update(g, . ~ . + z), lkdreg(y ~ x + z, data = d, family = "GPD"))
  same_fit(update(g, family = "NB1", formula.phi = ~ z), lkdreg(y ~ x, ~ z, data = d, family = "NB1"))
  all <- lkdreg(y ~ ., data = d[c("y", "x", "z")], family = "GPD")
  same_fit(update(all, . ~ . - z), g)
  q <- qpdreg(cbind(s, f) ~ x, data = d)
  same_fit(update(q, . ~ . - x, family = "BetaBinomial"), qpdreg(cbind(s, f) ~ 1, data = d, family = "BetaBinomial"))
  same_fit(update(q, formula.s = ~ z), qpdreg(cbind(s, f) ~ x, ~ z, data = d))
})

test_that("responses that are not counts are an error", {
  pois <- function(y) lkdreg(y ~ 1, family = "Poisson")
  expect_error(pois(c(0.5, 1.9, 2)), "Non-integer")
  expect_error(pois(c(1, -1, 2)), "Negative")
  expect_error(pois(factor(c("a", "b", "b"))), "numeric vector of counts")
  expect_error(pois(cbind(1:3, 1:3)), "cbind")
  expect_error(pois(c(3e9, 1, 2)), "above")
  expect_error(lkdreg(~ x, data = d), "response")
  # Rounding errors are removed, not truncated
  expect_identical(pois(c(1, 3 - 1e-12, 2))$y, c(1L, 3L, 2L))
  bin <- function(a, b) qpdreg(cbind(a, b) ~ 1, family = "Binomial")
  expect_error(bin(c(0.5, 1, 2), c(3, 3, 3)), "Non-integer")
  expect_error(bin(c(5, 1, 2), c(-1, 3, 3)), "exceed the trials")
  expect_error(bin(c(-1, 1, 2), c(3, 3, 3)), "Negative")
  expect_error(qpdreg(I(s / 8) ~ 1, data = d), "cbind")
  expect_identical(bin(c(0.1 * 3 / 0.3, 1, 2), 3)$size, c(4L, 4L, 5L))
  expect_identical(bin(c(3 - 1e-12, 1, 2), 3)$y, c(3L, 1L, 2L))
})

test_that("degenerate data give clear errors", {
  none <- transform(d, x = NA_real_)
  expect_error(lkdreg(y ~ x, data = none), "No observations")
  expect_error(qpdreg(cbind(s, f) ~ 1, ~ x, data = none), "No observations")
  inf <- transform(d, x = c(Inf, x[-1]))
  expect_error(lkdreg(y ~ x, data = inf), "non-finite.*`formula`: x")
  expect_error(lkdreg(y ~ 1, ~ x, data = inf), "non-finite.*`formula.phi`: x")
  expect_error(lkdreg(y ~ 1, formula.zi = ~ x, data = inf), "non-finite.*`formula.zi`: x")
  expect_error(qpdreg(cbind(s, f) ~ 1, ~ x, data = inf), "non-finite.*`formula.s`: x")
  expect_error(lkdreg(y ~ 1, data = inf, offset = x), "offset")
  expect_error(lkdreg(y ~ x + I(2 * x), data = d), "rank deficient.*I\\(2 \\* x\\)")
  expect_error(lkdreg(y ~ x, ~ z + I(1 - z), data = d), "`formula.phi` is rank deficient")
  expect_error(lkdreg(y ~ x, formula.zi = ~ z + I(1 - z), data = d), "`formula.zi` is rank deficient")
  expect_error(qpdreg(cbind(s, f) ~ x, ~ z + I(1 - z), data = d), "`formula.s` is rank deficient")
  expect_error(lkdreg(y ~ 0, data = d), "no terms")
  expect_error(lkdreg(y ~ x, ~ 0, data = d), "no terms")
})

test_that("unused factor levels are dropped", {
  f <- lkdreg(y ~ g, ~ g, data = d, family = "GPD")
  expect_named(coef(f), c("(Intercept)", "gb", "phi:(Intercept)", "phi:gb"))
  expect_equal(f$convergence, 0L)
  expect_named(coef(qpdreg(cbind(s, f) ~ g, ~ g, data = d)), c("(Intercept)", "gb", "s:(Intercept)", "s:gb"))
})

test_that("a dispersion formula without effect gives a warning", {
  expect_warning(f <- lkdreg(y ~ x, ~ z, data = d, family = "Poisson"), "ignored")
  same_fit(f, lkdreg(y ~ x, data = d, family = "Poisson"))
  expect_warning(qpdreg(cbind(s, f) ~ x, ~ z, data = d, family = "BetaBinomial"), "ignored")
  expect_no_warning(lkdreg(y ~ x, ~ 1, data = d, family = "Poisson"))
})

test_that("t.cap, tau and control are checked", {
  for (cap in list(0, -3, NA, c(5, 6), 2.7)) expect_error(lkdreg(y ~ 1, data = d, t.cap = cap), "positive integer")
  expect_error(lkdreg(y ~ 1, data = d, t.cap = 1), "above `t.cap`")
  for (tau in list(0, -1, NA, 1:2)) expect_error(qpdreg(cbind(s, f) ~ 1, data = d, tau = tau), "positive number")
  same_fit(lkdreg(y ~ 1, data = d, family = "GPD", control = list(maxit = 50)),
           lkdreg(y ~ 1, data = d, family = "GPD", maxit = 50))
})

test_that("the fit does not depend on the order of the rows of an unevaluated `data` expression", {
  set.seed(41)
  n <- 150
  dd <- data.frame(x = rnorm(n), z = rnorm(n))
  dd$y <- rpois(n, exp(0.5 + 0.3 * dd$x + 0.4 * dd$z))
  dd$k <- rbinom(n, 8, plogis(0.2 * dd$x))
  set.seed(1)
  expect_equal(lkdreg(y ~ x, ~ z, data = dd[sample(nrow(dd)), ], family = "GPD")$logLik,
               lkdreg(y ~ x, ~ z, data = dd, family = "GPD")$logLik, tolerance = 1e-8)
  expect_equal(lkdreg(y ~ x, formula.zi = ~ z, data = dd[sample(nrow(dd)), ], family = "Poisson")$logLik,
               lkdreg(y ~ x, formula.zi = ~ z, data = dd, family = "Poisson")$logLik, tolerance = 1e-8)
  expect_equal(qpdreg(cbind(k, 8 - k) ~ x, ~ z, data = dd[sample(nrow(dd)), ], family = "QBD2")$logLik,
               qpdreg(cbind(k, 8 - k) ~ x, ~ z, data = dd, family = "QBD2")$logLik, tolerance = 1e-8)
  # A resample is one sample for all submodels
  f <- lkdreg(y ~ x, ~ z, data = dd[sample(nrow(dd), replace = TRUE), ], family = "GPD")
  rows <- match(paste(f$model$y, f$model$x, f$model$z), paste(dd$y, dd$x, dd$z))
  expect_false(anyNA(rows))
})

quiet <- function(expr) suppressWarnings(expr)

# Counts with covariates of the mean (x), the dispersion (z) and the zero inflation (w)
set.seed(3)
n <- 150L
d <- data.frame(x = rnorm(n), z = runif(n), w = rnorm(n), g = factor(rep(c("a", "b", "c"), 50)),
                o = runif(n, -0.2, 0.2), n = rep(4:9, 25))
d$y <- rnbinom(n, mu = exp(0.6 + 0.3 * d$x + d$o), size = 3)
d$zi <- d$y * rbinom(n, 1, 0.75)
d$k <- rbinom(n, d$n, rbeta(n, 3 * plogis(0.4 * d$x), 3 * plogis(-0.4 * d$x)))
bounded <- function(...) quiet(qpdreg(cbind(k, n - k) ~ x, data = d, ...))

# Fits, and the variables that each type of predict() needs
cases <- list(
  Poisson = list(fit = quiet(lkdreg(zi ~ x, ~ z, ~ w, data = d, family = "Poisson")),
                 needs = list(link = "x", mu = "x", mean = "x", response = c("x", "w"), dispersion = NULL,
                              shape = NULL, zero = "w")),
  GPD = list(fit = quiet(lkdreg(zi ~ splines::ns(x, 3), ~ z, ~ w, data = d, family = "GPD")),
             needs = list(link = "x", nominal = "x", mean = c("x", "z"), response = c("x", "z", "w"),
                          dispersion = "z", shape = NULL, zero = "w")),
  full = list(fit = quiet(lkdreg(y ~ poly(x, 2), ~ z, data = d, family = "GPD", regime = "full")),
              needs = list(mu = "x", mean = c("x", "z"), response = c("x", "z"), dispersion = "z", zero = NULL)),
  NB1 = list(fit = quiet(lkdreg(y ~ x + offset(o), ~ g, data = d, family = "NB1")),
             needs = list(link = c("x", "o"), mean = c("x", "o"), response = c("x", "o"), dispersion = "g",
                          shape = "g")),
  capped = list(fit = quiet(lkdreg(pmin(y, 7) ~ x, ~ z, data = d, family = "NB1", t.cap = 7L)),
                needs = list(mu = "x", mean = c("x", "z"), response = c("x", "z"))),
  LKD = list(fit = quiet(lkdreg(y ~ x, ~ z, data = d)),
             needs = list(mu = "x", mean = c("x", "z"), dispersion = "z", shape = NULL)),
  Binomial = list(fit = bounded(family = "Binomial"),
                  needs = list(prob = "x", response = c("x", "k", "n"), dispersion = NULL, shape = NULL)),
  BetaBinomial = list(fit = bounded(family = "BetaBinomial"),
                      needs = list(prob = "x", link = "x", dispersion = NULL, shape = NULL)),
  softmin = list(fit = bounded(formula.s = ~ z),
                 needs = list(prob = "x", link = "x", response = c("x", "k", "n"), mean = c("x", "k", "n"),
                              dispersion = c("x", "z", "k", "n"), shape = NULL)),
  poly = list(fit = bounded(formula.s = ~ z, link.s = "poly"),
              needs = list(prob = "x", dispersion = c("x", "z", "k", "n"), shape = NULL)),
  identity = list(fit = bounded(formula.s = ~ z, link.s = "identity"),
                  needs = list(prob = "x", mu = c("x", "k", "n"), dispersion = "z")),
  QPD2 = list(fit = bounded(family = "QPD2", formula.s = ~ g, link.s = "log"),
              needs = list(prob = "x", dispersion = "g", shape = NULL))
)

test_that("predict() needs the variables of the type only", {
  new <- d[c(1:20, 141:150), ]
  for (k in names(cases)) {
    f <- cases[[k]]$fit
    for (type in names(cases[[k]]$needs)) {
      vars <- cases[[k]]$needs[[type]]
      info <- paste(k, type)
      all <- predict(f, new, type = type)
      expect_length(all, 30L)
      expect_identical(predict(f, new[vars], type = type), all, info = info)
      # A missing value in another variable has no effect, and one in a needed variable gives NA there
      other <- new
      other[2L, setdiff(names(new), vars)] <- NA
      expect_identical(predict(f, other, type = type), all, info = info)
      expect_identical(predict(f, other, type = type, na.action = na.omit), all, info = info)
      expect_identical(predict(f, other, type = type, na.action = na.fail), all, info = info)
      for (v in vars) {
        gone <- new
        gone[3L, v] <- NA
        expect_identical(which(is.na(predict(f, gone, type = type))), 3L, info = paste(info, v))
        expect_equal(predict(f, gone, type = type, na.action = na.omit), all[-3L], tolerance = 1e-13,
                     info = paste(info, v))
        expect_error(predict(f, new[setdiff(names(new), v)], type = type),
                     if (v %in% c("k", "n")) "number of trials is needed" else paste0("'", v, "'"),
                     info = paste(info, v))
      }
    }
  }
})

test_that("predict() ignores new levels and invalid counts that the type does not use", {
  f <- cases$NB1$fit
  new <- data.frame(x = 0:1, o = 0, g = "new")
  expect_equal(predict(f, new), exp(coef(f)[["(Intercept)"]] + coef(f)[["x"]] * 0:1), tolerance = 1e-14)
  expect_error(predict(f, new, type = "dispersion"), "new level")
  b <- cases$softmin$fit
  expect_identical(predict(b, data.frame(x = 0, k = 3, n = 1.5), type = "prob"),
                   predict(b, data.frame(x = 0), type = "prob"))
  expect_equal(predict(b, data.frame(x = 0), size = 7), 7 * predict(b, data.frame(x = 0), type = "prob"))
  # The argument `offset` of the fit is needed for the mean submodel only
  h <- quiet(lkdreg(y ~ x, ~ z, data = d, family = "GPD", offset = o))
  expect_length(predict(h, data.frame(z = 0:1), type = "dispersion"), 2L)
  expect_error(predict(h, data.frame(x = 0:1), type = "mu"), "supply its values")
  # Scores use the whole distribution
  expect_error(scoring.rules(f, d[c("x", "o", "y")]), "'g'")
  expect_error(scoring.rules(b, d[c("x", "k", "n")]), "'z'")
})

test_that("the mean of an NB1 at its Poisson limit depends on the dispersion submodel", {
  set.seed(11)
  u <- data.frame(x = rnorm(80), z = runif(80, 0.5, 1.5))
  u$y <- lagrangedist::rlkd(80, 3, 0.5, 0, truncate = TRUE)
  f <- quiet(lkdreg(y ~ x, ~ 0 + z, data = u, family = "NB1"))
  expect_true(f$at.bound && all(f$phi == 1))
  expect_error(predict(f, u["x"]), "'z'")
  expect_warning(m <- predict(f, data.frame(x = 0, z = c(1, -1))), "diverges")
  expect_identical(is.na(m), c(FALSE, TRUE))
  expect_length(predict(f, u["x"], type = "mu"), 80L)
})

test_that("the mean of an NB1 is mu for every finite dispersion", {
  set.seed(21)
  u <- data.frame(x = rnorm(400), z = runif(400))
  u$y <- rnbinom(400, mu = exp(1.5 + 0.3 * u$x), size = 4) * rbinom(400, 1, 0.6)
  f <- quiet(lkdreg(y ~ x, ~ z, ~ 1, data = u, family = "NB1"))
  pi <- plogis(f$coefficients$zero[[1L]])
  expect_gt(pi, 0.2)
  expect_false(f$at.bound)
  # Above a predictor of about 37.4, 1 - 1 / phi rounds to 1, and above 709.8 phi overflows
  a <- f$coefficients$dispersion
  new <- data.frame(x = 0.5, z = (c(0, 37, 38, 700, 1000) - a[[1L]]) / a[[2L]])
  mu <- exp(sum(coef(f, "mean") * c(1, 0.5)))
  expect_no_warning(m <- predict(f, new, type = "mean"))
  expect_equal(m, rep(mu, 5), tolerance = 1e-14)
  expect_no_warning(r <- predict(f, new, type = "response"))
  expect_equal(r, rep((1 - pi) * mu, 5), tolerance = 1e-14)
})

test_that("print() shows every estimated parameter", {
  shown <- function(f) paste(capture.output(print(f, digits = 5)), collapse = "\n")
  number <- function(v) format(v, digits = 5)
  for (f in list(cases$BetaBinomial$fit, bounded(family = "QPD2", link.r = "log"))) {
    r <- f$coefficients$r[[1L]]
    expect_match(shown(f), paste0("Shape parameter: r = ", number(exp(r)), " (log r = ", number(r), ")"), fixed = TRUE)
  }
  f <- bounded(family = "QPD2")
  expect_match(shown(f), paste0("Shape parameter: r = ", number(coef(f)[["r:(Intercept)"]]), "\n"), fixed = TRUE)
  expect_no_match(shown(bounded()), "Shape parameter")
  expect_match(shown(cases$LKD$fit), "Shape parameter: beta")
  expect_match(shown(cases$GPD$fit), "Zero-inflation coefficients")
  capture.output(v <- withVisible(print(f)))
  expect_false(v$visible)
  expect_identical(v$value, f)
})

test_that("wormplot() and residuals() leave the random number stream as it was", {
  f <- cases$NB1$fit
  kind <- RNGkind()
  on.exit(quiet(do.call(RNGkind, as.list(kind))))
  for (k in list(kind[1:3], c("Wichmann-Hill", "Ahrens-Dieter", "Rounding"))) {
    quiet(RNGkind(k[1L], k[2L], k[3L]))
    set <- RNGkind()
    set.seed(8)
    state <- .Random.seed
    w <- wormplot(f, plot = FALSE)
    expect_identical(.Random.seed, state)
    r <- residuals(f, seed = 123)
    expect_identical(.Random.seed, state)
    expect_error(quiet(residuals(f, seed = "a")))
    expect_error(quiet(wormplot(f, plot = NULL, seed = NA)))
    expect_identical(.Random.seed, state)
    # The draws are those that follow set.seed()
    set.seed(123)
    expect_identical(residuals(f), r)
    expect_equal(w$deviation, sort(r) - qnorm(ppoints(n)))
    # Without a seed the stream of the session goes on
    set.seed(123)
    expect_identical(wormplot(f, seed = NULL, plot = FALSE), w)
    expect_false(identical(wormplot(f, seed = NULL, plot = FALSE), w))
    # A generator without a state has none afterwards, and keeps its kind
    rm(".Random.seed", envir = globalenv())
    expect_identical(wormplot(f, plot = FALSE), w)
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    expect_identical(RNGkind(), set)
  }
})

test_that("the variance of the QBD-II and QPD-II is that of their mass function", {
  factor_of <- lagrangereg:::qpd2_variance_factor
  # Rows (n, p, s, r): both signs of s and r, and points next to the bounds of s and r
  pars <- rbind(c(2, 0.5, -0.2, 0), c(3, 0.3, 0.4, -0.5), c(7, 0.5, -0.5 / 7 * (1 - 1e-9), 0), c(12, 0.9, 0.3, 0),
                c(40, 0.2, -0.05, 2), c(40, 1e-7, 2, 0), c(41, 1 - 1e-7, 0, 0.3), c(300, 0.4, 1e-3, -1.2e-3),
                c(300, 0.4, -1e-3, -1e-4), c(5000, 0.5, -1e-4 * (1 - 1e-9), 0), c(5000, 0.05, 0.01, 0.2),
                c(5000, 0.6, 5, 0), c(5000, 0.5, -2e-4, 1.5), c(1e5, 0.5, 1e-5, 0.01))
  v <- factor_of(pars[, 1L], pars[, 3L], pars[, 4L])
  for (i in seq_len(nrow(pars))) {
    m <- pars[i, 1L]
    p <- pars[i, 2L]
    f <- lagrangedist::dqpd2(0:m, m, p, pars[i, 3L], pars[i, 4L])
    expect_equal(sum((0:m - m * p)^2 * f) / (m * p * (1 - p)), v[i], tolerance = 1e-11, info = i)
  }
  # Closed forms: binomial, beta-binomial and one trial, up to the largest number of trials
  top <- .Machine$integer.max
  expect_identical(factor_of(c(0, 1, 9, top), c(0, -3, 0, 0), c(0, 3, 0, 0)), rep(1, 4))
  expect_equal(factor_of(c(50, top, top), c(0, 0, 0.3), c(0.3, 0.3, -0.3)), 1 + (c(50, top, top) - 1) * 0.3 / 1.3,
               tolerance = 1e-14)
  # For n s fixed the limit is the variance ratio (1 + n s)^2 of the restricted generalized Poisson law
  expect_equal(factor_of(rep(top, 3), c(-0.5, 1, 20) / top * (1 - 1e-12), rep(0, 3)), c(0.25, 4, 441), tolerance = 1e-6)
})

test_that("Pearson residuals are available for the largest number of trials", {
  top <- .Machine$integer.max
  set.seed(5)
  size <- c(rep(20, 40), 1e6, 1e8, top, 0)
  y <- c(rbinom(40, 20, rbeta(40, 4, 6)), 0.41 * 1e6, 0.4 * 1e8, floor(0.39 * top), 0)
  for (family in c("QBD2", "QPD2")) {
    f <- bounded(family = family)
    # The fitted law of rows with these trials
    f$size <- as.integer(size)
    f$y <- as.integer(y)
    f$linear.predictors <- rep(qlogis(0.4), 44)
    f$s <- ifelse(size > 0, 0.4 * 0.8 / pmax(size, 1), 0)
    f$r <- rep(if (family == "QBD2") 0 else 0.02, 44)
    f$fitted.values <- 0.4 * size
    e <- residuals(f, type = "pearson")
    expect_true(all(is.finite(e)))
    expect_identical(e[44], 0)
    v <- lagrangereg:::qpd2_variance_factor(size, f$s, f$r)
    expect_equal(e[1:43], ((y - 0.4 * size) / sqrt(size * 0.24 * v))[1:43], tolerance = 1e-12)
  }
})

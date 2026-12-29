# Shifting a covariate by a constant moves the constant coefficients of the submodels and leaves the predictors, the
# maximum and the information about them unchanged.

# Integer covariate with values -4, ..., 4: every shift below is exact in double precision
origin_data <- function() {
  set.seed(1)
  n <- 60L
  x <- rbinom(n, 8, 0.5) - 4
  g <- gl(3, 1, n)
  y <- rnbinom(n, mu = exp(1 + 0.15 * x), size = exp(1 - 0.1 * x))
  w <- rbinom(n, 6, rbeta(n, 1 + plogis(x), 2))
  data.frame(y, x, g, w, yz = y * rbinom(n, 1, 0.8))
}
shifts <- c(2020, 1e6, 1.7e9)

# Matrix M with par(x + shift) = M par(x), for the coefficients `const` and `slope` of the submodels
shift_map <- function(par, shift, const, slope) {
  M <- diag(length(par))
  M[cbind(match(const, names(par)), match(slope, names(par)))] <- -shift
  M
}

expect_invariant <- function(fit, const, slope, tol = 1e-6) {
  data <- origin_data()
  f <- suppressWarnings(fit(data))
  slopes <- names(coef(f)) %in% slope
  for (s in shifts) {
    m <- suppressWarnings(fit(transform(data, x = x + s)))
    expect_lt(abs(m$logLik - f$logLik), 1e-8 * abs(f$logLik))
    expect_identical(m$convergence, f$convergence)
    M <- shift_map(coef(f), s, const, slope)
    ok <- !f$wald$affected
    expect_equal(coef(m)[ok & slopes], coef(f)[ok & slopes], tolerance = tol)
    if (all(ok)) expect_equal(unname(coef(m)), as.vector(M %*% coef(f)), tolerance = tol)
    for (type in c("observed", "sandwich")) {
      V <- vcov(f, type = type)
      W <- vcov(m, type = type)
      expect_identical(is.na(diag(W))[slopes], is.na(diag(V))[slopes])
      expect_equal(diag(W)[slopes], diag(V)[slopes], tolerance = tol)
      if (!anyNA(V)) expect_equal(unname(W), M %*% V %*% t(M), tolerance = tol)
    }
    # The same laws, for the data of the fit and as new data
    expect_equal(fitted(m), fitted(f), tolerance = 1e-6)
    new <- data.frame(x = -1:1, w = 3)
    expect_equal(predict(m, transform(new, x = x + s), type = "mean"), predict(f, new, type = "mean"), tolerance = 1e-5)
  }
}

test_that("count models do not depend on the origin of a covariate", {
  const <- c("(Intercept)", "phi:(Intercept)")
  slope <- c("x", "phi:x")
  expect_invariant(function(d) lkdreg(y ~ x, data = d, family = "Poisson"), const[1], slope[1])
  for (fam in c("NB1", "GPD", "LKD")) {
    expect_invariant(function(d) lkdreg(y ~ x, ~ x, data = d, family = fam), const, slope)
  }
  for (fam in c("GPD", "LKD")) {
    expect_invariant(function(d) lkdreg(y ~ x, ~ x, data = d, family = fam, regime = "full"), const, slope)
  }
  expect_invariant(function(d) lkdreg(y ~ x, ~ 1, data = d, family = "GPD", t.cap = 30), const[1], slope[1])
})

test_that("zero-inflated models do not depend on the origin of a covariate", {
  const <- c("(Intercept)", "phi:(Intercept)", "zi:(Intercept)")
  slope <- c("x", "phi:x", "zi:x")
  expect_invariant(function(d) lkdreg(yz ~ x, ~ x, ~ x, data = d, family = "GPD"), const, slope)
  expect_invariant(function(d) lkdreg(yz ~ x, ~ x, ~ 1, data = d, family = "NB1"), const[1:2], slope[1:2])
  expect_invariant(function(d) lkdreg(yz ~ x, ~ 1, ~ 1, data = d, regime = "full"), const[1], slope[1])
})

test_that("bounded count models do not depend on the origin of a covariate", {
  const <- c("(Intercept)", "s:(Intercept)")
  slope <- c("x", "s:x")
  for (fam in c("Binomial", "BetaBinomial")) {
    expect_invariant(function(d) qpdreg(cbind(w, 6 - w) ~ x, data = d, family = fam), const[1], slope[1])
  }
  for (link in c("softmin", "identity")) {
    expect_invariant(function(d) qpdreg(cbind(w, 6 - w) ~ x, ~ x, data = d, link.s = link), const, slope)
  }
  expect_invariant(function(d) qpdreg(cbind(w, 6 - w) ~ x, ~ x, data = d, family = "QPD2", link.s = "identity"),
                   const, slope)
  # The expected information too
  d <- origin_data()
  fit <- function(d) qpdreg(cbind(w, 6 - w) ~ x, ~ x, data = d, vcov.type = "expected")
  expect_equal(vcov(fit(transform(d, x = x + 1e6)))["x", "x"], vcov(fit(d))["x", "x"], tolerance = 1e-6)
})

test_that("designs without a constant column or with interactions do not depend on the origin", {
  d <- origin_data()
  ll <- function(f, d, ...) suppressWarnings(lkdreg(f, ..., data = d, family = "NB1"))$logLik
  for (s in shifts) {
    e <- transform(d, x = x + s)
    expect_lt(abs(ll(y ~ 0 + g + x, e, ~ 0 + g + x) - ll(y ~ g + x, d, ~ g + x)), 1e-6)
    # The interaction of a factor with a far covariate is nearly a multiple of the dummy variable
    expect_lt(abs(ll(y ~ g * x, e) - ll(y ~ g * x, d)), 1e-6)
  }
  # Two far covariates without the constant: the model of their difference and one of them
  e <- transform(d, u = x + 1e6, v = as.integer(g) + 1e6)
  expect_lt(abs(ll(y ~ 0 + u + v, e) - ll(y ~ 0 + I(u - v) + v, e)), 1e-6)
})

test_that("the Hessian is that of the coefficients of the covariate as given", {
  skip_if_not_installed("numDeriv")
  d <- origin_data()
  s <- 1e6
  f <- lkdreg(y ~ x, ~ x, data = transform(d, x = x + s), family = "NB1")
  expect_equal(f$convergence, 0L)
  X <- f$X
  loglik <- function(p) {
    mu <- exp(as.vector(X %*% p[1:2]))
    sum(dnbinom(d$y, size = mu / exp(as.vector(X %*% p[3:4])), mu = mu, log = TRUE))
  }
  expect_equal(loglik(coef(f)), f$logLik, tolerance = 1e-9)
  # Differences in directions that change the predictors by comparable amounts
  B <- rbind(c(1, -s, 0, 0), c(0, 1, 0, 0), c(0, 0, 1, -s), c(0, 0, 0, 1))
  H <- numDeriv::hessian(function(b) loglik(coef(f) + as.vector(B %*% b)), rep(0, 4), method.args = list(eps = 1e-2))
  expect_equal(t(B) %*% unname(f$hessian) %*% B, H, tolerance = 1e-4)
})

test_that("local influence does not depend on the origin of a covariate", {
  d <- origin_data()
  fit <- function(d) lkdreg(y ~ x, ~ x, data = d, family = "NB1")
  a <- local.influence(fit(d))
  b <- local.influence(fit(transform(d, x = x + 1e6)))
  expect_equal(b$C.i, a$C.i, tolerance = 1e-6)
  expect_equal(b$C.max, a$C.max, tolerance = 1e-6)
})

test_that("the search coordinates are an exact change of the coefficients", {
  basis <- lagrangereg:::search_basis
  set.seed(4)
  z <- 1e6 + sample(0:9, 40, TRUE)
  g <- rep(0:1, 20)
  for (X in list(cbind(1, z), cbind(2, z), cbind(1 - g, g, z), cbind(1, g, z, g * z), cbind(z, z + g))) {
    b <- basis(X)
    expect_equal(b$A %*% b$inverse, diag(ncol(X)), tolerance = 1e-9)
    S <- lagrangereg:::search_design(X, b)
    S <- sweep(S, 2, sqrt(colMeans(S^2)), "/")
    expect_gt(min(eigen(crossprod(S) / 40, TRUE)$values), 0.01)
    # The span is that of the design
    expect_lt(max(abs(qr.resid(qr(X, tol = 1e-15), S))), 1e-8)
  }
  # Nothing to change: one column, a factor, covariates without the constant
  expect_null(basis(cbind(z)))
  expect_null(basis(cbind(1 - g, g)))
  expect_null(basis(cbind(rnorm(40), rnorm(40))))
})

test_that("a group without positive counts leaves the standard errors of the others defined", {
  set.seed(1)
  d <- data.frame(b = rep(0:1, c(30, 10)), stamp = 1.7e9 + rep(0:4, 8))
  d$y <- c(rnbinom(30, mu = 3, size = 2), rep(0, 10))
  f <- lkdreg(y ~ b, data = d, family = "Poisson")
  expect_equal(f$convergence, 7L)
  # The intercept is the log mean of the other group
  expect_equal(coef(f)[["(Intercept)"]], log(mean(d$y[d$b == 0])), tolerance = 1e-6)
  expect_equal(vcov(f)[1, 1], 1 / sum(d$y), tolerance = 1e-6)
  expect_true(is.na(vcov(f)["b", "b"]))
  # Beside a far covariate too
  g <- lkdreg(y ~ b + stamp, data = d, family = "Poisson")
  h <- lkdreg(y ~ b + I(stamp - 1.7e9), data = d, family = "Poisson")
  expect_equal(vcov(g)["stamp", "stamp"], vcov(h)[3, 3], tolerance = 1e-6)
  expect_false(is.na(vcov(g)[1, 1]))
})

test_that("the wall of the full regime is checked in the coordinates of the search", {
  d <- origin_data()
  # A slope of either sign: one of them puts mixed coordinates outside the wall
  for (sgn in c(-1, 1)) {
    e <- transform(d, x = sgn * x + 1e6)
    f <- suppressWarnings(lkdreg(y ~ x, ~ x, data = e, family = "GPD", regime = "full"))
    expect_false(anyNA(fitted(f)))
    expect_equal(fitted(f), f$mu, tolerance = 1e-8)
  }
})

test_that("covariates near the origin are searched as given", {
  set.seed(1)
  b <- rep(0:1, 20)
  expect_null(lagrangereg:::search_basis(cbind(1, rnorm(40), b, 5 + rnorm(40))))
  A <- lagrangereg:::search_basis(cbind(1, b, 2020 + rnorm(40)))$A
  expect_equal(A[1, 2], 0)
  expect_lt(A[1, 3], -2000)
})

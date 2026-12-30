# Internal rules of lrtest(): nesting checks and reference distribution

is_constant <- function(M) ncol(M) == 1L && max(M) - min(M) < 1e-12 && abs(M[1L]) > 1e-12

# TRUE when the columns of A are linear combinations of the columns of B
in_span <- function(A, B) {
  res <- as.matrix(qr.resid(qr(B), A))
  all(sqrt(colSums(res^2)) <= 1e-7 * pmax(sqrt(colSums(as.matrix(A)^2)), 1e-300))
}

# Dispersion design of a fit, or NULL for families without a dispersion submodel
dispersion_design <- function(m) {
  if (m$family %in% c("Poisson", "Binomial", "BetaBinomial")) return(NULL)
  if (m$model.type == "bounded") m$Z.s else m$Z.phi
}

# Stop unless m0 is a submodel of m1 fitted to the same response
check_nested <- function(m0, m1) {
  fail <- function(...) stop("The models are not nested: ", ..., ".", call. = FALSE)
  larger <- list(Poisson = c("GPD", "NB1", "LKD"), GPD = "LKD", NB1 = "LKD",
                 Binomial = c("BetaBinomial", "QBD2", "QPD2"), BetaBinomial = "QPD2", QBD2 = "QPD2")
  if (m0$model.type != m1$model.type || m0$nobs != m1$nobs || length(m0$y) != length(m1$y) ||
      any(m0$y != m1$y) || !identical(m0$size, m1$size)) {
    stop("The models must be fitted to the same response.", call. = FALSE)
  }
  if (m0$df == m1$df) fail("they have the same number of parameters")
  if (m0$family != m1$family && !m1$family %in% larger[[m0$family]]) {
    fail(m0$family, " is not a submodel of ", m1$family)
  }
  # Rows without trials do not enter the likelihood
  use <- if (m0$model.type == "bounded") m0$size > 0L else rep(TRUE, length(m0$y))
  rows <- function(M) M[use, , drop = FALSE]
  if (!in_span(cbind(rows(m0$X), (m0$offset - m1$offset)[use]), rows(m1$X))) {
    fail("the mean submodel of the smaller one is not contained in that of the larger one")
  }
  Z0 <- dispersion_design(m0)
  Z1 <- dispersion_design(m1)
  one <- matrix(1.0, sum(use), 1L)
  if (paste(m0$family, m1$family) == "Poisson NB1" && !in_span(one, rows(Z1))) {
    # The Poisson has phi = 1 and the NB1 phi > 1; without a constant the reference of the test is not available
    fail("the Poisson is not a member of the NB1 family, ",
         if (is.null(positive_direction(rows(Z1)))) {
           "nor a limit of it, because no combination of the dispersion columns is positive in every row"
         } else {
           "only a limit of it, and this test is available only with a constant in the dispersion submodel"
         })
  }
  # The dispersion of these null families is reached as the constant of the predictor varies
  needs_one <- (m0$family == "NB1" && m1$family == "LKD") ||
    (is.null(Z0) && identical(m1$link.s, "log"))
  if (!is.null(Z1) && ((!is.null(Z0) && !in_span(rows(Z0), rows(Z1))) || (needs_one && !in_span(one, rows(Z1))))) {
    fail("the dispersion submodel of the smaller one is not contained in that of the larger one")
  }
  if (m0$model.type == "bounded") {
    if (m0$link != m1$link) fail("the mean links differ")
    if (!is.null(Z0) && !is.null(Z1) &&
        (m0$link.s != m1$link.s || (m0$link.s == "softmin" && m0$tau != m1$tau))) fail("the links of s differ")
    if (m0$family == "QPD2" && m0$link.r != m1$link.r) fail("the links of r differ")
    return(invisible())
  }
  if (m0$family == "NB1" && m1$family == "LKD" && !is_constant(m0$Z.phi)) {
    fail("NB1 with covariates in the dispersion is not a submodel of LKD")
  }
  cap <- function(m) if (m$regime == "full") -1L else cap_code(m$t.cap)
  if (cap(m0) != cap(m1)) fail("the supports are truncated at different points")
  if (m0$family %in% c("GPD", "LKD") && m0$regime != "full" && m1$regime == "full") {
    fail("the smaller one is not restricted to the full regime")
  }
  if (isTRUE(m0$zero.inflated)) {
    if (!isTRUE(m1$zero.inflated)) fail("only the smaller one has zero inflation")
    if (!in_span(m0$V.zi, m1$V.zi)) fail("the zero-inflation submodels are not nested")
  } else if (isTRUE(m1$zero.inflated) && !in_span(one, m1$V.zi)) {
    fail("the zero-inflation submodel has no constant, so it does not contain pi = 0")
  }
  invisible()
}

# TRUE when a change of the coefficients of s gives the same change of s in every row with two or
# more trials. The scores of s and r are then proportional at r = 0 and the information is singular.
singular_at_r0 <- function(m0, m1) {
  use <- m0$size >= 2L
  if (!any(use)) return(TRUE)
  prob <- mean_prob(m0$linear.predictors, m0$link)
  slope <- switch(m1$link.s,
    identity = rep(1.0, length(use)),
    log = m0$s,
    m0$s + softmin_scale(prob$p, prob$q, m0$size, m1$link.s, m1$tau)
  )
  !is.null(constant_coef((m1$Z.s * slope)[use, , drop = FALSE]))
}

# Reference distribution of the likelihood ratio statistic. Each difference between the models has
# one of three kinds: "regular" (null value interior, regular information), "boundary" (one
# parameter on the boundary) or "unknown". One boundary parameter alone gives the mixture of Self
# and Liang (1987, Case 5); regular differences alone give the chi-square distribution.
lrt_reference <- function(m0, m1, df) {
  regular <- list(kind = "regular", note = "")
  boundary <- function(note) list(kind = "boundary", note = note)
  unknown <- function(note) list(kind = "unknown", note = note)
  Z1 <- dispersion_design(m1)
  one_par <- !is.null(Z1) && is_constant(Z1)
  # Words for one coefficient of a covariate or for several
  slopes <- function(M) {
    if (ncol(M) > 1L + (!is.null(constant_coef(M)))) {
      "the coefficients of the covariates are not identified under the null model"
    } else {
      "the coefficient of the covariate is not identified under the null model"
    }
  }
  full <- identical(m1$regime, "full")
  # Null value s = 0: interior except for the log link
  s_zero <- if (!identical(m1$link.s, "log")) regular else if (one_par) {
    boundary("s = 0 is on the boundary of the parameter space")
  } else {
    unknown(paste("s = 0 is on the boundary and", slopes(Z1)))
  }
  r_zero <- function() {
    if (singular_at_r0(m0, m1)) return(unknown("the information of (s, r) is singular at r = 0"))
    # Only the variation of the factor of the predictor of s separates the scores of s and r under these links:
    # m_tau(p) / n, or s itself with the log link, which varies little when its covariates have small effects.
    # A boundary tested with other parameters has no p-value to comment on
    weak <- if (m1$link.s %in% c("softmin", "poly", "log") && (df == 1L || m1$link.r != "log")) {
      "the information of (s, r) can be nearly singular at r = 0 with this link of s, so the p-value is approximate"
    }
    if (m1$link.r == "log") {
      boundary(paste(c("r = 0 is on the boundary of the parameter space", weak), collapse = "; "))
    } else {
      list(kind = "regular", note = c(weak, "")[1L])
    }
  }
  fold <- unknown("beta = 0 is a fold of the LKD, where the score of beta is zero")

  family <- switch(paste(m0$family, m1$family),
    "Poisson GPD" = if (!full) regular else if (one_par) {
      boundary("phi = 1 is on the boundary of the full regime")
    } else {
      unknown(paste("phi = 1 is on the boundary of the full regime for",
                    if (ncol(Z1) > 1L) "several coefficients" else "the coefficient of a covariate"))
    },
    "Poisson NB1" = if (one_par) boundary("phi = 1 is on the boundary of the parameter space") else {
      unknown(paste("phi = 1 is on the boundary and", slopes(Z1)))
    },
    "Poisson LKD" = , "GPD LKD" = fold,
    "NB1 LKD" = if (full) unknown("the NB1 is on the wall phi (1 - beta) = 1 of the full regime") else regular,
    "Binomial BetaBinomial" = boundary("r = 0 is on the boundary of the parameter space"),
    "Binomial QBD2" = , "BetaBinomial QPD2" = s_zero,
    "Binomial QPD2" = if (s_zero$kind == "regular") r_zero() else {
      unknown("s = 0 is on the boundary and the information of (s, r) is singular at r = 0")
    },
    "QBD2 QPD2" = r_zero(),
    regular
  )
  zero <- if (isTRUE(m0$zero.inflated) || !isTRUE(m1$zero.inflated)) regular else if (is_constant(m1$V.zi)) {
    boundary("pi = 0 is on the boundary of the parameter space")
  } else {
    unknown(paste("pi = 0 is on the boundary and", slopes(m1$V.zi)))
  }
  # A null estimate at a wall, a limit or a flat direction is not interior
  null <- if (m0$convergence %in% 4:7) {
    unknown(sprintf("the null fit is not an interior maximum (convergence code %d)", m0$convergence))
  } else {
    regular
  }

  steps <- list(family, zero, null)
  kind <- vapply(steps, `[[`, "", "kind")
  note <- vapply(steps, `[[`, "", "note")
  if (any(kind == "unknown")) return(steps[[which(kind == "unknown")[1L]]])
  if (!any(kind == "boundary")) return(list(kind = "regular", note = paste(note[nzchar(note)], collapse = "; ")))
  note <- paste(note[kind == "boundary"], collapse = "; ")
  if (df > 1L) return(unknown(paste0(note, ", and other parameters are tested at the same time")))
  boundary(note)
}

# One response drawn from the fitted law of a count model
draw_response <- function(law, t.cap) {
  y <- rep(NA_integer_, law$n)
  for (tr in unique(law$truncate)) {
    i <- which(law$truncate == tr)
    y[i] <- lagrangedist::rzilkd(length(i), law$mu[i], law$phi[i], law$beta[i], law$pi[i],
                                 truncate = tr, t.cap = if (tr) t.cap)
  }
  y
}

# Log-likelihood of a count model fitted to another response with the designs and settings of the
# fit `m`; NA when the fit fails or does not converge
refit_loglik <- function(m, y) {
  # model.frame() would drop these rows
  if (anyNA(y)) return(NA_real_)
  env <- list2env(list(y = y, X = m$X, Z = m$Z.phi, V = m$V.zi, off = m$offset), parent = asNamespace("stats"))
  control <- m$control
  control$trace <- FALSE
  control$vcov.type <- "observed"
  fit <- tryCatch(
    suppressWarnings(lkdreg(
      stats::as.formula("y ~ 0 + X + offset(off)", env),
      formula.phi = if (m$family == "Poisson") ~ 1 else stats::as.formula("~ 0 + Z", env),
      formula.zi = if (isTRUE(m$zero.inflated)) stats::as.formula("~ 0 + V", env),
      family = m$family, regime = m$regime, t.cap = m$t.cap, control = control
    )),
    error = function(e) NULL
  )
  if (is.null(fit) || !is.finite(fit$logLik) || fit$convergence %in% c(1L, 3L)) NA_real_ else fit$logLik
}

# Likelihood ratio statistics of R responses drawn from the null fit m0, with both models fitted
# again to each one. The larger model is started from the solutions of its submodels by lkdreg().
bootstrap_lrt <- function(m0, m1, R) {
  law <- count_law(m0)
  vapply(seq_len(R), function(b) {
    y <- draw_response(law, m0$t.cap)
    l0 <- refit_loglik(m0, y)
    if (is.na(l0)) NA_real_ else 2.0 * (refit_loglik(m1, y) - l0)
  }, 0.0)
}

# Bootstrap p-value. An unknown value, from a failed refit or from a larger model below the smaller
# one, counts as at least as extreme as the observed statistic. The tolerance is that of the fits.
bootstrap_pvalue <- function(stat, star) {
  extreme <- is.na(star) | star < -1e-6 | star >= stat - 1e-6
  (1.0 + sum(extreme)) / (length(star) + 1.0)
}

# Conditions of the asymptotic theory for beta = 0 that a pair of fits does not meet. The regime
# of a Poisson fit is not looked at, because its law does not depend on it.
fold_conditions <- function(m0, m1) {
  same <- function(v) max(v) - min(v) < 1e-12
  iid <- is_constant(m0$X) && is_constant(m1$X) && is_constant(m0$Z.phi) && is_constant(m1$Z.phi) &&
    same(m0$offset) && same(m1$offset)
  zi <- isTRUE(m0$zero.inflated) || isTRUE(m1$zero.inflated)
  c(if (m0$family != "GPD" || m1$family != "LKD") "comparisons other than GPD against LKD",
    if (!iid) "covariates or offsets",
    if (zi) "zero inflation",
    if (!all(c(m0$regime, m1$regime)[c(m0$family, m1$family) != "Poisson"] == "full")) {
      "regimes other than \"full\""
    },
    if (m0$family == "GPD" && !all(m0$phi > 1.0 + 1e-6)) "a null dispersion phi <= 1")
}

# Internal helpers for the distribution of each observation: designs of new data, parameters,
# means and variances. fitted(), predict(), residuals() and scoring.rules() share them.

# Design matrix of a submodel with the terms, levels and contrasts that rebuild it for new data
design_info <- function(M, tt, mf) {
  list(matrix = M, info = list(terms = tt, xlevels = stats::.getXlevels(tt, mf),
                               contrasts = attr(M, "contrasts")))
}

# Design matrix and formula offset of a submodel for new data; rows with NA are kept
new_design <- function(info, newdata) {
  tt <- stats::delete.response(info$terms)
  mf <- model.frame(tt, newdata, na.action = stats::na.pass, xlev = info$xlevels)
  if (!is.null(cl <- attr(tt, "dataClasses"))) stats::.checkMFClasses(cl, mf)
  M <- model.matrix(tt, mf, contrasts.arg = info$contrasts)
  if (nrow(M) != nrow(newdata)) {
    stop("The variables of the model do not have one value per row of `newdata`.", call. = FALSE)
  }
  list(matrix = M, offset = model.offset(mf))
}

# Mean predictor for new data. The `offset` argument of the fit is not part of the terms, so its
# values for the new rows must be supplied.
new_mean_predictor <- function(object, newdata, offset) {
  d <- new_design(object$design$mean, newdata)
  if (is.null(offset) && "(offset)" %in% names(object$model)) {
    stop("The model was fitted with the argument `offset`; supply its values for `newdata` in `offset`.",
         call. = FALSE)
  }
  eta <- as.vector(d$matrix %*% object$coefficients$mean)
  if (!is.null(d$offset)) eta <- eta + as.vector(d$offset)
  if (!is.null(offset)) eta <- eta + recycle_new(offset, nrow(newdata), "offset")
  eta
}

# Numeric argument with one value, or one value per row of the new data
recycle_new <- function(x, n, what) {
  if (!is.numeric(x) || !length(x) %in% c(1L, n)) {
    stop("`", what, "` must be numeric with one value or one value per row of `newdata`.", call. = FALSE)
  }
  rep_len(as.vector(x), n)
}

check_newdata <- function(newdata) {
  if (!is.data.frame(newdata)) stop("`newdata` must be a data frame.", call. = FALSE)
}

# Response of the model formula evaluated in new data, or NULL when a variable is missing there
new_response <- function(object, newdata) {
  tt <- object$terms
  lhs <- attr(tt, "variables")[[attr(tt, "response") + 1L]]
  if (!length(all.vars(lhs)) || !all(all.vars(lhs) %in% names(newdata))) return(NULL)
  eval(lhs, newdata, environment(tt))
}

# Dispersion phi and shape beta of a count model from the dispersion predictor
count_dispersion <- function(family, eta, eta.beta, n) {
  switch(family,
    Poisson = list(phi = rep(1.0, n), beta = 0.0),
    GPD = list(phi = exp(eta), beta = 0.0),
    NB1 = {
      phi <- 1.0 + exp(eta)
      list(phi = phi, beta = 1.0 - 1.0 / phi)
    },
    LKD = list(phi = exp(eta), beta = plogis(eta.beta))
  )
}

# TRUE where the likelihood uses the truncated mass function. The comparison phi < phi_min(beta) is the
# exact one of the likelihood.
uses_truncation <- function(family, regime, t.cap, phi, beta) {
  if (regime == "full") return(rep(FALSE, length(phi)))
  if (!is.null(t.cap)) return(rep(TRUE, length(phi)))
  if (family %in% c("Poisson", "NB1")) return(rep(FALSE, length(phi)))
  if (regime == "truncated") return(rep(TRUE, length(phi)))
  lkd_truncated_cpp(phi, rep_len(beta, length(phi))) %in% TRUE
}

# TRUE for an NB1 fit at its Poisson limit, where the dispersion of new data is a limit too
at_poisson_limit <- function(object) {
  object$family == "NB1" && isTRUE(object$at.bound) && all(object$phi == 1.0)
}

# Parts of the model that a type of predict() depends on: the submodels "mean", "dispersion" and "zero",
# and "size" for the number of trials
used_parts <- function(object, type) {
  if (object$model.type == "bounded") {
    has_s <- object$family %in% c("QBD2", "QPD2")
    return(switch(type,
      prob = , link = "mean",
      response = , mean = , mu = , nominal = c("mean", "size"),
      dispersion = if (has_s) c("dispersion", if (object$link.s %in% c("softmin", "poly")) c("mean", "size")),
      shape = NULL
    ))
  }
  # E(C) depends on phi where the law can be truncated, or undefined for some phi; otherwise it is mu
  by_phi <- object$family %in% c("GPD", "LKD") || (object$family == "NB1" && !is.null(object$t.cap)) ||
    at_poisson_limit(object)
  count <- c("mean", if (by_phi) "dispersion")
  zero <- if (isTRUE(object$zero.inflated)) "zero"
  switch(type,
    link = , mu = , nominal = "mean",
    mean = count, response = c(count, zero),
    dispersion = if (object$family != "Poisson") "dispersion",
    shape = if (object$family == "NB1") "dispersion",
    zero = zero
  )
}

# Fitted count distributions, or those of new data: parameters, end of the support (NA when it is
# not truncated), and mean and variance of the counts and of the response with zero inflation.
# For new data only the submodels in `use` are evaluated, and the values that depend on the others have no
# meaning. `moments = FALSE` leaves out the mean and variance.
count_law <- function(object, newdata = NULL, offset = NULL, use = c("mean", "dispersion", "zero"),
                      moments = TRUE) {
  mean <- is.null(newdata) || "mean" %in% use
  zi <- isTRUE(object$zero.inflated)
  if (is.null(newdata)) {
    n <- length(object$y)
    phi <- object$phi
    beta <- rep_len(object$beta, n)
    eta <- object$linear.predictors
    Z <- object$Z.phi
    eta.pi <- if (zi) as.vector(object$V.zi %*% object$coefficients$zero)
  } else {
    check_newdata(newdata)
    n <- nrow(newdata)
    # Without its submodel the dispersion is that of a Poisson, whose mean is mu as well
    family <- if ("dispersion" %in% use) object$family else "Poisson"
    eta.phi <- if (family != "Poisson") {
      Z <- new_design(object$design$dispersion, newdata)$matrix
      as.vector(Z %*% object$coefficients$dispersion)
    }
    # An NB1 at its Poisson limit: every predictor other than 0 goes to -Inf or Inf
    if (family == "NB1" && at_poisson_limit(object)) {
      eta.phi <- ifelse(eta.phi == 0.0, 0.0, Inf * sign(eta.phi))
      if (moments && any(eta.phi > 0.0, na.rm = TRUE)) {
        warning("Some rows of `newdata` have a dispersion that diverges at the Poisson limit of the fit; ",
                "their mean, variance and scores are NA.", call. = FALSE)
      }
    }
    disp <- count_dispersion(family, eta.phi, unname(object$coefficients$shape), n)
    phi <- disp$phi
    beta <- rep_len(if (object$family == "LKD") object$beta else disp$beta, n)
    eta <- if (mean) new_mean_predictor(object, newdata, offset)
    zi <- zi && "zero" %in% use
    eta.pi <- if (zi) as.vector(new_design(object$design$zero, newdata)$matrix %*% object$coefficients$zero)
  }
  if (!zi) eta.pi <- rep(-Inf, n)
  out <- list(n = n, eta = eta, phi = phi, beta = beta, eta.pi = eta.pi, pi = plogis(eta.pi))
  if (!mean) return(out)
  out$mu <- exp(eta)
  if (!moments) return(out)
  outside <- outside_wall(object$family, object$regime, Z, object$coefficients$dispersion, object$coefficients$shape)
  out <- c(out, count_moments(object$family, object$regime, object$t.cap, out$mu, phi, beta, out$pi, outside))
  if (!is.null(newdata) && any(out$outside)) {
    warning("Some rows of `newdata` have parameters outside the domain phi (1 - beta) >= 1 of regime = \"full\"; ",
            "their distribution is undefined and gives NA.", call. = FALSE)
  }
  out
}

# Moments of the fitted distribution: sums over the finite support under truncation, mu and phi mu
# otherwise; then the mixture with a point mass at zero. outside: rows without a distribution, see outside_wall()
count_moments <- function(family, regime, t.cap, mu, phi, beta, pi, outside = FALSE) {
  n <- length(mu)
  beta <- rep_len(beta, n)
  truncate <- uses_truncation(family, regime, t.cap, phi, beta)
  law <- lkd_law_cpp(mu, phi, beta, truncate, cap_code(t.cap))
  outside <- rep_len(outside, n)
  law$mean[outside] <- law$var[outside] <- NA_real_
  list(count.mean = law$mean, count.var = law$var, last = law$last, truncate = truncate,
       outside = outside, mean = (1.0 - pi) * law$mean,
       var = (1.0 - pi) * (law$var + pi * law$mean^2))
}

# Rows of the dispersion design Z where phi (1 - beta) < 1: the non-truncated formula is not a distribution there.
# Fits on the wall itself stay inside, with an allowance that covers the one of the likelihood for a rounded slack.
outside_wall <- function(family, regime, Z, delta, eta.beta) {
  if (regime != "full" || !family %in% c("GPD", "LKD")) return(FALSE)
  soft <- if (length(eta.beta)) log1p(exp(eta.beta)) else 0.0
  size <- as.vector(abs(Z) %*% abs(delta)) + soft
  slack <- as.vector(Z %*% delta) - soft
  !is.na(slack) & slack < -pmax(1e-9, 2.0 * (6.0 + ncol(Z)) * .Machine$double.eps * size)
}

cap_code <- function(t.cap) if (is.null(t.cap)) -1L else as.integer(t.cap)

# s of the bounded models from its predictor eta
dispersion_s <- function(eta, p, q, size, link.s, tau) {
  switch(link.s,
    softmin = , poly = {
      s <- softmin_scale(p, q, size, link.s, tau) * (exp(eta) - 1.0)
      # min(p, q) + n s > 0 for every eta; s is kept inside the domain where the slack is lost in its rounding.
      # The mass function is evaluated with 1 - p, rounded, unless small_tail() exchanges p and q.
      low <- ifelse(q < 1e-6, q, pmin(p, q, 1.0 - p))
      pmax(s, -(low / size) * (1.0 - 2.0 * .Machine$double.eps))
    },
    identity = eta,
    log = exp(eta)
  )
}

# Factor m_tau(p) / n of the links "softmin" and "poly"
softmin_scale <- function(p, q, size, link.s, tau) {
  if (link.s == "poly") return(p * q / size)
  pmin(p, q) * exp(-(1.0 / tau) * log1p(exp(-tau * abs(log(q) - log(p))))) / size
}

# Fitted distributions of the bounded models, or those of new data. `size` is NA for new rows whose
# number of trials is unknown. For new data only the parts in `use` are evaluated.
bounded_law <- function(object, newdata = NULL, offset = NULL, size = NULL,
                        use = c("mean", "dispersion", "size")) {
  if (is.null(newdata)) {
    prob <- mean_prob(object$linear.predictors, object$link)
    return(list(n = length(object$y), eta = object$linear.predictors, p = prob$p, q = prob$q,
                size = object$size, s = object$s, r = object$r))
  }
  check_newdata(newdata)
  n <- nrow(newdata)
  if (is.null(size)) {
    # s is 0 in rows known to have no trials, for every link
    resp <- if (any(c("size", "dispersion") %in% use)) new_response(object, newdata)
    size <- if (is.null(resp)) rep(NA_real_, n) else as.vector(resp[, 1L] + resp[, 2L])
    known <- !is.null(resp)
  } else {
    size <- recycle_new(size, n, "size")
    known <- TRUE
  }
  if (any(size < 0 | size != round(size), na.rm = TRUE)) {
    stop("The number of trials must be a non-negative integer.", call. = FALSE)
  }
  out <- list(n = n, size = size, size.known = known)
  k <- object$coefficients$r
  out$r <- rep(if (!length(k)) 0.0 else if (object$family == "BetaBinomial" || object$link.r == "log") {
    exp(unname(k))
  } else {
    unname(k)
  }, n)
  if ("mean" %in% use) {
    out$eta <- new_mean_predictor(object, newdata, offset)
    prob <- mean_prob(out$eta, object$link)
    out$p <- prob$p
    out$q <- prob$q
  }
  if (!object$family %in% c("QBD2", "QPD2")) {
    out$s <- rep(0.0, n)
  } else if ("dispersion" %in% use) {
    eta.s <- as.vector(new_design(object$design$dispersion, newdata)$matrix %*% object$coefficients$dispersion)
    out$s <- dispersion_s(eta.s, out$p, out$q, size, object$link.s, object$tau)
  }
  out$s[!is.na(size) & size == 0] <- 0.0
  out
}

# Stop when a quantity of new data depends on the unknown number of trials
need_size <- function(law) {
  if (isFALSE(law$size.known)) {
    stop("The number of trials is needed: supply `size`, or all variables of the response in `newdata`.",
         call. = FALSE)
  }
}

# Variance n p q (1 + (n - 1) e) of the bounded models, with e = 0 for the binomial and e = r / (1 + r) for
# the beta-binomial
bounded_variance <- function(object, law = bounded_law(object)) {
  v <- law$size * law$p * law$q
  switch(object$family,
    Binomial = v,
    BetaBinomial = v * (1.0 + (law$size - 1.0) * law$r / (1.0 + law$r)),
    v * qpd2_variance_factor(as.double(law$size), law$s, law$r)
  )
}

# Factor 1 + (n - 1) e_0 of the variance of the QPD-II, which does not depend on p. The probabilities are
# A_y(p) A_{n-y}(q) / A_n(1) with sum_y A_y(a) z^y = B(z)^a, so that E{Y (n - Y)} = p q [z^n] B (z B'/B)^2 / A_n(1).
# Lagrange inversion of this coefficient gives, for r >= 0, the finite recursion e_{n-1} = 0 and
#   e_j = {(j + 2) s + (j + 1) r + (n - 2 - j) s e_{j+1}} / {1 + n s + (j + 1) r},  j = n - 2, ..., 0,
# where every |e_j| <= 1. With w_j = 1 + (j + 2) s + (j + 1) r >= 1/2 and e_j = 1 - 1 / w_j + d_j it is
#   d_j = f_j {d_{j+1} + (s + r) / (w_j w_{j+1})},  f_j = (n - 2 - j) s / {1 + n s + (j + 1) r},
# whose terms are nonnegative for s >= 0 and do not grow with j for s < 0, where they alternate.
qpd2_variance_factor <- function(n, s, r) {
  out <- ifelse(n < 2, 1.0, NA_real_)
  # (s + r, -r) gives the same law as (s, r)
  s <- ifelse(r < 0.0, s + r, s)
  r <- abs(r)
  # The weight of d_K, |d_K| <= 2, in d_0 is at most |f_0| exp(-x l - x^2 / (2 n)), x = K - 1, for |f_j| <= exp(-l) <= 1,
  # j >= 1. The recursion starts from d_K = 0 at the K where the weight is 2^-61 / n.
  ns <- n * s
  l <- pmax(-log(abs(ns) / (1.0 + ns + 2.0 * r)), 0.0)
  size <- log(n) + 61.0 * log(2.0) + log1p(abs(ns) / (1.0 + ns + r))
  K <- pmin(n - 2.0, 1.0 + ceiling(2.0 * size / (l + sqrt(l^2 + 2.0 * size / n))))
  rows <- which(n >= 2 & !is.na(K))
  # Rows with a similar number of steps are computed together
  for (i in split(rows, ceiling(log2(K[rows] + 1.0)))) {
    ni <- n[i]
    si <- s[i]
    ri <- r[i]
    A <- 1.0 + ns[i]
    d <- 0.0
    w1 <- 1.0 + (max(K[i]) + 3.0) * si + (max(K[i]) + 2.0) * ri
    for (j in max(K[i]):0) {
      m <- ni - 2.0 - j
      w <- 1.0 + (j + 2.0) * si + (j + 1.0) * ri
      d <- (m > 0.0) * m * si / (A + (j + 1.0) * ri) * (d + (si + ri) / (w * w1))
      w1 <- w
    }
    # 1 - 1 / w_0 without cancellation
    out[i] <- 1.0 + (ni - 1.0) * ((2.0 * si + ri) / w + d)
  }
  out
}

# Matrix of the scores of the observations at the estimates, one row per observation
score_contributions <- function(object) {
  if (object$model.type == "bounded") {
    code <- bounded_codes(object)
    qpd2_scores_cpp(object$par, object$y, object$size, object$X, object$Z.s, object$offset,
                    code$model, code$link, code$link.s, code$link.r, as.double(object$tau))
  } else {
    code <- count_codes(object)
    lkd_scores_cpp(object$par, object$y, object$X, object$Z.phi, object$V.zi, object$offset,
                   code$model, code$regime, cap_code(object$t.cap))
  }
}

# Integer codes of the model settings used by the compiled functions
bounded_codes <- function(object) {
  list(model = switch(object$family, Binomial = 0L, QBD2 = 1L, BetaBinomial = 2L, QPD2 = 3L),
       link = switch(object$link, logit = 0L, probit = 1L, cloglog = 2L, cauchit = 3L),
       link.s = switch(object$link.s, softmin = 0L, poly = 1L, identity = 2L, log = 3L),
       link.r = switch(object$link.r, identity = 0L, log = 1L))
}

count_codes <- function(object) {
  list(model = switch(object$family, Poisson = 0L, GPD = 1L, NB1 = 2L, LKD = 3L),
       regime = switch(object$regime, auto = 0L, full = 1L, truncated = 2L))
}

# Expected information of a bounded model at the estimates
expected_information <- function(object) {
  if (nrow(object$fisher) == length(object$par)) return(object$fisher)
  code <- bounded_codes(object)
  # Without iterations the engine only evaluates the model
  f <- qpd2_fit_cpp(object$par, object$y, object$size, object$X, object$Z.s, object$offset,
                    code$model, code$link, code$link.s, code$link.r, as.double(object$tau),
                    0L, 1e-10, 1e-8, compute_fisher = TRUE, trace = FALSE)$fisher
  dimnames(f) <- dimnames(object$hessian)
  f
}

# Covariance matrix of the estimates of a fit
covariance <- function(object, type) {
  s <- search_form(object)
  given_vcov(switch(type,
    observed = wald_vcov(-s$hessian, s$wald),
    expected = wald_vcov(expected_information(s), s$wald),
    sandwich = wald_vcov(-s$hessian, s$wald, crossprod(score_contributions(s)))
  ), object)
}

#' Quasi-Binomial II and Quasi-Polya II Bounded Count Regression
#'
#' Fits regression models for bounded count / discrete proportion responses
#' \eqn{Y_i \in \{0, 1, \dots, n_i\}} using the Quasi-Binomial II (`"QBD2"`),
#' Quasi-Polya II (`"QPD2"`), Beta-Binomial (`"BetaBinomial"`), or Binomial
#' (`"Binomial"`) families with exact orthogonal mean \eqn{E[Y_i] = n_i p_i}.
#'
#' @param formula Two-sided formula with `cbind(successes, failures) ~ ...`
#'   specifying the mean proportion submodel.
#' @param formula.s One-sided formula specifying the dispersion submodel
#'   (default `~ 1`).
#' @param data Optional data frame containing the variables in the model.
#' @param subset Optional subset specification.
#' @param na.action Function indicating what should happen when data contain `NA`s.
#' @param offset Optional numeric offset vector for the mean linear predictor.
#' @param family One of `"QBD2"`, `"QPD2"`, `"BetaBinomial"`, or `"Binomial"`.
#' @param link Mean link function: `"logit"` (default), `"probit"`, `"cloglog"`,
#'   or `"cauchit"`.
#' @param link.s Dispersion link for `s`: `"softmin"` (default, Theorem 4
#'   unconstrained C-infinity link), `"poly"`, `"identity"`, or `"log"`.
#' @param link.r Dispersion link for `r` (used in `"QPD2"`): `"identity"`
#'   (default) or `"log"`.
#' @param tau Soft-min sharpness parameter (default `20`; used when `link.s = "softmin"`).
#' @param control Control list created by [lagrangereg.control()].
#' @param ... Additional arguments passed to [lagrangereg.control()].
#'
#' @return An object of class `c("qpdreg", "lagrangereg")`.
#' @export
qpdreg <- function(formula,
                   formula.s = ~ 1,
                   data,
                   subset,
                   na.action,
                   offset,
                   family = c("QBD2", "QPD2", "BetaBinomial", "Binomial"),
                   link = c("logit", "probit", "cloglog", "cauchit"),
                   link.s = c("softmin", "poly", "identity", "log"),
                   link.r = c("identity", "log"),
                   tau = 20,
                   control = lagrangereg.control(),
                   ...) {
  cl <- match.call()
  family <- match.arg(family)
  link <- match.arg(link)
  link.s <- match.arg(link.s)
  link.r <- match.arg(link.r)

  if (missing(data)) data <- environment(formula)
  mf_call <- match.call(expand.dots = FALSE)
  m_idx <- match(c("formula", "data", "subset", "na.action", "offset"), names(mf_call), 0L)
  mf_call <- mf_call[c(1L, m_idx)]
  mf_call[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf_call, parent.frame())

  resp <- model.response(mf)
  if (!is.matrix(resp) || ncol(resp) != 2L) {
    stop("Response must be specified as cbind(successes, failures).")
  }
  y <- as.integer(resp[, 1L])
  size <- as.integer(resp[, 1L] + resp[, 2L])
  X <- model.matrix(terms(mf), mf)
  m <- length(y)
  px <- ncol(X)

  off <- model.offset(mf)
  if (is.null(off)) off <- rep(0.0, m) else off <- as.double(off)

  Z_s <- model.matrix(formula.s, data = if (is.data.frame(data)) data[rownames(mf), , drop = FALSE] else mf)
  ps <- ncol(Z_s)

  model_code <- switch(family, Binomial = 0L, QBD2 = 1L, BetaBinomial = 2L, QPD2 = 3L)
  link_code <- switch(link, logit = 0L, probit = 1L, cloglog = 2L, cauchit = 3L)
  link_s_code <- switch(link.s, softmin = 0L, poly = 1L, identity = 2L, log = 3L)
  link_r_code <- switch(link.r, identity = 0L, log = 1L)

  # Stage 1 initialization: Binomial GLM + empirical extra-binomial ratio
  bin_fit <- glm.fit(X, resp, offset = off, family = binomial(link = link))
  beta0 <- unname(coef(bin_fit))
  beta0[is.na(beta0)] <- 0.0
  p0 <- pmin(pmax(bin_fit$fitted.values, 1e-4), 1 - 1e-4)
  phi_eb <- max(0.10, sum((y - size * p0)^2 / (size * p0 * (1 - p0))) / max(1, m - px))

  if (family == "Binomial") {
    par_init <- beta0
  } else if (family == "QBD2") {
    if (link.s %in% c("softmin", "poly")) {
      m_bar <- mean(pmin(p0, 1 - p0))
      d0 <- log(max(0.05, 1 + (sqrt(phi_eb) - 1) / max(m_bar, 1e-3)))
      d0 <- max(-5.0, min(3.0, d0))
      par_init <- c(beta0, d0, rep(0.0, ps - 1L))
    } else if (link.s == "identity") {
      lim_lo <- min(pmin(p0, 1 - p0) / size)
      d0 <- max(-0.85 * lim_lo, min(2.0, (sqrt(phi_eb) - 1) / mean(size)))
      par_init <- c(beta0, d0, rep(0.0, ps - 1L))
    } else {
      par_init <- c(beta0, log(max(1e-3, (sqrt(max(1.01, phi_eb)) - 1) / mean(size))), rep(0.0, ps - 1L))
    }
  } else if (family == "BetaBinomial") {
    idx <- size >= 2L
    num <- sum((y[idx] - size[idx] * p0[idx])^2 - size[idx] * p0[idx] * (1 - p0[idx]))
    den <- sum(size[idx]^2 * p0[idx] * (1 - p0[idx]) - (y[idx] - size[idx] * p0[idx])^2)
    r_mom <- if (den > 0 && num > 0) num / den else 1e-4
    par_init <- c(beta0, max(-6.0, min(2.0, log(max(1e-4, r_mom)))))
  } else {
    # QPD2: initialize from fitted QBD2 + tiny r
    d0 <- if (link.s %in% c("softmin", "poly")) {
      m_bar <- mean(pmin(p0, 1 - p0))
      max(-4.0, min(2.5, log(max(0.1, 1 + (sqrt(phi_eb) - 1) / max(m_bar, 1e-3)))))
    } else if (link.s == "identity") {
      0.01
    } else {
      -3.0
    }
    r0 <- if (link.r == "identity") 0.01 else -3.0
    par_init <- c(beta0, d0, rep(0.0, ps - 1L), r0)
  }

  fit <- qpd2_fit_cpp(
    par_init = par_init, y = y, size = size, X = X, Z_s = Z_s, offset = off,
    model_code = model_code, link_code = link_code,
    link_s_code = link_s_code, link_r_code = link_r_code,
    tau = as.double(tau),
    maxit = control$maxit, reltol = control$reltol, gradtol = control$gradtol,
    compute_fisher = (control$vcov.type == "expected"),
    trace = control$trace
  )

  par_hat <- as.vector(fit$par)
  beta_hat <- par_hat[seq_len(px)]
  names(beta_hat) <- colnames(X)

  eta1 <- as.vector(X %*% beta_hat + off)
  p_hat <- switch(link,
    logit = plogis(eta1),
    probit = pnorm(eta1),
    cloglog = 1 - exp(-exp(pmin(eta1, 3.5))),
    cauchit = 0.5 + atan(eta1) / pi
  )

  delta_hat <- numeric(0)
  r_par_hat <- numeric(0)
  s_vec <- rep(0.0, m)
  r_vec <- rep(0.0, m)

  if (family %in% c("QBD2", "QPD2")) {
    delta_hat <- par_hat[(px + 1L):(px + ps)]
    names(delta_hat) <- colnames(Z_s)
    eta2 <- as.vector(Z_s %*% delta_hat)
    if (link.s == "softmin") {
      min_pq <- pmin(p_hat, 1 - p_hat)
      m_tau <- min_pq * exp(-(1 / tau) * log1p(exp(-tau * abs(log(1 - p_hat) - log(p_hat)))))
      s_vec <- (m_tau / size) * (exp(pmin(pmax(eta2, -20), 12)) - 1)
    } else if (link.s == "poly") {
      s_vec <- (p_hat * (1 - p_hat) / size) * (exp(pmin(pmax(eta2, -20), 12)) - 1)
    } else if (link.s == "identity") {
      s_vec <- eta2
    } else {
      s_vec <- exp(eta2)
    }
  }
  if (family == "BetaBinomial") {
    r_par_hat <- c("(r)" = par_hat[px + 1L])
    r_vec <- rep(exp(par_hat[px + 1L]), m)
  } else if (family == "QPD2") {
    r_par_hat <- c("(r)" = par_hat[px + ps + 1L])
    r_vec <- rep(if (link.r == "identity") par_hat[px + ps + 1L] else exp(par_hat[px + ps + 1L]), m)
  }

  par_names <- c(colnames(X),
                 if (length(delta_hat)) paste0("s:", names(delta_hat)),
                 if (length(r_par_hat)) "r:(Intercept)")
  names(par_hat) <- par_names
  hess <- fit$hess
  rownames(hess) <- colnames(hess) <- par_names

  vcov_mat <- if (control$vcov.type == "expected" && nrow(fit$fisher) == length(par_hat)) {
    tryCatch(solve(fit$fisher), error = function(e) matrix(NA_real_, length(par_hat), length(par_hat)))
  } else {
    tryCatch(solve(-hess), error = function(e) matrix(NA_real_, length(par_hat), length(par_hat)))
  }
  rownames(vcov_mat) <- colnames(vcov_mat) <- par_names

  ll <- as.double(fit$ll)
  k <- length(par_hat)

  structure(list(
    call = cl,
    family = family,
    model.type = "bounded",
    link = link,
    link.s = link.s,
    link.r = link.r,
    tau = tau,
    coefficients = list(mean = beta_hat, dispersion = delta_hat, r = r_par_hat),
    par = par_hat,
    vcov = vcov_mat,
    hessian = hess,
    fisher = fit$fisher,
    cond.hess = fit$cond.hess,
    fitted.prob = p_hat,
    fitted.values = size * p_hat,
    s = s_vec,
    r = r_vec,
    linear.predictors = eta1,
    logLik = ll,
    df = k,
    nobs = m,
    AIC = -2 * ll + 2 * k,
    BIC = -2 * ll + log(m) * k,
    iterations = fit$iterations,
    convergence = fit$convergence,
    y = y,
    size = size,
    X = X,
    Z.s = Z_s,
    offset = off,
    terms = terms(mf),
    formula = formula,
    formula.s = formula.s,
    model = mf,
    control = control
  ), class = c("qpdreg", "lagrangereg"))
}

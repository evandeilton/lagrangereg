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
#' @param ... Arguments of [lagrangereg.control()], which override those in
#'   `control`. Other arguments are an error.
#'
#' @details
#' Every model is also started from the fits of its submodels, and the best point
#' found is returned. Up to 1e-8, its log-likelihood is therefore not below that of
#' these submodels fitted with the same data, links and settings: Quasi-Binomial II
#' (\eqn{r = 0}) and Beta-Binomial (\eqn{s = 0}) within QPD-II, a constant
#' dispersion submodel within `formula.s` (when it contains the constant), and
#' Binomial within all families. This does not imply that the global maximum is
#' found.
#'
#' The parameters \eqn{(s, r)} and \eqn{(s + r, -r)} give the same distribution.
#' With `link.r = "identity"` the solution with \eqn{r \ge 0} is reported when the
#' link of \eqn{s} can represent \eqn{s + r}: `link.s = "identity"` with a
#' constant in `formula.s`, and `link.s = "log"` with constant \eqn{s} and
#' \eqn{s + r > 0}. The other links do not have this symmetry.
#'
#' Rows with zero trials have no effect on the fit and are not counted in `nobs`,
#' as in [stats::glm()]. Predictors of \eqn{s} and \eqn{r} on a log-type link are
#' restricted to \eqn{[-10^5, 30]}{[-1e5, 30]}.
#'
#' @return An object of class `c("qpdreg", "lagrangereg")`. The components
#'   `convergence` and `message` describe the solution; the codes are listed in
#'   [lagrangereg.control()]. Standard errors that are undefined at the solution
#'   are `NA` in `vcov`.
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
  control <- merge_control(control, list(...))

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

  link_code <- switch(link, logit = 0L, probit = 1L, cloglog = 2L, cauchit = 3L)
  link_s_code <- switch(link.s, softmin = 0L, poly = 1L, identity = 2L, log = 3L)
  link_r_code <- switch(link.r, identity = 0L, log = 1L)

  has_trials <- size > 0L
  if (!any(has_trials)) stop("All observations have zero trials.")

  # Stage 1 initialization: Binomial GLM + empirical extra-binomial ratio
  bin_fit <- glm.fit(X, resp, offset = off, family = binomial(link = link))
  beta0 <- unname(coef(bin_fit))
  beta0[is.na(beta0)] <- 0.0
  p0 <- pmin(pmax(bin_fit$fitted.values, 1e-4), 1 - 1e-4)
  phi_eb <- max(0.10, sum(((y - size * p0)^2 / (size * p0 * (1 - p0)))[has_trials]) /
                  max(1, sum(has_trials) - px))

  # A model is given by its family and the use of the covariates of s (z). Each model starts from
  # the solutions of its submodels, so its log-likelihood is never below theirs.
  one <- matrix(1.0, m, 1L)
  const_s <- constant_coef(Z_s)
  engine <- function(fam, z) {
    code <- switch(fam, Binomial = 0L, QBD2 = 1L, BetaBinomial = 2L, QPD2 = 3L)
    Z <- if (z) Z_s else one
    function(par, maxit = control$maxit, warm = FALSE) {
      qpd2_fit_cpp(
        par_init = par, y = y, size = size, X = X, Z_s = Z, offset = off,
        model_code = code, link_code = link_code,
        link_s_code = link_s_code, link_r_code = link_r_code,
        tau = as.double(tau),
        maxit = maxit, reltol = control$reltol, gradtol = control$gradtol,
        compute_fisher = (control$vcov.type == "expected"),
        trace = control$trace
      )
    }
  }
  s_zero <- if (link.s == "log") -30.0 else 0.0
  r_of <- function(v) if (link.r == "log") log(v) else v
  p_low <- min((pmin(p0, 1 - p0) / size)[has_trials])
  # Moment value of the dispersion predictor from the ratio phi_eb
  s_mom <- if (link.s %in% c("softmin", "poly")) {
    m_bar <- mean(pmin(p0, 1 - p0))
    max(-5.0, min(3.0, log(max(0.05, 1 + (sqrt(phi_eb) - 1) / max(m_bar, 1e-3)))))
  } else if (link.s == "identity") {
    max(-0.85 * p_low, min(2.0, (sqrt(phi_eb) - 1) / mean(size)))
  } else {
    log(max(1e-3, (sqrt(max(1.01, phi_eb)) - 1) / mean(size)))
  }

  # Slopes of either sign added to a constant predictor of s, for up to three covariates of s
  sd_s <- apply(Z_s, 2L, sd)
  vary_s <- which(sd_s > 1e-8)
  slope_starts <- function(par) {
    if (is.null(const_s) || length(vary_s) > 3L) return(list())
    size_of <- if (link.s == "identity") 0.5 * p_low * c(-1, 1) else c(-3, -1, 1, 3)
    out <- list()
    for (j in vary_s) for (e in size_of / sd_s[j]) {
      v <- par
      v[px + seq_len(ps)] <- v[px + seq_len(ps)] - e * mean(Z_s[, j]) * const_s
      v[px + j] <- v[px + j] + e
      out <- c(out, list(v))
    }
    # Log-type links: s near its lower limit on one side of a cut point of the covariate and
    # rising to a moderate dispersion on the other side
    if (link.s != "identity") for (j in vary_s) for (sgn in c(-1, 1)) {
      v0 <- sgn * Z_s[, j]
      # The last two cut points leave only the one or two most extreme values above them
      ends <- sort(unique(v0), decreasing = TRUE)
      ends <- if (length(ends) > 3L) (ends[1:2] + ends[2:3]) / 2 else numeric(0)
      for (cut in c(quantile(v0, c(0.2, 0.5, 0.8), names = FALSE), ends)) {
        low <- if (link.s == "log") -8 else 0
        e <- (if (link.s == "log") 6 else 3) / max(max(v0) - cut, 1e-3 * sd_s[j])
        v <- par
        v[px + seq_len(ps)] <- (low - e * cut) * const_s
        v[px + j] <- v[px + j] + sgn * e
        out <- c(out, list(v))
      }
    }
    out
  }

  solved <- list()
  solve_model <- function(fam, z) {
    key <- paste(fam, z)
    if (is.null(solved[[key]])) solved[[key]] <<- compute_model(fam, z)
    as.vector(solved[[key]]$par)
  }
  compute_model <- function(fam, z) {
    k <- if (z) ps else 1L
    up <- if (z) const_s else 1.0
    b <- seq_len(px)
    starts <- nested <- list()
    if (fam == "Binomial") {
      starts <- list(beta0)
      nested <- list(rep(0.0, px))
    } else if (fam == "BetaBinomial") {
      q <- solve_model("Binomial", FALSE)
      nested <- list(c(q, -30.0))
      num <- sum((y - size * p0)^2 - size * p0 * (1 - p0))
      den <- sum(size^2 * p0 * (1 - p0) - (y - size * p0)^2)
      r_mom <- if (den > 0 && num > 0) num / den else 1e-4
      starts <- lapply(c(max(-6.0, min(2.0, log(max(1e-4, r_mom)))), -3.0), function(e) c(q, e))
    } else if (fam == "QBD2") {
      q <- solve_model("Binomial", FALSE)
      if (z && !is.null(const_s)) {
        w <- solve_model(fam, FALSE)
        nested <- list(c(w[b], w[px + 1L] * const_s))
      }
      if (link.s != "log") {
        nested <- c(nested, list(c(q, rep(0.0, k))))
      } else if (!is.null(up)) {
        nested <- c(nested, list(c(q, s_zero * up)))
      }
      alt <- switch(link.s, identity = c(-0.5 * p_low, 0.02), log = c(-6.0, -3.0), c(-2.0, 0.8))
      starts <- c(nested[z], lapply(c(s_mom, alt), function(e) {
        c(q, if (is.null(up)) rep(0.0, k) else e * up)
      }))
      if (z && !is.null(const_s)) starts <- c(starts, slope_starts(nested[[1L]]))
    } else {
      w <- solve_model("QBD2", z)
      bb <- solve_model("BetaBinomial", FALSE)
      if (z && !is.null(const_s)) {
        v <- solve_model(fam, FALSE)
        nested <- list(c(v[b], v[px + 1L] * const_s, v[px + 2L]))
      }
      if (length(nested)) {
        near <- if (link.s == "log") -4.0 else 0.0
        bb_start <- c(bb[b], near * const_s, r_of(max(exp(bb[px + 1L]), 0.05)))
        starts <- c(nested, slope_starts(nested[[1L]]), slope_starts(bb_start))
      }
      nested <- c(nested, list(c(w, if (link.r == "log") -30.0 else 0.0)))
      if (!is.null(up) || link.s != "log") {
        zero <- if (link.s == "log") s_zero * up else rep(0.0, k)
        nested <- c(nested, list(c(bb[b], zero, r_of(exp(bb[px + 1L])))))
      }
      # The score vanishes along (s, r) = (-1/2, 1) at r = 0, so the start leaves r = 0 that way
      for (e in c(1e-6, 1e-3, 1e-2, 0.1)) {
        v <- w
        if (link.s == "identity" && !is.null(up)) v[px + seq_len(k)] <- v[px + seq_len(k)] - up * e / 2
        starts <- c(starts, list(c(v, r_of(e))))
      }
      if (!is.null(up)) {
        near <- switch(link.s, identity = 1e-3, log = -4.0, 0.05)
        for (e in c(near, if (link.s != "log") -near)) {
          starts <- c(starts, list(c(bb[b], e * up, r_of(exp(bb[px + 1L])))))
        }
      }
    }
    walls <- (fam %in% c("QBD2", "QPD2") && link.s == "identity") || (fam == "QPD2" && link.r == "identity")
    best_fit(starts, nested, engine(fam, z), screen = if (walls) 0L else 6L)
  }
  use_z <- family %in% c("QBD2", "QPD2") && !(ps == 1L && all(Z_s == 1.0))
  solve_model(family, use_z)
  fit <- solved[[paste(family, use_z)]]

  # P(y | p, s, r) = P(y | p, s + r, -r). The solution with r >= 0 is reported whenever the link of
  # s can represent s + r for every observation.
  is <- px + 1L
  ir <- px + ps + 1L
  if (family == "QPD2" && link.r == "identity" && fit$par[ir] < 0) {
    par2 <- fit$par
    par2[ir] <- -par2[ir]
    s2 <- if (link.s == "log" && ps == 1L && all(Z_s == 1.0)) exp(fit$par[is]) + fit$par[ir] else -1.0
    if (link.s == "identity" && !is.null(const_s)) {
      par2[px + seq_len(ps)] <- par2[px + seq_len(ps)] + fit$par[ir] * const_s
    } else {
      par2[is] <- if (s2 > 0) log(s2) else NA_real_
    }
    if (!anyNA(par2)) {
      mirror <- engine(family, use_z)(par2)
      if (isTRUE(mirror$valid) && mirror$par[ir] >= 0 && mirror$ll >= fit$ll - 1e-9) fit <- mirror
    }
  }

  par_hat <- as.vector(fit$par)
  beta_hat <- par_hat[seq_len(px)]
  names(beta_hat) <- colnames(X)

  eta1 <- as.vector(X %*% beta_hat + off)
  prob <- mean_prob(eta1, link)
  p_hat <- prob$p
  q_hat <- prob$q

  delta_hat <- numeric(0)
  r_par_hat <- numeric(0)
  s_vec <- rep(0.0, m)
  r_vec <- rep(0.0, m)

  if (family %in% c("QBD2", "QPD2")) {
    delta_hat <- par_hat[(px + 1L):(px + ps)]
    names(delta_hat) <- colnames(Z_s)
    eta2 <- as.vector(Z_s %*% delta_hat)
    if (link.s == "softmin") {
      min_pq <- pmin(p_hat, q_hat)
      m_tau <- min_pq * exp(-(1 / tau) * log1p(exp(-tau * abs(log(q_hat) - log(p_hat)))))
      s_vec <- (m_tau / size) * (exp(eta2) - 1)
    } else if (link.s == "poly") {
      s_vec <- (p_hat * q_hat / size) * (exp(eta2) - 1)
    } else if (link.s == "identity") {
      s_vec <- eta2
    } else {
      s_vec <- exp(eta2)
    }
  }
  s_vec[!has_trials] <- 0.0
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

  fisher <- fit$fisher
  has_fisher <- nrow(fisher) == length(par_hat)
  if (has_fisher) rownames(fisher) <- colnames(fisher) <- par_names
  wald <- wald_info(fit)
  vcov_mat <- wald_vcov(if (has_fisher) fisher else -hess, wald)
  warn_not_converged(fit)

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
    fisher = fisher,
    cond.hess = fit$cond.hess,
    fitted.prob = p_hat,
    fitted.values = size * p_hat,
    s = s_vec,
    r = r_vec,
    linear.predictors = eta1,
    logLik = ll,
    df = k,
    nobs = sum(has_trials),
    AIC = -2 * ll + 2 * k,
    BIC = -2 * ll + log(sum(has_trials)) * k,
    iterations = fit$iterations,
    convergence = fit$convergence,
    message = convergence_message(fit$convergence, fit$at.bound),
    wald = wald,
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

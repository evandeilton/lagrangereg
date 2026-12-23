#' Orthogonally Parameterized Lagrangian Katz (LKD) and ZILKD Regression
#'
#' Fits regression models for count data \eqn{Y_i \in \{0, 1, 2, \dots\}} using
#' the orthogonally parameterized Lagrangian Katz (`"LKD"`), Generalized Poisson
#' (`"GPD"`), Negative Binomial Type 1 (`"NB1"`), or Poisson (`"Poisson"`)
#' families with fixed or varying dispersion (`formula.phi`), optional
#' zero-inflation (`formula.zi`), and truncated normalized underdispersion
#' (`regime = "truncated"` or `"auto"`).
#'
#' @param formula Two-sided formula specifying the log-mean submodel
#'   \eqn{\log \mu_i = x_i^\top \gamma}.
#' @param formula.phi One-sided formula specifying the log-dispersion submodel
#'   \eqn{\log \phi_i = z_i^\top \delta} (default `~ 1`).
#' @param formula.zi Optional one-sided formula specifying the logit zero-inflation
#'   submodel \eqn{\mathrm{logit}(\pi_i) = v_i^\top \alpha} (default `NULL`).
#' @param data Optional data frame containing the variables in the model.
#' @param subset Optional subset specification.
#' @param na.action Function indicating what should happen when data contain `NA`s.
#' @param offset Optional numeric offset vector for the log-mean linear predictor.
#' @param family One of `"LKD"`, `"GPD"`, `"NB1"`, or `"Poisson"`.
#' @param regime Support regime: `"auto"` (default), `"full"`, or `"truncated"`.
#' @param t.cap Optional positive integer truncation cap.
#' @param control Control list created by [lagrangereg.control()].
#' @param ... Arguments of [lagrangereg.control()], which override those in
#'   `control`. Other arguments are an error.
#'
#' @details
#' Zero-inflated models start with a few EM iterations and continue with Newton
#' steps on the observed-data log-likelihood.
#'
#' Every model is also started from the fits of its submodels, and the best point
#' found is returned. Up to 1e-8, its log-likelihood is therefore not below that of
#' these submodels fitted with the same data and settings:
#' \itemize{
#'   \item the same family with constant dispersion, with constant inflation, or
#'     without inflation (when the constant is in the span of the covariates);
#'   \item the full regime, for `regime = "auto"` or `"truncated"` without `t.cap`;
#'   \item GPD within LKD, NB1 within LKD with constant dispersion, and Poisson
#'     within all families.
#' }
#' This does not imply that the global maximum is found.
#'
#' The predictors are restricted to \eqn{[-300, 30]}{[-300, 30]} for
#' \eqn{\log \mu}{log mu} and for the NB1 dispersion, \eqn{[-30, 30]}{[-30, 30]}
#' for \eqn{\log \phi}{log phi} and `eta.beta`, and \eqn{[-10^5, 10^5]}{[-1e5, 1e5]}
#' for the inflation part.
#'
#' The end of the support of the truncated model is computed with a relative
#' tolerance of 1e-12, so at a parameter value where the support size changes the
#' log-likelihood is the one-sided limit.
#'
#' @return An object of class `c("lkdreg", "lagrangereg")`. The components
#'   `convergence` and `message` describe the solution; the codes are listed in
#'   [lagrangereg.control()]. Standard errors that are undefined at the solution
#'   are `NA` in `vcov`.
#' @export
lkdreg <- function(formula,
                   formula.phi = ~ 1,
                   formula.zi = NULL,
                   data,
                   subset,
                   na.action,
                   offset,
                   family = c("LKD", "GPD", "NB1", "Poisson"),
                   regime = c("auto", "full", "truncated"),
                   t.cap = NULL,
                   control = lagrangereg.control(),
                   ...) {
  cl <- match.call()
  family <- match.arg(family)
  regime <- match.arg(regime)
  control <- merge_control(control, list(...))

  if (missing(data)) data <- environment(formula)
  mf_call <- match.call(expand.dots = FALSE)
  m_idx <- match(c("formula", "data", "subset", "na.action", "offset"), names(mf_call), 0L)
  mf_call <- mf_call[c(1L, m_idx)]
  mf_call[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf_call, parent.frame())

  y <- as.integer(model.response(mf))
  X <- model.matrix(terms(mf), mf)
  n <- length(y)
  px <- ncol(X)

  off <- model.offset(mf)
  if (is.null(off)) off <- rep(0.0, n) else off <- as.double(off)

  data_sub <- if (is.data.frame(data)) data[rownames(mf), , drop = FALSE] else mf
  Z_phi <- model.matrix(formula.phi, data = data_sub)
  pphi <- ncol(Z_phi)

  has_zi <- !is.null(formula.zi)
  V_zi <- if (has_zi) model.matrix(formula.zi, data = data_sub) else matrix(0.0, nrow = n, ncol = 0L)
  pv <- ncol(V_zi)

  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)

  # Poisson regression and the Pearson dispersion supply the starting values
  pois_fit <- glm.fit(X, y, offset = off, family = poisson())
  gamma0 <- unname(coef(pois_fit))
  gamma0[is.na(gamma0)] <- 0.0
  mu0 <- pmax(exp(as.vector(X %*% gamma0 + off)), 1e-4)
  phi_p <- max(1e-3, sum((y - mu0)^2 / mu0) / max(1, n - px))

  # A model is given by its family, the use of the covariates of phi (z), the inflation part
  # (v: 0 none, 1 constant, 2 with covariates) and the regime. Each model starts from the
  # solutions of its submodels, so its log-likelihood is never below theirs.
  const_z <- constant_coef(Z_phi)
  const_v <- if (has_zi) constant_coef(V_zi) else NULL
  one <- matrix(1.0, n, 1L)
  pi0 <- max(0.02, min(0.90, mean(y == 0L) - mean(exp(-mu0))))
  # Starts of a non-constant inflation predictor: the logistic regression of I(y = 0) and, for few
  # covariates, a steep slope of either sign in each one
  zi_starts <- if (has_zi) {
    a <- unname(coef(suppressWarnings(glm.fit(V_zi, as.numeric(y == 0L), family = binomial()))))
    out <- list(pmax(pmin(ifelse(is.na(a), 0.0, a), 10.0), -10.0))
    sdv <- apply(V_zi, 2L, sd)
    vary <- which(sdv > 1e-8)
    if (!is.null(const_v) && length(vary) <= 3L) {
      for (k in vary) for (slope in c(-3.0, 3.0) / sdv[k]) {
        a <- (qlogis(pi0) - slope * mean(V_zi[, k])) * const_v
        a[k] <- a[k] + slope
        out <- c(out, list(a))
      }
      # Counts are all zero beyond the most extreme positive count: a step in the inflation
      # probability placed there is a separation that always raises the likelihood
      for (k in vary) for (sgn in c(-1.0, 1.0)) {
        v <- sgn * V_zi[, k]
        cut <- max(v[y > 0L], -Inf)
        if (!is.finite(cut) || !any(v > cut)) next
        slope <- 40.0 / max(min(v[v > cut]) - cut, 1e-3 * sdv[k])
        a <- -slope * (cut + min(v[v > cut])) / 2 * const_v
        a[k] <- a[k] + sgn * slope
        a <- a * min(1.0, 5e4 / max(abs(V_zi %*% a)))
        out <- c(out, list(structure(a, separation = TRUE)))
      }
    }
    out
  }

  engine <- function(m) {
    Z <- if (m$z) Z_phi else one
    V <- if (m$v == 2L) V_zi else one
    nc <- px + if (m$fam == "Poisson") 0L else ncol(Z) + (m$fam == "LKD")
    code <- switch(m$fam, Poisson = 0L, GPD = 1L, NB1 = 2L, LKD = 3L)
    reg <- switch(m$regime, auto = 0L, full = 1L, truncated = 2L)
    # EM iterations help only when the inflation part was not fitted jointly with the counts
    function(par, maxit = control$maxit, warm = FALSE) {
      em <- if (!warm && maxit > 0L && isTRUE(attr(par, "em"))) 2L else 0L
      if (m$v == 0L) {
        lkd_fit_cpp(par, y, X, Z, off, code, reg, tc,
                    maxit, control$reltol, control$gradtol, control$trace)
      } else {
        zilkd_fit_cpp(par[seq_len(nc)], par[-seq_len(nc)], y, X, Z, V, off, code, reg, tc,
                      maxit, control$reltol, control$gradtol, em, control$trace)
      }
    }
  }
  # Split a parameter vector into its mean, dispersion, shape and inflation blocks
  blocks <- function(par, m) {
    k <- if (m$fam == "Poisson") 0L else if (m$z) pphi else 1L
    b <- if (m$fam == "LKD") px + k + 1L else integer(0)
    at <- px + k + length(b)
    list(g = par[seq_len(px)], d = par[px + seq_len(k)], b = par[b],
         a = if (m$v > 0L) par[(at + 1L):length(par)])
  }
  # Move the dispersion coefficients of a start inside the full domain phi (1 - beta) > 1
  interior <- function(w, m, gap = 0.05) {
    if (m$regime != "full" || !m$fam %in% c("GPD", "LKD")) return(w)
    Z <- if (m$z) Z_phi else one
    wall <- if (m$fam == "LKD") log1p(exp(w$b)) else 0.0
    low <- min(Z %*% w$d) - wall
    if (low < gap) {
      up <- if (m$z) const_z else 1.0
      w$d <- if (is.null(up)) {
        d <- qr.coef(qr(Z), rep(wall + 2 * gap, n))
        ifelse(is.na(d), 0.0, d)
      } else {
        w$d + (gap - low) * up
      }
    }
    w
  }

  solved <- list()
  solve_model <- function(m) {
    key <- paste(unlist(m), collapse = "/")
    if (is.null(solved[[key]])) solved[[key]] <<- compute_model(m)
    solved[[key]]
  }
  sub_model <- function(m, ...) {
    m2 <- m
    ch <- list(...)
    m2[names(ch)] <- ch
    if (m2$fam %in% c("Poisson", "NB1")) m2$regime <- if (is.null(t.cap)) "auto" else regime
    if (m2$fam == "Poisson") m2$z <- FALSE
    fit <- solve_model(m2)
    structure(blocks(as.vector(fit$par), m2), ll = fit$ll)
  }
  compute_model <- function(m) {
    starts <- nested <- list()
    add <- function(w, em = FALSE, keep = FALSE) {
      s <- structure(unlist(interior(w, m), use.names = FALSE), em = em, keep = keep, base = attr(w, "ll"))
      starts <<- c(starts, list(s))
    }
    nest <- function(w) nested <<- c(nested, list(unlist(w, use.names = FALSE)))
    up <- if (m$z) const_z else 1.0

    if (m$z && !is.null(const_z)) {
      w <- sub_model(m, z = FALSE)
      w$d <- w$d * const_z
      add(w)
      nest(w)
    }
    if (m$v == 2L && !is.null(const_v)) {
      w <- sub_model(m, v = 1L)
      w$a <- w$a * const_v
      add(w)
      nest(w)
    }
    if (m$v > 0L) {
      w <- sub_model(m, v = 0L)
      if (m$v == 1L) {
        nest(c(w[c("g", "d", "b")], list(a = -30.0)))
        for (a in unique(c(qlogis(pi0), if (pi0 > 0.1) -3.0))) add(c(w[c("g", "d", "b")], list(a = a)), em = TRUE)
      } else {
        for (a in zi_starts) {
          add(c(w[c("g", "d", "b")], list(a = a)), em = TRUE, keep = isTRUE(attr(a, "separation")))
        }
      }
    }
    if (m$regime != "full" && is.null(t.cap) && m$fam %in% c("GPD", "LKD")) {
      w <- sub_model(m, regime = "full")
      add(w)
      nest(w)
    }
    if (m$fam == "GPD") {
      w <- sub_model(m, fam = "Poisson")
      w$d <- rep(0.0, if (m$z) pphi else 1L)
      nest(w)
      if (!is.null(up)) w$d <- log(phi_p) * up
      add(w)
    } else if (m$fam == "NB1" && !is.null(up)) {
      w <- sub_model(m, fam = "Poisson")
      w$d <- -30.0 * up
      nest(w)
      for (e in c(log(max(0.1, phi_p - 1.0)), -3.0)) {
        w$d <- e * up
        add(w)
      }
    } else if (m$fam == "LKD") {
      w <- sub_model(m, fam = "GPD")
      w$b <- -30.0
      nest(w)
      # With inflation the count model already supplies its best shape as a start; small samples
      # have more local maxima
      for (eb in if (m$v == 0L || n <= 200L) c(-2.5, -0.8, 0.2, 1.2) else c(-2.5, 0.2)) {
        w$b <- eb
        add(w)
      }
      if (!m$z) {
        # NB1 is the LKD with b = 0, that is beta = 1 - 1 / phi
        w <- sub_model(m, fam = "NB1")
        w$b <- max(-30.0, w$d)
        w$d <- log1p(exp(w$b))
        nest(w)
        if (m$regime == "full" && w$b > -30.0) {
          attr(nested[[length(nested)]], "wall") <- px + 1:2
        }
        wall <- w$d
        for (h in c(-0.1, 0.1)) {
          w$d <- wall + h
          add(w)
        }
      }
    }
    if (m$fam == "Poisson" && m$v == 0L) {
      starts <- list(gamma0)
      nested <- list(rep(0.0, px))
    }
    best_fit(starts, nested, engine(m), screen = if (m$regime == "full") 0L else 6L,
             quick = sum(y) > 1000)
  }

  fit <- solve_model(list(fam = family, z = family != "Poisson" && pphi > 1L,
                          v = if (!has_zi) 0L else if (pv == 1L && all(V_zi == 1.0)) 1L else 2L,
                          regime = regime))

  if (!has_zi) {
    par_hat <- as.vector(fit$par)
    gamma_hat <- par_hat[seq_len(px)]
    names(gamma_hat) <- colnames(X)
    delta_hat <- if (family == "Poisson") numeric(0) else {
      d <- par_hat[(px + 1L):(px + pphi)]
      names(d) <- colnames(Z_phi)
      d
    }
    shape_hat <- if (family == "LKD") c(eta.beta = par_hat[px + pphi + 1L]) else numeric(0)
    alpha_hat <- numeric(0)
    pi_vec <- rep(0.0, n)
  } else {
    par_hat <- as.vector(fit$par)
    cpar_hat <- as.vector(fit$count.par)
    gamma_hat <- cpar_hat[seq_len(px)]
    names(gamma_hat) <- colnames(X)
    delta_hat <- if (family == "Poisson") numeric(0) else {
      d <- cpar_hat[(px + 1L):(px + pphi)]
      names(d) <- colnames(Z_phi)
      d
    }
    shape_hat <- if (family == "LKD") c(eta.beta = cpar_hat[px + pphi + 1L]) else numeric(0)
    alpha_hat <- as.vector(fit$alpha)
    names(alpha_hat) <- colnames(V_zi)
    pi_vec <- plogis(as.vector(V_zi %*% alpha_hat))
  }

  eta_mu <- as.vector(X %*% gamma_hat + off)
  mu_hat <- exp(eta_mu)
  if (family == "Poisson") {
    phi_vec <- rep(1.0, n)
    beta_hat <- 0.0
  } else if (family == "GPD") {
    phi_vec <- exp(as.vector(Z_phi %*% delta_hat))
    beta_hat <- 0.0
  } else if (family == "NB1") {
    phi_vec <- 1.0 + exp(as.vector(Z_phi %*% delta_hat))
    beta_hat <- 1.0 - 1.0 / phi_vec
  } else {
    phi_vec <- exp(as.vector(Z_phi %*% delta_hat))
    beta_hat <- plogis(unname(shape_hat[1L]))
  }

  # Exact response mean (accounting for zero-inflation and truncation)
  fitted_resp <- (1 - pi_vec) * mu_hat

  par_names <- c(colnames(X),
                 if (length(delta_hat)) paste0("phi:", names(delta_hat)),
                 if (length(shape_hat)) "shape:eta.beta",
                 if (length(alpha_hat)) paste0("zi:", names(alpha_hat)))
  names(par_hat) <- par_names
  hess <- fit$hess
  rownames(hess) <- colnames(hess) <- par_names
  wald <- wald_info(fit)
  vcov_mat <- wald_vcov(-hess, wald)
  warn_not_converged(fit)

  ll <- as.double(fit$ll)
  k <- length(par_hat)

  structure(list(
    call = cl,
    family = family,
    model.type = "count",
    regime = regime,
    t.cap = t.cap,
    zero.inflated = has_zi,
    coefficients = list(mean = gamma_hat, dispersion = delta_hat, shape = shape_hat, zero = alpha_hat),
    par = par_hat,
    vcov = vcov_mat,
    hessian = hess,
    cond.hess = fit$cond.hess,
    fitted.values = fitted_resp,
    mu = mu_hat,
    phi = phi_vec,
    beta = beta_hat,
    pi = pi_vec,
    linear.predictors = eta_mu,
    logLik = ll,
    df = k,
    nobs = n,
    AIC = -2 * ll + 2 * k,
    BIC = -2 * ll + log(n) * k,
    iterations = fit$iterations,
    convergence = fit$convergence,
    message = convergence_message(fit$convergence, fit$at.bound),
    wald = wald,
    y = y,
    X = X,
    Z.phi = Z_phi,
    V.zi = V_zi,
    offset = off,
    terms = terms(mf),
    formula = formula,
    formula.phi = formula.phi,
    formula.zi = formula.zi,
    model = mf,
    control = control
  ), class = c("lkdreg", "lagrangereg"))
}

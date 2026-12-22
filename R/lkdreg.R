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
#' @param ... Additional arguments passed to [lagrangereg.control()].
#'
#' @return An object of class `c("lkdreg", "lagrangereg")`.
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

  model_code <- switch(family, Poisson = 0L, GPD = 1L, NB1 = 2L, LKD = 3L)
  regime_code <- switch(regime, auto = 0L, full = 1L, truncated = 2L)
  tc <- if (is.null(t.cap)) -1L else as.integer(t.cap)

  # Gate G1 Initialization (without the prototype 1.1 underdispersion clamp bug!)
  pois_fit <- glm.fit(X, y, offset = off, family = poisson())
  gamma0 <- unname(coef(pois_fit))
  gamma0[is.na(gamma0)] <- 0.0
  mu0 <- pmax(exp(as.vector(X %*% gamma0 + off)), 1e-4)
  phi_p <- max(1e-3, sum((y - mu0)^2 / mu0) / max(1, n - px))

  delta0_int <- if (family == "NB1") {
    log(max(0.1, phi_p - 1.0))
  } else if (regime == "full") {
    log(max(1.05, phi_p))
  } else {
    log(phi_p)
  }

  if (!has_zi) {
    if (family == "Poisson") {
      par_init <- gamma0
      fit <- lkd_fit_cpp(par_init, y, X, Z_phi, off, model_code, regime_code, tc,
                         control$maxit, control$reltol, control$gradtol, control$trace)
    } else if (family %in% c("GPD", "NB1")) {
      par_init <- c(gamma0, delta0_int, rep(0.0, pphi - 1L))
      fit <- lkd_fit_cpp(par_init, y, X, Z_phi, off, model_code, regime_code, tc,
                         control$maxit, control$reltol, control$gradtol, control$trace)
    } else {
      # Multi-start away from beta = 0 fold (Gate G1 Sec. 3.2: GPD first, then eta_beta in {-2.0, -0.5})
      gpd_init <- c(gamma0, delta0_int, rep(0.0, pphi - 1L))
      gpd_fit <- lkd_fit_cpp(gpd_init, y, X, Z_phi, off, 1L, regime_code, tc,
                             control$maxit, control$reltol, control$gradtol, FALSE)
      base_par <- if (isTRUE(gpd_fit$valid)) as.vector(gpd_fit$par) else gpd_init
      best_fit <- NULL
      for (eb0 in c(-2.5, -0.8, 0.2)) {
        cand_init <- c(base_par, eb0)
        cand <- lkd_fit_cpp(cand_init, y, X, Z_phi, off, 3L, regime_code, tc,
                            control$maxit, control$reltol, control$gradtol, control$trace)
        if (isTRUE(cand$valid) && (is.null(best_fit) || cand$ll > best_fit$ll)) {
          best_fit <- cand
        }
      }
      fit <- best_fit
    }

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
    # ZILKD via Native C++ Monotonic EM (Theorem 5)
    p0_emp <- mean(y == 0L)
    p0_poi <- mean(exp(-mu0))
    pi0 <- max(0.02, min(0.90, p0_emp - p0_poi))
    alpha0 <- c(log(pi0 / (1 - pi0)), rep(0.0, pv - 1L))

    cpar0 <- if (family == "Poisson") {
      gamma0
    } else if (family %in% c("GPD", "NB1")) {
      c(gamma0, delta0_int, rep(0.0, pphi - 1L))
    } else {
      c(gamma0, delta0_int, rep(0.0, pphi - 1L), -1.2)
    }

    fit <- zilkd_em_fit_cpp(
      count_par_init = cpar0, alpha_init = alpha0,
      y = y, X = X, Z_phi = Z_phi, V_zi = V_zi, offset = off,
      model_code = model_code, regime_code = regime_code, t_cap = tc,
      maxit = control$maxit, reltol = control$reltol, trace = control$trace
    )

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
  vcov_mat <- tryCatch(solve(-hess), error = function(e) matrix(NA_real_, length(par_hat), length(par_hat)))
  rownames(vcov_mat) <- colnames(vcov_mat) <- par_names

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

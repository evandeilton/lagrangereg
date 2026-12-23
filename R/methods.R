#' S3 Methods and Diagnostics for `lagrangereg` Objects
#'
#' Standard R S3 methods and Gate G1 diagnostic/inference generics for objects
#' of class `"lagrangereg"` (including subclasses `"qpdreg"` and `"lkdreg"`).
#'
#' @param object,x An object of class `"lagrangereg"`.
#' @param digits Number of significant digits to print.
#' @param what Component selector for [coef()] (`"all"`, `"mean"`,
#'   `"dispersion"`, `"shape"`, `"zero"`).
#' @param type Type selector for [residuals()], [predict()], or [vcov()].
#' @param newdata Optional data frame for predictions.
#' @param seed Optional RNG seed for randomized quantile residuals.
#' @param ... Additional arguments.
#'
#' @section Standard errors:
#' `vcov()` and `summary()` return `NA` for every parameter whose Wald standard
#' error is undefined at the reported solution (see the convergence codes in
#' [lagrangereg.control()]):
#' \describe{
#'   \item{Code 4 (wall)}{the dispersion and shape parameters of [lkdreg()], and
#'     all parameters of [qpdreg()]. The other parameters get their covariance
#'     along the wall.}
#'   \item{Codes 6 and 7 (flat direction, limit)}{the parameters that move along
#'     the flat direction or run to a limit. The others get the covariance of the
#'     model with those parameters fixed.}
#'   \item{Codes 1, 3 and 5}{all parameters.}
#' }
#'
#' @name lagrangereg-methods
NULL

#' @rdname lagrangereg-methods
#' @export
print.lagrangereg <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Lagrangian / Quasi-Probability Regression Model\n")
  cat("Family:", x$family,
      if (isTRUE(x$zero.inflated)) "(Zero-Inflated)" else "",
      if (!is.null(x$regime)) paste0("[regime = ", x$regime, "]") else "",
      "\n")
  cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  cat("Mean coefficients:\n")
  print.default(format(x$coefficients$mean, digits = digits), print.gap = 2L, quote = FALSE)
  if (length(x$coefficients$dispersion) > 0L) {
    cat("\nDispersion coefficients:\n")
    print.default(format(x$coefficients$dispersion, digits = digits), print.gap = 2L, quote = FALSE)
  }
  if (length(x$coefficients$shape) > 0L) {
    cat(sprintf("\nShape parameter: beta = %.4f (eta.beta = %.4f)\n",
                x$beta, x$coefficients$shape[1L]))
  }
  if (length(x$coefficients$zero) > 0L) {
    cat("\nZero-inflation coefficients (logit):\n")
    print.default(format(x$coefficients$zero, digits = digits), print.gap = 2L, quote = FALSE)
  }
  cat(sprintf("\nLog-likelihood: %.4f on %d df | AIC: %.2f | BIC: %.2f\n",
              x$logLik, x$df, x$AIC, x$BIC))
  if (x$convergence != 0L) {
    cat(sprintf("Convergence code %d: %s\n", x$convergence, x$message))
  }
  invisible(x)
}

#' @rdname lagrangereg-methods
#' @export
summary.lagrangereg <- function(object, ...) {
  se <- sqrt(diag(object$vcov))
  zval <- object$par / se
  pval <- 2 * pnorm(abs(zval), lower.tail = FALSE)
  ctab <- cbind(Estimate = object$par, `Std. Error` = se, `z value` = zval, `Pr(>|z|)` = pval)
  structure(list(
    call = object$call,
    family = object$family,
    zero.inflated = isTRUE(object$zero.inflated),
    coefficients = ctab,
    logLik = object$logLik,
    df = object$df,
    nobs = object$nobs,
    AIC = object$AIC,
    BIC = object$BIC,
    iterations = object$iterations,
    convergence = object$convergence,
    message = object$message,
    cond.hess = object$cond.hess
  ), class = "summary.lagrangereg")
}

#' @rdname lagrangereg-methods
#' @export
print.summary.lagrangereg <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  cat("Family:", x$family, if (x$zero.inflated) "(Zero-Inflated)" else "", "\n\n")
  cat("Coefficients:\n")
  stats::printCoefmat(x$coefficients, digits = digits, signif.stars = TRUE, ...)
  cat(sprintf("\nLog-likelihood: %.4f on %d df (N = %d) | AIC: %.2f | BIC: %.2f\n",
              x$logLik, x$df, x$nobs, x$AIC, x$BIC))
  cat(sprintf("Convergence: %d (%d iterations) | Hessian cond: %.2e\n",
              x$convergence, x$iterations, x$cond.hess))
  cat("Message:", x$message, "\n")
  if (anyNA(x$coefficients[, "Std. Error"])) {
    cat("Note: Wald standard errors are undefined (NA) for parameters on a wall, at a kink,\n",
        "at a limit or in a flat direction; see ?lagrangereg.control.\n", sep = "")
  }
  if (is.finite(x$cond.hess) && x$cond.hess > 1e8) {
    cat("Note: Hessian condition number exceeds 1e8 (boundary / ridge ill-conditioning).\n")
  }
  invisible(x)
}

#' @rdname lagrangereg-methods
#' @export
coef.lagrangereg <- function(object, what = c("all", "mean", "dispersion", "shape", "zero"), ...) {
  what <- match.arg(what)
  switch(what,
    all = object$par,
    mean = object$coefficients$mean,
    dispersion = object$coefficients$dispersion,
    shape = object$coefficients$shape,
    zero = object$coefficients$zero
  )
}

#' @rdname lagrangereg-methods
#' @export
vcov.lagrangereg <- function(object, type = c("observed", "expected", "sandwich"), ...) {
  type <- match.arg(type)
  if (type == "expected" && !is.null(object$fisher) && nrow(object$fisher) == length(object$par)) {
    return(wald_vcov(object$fisher, object$wald))
  }
  object$vcov
}

#' @rdname lagrangereg-methods
#' @export
logLik.lagrangereg <- function(object, ...) {
  val <- object$logLik
  attr(val, "df") <- object$df
  attr(val, "nobs") <- object$nobs
  class(val) <- "logLik"
  val
}

#' @rdname lagrangereg-methods
#' @export
nobs.lagrangereg <- function(object, ...) object$nobs

#' @rdname lagrangereg-methods
#' @export
fitted.lagrangereg <- function(object, ...) object$fitted.values

#' @rdname lagrangereg-methods
#' @export
predict.lagrangereg <- function(object, newdata = NULL,
                                type = c("response", "prob", "mean", "dispersion", "zero", "link", "nominal"),
                                ...) {
  type <- match.arg(type)
  if (is.null(newdata)) {
    if (object$model.type == "bounded") {
      return(switch(type,
        response = object$fitted.values,
        prob = object$fitted.prob,
        mean = object$fitted.values,
        dispersion = object$s,
        link = object$linear.predictors,
        object$fitted.values
      ))
    } else {
      return(switch(type,
        response = object$fitted.values,
        mean = object$mu,
        nominal = object$mu,
        dispersion = object$phi,
        zero = object$pi,
        link = object$linear.predictors,
        object$fitted.values
      ))
    }
  }
  tt <- stats::delete.response(object$terms)
  X_new <- model.matrix(tt, data = newdata)
  eta1 <- as.vector(X_new %*% object$coefficients$mean)
  if (object$model.type == "bounded") {
    p_new <- switch(object$link,
      logit = plogis(eta1), probit = pnorm(eta1),
      cloglog = -expm1(-exp(eta1)), cauchit = 0.5 + atan(eta1) / pi
    )
    if (type == "link") return(eta1)
    return(p_new)
  } else {
    mu_new <- exp(eta1)
    if (type == "link") return(eta1)
    if (type %in% c("mean", "nominal")) return(mu_new)
    if (isTRUE(object$zero.inflated)) {
      V_new <- model.matrix(object$formula.zi, data = newdata)
      pi_new <- plogis(as.vector(V_new %*% object$coefficients$zero))
      if (type == "zero") return(pi_new)
      return((1 - pi_new) * mu_new)
    }
    return(mu_new)
  }
}

#' @rdname lagrangereg-methods
#' @export
residuals.lagrangereg <- function(object, type = c("quantile", "pearson", "response"),
                                  seed = NULL, ...) {
  type <- match.arg(type)
  if (type == "response") {
    return(object$y - object$fitted.values)
  }
  if (type == "pearson") {
    if (object$model.type == "bounded") {
      # A row without trials has v = 0 and residual 0
      prob <- mean_prob(object$linear.predictors, object$link)
      v <- object$size * prob$p * prob$q
      return((object$y - object$fitted.values) / sqrt(pmax(v, 1e-12)))
    } else {
      v <- object$phi * object$mu
      return((object$y - object$fitted.values) / sqrt(pmax(v, 1e-12)))
    }
  }

  # Exact Dunn & Smyth (1996) Randomized Quantile Residuals (Theorem 6)
  if (!is.null(seed)) set.seed(seed)
  y <- object$y
  if (object$model.type == "bounded") {
    k <- small_tail(object)
    # P(Y <= y) is the upper tail of the complement n - Y where the counts are mirrored
    cdf <- function(q) {
      out <- rep(NA_real_, length(y))
      for (m in c(FALSE, TRUE)) {
        i <- which(k$mirrored == m & object$size > 0L)
        if (!length(i)) next
        at <- if (m) object$size[i] - q[i] - 1L else q[i]
        out[i] <- lagrangedist::pqpd2(at, object$size[i], k$prob[i], object$s[i], object$r[i],
                                      lower.tail = !m)
      }
      out
    }
    a <- ifelse(y == 0L, 0.0, cdf(y - 1L))
    b <- cdf(y)
    # A row without trials carries no information: its residual is a standard normal draw
    a[object$size == 0L] <- 0.0
    b[object$size == 0L] <- 1.0
  } else if (isTRUE(object$zero.inflated)) {
    is_tr <- (object$regime == "truncated")
    a <- ifelse(y == 0L, 0.0, lagrangedist::pzilkd(y - 1L, object$mu, object$phi, object$beta, object$pi,
                                                   truncate = is_tr, t.cap = object$t.cap))
    b <- lagrangedist::pzilkd(y, object$mu, object$phi, object$beta, object$pi,
                              truncate = is_tr, t.cap = object$t.cap)
  } else {
    is_tr <- (object$regime == "truncated")
    a <- ifelse(y == 0L, 0.0, lagrangedist::plkd(y - 1L, object$mu, object$phi, object$beta,
                                                 truncate = is_tr, t.cap = object$t.cap))
    b <- lagrangedist::plkd(y, object$mu, object$phi, object$beta,
                            truncate = is_tr, t.cap = object$t.cap)
  }
  u <- runif(length(y), min = pmin(a, b), max = pmax(a, b))
  qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
}

#' Likelihood Ratio Test with Automatic Theorem 5 Boundary Mixtures
#'
#' Performs nested Likelihood Ratio Tests for `lagrangereg` models, applying
#' standard \eqn{\chi^2} distributions for interior hypotheses (e.g., Binomial
#' vs. QBD-II) and Self-Liang boundary mixtures (\eqn{\frac{1}{2}\chi^2_0 +
#' \frac{1}{2}\chi^2_1} or \eqn{\frac{1}{2}\chi^2_1 + \frac{1}{2}\chi^2_2})
#' where appropriate (Beta-Binomial vs. Binomial, GPD vs. LKD).
#'
#' @param object Null (nested) model of class `"lagrangereg"`.
#' @param ... Alternative (larger) model of class `"lagrangereg"`.
#' @export
lrtest <- function(object, ...) UseMethod("lrtest")

#' @rdname lrtest
#' @export
lrtest.lagrangereg <- function(object, ...) {
  models <- list(object, ...)
  if (length(models) != 2L) stop("lrtest.lagrangereg requires two nested models (null, alt).")
  m0 <- models[[1L]]
  m1 <- models[[2L]]
  stat <- max(0.0, 2.0 * (m1$logLik - m0$logLik))
  df_diff <- m1$df - m0$df

  # Automatic Theorem 5 boundary mixture detection
  boundary_note <- "Standard chi-square"
  if (m0$family == "Binomial" && m1$family == "BetaBinomial" && df_diff == 1L) {
    pval <- if (stat <= 0) 1.0 else 0.5 * pchisq(stat, df = 1, lower.tail = FALSE)
    boundary_note <- "Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1)"
  } else if (m0$family == "GPD" && m1$family == "LKD" && df_diff == 1L) {
    pval <- if (stat <= 0) 1.0 else 0.5 * pchisq(stat, df = 1, lower.tail = FALSE)
    boundary_note <- "Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1) (fold xi = 0)"
  } else if (m0$family == "Poisson" && m1$family == "LKD" && df_diff == 2L) {
    pval <- 0.5 * pchisq(stat, df = 1, lower.tail = FALSE) + 0.5 * pchisq(stat, df = 2, lower.tail = FALSE)
    boundary_note <- "Self-Liang boundary mixture: 0.5*chi2(1) + 0.5*chi2(2)"
  } else {
    pval <- pchisq(stat, df = max(1L, df_diff), lower.tail = FALSE)
  }

  structure(list(
    null.family = m0$family, alt.family = m1$family,
    logLik.null = m0$logLik, logLik.alt = m1$logLik,
    statistic = stat, df = df_diff, p.value = pval,
    null.distribution = boundary_note
  ), class = "lrtest.lagrangereg")
}

#' @export
print.lrtest.lagrangereg <- function(x, ...) {
  cat("Likelihood Ratio Test (", x$null.family, " vs. ", x$alt.family, ")\n", sep = "")
  cat(sprintf("  LRT = %.4f, df = %d, p-value = %.4g\n", x$statistic, x$df, x$p.value))
  cat("  Null distribution:", x$null.distribution, "\n")
  invisible(x)
}

#' Cook (1986) Local Influence Diagnostics in C++
#'
#' Computes local influence curvature diagnostics (\eqn{C_{\max}}, \eqn{l_{\max}},
#' \eqn{C_i}, conformal curvature \eqn{B_i}, and benchmark threshold \eqn{2/n})
#' natively in C++ via `arma::eig_sym` (Theorem 6).
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param type Perturbation scheme (`"case.weight"`).
#' @param ... Additional arguments.
#' @export
local.influence <- function(object, type = c("case.weight"), ...) UseMethod("local.influence")

#' @rdname local.influence
#' @export
local.influence.lagrangereg <- function(object, type = c("case.weight"), ...) {
  type <- match.arg(type)
  if (object$convergence != 0L) {
    warning("Local influence assumes an interior maximum; the fit has convergence code ",
            object$convergence, ".", call. = FALSE)
  }
  if (object$model.type == "bounded") {
    model_code <- switch(object$family, Binomial = 0L, QBD2 = 1L, BetaBinomial = 2L, QPD2 = 3L)
    link_code <- switch(object$link, logit = 0L, probit = 1L, cloglog = 2L, cauchit = 3L)
    link_s_code <- switch(object$link.s, softmin = 0L, poly = 1L, identity = 2L, log = 3L)
    link_r_code <- switch(object$link.r, identity = 0L, log = 1L)
    return(qpd2_local_influence_cpp(
      object$par, object$y, object$size, object$X, object$Z.s, object$offset,
      object$hessian, model_code, link_code, link_s_code, link_r_code, as.double(object$tau)
    ))
  } else {
    if (isTRUE(object$zero.inflated)) {
      stop("local.influence for ZILKD is scheduled for the next increment.")
    }
    model_code <- switch(object$family, Poisson = 0L, GPD = 1L, NB1 = 2L, LKD = 3L)
    regime_code <- switch(object$regime, auto = 0L, full = 1L, truncated = 2L)
    tc <- if (is.null(object$t.cap)) -1L else as.integer(object$t.cap)
    return(lkd_local_influence_cpp(
      object$par, object$y, object$X, object$Z.phi, object$offset,
      object$hessian, model_code, regime_code, tc
    ))
  }
}

#' Proper Scoring Rules (Log-Score, Brier/DSS, Ranked Probability Score) in C++
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param newdata Optional data frame for out-of-sample evaluation.
#' @param y.new Optional response vector for out-of-sample evaluation.
#' @param ... Additional arguments.
#' @export
scoring.rules <- function(object, newdata = NULL, y.new = NULL, ...) UseMethod("scoring.rules")

#' @rdname scoring.rules
#' @export
scoring.rules.lagrangereg <- function(object, newdata = NULL, y.new = NULL, ...) {
  if (object$model.type == "bounded") {
    k <- small_tail(object)
    use <- object$size > 0L
    return(qpd2_scoring_rules_cpp(k$y[use], object$size[use], k$prob[use], object$s[use], object$r[use]))
  } else {
    is_tr <- (object$regime == "truncated")
    tc <- if (is.null(object$t.cap)) -1L else as.integer(object$t.cap)
    return(lkd_scoring_rules_cpp(object$y, object$mu, object$phi,
                                 rep_len(object$beta, object$nobs), object$pi,
                                 truncate = is_tr, t_cap = tc))
  }
}

#' Detrended Q-Q (Worm) Plot of Randomized Quantile Residuals
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param seed Optional RNG seed.
#' @param plot Logical; if `TRUE`, draws the worm plot.
#' @param ... Graphical parameters passed to [graphics::plot()].
#' @export
wormplot <- function(object, seed = 123L, plot = TRUE, ...) UseMethod("wormplot")

#' @rdname wormplot
#' @export
wormplot.lagrangereg <- function(object, seed = 123L, plot = TRUE, ...) {
  r <- sort(residuals(object, type = "quantile", seed = seed))
  n <- length(r)
  z <- qnorm(stats::ppoints(n))
  detrended <- r - z
  if (isTRUE(plot)) {
    plot(z, detrended, xlab = "Unit normal quantile", ylab = "Deviation",
         main = paste("Worm Plot:", object$family), ...)
    abline(h = 0, lty = 2)
  }
  invisible(data.frame(theoretical = z, deviation = detrended))
}

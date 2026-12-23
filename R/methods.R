#' Methods for `lagrangereg` Objects
#'
#' Printing, summaries, extraction, prediction and residuals for objects of
#' class `"lagrangereg"`, which includes the subclasses `"lkdreg"` (from
#' [lkdreg()]) and `"qpdreg"` (from [qpdreg()]).
#'
#' @param object,x An object of class `"lagrangereg"`; for
#'   `print.summary.lagrangereg`, the value of `summary()`.
#' @param digits Number of significant digits to print.
#' @param what Component returned by `coef()`: `"all"` (default), `"mean"`,
#'   `"dispersion"`, `"shape"` or `"zero"`.
#' @param type For `vcov()`, `"observed"` (default), `"expected"` or
#'   `"sandwich"`; for `predict()`, `"response"` (default), `"prob"`, `"mean"`,
#'   `"dispersion"`, `"zero"`, `"link"` or `"nominal"`; for `residuals()`,
#'   `"quantile"` (default), `"pearson"` or `"response"`.
#' @param newdata Optional data frame for predictions.
#' @param seed Optional seed, passed to [set.seed()], for randomized quantile
#'   residuals. A seed changes the state of the random number generator of the
#'   session.
#' @param ... Further arguments; passed to [stats::printCoefmat()] by the print
#'   method of the summary and otherwise not used.
#'
#' @section Extractors:
#' `coef()` returns a named numeric vector; for `"qpdreg"` objects
#' `what = "shape"` and `what = "zero"` give `NULL`, and \eqn{r}{r} is in
#' `object$coefficients$r`. `logLik()` returns a `"logLik"` object with
#' attributes `df` and `nobs`, so that [stats::AIC()] and [stats::BIC()]
#' apply. `nobs()` returns the number of observations, `fitted()` the component
#' `fitted.values` (see [lkdreg()] and [qpdreg()]), and [stats::confint()] gives
#' Wald intervals from `coef()` and `vcov()`.
#'
#' `vcov()` returns the covariance matrix stored in the fit, which is based on
#' the observed information unless a [qpdreg()] model is fitted with
#' `vcov.type = "expected"`; this holds for `type = "observed"` as well. With
#' `type = "expected"` the inverse expected information is returned when the fit
#' stores it, and the stored matrix otherwise. No sandwich estimator is
#' computed: `type = "sandwich"` returns the stored matrix.
#'
#' @section Summary and printing:
#' `summary()` returns a list of class `"summary.lagrangereg"` with `call`,
#' `family`, `zero.inflated`, `coefficients` (a matrix of estimates, standard
#' errors, z values and two-sided normal p-values), `logLik`, `df`, `nobs`,
#' `AIC`, `BIC`, `iterations`, `convergence`, `message` and `cond.hess`. The
#' print methods return their argument invisibly.
#'
#' @section Predictions:
#' Without `newdata`, `predict()` returns a component of the fit, one value per
#' observation.
#'
#' | `type` | `"lkdreg"` | `"qpdreg"` |
#' |---|---|---|
#' | `"response"` | \eqn{(1-\pi)\mu}{(1 - pi) mu} | \eqn{n p}{n p} |
#' | `"prob"` | \eqn{(1-\pi)\mu}{(1 - pi) mu} | \eqn{p}{p} |
#' | `"mean"` | \eqn{\mu}{mu} | \eqn{n p}{n p} |
#' | `"nominal"` | \eqn{\mu}{mu} | \eqn{n p}{n p} |
#' | `"dispersion"` | \eqn{\phi}{phi} | \eqn{s}{s} |
#' | `"zero"` | \eqn{\pi}{pi} | \eqn{n p}{n p} |
#' | `"link"` | \eqn{\log\mu}{log mu} | \eqn{g(p)}{g(p)} |
#'
#' With `newdata`, the values differ as follows.
#' \itemize{
#'   \item For `"qpdreg"` objects every `type` except `"link"` returns the
#'     probability \eqn{p}{p}, **not** a count: multiply by the number of
#'     trials to obtain the mean.
#'   \item For `"lkdreg"` objects, `"link"` returns \eqn{\log\mu}{log mu};
#'     `"mean"` and `"nominal"` return \eqn{\mu}{mu}; `"zero"` returns
#'     \eqn{\pi}{pi} and `"response"`, `"prob"` and `"dispersion"` return
#'     \eqn{(1-\pi)\mu}{(1 - pi) mu} for zero-inflated fits. For other fits
#'     every `type` except `"link"` returns \eqn{\mu}{mu}. The dispersion is
#'     not predicted for new data.
#'   \item Offsets are not applied, but the variables of [stats::offset()]
#'     terms must be in `newdata`.
#'   \item Factors in `newdata` need the same levels, in the same order, as in
#'     the fitted data.
#' }
#' For observations of a truncated model, \eqn{\mu}{mu} is not the mean of the
#' response (see [lkdreg()]).
#'
#' @section Residuals:
#' \describe{
#'   \item{`"response"`}{\eqn{y_i - \hat y_i}{y_i - yhat_i}, with
#'     \eqn{\hat y_i}{yhat_i} the fitted value.}
#'   \item{`"pearson"`}{for [lkdreg()],
#'     \eqn{(y_i - \hat y_i)/\sqrt{\phi_i\mu_i}}{(y_i - yhat_i)/sqrt(phi_i mu_i)},
#'     a variance that does not account for zero inflation or truncation; for
#'     [qpdreg()], \eqn{(y_i - n_i p_i)/\sqrt{n_i p_i q_i}}{(y_i - n_i p_i)/sqrt(n_i p_i q_i)},
#'     the binomial variance, for every family. The variance is bounded below
#'     by 1e-12.}
#'   \item{`"quantile"`}{randomized quantile residuals (Dunn and Smyth, 1996),
#'     \eqn{\Phi^{-1}(u_i)}{qnorm(u_i)} with \eqn{u_i}{u_i} uniform on
#'     \eqn{(F_i(y_i - 1), F_i(y_i))}{(F_i(y_i - 1), F_i(y_i))} and limited to
#'     \eqn{[10^{-12}, 1 - 10^{-12}]}{[1e-12, 1 - 1e-12]}, where
#'     \eqn{F_i}{F_i} is the fitted distribution function. A row of
#'     [qpdreg()] without trials gets a standard normal draw.}
#' }
#' For [lkdreg()], \eqn{F_i}{F_i} is truncated only when
#' `regime = "truncated"`. A fit with `regime = "auto"` whose likelihood is
#' truncated (\eqn{\phi_i < \phi_{\min}}{phi_i < phi_min} or `t.cap` given)
#' gets quantile residuals from the formula without truncation; fit with
#' `regime = "truncated"`, which has the same likelihood, to obtain them from
#' the fitted distribution.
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
#' @return `coef()`, `fitted()`, `predict()` and `residuals()` return numeric
#'   vectors, `vcov()` a matrix, `logLik()` a `"logLik"` object, `nobs()` an
#'   integer, `summary()` a list of class `"summary.lagrangereg"`, and the print
#'   methods their argument, invisibly.
#'
#' @references
#' Dunn, P. K. and Smyth, G. K. (1996). Randomized quantile residuals.
#' *Journal of Computational and Graphical Statistics*, 5(3), 236-244.
#' \doi{10.1080/10618600.1996.10474708}
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(x = rnorm(100))
#' d$y <- rnbinom(100, mu = exp(0.5 + 0.5 * d$x), size = 2)
#' fit <- lkdreg(y ~ x, data = d, family = "GPD")
#' fit
#' fit$convergence
#' coef(fit)
#' coef(fit, what = "dispersion")
#' vcov(fit)
#' confint(fit)
#' logLik(fit)
#' AIC(fit)
#' head(predict(fit, type = "dispersion"))
#' predict(fit, newdata = data.frame(x = 0:1))
#' head(residuals(fit, type = "pearson"))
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

#' Likelihood Ratio Test Between Two `lagrangereg` Fits
#'
#' Compares a null model with a larger alternative model by twice the
#' difference of their log-likelihoods.
#'
#' @details
#' With log-likelihoods \eqn{\ell_0}{l0} and \eqn{\ell_1}{l1} and numbers of
#' parameters \eqn{k_0}{k0} and \eqn{k_1}{k1}, the statistic is
#' \eqn{\Lambda = \max\{0, 2(\ell_1 - \ell_0)\}}{LR = max(0, 2 (l1 - l0))} on
#' \eqn{d = k_1 - k_0}{d = k1 - k0} degrees of freedom. The reference
#' distribution depends on the two families (Self and Liang, 1987):
#'
#' | null, alternative | \eqn{d}{d} | p-value |
#' |---|---|---|
#' | Binomial, BetaBinomial | 1 | \eqn{P(\chi^2_1 > \Lambda)/2}{P(chi2_1 > LR)/2}, and 1 if \eqn{\Lambda = 0}{LR = 0} |
#' | GPD, LKD | 1 | the same |
#' | Poisson, LKD | 2 | \eqn{\{P(\chi^2_1 > \Lambda) + P(\chi^2_2 > \Lambda)\}/2}{(P(chi2_1 > LR) + P(chi2_2 > LR))/2} |
#' | any other | | \eqn{P(\chi^2_{\max(1, d)} > \Lambda)}{P(chi2_max(1,d) > LR)} |
#'
#' The function does not check that the models are nested, that they are fitted
#' to the same data or that the first one is the smaller. It uses only the
#' families, the log-likelihoods and the numbers of parameters. The rows of the
#' table are selected by the family names, whatever the formulas.
#'
#' The last row applies the usual \eqn{\chi^2}{chi-square} distribution, whose
#' conditions do not hold for every pair. A null value on the boundary of the
#' parameter space occurs, for example, for Poisson against NB1, for Poisson
#' against GPD with `regime = "full"` and in tests of zero inflation. In QPD-II
#' with `link.s = "identity"`, the information of \eqn{(s, r)}{(s, r)} is
#' singular at \eqn{r = 0}{r = 0}, which concerns Binomial and QBD-II against
#' QPD-II. Interpret these p-values with care, and check the
#' `convergence` code of both fits: the asymptotic theory assumes maxima.
#'
#' @param object The null (smaller) model, of class `"lagrangereg"`.
#' @param ... The alternative (larger) model, of class `"lagrangereg"`.
#'
#' @return A list of class `"lrtest.lagrangereg"` with components
#'   `null.family`, `alt.family`, `logLik.null`, `logLik.alt`, `statistic`,
#'   `df`, `p.value` and `null.distribution` (a description of the reference
#'   distribution). Its print method returns the object invisibly.
#'
#' @references
#' Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum
#' likelihood estimators and likelihood ratio tests under nonstandard
#' conditions. *Journal of the American Statistical Association*, 82(398),
#' 605-610. \doi{10.1080/01621459.1987.10478472}
#'
#' Paul, S. R. (1982). Analysis of proportions of affected foetuses in
#' teratological experiments. *Biometrics*, 38(2), 361-370.
#' \doi{10.2307/2530450}
#'
#' @examples
#' set.seed(1)
#' y <- rnbinom(200, mu = 3, size = 2)
#' pois <- lkdreg(y ~ 1, family = "Poisson")
#' gpd <- lkdreg(y ~ 1, family = "GPD")
#' c(Poisson = pois$convergence, GPD = gpd$convergence)
#' lrtest(pois, gpd)
#'
#' # Rabbit fetus data (Paul, 1982): binomial against beta-binomial
#' if (requireNamespace("aod", quietly = TRUE)) {
#'   data("rabbits", package = "aod")
#'   f <- cbind(y, n - y) ~ group
#'   m0 <- qpdreg(f, data = rabbits, family = "Binomial")
#'   m1 <- qpdreg(f, data = rabbits, family = "BetaBinomial")
#'   print(c(m0$convergence, m1$convergence))
#'   test <- lrtest(m0, m1)
#'   print(test)
#'   print(test$p.value)
#' }
#'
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

#' Local Influence Diagnostics
#'
#' Local influence of the observations under case-weight perturbation
#' (Cook, 1986).
#'
#' @details
#' Let \eqn{\ell_\omega(\theta) = \sum_i \omega_i \ell_i(\theta)}{l_w(theta) = sum_i w_i l_i(theta)}
#' be the perturbed log-likelihood, \eqn{\Delta}{Delta} the matrix whose column
#' \eqn{i}{i} is the score \eqn{\Delta_i}{Delta_i} of observation \eqn{i}{i} at
#' the estimate, and \eqn{H}{H} the observed Hessian. The normal curvature in
#' the direction \eqn{l}{l}, \eqn{\|l\| = 1}{|l| = 1}, is
#' \deqn{C_l = 2\, l^\top \Delta^\top (-H)^{-1} \Delta\, l.}{C_l = 2 l' Delta' (-H)^{-1} Delta l.}
#' The function returns the maximum curvature \eqn{C_{\max}}{C.max}, its
#' direction \eqn{l_{\max}}{l.max}, the total local influence
#' \deqn{C_i = 2\, \Delta_i^\top (-H)^{-1} \Delta_i,}{C_i = 2 Delta_i' (-H)^{-1} Delta_i,}
#' the normalized values \eqn{B_i = C_i / \sum_j C_j}{B_i = C_i / sum_j C_j} and
#' the reference value \eqn{2/n}{2/n}, twice the mean of the \eqn{B_i}{B_i},
#' where \eqn{n}{n} is the number of rows. Eigenvalues of \eqn{-H}{-H} below
#' 1e-12 are replaced by 1e-12.
#'
#' The theory assumes an interior maximum; a warning is given when the
#' `convergence` code is not 0. Zero-inflated models are not supported and give
#' an error.
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param type Perturbation scheme; only `"case.weight"`.
#' @param ... Not used.
#'
#' @return A list with the components below. Rows of a [qpdreg()] fit without
#'   trials have influence 0.
#' \item{C.max}{numeric, the maximum curvature.}
#' \item{l.max}{one-column matrix, the unit direction of maximum curvature (its
#'   sign is arbitrary).}
#' \item{C.i}{one-column matrix of total local influences.}
#' \item{B.i}{one-column matrix \eqn{C_i / \sum_j C_j}{C_i / sum_j C_j}.}
#' \item{threshold}{numeric, \eqn{2/n}{2/n}.}
#'
#' @references
#' Cook, R. D. (1986). Assessment of local influence. *Journal of the Royal
#' Statistical Society, Series B*, 48(2), 133-169.
#' \doi{10.1111/j.2517-6161.1986.tb01398.x}
#'
#' Cameron, A. C. and Trivedi, P. K. (1986). Econometric models based on count
#' data: comparisons and applications of some estimators and tests. *Journal of
#' Applied Econometrics*, 1(1), 29-53. \doi{10.1002/jae.3950010104}
#'
#' @examples
#' set.seed(1)
#' y <- c(rpois(50, 3), 20)
#' fit <- lkdreg(y ~ 1, family = "GPD")
#' fit$convergence
#' li <- local.influence(fit)
#' which(li$B.i > li$threshold)
#'
#' # Doctor visits, Australian Health Survey (Cameron and Trivedi, 1986)
#' if (requireNamespace("AER", quietly = TRUE)) {
#'   data("DoctorVisits", package = "AER")
#'   gp <- lkdreg(visits ~ gender + age + illness + reduced,
#'                data = DoctorVisits, family = "GPD")
#'   print(gp$convergence)
#'   li <- local.influence(gp)
#'   print(li$C.max)
#'   top <- order(li$B.i, decreasing = TRUE)[1:5]
#'   print(DoctorVisits[top, c("visits", "illness", "reduced")])
#'   plot(li$B.i, type = "h", xlab = "observation", ylab = "B_i")
#'   abline(h = li$threshold, lty = 2)
#' }
#'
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

#' Proper Scoring Rules for Fitted Models
#'
#' Scores of the fitted predictive distributions at the observed counts
#' (Gneiting and Raftery, 2007; Czado, Gneiting and Held, 2009), negatively
#' oriented: smaller values are better.
#'
#' @details
#' With \eqn{P_i}{P_i} the fitted mass function, \eqn{F_i}{F_i} its
#' distribution function and \eqn{y_i}{y_i} the count:
#' \describe{
#'   \item{logarithmic score}{\eqn{-\log P_i(y_i)}{-log P_i(y_i)}.}
#'   \item{ranked probability score}{\eqn{\sum_k \{F_i(k) - I(y_i \le k)\}^2}{sum_k (F_i(k) - I(y_i <= k))^2}.
#'     For bounded counts the sum is over
#'     \eqn{k = 0, \ldots, n_i - 1}{k = 0, ..., n_i - 1}. For unbounded counts
#'     it starts at 0 and stops at the first
#'     \eqn{k \ge y_i}{k >= y_i} with
#'     \eqn{1 - F_i(k) < 10^{-8}}{1 - F_i(k) < 1e-8}, and at the latest at the
#'     larger of \eqn{y_i + 15}{y_i + 15} and the mean plus 8 standard
#'     deviations.}
#'   \item{Brier (quadratic) score, bounded counts only}{\eqn{\sum_{k=0}^{n_i} \{P_i(k) - I(y_i = k)\}^2}{sum_{k=0}^{n_i} (P_i(k) - I(y_i = k))^2}.}
#'   \item{Dawid-Sebastiani score, unbounded counts only}{\eqn{\log \sigma_i^2 + (y_i - m_i)^2/\sigma_i^2}{log sigma_i^2 + (y_i - m_i)^2 / sigma_i^2},
#'     with \eqn{m_i = (1 - \pi_i)\mu_i^*}{m_i = (1 - pi_i) mu*_i} and
#'     \eqn{\sigma_i^2 = (1 - \pi_i)(v_i^* + \pi_i \mu_i^{*2})}{sigma_i^2 = (1 - pi_i) (v*_i + pi_i mu*_i^2)},
#'     where \eqn{\mu_i^*}{mu*_i} and \eqn{v_i^*}{v*_i} are
#'     \eqn{\mu_i}{mu_i} and \eqn{\phi_i\mu_i}{phi_i mu_i}, or the mean and
#'     variance of the truncated distribution when `regime = "truncated"`.}
#' }
#' The scores are computed on the data of the fit: `newdata` and `y.new` are
#' not used.
#'
#' For [lkdreg()], the distribution is truncated only when
#' `regime = "truncated"`. For a fit with `regime = "auto"` whose likelihood is
#' truncated (\eqn{\phi_i < \phi_{\min}}{phi_i < phi_min} or `t.cap` given) the
#' scores use the formula without truncation, and the logarithmic scores do not
#' add up to `-logLik(object)`; fit with `regime = "truncated"`, which has the
#' same likelihood.
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param newdata,y.new Not used.
#' @param ... Not used.
#'
#' @return A list with one-column matrices of scores per observation and their
#'   means: `log.score`, `rps`, `mean.log.score` and `mean.rps`, and `brier`
#'   and `mean.brier` for [qpdreg()] or `dss` and `mean.dss` for [lkdreg()].
#'   Rows of a [qpdreg()] fit without trials are omitted.
#'
#' @references
#' Gneiting, T. and Raftery, A. E. (2007). Strictly proper scoring rules,
#' prediction, and estimation. *Journal of the American Statistical
#' Association*, 102(477), 359-378. \doi{10.1198/016214506000001437}
#'
#' Czado, C., Gneiting, T. and Held, L. (2009). Predictive model assessment for
#' count data. *Biometrics*, 65(4), 1254-1261.
#' \doi{10.1111/j.1541-0420.2009.01191.x}
#'
#' Gange, S. J., Munoz, A., Saez, M. and Alonso, J. (1996). Use of the
#' beta-binomial distribution to model the effect of policy changes on
#' appropriateness of hospital stays. *Applied Statistics*, 45(3), 371-382.
#' \doi{10.2307/2986094}
#'
#' @examples
#' set.seed(1)
#' y <- rnbinom(100, mu = 3, size = 2)
#' fit <- lkdreg(y ~ 1, family = "GPD")
#' fit$convergence
#' sc <- scoring.rules(fit)
#' c(log = sc$mean.log.score, rps = sc$mean.rps, dss = sc$mean.dss)
#'
#' # Inappropriate hospital days (Gange et al., 1996)
#' if (requireNamespace("gamlss.data", quietly = TRUE)) {
#'   data("aep", package = "gamlss.data")
#'   f <- cbind(noinap, los - noinap) ~ ward + year + loglos
#'   fits <- list(Binomial = qpdreg(f, data = aep, family = "Binomial"),
#'                BetaBinomial = qpdreg(f, data = aep, family = "BetaBinomial"),
#'                QBD2 = qpdreg(f, data = aep))
#'   print(sapply(fits, function(m) m$convergence))
#'   print(sapply(fits, function(m) {
#'     sc <- scoring.rules(m)
#'     c(log = sc$mean.log.score, brier = sc$mean.brier, rps = sc$mean.rps)
#'   }))
#' }
#'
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

#' Worm Plot of Randomized Quantile Residuals
#'
#' Detrended normal Q-Q plot (van Buuren and Fredriks, 2001) of the randomized
#' quantile residuals of a fitted model.
#'
#' @details
#' With the ordered residuals \eqn{r_{(i)}}{r_(i)} of
#' `residuals(object, type = "quantile", seed = seed)` and
#' \eqn{z_i = \Phi^{-1}\{p_i\}}{z_i = qnorm(p_i)}, where
#' \eqn{p_i}{p_i} are the points of [stats::ppoints()], the plot shows
#' \eqn{r_{(i)} - z_i}{r_(i) - z_i} against \eqn{z_i}{z_i}, with a dashed line
#' at zero. A model that describes the data gives points scattered around that
#' line. No pointwise bands are drawn. See [lagrangereg-methods] for the
#' residuals, including truncated [lkdreg()] fits.
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param seed Seed of the randomization (default 123); `NULL` uses the current
#'   state of the random number generator.
#' @param plot Logical; if `TRUE` (default), draws the plot.
#' @param ... Graphical parameters passed to [graphics::plot()]; `xlab`, `ylab`
#'   and `main` are set by the function and cannot be given.
#'
#' @return Invisibly, a data frame with columns `theoretical`
#'   (\eqn{z_i}{z_i}) and `deviation` (\eqn{r_{(i)} - z_i}{r_(i) - z_i}).
#'
#' @references
#' van Buuren, S. and Fredriks, M. (2001). Worm plot: a simple diagnostic
#' device for modelling growth reference curves. *Statistics in Medicine*,
#' 20(8), 1259-1277. \doi{10.1002/sim.746}
#'
#' Gange, S. J., Munoz, A., Saez, M. and Alonso, J. (1996). Use of the
#' beta-binomial distribution to model the effect of policy changes on
#' appropriateness of hospital stays. *Applied Statistics*, 45(3), 371-382.
#' \doi{10.2307/2986094}
#'
#' @examples
#' set.seed(1)
#' y <- rnbinom(100, mu = 3, size = 2)
#' fit <- lkdreg(y ~ 1, family = "GPD")
#' fit$convergence
#' w <- wormplot(fit)
#' head(w)
#'
#' # Inappropriate hospital days (Gange et al., 1996)
#' if (requireNamespace("gamlss.data", quietly = TRUE)) {
#'   data("aep", package = "gamlss.data")
#'   f <- cbind(noinap, los - noinap) ~ ward + year + loglos
#'   bin <- qpdreg(f, data = aep, family = "Binomial")
#'   qbd <- qpdreg(f, data = aep)
#'   print(c(bin$convergence, qbd$convergence))
#'   op <- par(mfrow = c(1, 2))
#'   wormplot(bin)
#'   wormplot(qbd)
#'   par(op)
#' }
#'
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

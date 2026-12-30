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
#' @param type For `vcov()`, `"observed"`, `"expected"` or `"sandwich"`, and `NULL`
#'   (default) for the matrix chosen in the fit; for `predict()`, one of the
#'   types of the section Predictions (default `"response"`); for `residuals()`,
#'   `"quantile"` (default), `"pearson"` or `"response"`.
#' @param newdata Optional data frame for predictions.
#' @param offset Numeric values, one or one per row of `newdata`, added to the
#'   linear predictor of the mean. Required with `newdata` when the model was
#'   fitted with the argument `offset`.
#' @param size Number of trials of the rows of `newdata`, one value or one per
#'   row, for [qpdreg()] models. By default it is taken from the response of the
#'   model formula, when all of its variables are in `newdata`.
#' @param seed Seed of the randomized quantile residuals: `NULL` (default)
#'   continues the random number stream of the session; a value is passed to
#'   [set.seed()], and `.Random.seed` is restored at the end. For the normal kind
#'   `"Box-Muller"` of [RNGkind()], a second value of a pair not yet used is lost.
#' @param ... Further arguments; passed to [stats::printCoefmat()] by the print
#'   method of the summary. The other methods accept the standard arguments of
#'   the methods for `lm` and `glm` objects, such as `complete` or, for new data
#'   in `predict()`, `na.action`, and ignore names that they do not know. A name
#'   close to one of the arguments of the method, such as `nwdata` for `newdata`,
#'   is an error, and so is a request for a result that is not available: `se.fit = TRUE` or
#'   `interval` in `predict()`, `correlation = TRUE`, `dispersion` or `vcov` in
#'   `summary()`, and `REML = TRUE` in `logLik()`. `vcov()` and `summary()`
#'   accept `vcov.type`, with the values of `type` in `vcov()`.
#'
#' @section Extractors:
#' `coef()` returns a named numeric vector; for `"qpdreg"` objects
#' `what = "shape"` and `what = "zero"` give `NULL`, and \eqn{r}{r} is in
#' `object$coefficients$r`. `logLik()` returns a `"logLik"` object with
#' attributes `df` and `nobs`, so that [stats::AIC()] and [stats::BIC()]
#' apply. `nobs()` returns the number of observations used, `fitted()` the
#' component `fitted.values` (see [lkdreg()] and [qpdreg()]), and
#' [`confint()`][confint.lagrangereg()] gives Wald intervals from `coef()` and `vcov()`,
#' or profile likelihood intervals.
#'
#' For a fit with `na.action = na.exclude`, `fitted()`, `residuals()` and
#' `predict()` without `newdata` have one value per row of the data after
#' `subset`, with `NA` for the rows removed for missing values, as in
#' [stats::glm()]. The components of the fit, [local.influence()] and
#' [scoring.rules()] have the rows used only.
#'
#' `vcov()` returns the covariance matrix stored in the fit, which is of the
#' type `vcov.type` of [lagrangereg.control()]. With \eqn{A}{A} the observed
#' information, minus the Hessian of the log-likelihood, and \eqn{u_i}{u_i} the
#' score of observation \eqn{i}{i} at the estimates, the argument `type` gives
#' \describe{
#'   \item{`"observed"`}{\eqn{A^{-1}}{A^-1}.}
#'   \item{`"expected"`}{the inverse of the expected information, for
#'     [qpdreg()] only; an error for [lkdreg()].}
#'   \item{`"sandwich"`}{\eqn{A^{-1} B A^{-1}}{A^-1 B A^-1} with
#'     \eqn{B = \sum_i u_i u_i^\top}{B = sum_i u_i u_i'} (White, 1982), without
#'     a small-sample factor.}
#' }
#'
#' @section Summary and printing:
#' `summary()` returns a list of class `"summary.lagrangereg"` with `call`,
#' `family`, `zero.inflated`, `coefficients` (a matrix of estimates, standard
#' errors, z values and two-sided normal p-values), `logLik`, `df`, `nobs`,
#' `na.action`, `AIC`, `BIC`, `iterations`, `convergence`, `message` and
#' `cond.hess`. The print methods return their argument invisibly.
#'
#' @section Predictions:
#' `predict()` returns one value per observation used, or per row of `newdata`. The
#' meaning of `type` is the same in both cases. \eqn{E(C)}{E(C)} is the mean of
#' the count distribution without zero inflation: \eqn{\mu}{mu} for an
#' observation that is not truncated, and the sum
#' \eqn{\sum_y y P(y)}{sum_y y P(y)} over the finite support for a truncated one
#' (see [lkdreg()]).
#'
#' | `type` | `"lkdreg"` | `"qpdreg"` |
#' |---|---|---|
#' | `"response"` | mean of the response, \eqn{(1-\pi)E(C)}{(1 - pi) E(C)} | \eqn{n p}{n p} |
#' | `"mean"` | \eqn{E(C)}{E(C)} | \eqn{n p}{n p} |
#' | `"mu"`, `"nominal"` | parameter \eqn{\mu}{mu} | \eqn{n p}{n p} |
#' | `"link"` | \eqn{\log\mu}{log mu} | \eqn{g(p)}{g(p)} |
#' | `"prob"` | error | \eqn{p}{p} |
#' | `"dispersion"` | \eqn{\phi}{phi} | \eqn{s}{s} |
#' | `"shape"` | \eqn{\beta}{beta} | \eqn{r}{r} |
#' | `"zero"` | \eqn{\pi}{pi} | error |
#'
#' For new data:
#' \itemize{
#'   \item Each submodel is evaluated with its own formula and with the factor
#'     levels, contrasts and data-dependent bases of the fit. A factor may have only some
#'     of the levels, in any order; a new level is an error.
#'   \item Only the submodels on which `type` depends are evaluated, and `newdata` needs
#'     their variables only. For [lkdreg()] models, `"mu"`, `"nominal"` and `"link"` use the
#'     mean submodel, `"dispersion"` the dispersion submodel and `"zero"` the zero-inflation
#'     submodel. `"shape"` uses the dispersion submodel for the NB1 and none for the
#'     other families. `"mean"` uses the mean submodel and, for the GPD, the LKD, an NB1
#'     with `t.cap` and an NB1 at its Poisson limit (see below), the dispersion submodel;
#'     `"response"` uses the zero-inflation submodel as well. For [qpdreg()] models,
#'     `"prob"`, `"link"`, `"response"`, `"mean"`, `"mu"` and `"nominal"` use the mean
#'     submodel, `"dispersion"` the submodel of \eqn{s}{s} and, with the links `"softmin"`
#'     and `"poly"`, that of the mean, and `"shape"` none. With every link, `"dispersion"`
#'     is 0 in rows whose response in `newdata` has no trials.
#'   \item With `na.action = na.omit`, `predict()` leaves out the rows with a missing
#'     value in the model frame of a submodel that `type` uses, which includes the `NaN` of a
#'     transformation such as `log(x)`, or, where `type` depends on it, a missing
#'     number of trials. With `na.action = na.fail` such rows are an error. With
#'     `na.pass` or `na.exclude`, as by default, they are kept, with `NA` where the
#'     value depends on what is missing.
#'   \item [stats::offset()] terms of the formula are evaluated in `newdata`. The
#'     values given to the argument `offset` of the fit are not known for new
#'     rows: supply them in `offset`, otherwise the types that depend on the mean
#'     submodel give an error.
#'   \item For [qpdreg()] models, `"response"`, `"mean"`, `"mu"`, `"nominal"`, and
#'     `"dispersion"` with the links `"softmin"` and `"poly"`, depend on the
#'     number of trials. It is `size` or, by default, successes plus failures of
#'     the response in `newdata`; an error is given when neither is available.
#'   \item For [lkdreg()] models with `regime = "full"`, rows with
#'     \eqn{\phi(1 - \beta) < 1}{phi (1 - beta) < 1} have no distribution:
#'     `"response"` and `"mean"` are `NA`, with a warning.
#'   \item For an NB1 fit without a constant in the dispersion design that is at its
#'     Poisson limit (`at.bound = TRUE` and \eqn{\phi = 1}{phi = 1} in every row, see
#'     [lkdreg()]), the dispersion of a new row is also a limit: 1 where the predictor
#'     given by the returned coefficients is negative, 2 where it is 0 and `Inf` where
#'     it is positive. In rows of the last kind the law tends to a point mass at 0,
#'     whose mean is not \eqn{\mu}{mu}: `"response"` and `"mean"` are `NA`, with a
#'     warning.
#' }
#'
#' @section Residuals:
#' \describe{
#'   \item{`"response"`}{\eqn{y_i - \hat y_i}{y_i - yhat_i}, with
#'     \eqn{\hat y_i}{yhat_i} the fitted value.}
#'   \item{`"pearson"`}{\eqn{(y_i - \hat y_i)/\sqrt{v_i}}{(y_i - yhat_i)/sqrt(v_i)},
#'     with \eqn{v_i}{v_i} the variance of the fitted distribution, bounded below
#'     by 1e-12. For [lkdreg()],
#'     \eqn{v = (1 - \pi)\{V(C) + \pi E(C)^2\}}{v = (1 - pi) (V(C) + pi E(C)^2)},
#'     where \eqn{V(C)}{V(C)} is \eqn{\phi\mu}{phi mu}, or the variance of the
#'     truncated distribution, summed over its support. For [qpdreg()],
#'     \eqn{v}{v} is \eqn{n p q}{n p q} for binomial,
#'     \eqn{n p q\{1 + (n - 1) r/(1 + r)\}}{n p q (1 + (n - 1) r/(1 + r))} for
#'     beta-binomial, and \eqn{n p q\{1 + (n - 1) e_0\}}{n p q (1 + (n - 1) e_0)} for
#'     QBD-II and QPD-II, where \eqn{e_{n-1} = 0}{e_{n-1} = 0} and
#'     \deqn{e_j = \frac{(j + 2) s + (j + 1) r + (n - 2 - j) s e_{j+1}}{1 + n s + (j + 1) r},
#'     \quad j = n - 2, \ldots, 0,}{e_j = ((j + 2) s + (j + 1) r + (n - 2 - j) s e_{j+1}) / (1 + n s + (j + 1) r),
#'     j = n - 2, ..., 0,}
#'     with \eqn{(s, r)}{(s, r)} replaced by \eqn{(s + r, -r)}{(s + r, -r)} for
#'     \eqn{r < 0}{r < 0}. This is the exact variance. The recursion is started where the
#'     terms left out change the factor of \eqn{n p q}{n p q} by less than
#'     \eqn{2^{-60}}{2^-60}, so that it takes
#'     at most about \eqn{12\sqrt{n}}{12 sqrt(n)} steps.}
#'   \item{`"quantile"`}{randomized quantile residuals (Dunn and Smyth, 1996),
#'     \eqn{\Phi^{-1}(u_i)}{qnorm(u_i)} with \eqn{u_i}{u_i} uniform on
#'     \eqn{(F_i(y_i - 1), F_i(y_i))}{(F_i(y_i - 1), F_i(y_i))} and limited to
#'     \eqn{[10^{-12}, 1 - 10^{-12}]}{[1e-12, 1 - 1e-12]}, where
#'     \eqn{F_i}{F_i} is the distribution function of the fitted distribution of
#'     the observation, truncated where the likelihood is. A row of [qpdreg()]
#'     without trials gets a standard normal draw.}
#' }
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
#' White, H. (1982). Maximum likelihood estimation of misspecified models.
#' *Econometrica*, 50(1), 1-25. \doi{10.2307/1912526}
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
#' sqrt(diag(vcov(fit, type = "sandwich")))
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
  check_dots("digits", character(0), ...)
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
  if (length(k <- x$coefficients$r) > 0L) {
    # r on its own scale, and the coefficient where its link is the logarithm
    log_r <- x$family == "BetaBinomial" || x$link.r == "log"
    cat("\nShape parameter: r = ", format(if (log_r) exp(k[[1L]]) else k[[1L]], digits = digits),
        if (log_r) paste0(" (log r = ", format(k[[1L]], digits = digits), ")"), "\n", sep = "")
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
  check_dots(c("object", "vcov.type"), c("dispersion", "correlation", "symbolic.cor", "vcov", "vcov."), ...)
  dots <- list(...)
  if (!is.null(dots$vcov.type)) object$vcov <- vcov(object, type = dots$vcov.type)
  if (!is.null(dots[["vcov"]]) || !is.null(dots[["vcov."]])) {
    stop("A covariance matrix cannot be given; use `vcov.type`, or lmtest::coeftest() with `vcov.`.", call. = FALSE)
  }
  if (isTRUE(dots$correlation)) not_available("The correlation of the coefficients is")
  if (!is.null(dots$dispersion)) not_available("A given `dispersion` is")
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
    na.action = object$na.action,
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
  check_dots("digits", names(formals(stats::printCoefmat)), ...)
  cat("Call:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  cat("Family:", x$family, if (x$zero.inflated) "(Zero-Inflated)" else "", "\n\n")
  cat("Coefficients:\n")
  stats::printCoefmat(x$coefficients, digits = digits, signif.stars = TRUE, ...)
  cat(sprintf("\nLog-likelihood: %.4f on %d df (N = %d) | AIC: %.2f | BIC: %.2f\n",
              x$logLik, x$df, x$nobs, x$AIC, x$BIC))
  if (nzchar(removed <- stats::naprint(x$na.action))) cat("(", removed, ")\n", sep = "")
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
  check_dots("what", "complete", ...)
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
vcov.lagrangereg <- function(object, type = NULL, ...) {
  check_dots(c("type", "vcov.type"), c("complete", "dispersion"), ...)
  if (!is.null(v <- list(...)$vcov.type)) {
    if (!is.null(type) && !identical(type, v)) stop("`type` and `vcov.type` differ.", call. = FALSE)
    type <- v
  }
  if (is.null(type)) return(object$vcov)
  type <- match.arg(type, c("observed", "expected", "sandwich"))
  if (type == "expected" && object$model.type != "bounded") {
    stop("The expected information is available for qpdreg() models only.", call. = FALSE)
  }
  covariance(object, type)
}

#' @rdname lagrangereg-methods
#' @export
logLik.lagrangereg <- function(object, ...) {
  check_dots("object", "REML", ...)
  if (isTRUE(list(...)$REML)) not_available("The restricted log-likelihood is")
  val <- object$logLik
  attr(val, "df") <- object$df
  attr(val, "nobs") <- object$nobs
  class(val) <- "logLik"
  val
}

#' @rdname lagrangereg-methods
#' @export
nobs.lagrangereg <- function(object, ...) {
  check_dots("object", "use.fallback", ...)
  object$nobs
}

#' @rdname lagrangereg-methods
#' @export
fitted.lagrangereg <- function(object, ...) {
  check_dots("object", character(0), ...)
  stats::napredict(object$na.action, object$fitted.values)
}

#' @rdname lagrangereg-methods
#' @export
predict.lagrangereg <- function(object, newdata = NULL,
                                type = c("response", "prob", "mean", "mu", "dispersion", "shape",
                                         "zero", "link", "nominal"),
                                offset = NULL, size = NULL, ...) {
  check_dots(c("newdata", "type", "offset", "size"),
             c("se.fit", "dispersion", "terms", "na.action", "interval", "level", "scale", "df"), ...)
  dots <- list(...)
  if (isTRUE(dots$se.fit)) not_available("Standard errors of predictions (`se.fit = TRUE`) are")
  if (!is.null(dots$interval) && !identical(dots$interval, "none")) not_available("Prediction intervals are")
  if (!is.null(newdata)) check_newdata(newdata)
  type <- match.arg(type)
  if (is.null(newdata) && !(is.null(offset) && is.null(size))) {
    stop("`offset` and `size` apply to `newdata` only.", call. = FALSE)
  }
  # With na.exclude, the values of the fitted rows are padded with NA for the removed rows. For new data
  # `na.action` applies to the rows with missing predictors of the submodels used or, where the value depends
  # on it, number of trials
  pad <- function(v, size = NULL) {
    if (is.null(newdata)) return(stats::napredict(object$na.action, v))
    if (is.null(dots$na.action)) return(v)
    absent <- missing_predictors(list(design = object$design[intersect(use, names(object$design))]), newdata)
    if (!is.null(size)) absent <- absent | is.na(size)
    v[kept_rows(absent, dots$na.action)]
  }
  bounded <- object$model.type == "bounded"
  if (type == "prob" && !bounded) {
    stop("type = \"prob\" is available for qpdreg() models only.", call. = FALSE)
  }
  if (type == "zero" && bounded) {
    stop("type = \"zero\" is available for lkdreg() models only.", call. = FALSE)
  }
  if (!is.null(size) && !bounded) {
    stop("`size` applies to qpdreg() models only.", call. = FALSE)
  }
  use <- used_parts(object, type)
  if (!bounded) {
    law <- count_law(object, newdata, offset, use, moments = type %in% c("response", "mean"))
    return(pad(switch(type,
      response = law$mean, mean = law$count.mean, mu = , nominal = law$mu,
      dispersion = law$phi, shape = law$beta, zero = law$pi, link = law$eta
    )))
  }
  law <- bounded_law(object, newdata, offset, size, use)
  by_size <- "size" %in% use
  if (by_size) need_size(law)
  pad(switch(type,
    response = , mean = , mu = , nominal = law$size * law$p,
    prob = law$p, dispersion = law$s, shape = law$r, link = law$eta
  ), if (by_size) law$size)
}

#' @rdname lagrangereg-methods
#' @export
residuals.lagrangereg <- function(object, type = c("quantile", "pearson", "response"),
                                  seed = NULL, ...) {
  check_dots(c("type", "seed"), character(0), ...)
  type <- match.arg(type)
  if (type == "response") {
    return(stats::naresid(object$na.action, object$y - object$fitted.values))
  }
  if (type == "pearson") {
    # Variance of the fitted distribution; a row without trials has v = 0 and residual 0
    v <- if (object$model.type == "bounded") bounded_variance(object) else count_law(object)$var
    return(stats::naresid(object$na.action, (object$y - object$fitted.values) / sqrt(pmax(v, 1e-12))))
  }

  # Randomized quantile residuals of Dunn and Smyth (1996)
  if (!is.null(seed)) {
    # The generator of the session is left as it was, also when it had no state yet
    old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (!is.null(old)) {
        assign(".Random.seed", old, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    })
    set.seed(seed)
  }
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
  } else {
    law <- count_law(object)
    # Distribution function of the law of each observation, truncated or not
    cdf <- function(q) {
      out <- rep(NA_real_, length(y))
      for (tr in unique(law$truncate)) {
        i <- which(law$truncate == tr)
        out[i] <- lagrangedist::pzilkd(q[i], law$mu[i], law$phi[i], law$beta[i], law$pi[i],
                                       truncate = tr, t.cap = if (tr) object$t.cap)
      }
      out
    }
    a <- ifelse(y == 0L, 0.0, cdf(y - 1L))
    b <- cdf(y)
  }
  u <- runif(length(y), min = pmin(a, b), max = pmax(a, b))
  stats::naresid(object$na.action, qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12)))
}

#' Likelihood Ratio Test Between Two `lagrangereg` Fits
#'
#' Compares a null model with a larger alternative model by twice the
#' difference of their log-likelihoods.
#'
#' @details
#' With log-likelihoods \eqn{\ell_0}{l0} and \eqn{\ell_1}{l1} and numbers of
#' parameters \eqn{k_0 < k_1}{k0 < k1}, the statistic is
#' \eqn{\Lambda = \max\{0, 2(\ell_1 - \ell_0)\}}{LR = max(0, 2 (l1 - l0))} on
#' \eqn{d = k_1 - k_0}{d = k1 - k0} degrees of freedom.
#'
#' ## Conditions
#' The two models can be given in any order; the one with fewer parameters is the
#' null model. An error is given when the responses differ, when the numbers of
#' parameters are equal, or when the models are not nested: by family, by the
#' column spaces of the submodels, or by link, `regime` and `t.cap`. A warning is
#' given when the larger model has a log-likelihood more than 1e-6 below that of
#' the smaller one, or when a fit did not converge: then at least one fit is not
#' at its maximum.
#'
#' ## Reference distribution
#' Each difference between the two models is of one kind.
#'
#' | difference | kind |
#' |---|---|
#' | covariates added to a submodel that both models have | regular |
#' | Poisson, GPD (`regime` `"auto"` or `"truncated"`) | regular |
#' | Poisson, GPD (`regime = "full"`), constant dispersion | boundary, \eqn{\phi = 1}{phi = 1} |
#' | Poisson, NB1, constant dispersion | boundary, \eqn{\phi = 1}{phi = 1} |
#' | NB1, LKD (`regime` `"auto"` or `"truncated"`) | regular |
#' | NB1, LKD (`regime = "full"`) | unknown, wall of the domain |
#' | Poisson or GPD, LKD | unknown, \eqn{\beta = 0}{beta = 0} is a fold where the score of \eqn{\beta}{beta} is zero |
#' | zero inflation, constant | boundary, \eqn{\pi = 0}{pi = 0} |
#' | zero inflation with covariates | unknown |
#' | Binomial, BetaBinomial | boundary, \eqn{r = 0}{r = 0} |
#' | Binomial, QBD2; BetaBinomial, QPD2 | regular; with `link.s = "log"`, boundary for constant \eqn{s}{s} |
#' | Binomial or QBD2, QPD2 | regular; unknown when the information of \eqn{(s, r)}{(s, r)} is singular at \eqn{r = 0}{r = 0}; boundary with `link.r = "log"` |
#'
#' The information of \eqn{(s, r)}{(s, r)} is singular at \eqn{r = 0}{r = 0} when
#' the coefficients of \eqn{s}{s} can change every \eqn{s_i}{s_i} by the same
#' amount: with `link.s = "identity"` and a constant in `formula.s`, and with the
#' other links when the factor that multiplies the predictor is constant.
#' With `link.s = "softmin"` or `"poly"` this factor is
#' \eqn{m_\tau(p_i)/n_i}{m_tau(p_i)/n_i} for a constant \eqn{s}{s} predictor. With
#' `link.s = "log"` it is \eqn{s_i}{s_i}, which varies little when the covariates of
#' `formula.s` have small effects; without them, or with a single factor, the information is
#' singular. Where the factor varies little between the rows the information is nearly
#' singular. The p-value is then approximate: the test can reject less often than its level,
#' and with `link.s = "log"` more often, mostly if `link.r = "log"` too. `note` says so
#' whenever a p-value is given for a test of \eqn{r = 0}{r = 0} with these three links.
#' Where the table gives a boundary at \eqn{\phi = 1}{phi = 1} or
#' \eqn{s = 0}{s = 0}, a dispersion submodel with covariates is unknown.
#'
#' The p-value is
#' \itemize{
#'   \item \eqn{P(\chi^2_d > \Lambda)}{P(chi2_d > LR)} when every difference is
#'     regular;
#'   \item \eqn{P(\chi^2_1 > \Lambda)/2}{P(chi2_1 > LR)/2}, and 1 for
#'     \eqn{\Lambda = 0}{LR = 0} (below 1e-6), when the only difference is one
#'     boundary parameter: the mixture
#'     \eqn{0.5\chi^2_0 + 0.5\chi^2_1}{0.5 chi2_0 + 0.5 chi2_1} of Self and Liang
#'     (1987, Case 5);
#'   \item `NA` in all other cases, with the reason in `note`: an unknown
#'     difference, a boundary parameter tested together with other parameters, or
#'     a null fit with `convergence` code 4 to 7, which is not an interior
#'     maximum.
#' }
#'
#' ## Parametric bootstrap
#' With `reference = "bootstrap"` the p-value comes from responses drawn from the
#' fitted null model. It is available for the pairs of [lkdreg()] fits whose
#' difference is unknown or a boundary, and is meant for the test of
#' \eqn{\beta = 0}{beta = 0}, GPD against LKD. Each of the `R` responses
#' \eqn{y^*_b}{y*_b} is drawn from the law of the null fit, with its designs, offset
#' and zero inflation, and both models are fitted to it with the settings of the
#' original fits, which gives \eqn{\Lambda^*_b}{LR*_b}. The p-value is
#' \deqn{p = \frac{1 + \#\{b : \Lambda^*_b \ge \Lambda\}}{R + 1},}{p = (1 + #{b : LR*_b >= LR}) / (R + 1),}
#' where the comparison has a tolerance of 1e-6, so that
#' \eqn{\Lambda = 0}{LR = 0} gives \eqn{p = 1}{p = 1}. A replicate has an unknown
#' statistic when a refit gives an error or ends with `convergence` code 1 or 3, or
#' when the larger model has \eqn{\Lambda^*_b < -10^{-6}}{LR*_b < -1e-6}. It then counts
#' as \eqn{\Lambda^*_b \ge \Lambda}{LR*_b >= LR}, which can only make the p-value
#' larger. The numbers of these replicates are returned and printed, with a warning when
#' they are more than 5% of `R`.
#'
#' The responses are drawn under the null hypothesis because drawing them from the
#' larger fit is not valid: for GPD against LKD under the conditions of the next
#' paragraph, the probability of rejection then tends to 0 at every level below 1/2.
#'
#' The asymptotic theory covers GPD against LKD for independent and identically
#' distributed counts (constant submodels and offset, no zero inflation) with
#' \eqn{\phi > 1}{phi > 1} and both models fitted with `regime = "full"`, that is, over
#' \eqn{\phi \ge \phi_{\min}(\beta)}{phi >= phi_min(beta)}. The shape enters the law
#' through \eqn{\xi = \beta^2/(1 - \beta)}{xi = beta^2/(1 - beta)}, and
#' \eqn{\xi = 0}{xi = 0} is on the boundary of a regular model in
#' \eqn{(\mu, \phi, \xi)}{(mu, phi, xi)}. The statistic then tends to
#' \eqn{0.5\chi^2_0 + 0.5\chi^2_1}{0.5 chi2_0 + 0.5 chi2_1} (Self and Liang, 1987,
#' Case 5), and the bootstrap test has the nominal level, below 1/2, as the sample size
#' and `R` grow. The p-value of this mixture is returned as `p.mixture`. The mixture can be a poor
#' approximation in samples of ordinary size when \eqn{\phi}{phi} is not large, and the
#' test based on it is then conservative.
#'
#' In all other cases the result is a parametric bootstrap whose validity is not proved,
#' and `note` says which conditions are not met. This includes models with covariates,
#' offsets or zero inflation, the regimes `"auto"` and `"truncated"`,
#' \eqn{\phi \le 1}{phi <= 1} and hypotheses at a support change. The conditions on
#' \eqn{\phi}{phi} are checked at the estimate. In samples of moderate size the test
#' can be conservative, mostly at levels of 1% or less and for \eqn{\phi}{phi} above
#' but near 1.
#'
#' The time is that of `R` fits of each model, in one thread; the regimes `"auto"` and
#' `"truncated"` take longer than `"full"`.
#'
#' @param object A fitted model of class `"lagrangereg"`.
#' @param ... The second fitted model, of class `"lagrangereg"`.
#' @param reference `"default"` for the distributions of the section Reference
#'   distribution, or `"bootstrap"` for the parametric bootstrap. This argument and the
#'   next two must be given by their full names.
#' @param R Number of bootstrap responses, a positive whole number (default `999L`).
#'   The p-value is at least `1/(R + 1)`. Used with `reference = "bootstrap"` only.
#' @param seed Seed of the bootstrap, used as in [stats::simulate()]: `NULL` (default)
#'   continues the random number stream of the session; a value is passed to
#'   [set.seed()], and the state of the generator is restored at the end.
#'
#' @return A list of class `"lrtest.lagrangereg"` with components
#'   `null.family`, `alt.family`, `logLik.null`, `logLik.alt`, `statistic`,
#'   `df`, `p.value` (`NA` when no reference distribution applies),
#'   `null.distribution` (the reference distribution used) and `note` (the null
#'   value on the boundary, the reason for `NA` or for an approximate p-value; empty
#'   in the other cases). Its print method returns the object invisibly.
#'
#'   With `reference = "bootstrap"`, `p.value` is the bootstrap p-value, `note` names the
#'   conditions of the asymptotic theory that are not met (empty when all are), and there
#'   are two more components:
#' \item{p.mixture}{the p-value of the mixture
#'   \eqn{0.5\chi^2_0 + 0.5\chi^2_1}{0.5 chi2_0 + 0.5 chi2_1}, or `NA` when a condition
#'   is not met.}
#' \item{bootstrap}{a list with `R`; `statistic`, the `R` values
#'   \eqn{\Lambda^*_b}{LR*_b}, `NA` for a failed refit and with values in
#'   \eqn{[-10^{-6}, 0)}{[-1e-6, 0)} set to 0; `failed`, the number of failed refits;
#'   `negative`, the number of values below -1e-6; and `seed`, the seed or the state of
#'   the generator before the first draw.}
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
#' lrtest(pois, lkdreg(y ~ 1, family = "NB1"))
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
#' # Test of beta = 0 by the bootstrap, with both fits over phi >= phi_min(beta).
#' # R = 999 is preferable to the small value used here.
#' set.seed(4)
#' y <- lagrangedist::rlkd(300, mu = 3, phi = 4, beta = 0.7)
#' gpd <- lkdreg(y ~ 1, family = "GPD", regime = "full")
#' lkd <- lkdreg(y ~ 1, family = "LKD", regime = "full")
#' \donttest{
#' lrtest(gpd, lkd, reference = "bootstrap", R = 199, seed = 1)
#' }
#'
#' @export
lrtest <- function(object, ...) UseMethod("lrtest")

#' @rdname lrtest
#' @export
lrtest.lagrangereg <- function(object, ..., reference = c("default", "bootstrap"), R = 999L, seed = NULL) {
  models <- list(object, ...)
  if (length(models) != 2L || !all(vapply(models, inherits, NA, "lagrangereg"))) {
    stop("lrtest() requires two nested models of class \"lagrangereg\".", call. = FALSE)
  }
  reference <- match.arg(reference)
  if (models[[1L]]$df > models[[2L]]$df) models <- rev(models)
  m0 <- models[[1L]]
  m1 <- models[[2L]]
  check_nested(m0, m1)
  gain <- m1$logLik - m0$logLik
  if (gain < -1e-6) {
    warning("The larger model has the smaller log-likelihood: at least one fit is not at its maximum.",
            call. = FALSE)
  } else if (any(c(m0$convergence, m1$convergence) %in% c(1L, 3L))) {
    warning("At least one of the fits did not converge.", call. = FALSE)
  }
  stat <- max(0.0, 2.0 * gain)
  df <- as.integer(m1$df - m0$df)
  ref <- lrt_reference(m0, m1, df)
  # At a boundary estimate the two log-likelihoods agree up to the optimizer tolerance
  mixture <- if (stat < 1e-6) 1.0 else 0.5 * pchisq(stat, df = 1, lower.tail = FALSE)
  pval <- switch(ref$kind,
    regular = pchisq(stat, df = df, lower.tail = FALSE),
    boundary = mixture,
    unknown = NA_real_
  )
  out <- structure(list(
    null.family = m0$family, alt.family = m1$family,
    logLik.null = m0$logLik, logLik.alt = m1$logLik,
    statistic = stat, df = df, p.value = pval,
    null.distribution = switch(ref$kind,
      regular = sprintf("chi-square with %d df", df),
      boundary = "Self-Liang boundary mixture: 0.5*chi2(0) + 0.5*chi2(1)",
      unknown = "not available"
    ),
    note = ref$note
  ), class = "lrtest.lagrangereg")
  if (reference == "default") return(out)

  check_number(R, "R", whole = TRUE)
  if (m0$model.type != "count") {
    stop("reference = \"bootstrap\" is available for lkdreg() fits only.", call. = FALSE)
  }
  if (ref$kind == "regular") {
    stop("The chi-square distribution applies to these models; use reference = \"default\".", call. = FALSE)
  }
  if (any(c(m0$convergence, m1$convergence) %in% c(1L, 3L))) {
    stop("reference = \"bootstrap\" requires fits that converged.", call. = FALSE)
  }
  # The seed is handled as in stats::simulate()
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) runif(1L)
  old <- used <- get(".Random.seed", envir = .GlobalEnv)
  if (!is.null(seed)) {
    on.exit(assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
    used <- structure(seed, kind = as.list(RNGkind()))
  }
  R <- as.integer(R)
  star <- bootstrap_lrt(m0, m1, R)
  negative <- sum(star < -1e-6, na.rm = TRUE)
  failed <- sum(is.na(star))
  if (failed + negative > 0.05 * R) {
    warning(failed + negative, " of ", R, " bootstrap replicates have no statistic (", failed,
            " with a failed refit, ", negative, " with the larger model below the smaller one); ",
            "they count as at least as extreme as the observed statistic, which makes the p-value larger.",
            call. = FALSE)
  }
  outside <- fold_conditions(m0, m1)
  out$p.value <- bootstrap_pvalue(stat, star)
  out$null.distribution <- sprintf("parametric bootstrap, %d responses drawn from the null fit", R)
  out$note <- if (length(outside)) {
    paste("the asymptotic validity of this bootstrap is not proved for", paste(outside, collapse = ", "))
  } else {
    ""
  }
  out$p.mixture <- if (length(outside)) NA_real_ else mixture
  out$bootstrap <- list(R = R, statistic = ifelse(star < -1e-6, star, pmax(star, 0.0)),
                        failed = failed, negative = negative, seed = used)
  out
}

#' @export
print.lrtest.lagrangereg <- function(x, ...) {
  cat("Likelihood Ratio Test (", x$null.family, " vs. ", x$alt.family, ")\n", sep = "")
  cat(sprintf("  LRT = %.4f, df = %d, p-value = %s\n", x$statistic, x$df,
              if (is.na(x$p.value)) "NA" else sprintf("%.4g", x$p.value)))
  cat("  Null distribution:", x$null.distribution, "\n")
  if (!is.null(x$bootstrap)) {
    cat(sprintf("  Failed refits: %d; larger model below the smaller one: %d (of %d)\n",
                x$bootstrap$failed, x$bootstrap$negative, x$bootstrap$R))
    if (!is.na(x$p.mixture)) {
      cat(sprintf("  Asymptotic p-value, mixture 0.5*chi2(0) + 0.5*chi2(1): %.4g\n", x$p.mixture))
    }
  }
  if (nzchar(x$note)) cat("  Note:", x$note, "\n")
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
#' @param ... Not used. A name close to `type` is an error.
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
  check_dots("type", character(0), ...)
  type <- match.arg(type)
  if (object$convergence != 0L) {
    warning("Local influence assumes an interior maximum; the fit has convergence code ",
            object$convergence, ".", call. = FALSE)
  }
  # The measures do not depend on the coordinates of the parameters
  object <- search_form(object)
  if (object$model.type == "bounded") {
    code <- bounded_codes(object)
    return(qpd2_local_influence_cpp(
      object$par, object$y, object$size, object$X, object$Z.s, object$offset,
      object$hessian, code$model, code$link, code$link.s, code$link.r, as.double(object$tau)
    ))
  } else {
    if (isTRUE(object$zero.inflated)) {
      stop("local.influence() is not available for zero-inflated fits.", call. = FALSE)
    }
    code <- count_codes(object)
    return(lkd_local_influence_cpp(
      object$par, object$y, object$X, object$Z.phi, object$offset,
      object$hessian, code$model, code$regime, cap_code(object$t.cap)
    ))
  }
}

#' Proper Scoring Rules for Fitted Models
#'
#' Scores of the fitted predictive distributions at the counts of the fit or of
#' new data (Gneiting and Raftery, 2007; Czado, Gneiting and Held, 2009), negatively
#' oriented: smaller values are better.
#'
#' @details
#' With \eqn{P_i}{P_i} the fitted mass function, truncated where the likelihood is, \eqn{F_i}{F_i} its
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
#'     with \eqn{m_i}{m_i} and \eqn{\sigma_i^2}{sigma_i^2} the mean and variance
#'     of the fitted distribution, with truncation and zero inflation (see
#'     [lagrangereg-methods]).}
#' }
#' On the data of the fit, the logarithmic scores add up to `-logLik(object)`.
#'
#' With `newdata`, the distributions are those of [predict()][predict.lagrangereg]
#' for the new rows and the scores are evaluated at `y.new` or, by default, at the
#' response of the model formula in `newdata`. Rows with missing values, or with
#' parameters for which the distribution is undefined, have score `NA`, and so
#' have the means.
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param newdata Optional data frame of new observations.
#' @param y.new Observed counts of the rows of `newdata`. For [qpdreg()] models,
#'   the successes or a two-column matrix of successes and failures. Needed when
#'   the variables of the response are not in `newdata`.
#' @param offset,size Offset and number of trials for `newdata`, as in
#'   [predict()][predict.lagrangereg].
#' @param ... Arguments of the method, such as `offset` and `size`.
#'
#' @return A list with one-column matrices of scores per observation and their
#'   means: `log.score`, `rps`, `mean.log.score` and `mean.rps`, and `brier`
#'   and `mean.brier` for [qpdreg()] or `dss` and `mean.dss` for [lkdreg()].
#'   Rows of [qpdreg()] models without trials are omitted.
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
#' new <- data.frame(y = rnbinom(50, mu = 3, size = 2))
#' scoring.rules(fit, newdata = new)$mean.log.score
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
scoring.rules.lagrangereg <- function(object, newdata = NULL, y.new = NULL, offset = NULL,
                                      size = NULL, ...) {
  check_dots(c("newdata", "y.new", "offset", "size"), character(0), ...)
  if (is.null(newdata) && !(is.null(y.new) && is.null(offset) && is.null(size))) {
    stop("`y.new`, `offset` and `size` apply to `newdata` only.", call. = FALSE)
  }
  if (object$model.type == "bounded") return(score_bounded(object, newdata, y.new, offset, size))
  if (!is.null(size)) stop("`size` applies to qpdreg() models only.", call. = FALSE)
  law <- count_law(object, newdata, offset)
  y <- if (is.null(newdata)) object$y else observed_counts(object, newdata, y.new)
  y[is.na(law$var)] <- NA
  complete_scores(!is.na(y), c("log.score", "rps", "dss"), function(i) {
    lkd_scoring_rules_cpp(y[i], law$mu[i], law$phi[i], law$beta[i], law$eta.pi[i], law$truncate[i],
                          cap_code(object$t.cap))
  })
}

# Scores of the bounded models; rows without trials are omitted
score_bounded <- function(object, newdata, y.new, offset, size) {
  if (is.null(newdata)) {
    law <- bounded_law(object)
    y <- object$y
  } else {
    if (is.matrix(y.new)) {
      if (ncol(y.new) != 2L || nrow(y.new) != nrow(newdata)) {
        stop("A matrix `y.new` must have the columns successes and failures and one row per row of `newdata`.",
             call. = FALSE)
      }
      if (is.null(size)) size <- unname(y.new[, 1L] + y.new[, 2L])
      y.new <- unname(y.new[, 1L])
    }
    law <- bounded_law(object, newdata, offset, size)
    need_size(law)
    y <- observed_counts(object, newdata, y.new)
    if (any(y > law$size, na.rm = TRUE)) stop("Successes exceed the number of trials.", call. = FALSE)
  }
  use <- is.na(law$size) | law$size > 0
  k <- small_tail(list(linear.predictors = law$eta, link = object$link, size = law$size, y = y))
  if (!is.null(newdata)) {
    # New rows can leave the domain of the mass function under identity links
    bad <- use & !is.na(k$prob) & !is.na(law$size) & !is.na(law$s) & is.nan(suppressWarnings(
      lagrangedist::dqpd2(0L, law$size, k$prob, law$s, law$r)))
    if (any(bad)) {
      warning("Some rows of `newdata` have (p, s, r) outside the admissible parameters; their scores are NA.",
              call. = FALSE)
      k$y[bad] <- NA
    }
  }
  ok <- !is.na(k$y) & !is.na(k$prob) & !is.na(law$s) & !is.na(law$size)
  complete_scores(ok[use], c("log.score", "brier", "rps"), function(i) {
    i <- which(use)[i]
    qpd2_scoring_rules_cpp(k$y[i], law$size[i], k$prob[i], law$s[i], law$r[i])
  })
}

# Counts of new data: `y.new`, or the response of the model formula evaluated in `newdata`
observed_counts <- function(object, newdata, y.new) {
  y <- if (is.null(y.new)) new_response(object, newdata) else y.new
  if (is.null(y)) {
    stop("Supply the observed counts in `y.new`, or the variables of the response in `newdata`.", call. = FALSE)
  }
  if (is.matrix(y)) y <- y[, 1L]
  if (!is.numeric(y) || length(y) != nrow(newdata) || any(y < 0 | y != round(y), na.rm = TRUE)) {
    stop("The observed counts must be non-negative integers, one per row of `newdata`.", call. = FALSE)
  }
  as.vector(y)
}

# Scores of the rows `ok`, with NA for the other rows and for the means when there are any
complete_scores <- function(ok, names, score) {
  if (!any(ok)) {
    # No row can be scored: the engine is not called on empty input
    out <- rep(list(matrix(NA_real_, length(ok), 1L)), length(names))
    return(stats::setNames(c(out, as.list(rep(NA_real_, length(names)))), c(names, paste0("mean.", names))))
  }
  out <- score(which(ok))
  if (all(ok)) return(out)
  lapply(out, function(v) {
    if (!is.matrix(v)) return(NA_real_)
    full <- matrix(NA_real_, length(ok), 1L)
    full[ok, 1L] <- v
    full
  })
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
#' residuals.
#'
#' @param object Fitted model of class `"lagrangereg"`.
#' @param seed Seed of the randomization (default 123), passed to [set.seed()]; the
#'   state of the generator is restored at the end, with the exception given in
#'   [residuals()][lagrangereg-methods]. `NULL` continues the random number stream of the
#'   session.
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
  check_dots(c("seed", "plot"), "plt", ...)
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

#' Fit a Lagrangian or Quasi-Probability Regression Model
#'
#' Calls [qpdreg()] for the families of bounded counts (`"QBD2"`, `"QPD2"`,
#' `"BetaBinomial"`, `"Binomial"`) and [lkdreg()] for the families of unbounded
#' counts (`"LKD"`, `"GPD"`, `"NB1"`, `"Poisson"`).
#'
#' @details
#' The models, links and estimation are described in [lkdreg()] and
#' [qpdreg()]. The arguments are passed on as written and evaluated in the
#' environment of the caller, so that `subset`, `na.action` and `offset` work as
#' in these functions. The component `call` of the result is the call of
#' `lagrangereg()`, and [stats::update()] applies to it.
#'
#' @param formula Model formula of the mean submodel, with a
#'   `cbind(successes, failures)` response for bounded counts.
#' @param data Optional data frame, list or environment with the variables, as
#'   in [lkdreg()] and [qpdreg()].
#' @param family Family name (default `"QBD2"`, for bounded counts).
#' @param ... Further arguments of [qpdreg()] or [lkdreg()].
#'
#' @return The value of [qpdreg()] (class `c("qpdreg", "lagrangereg")`) or of
#'   [lkdreg()] (class `c("lkdreg", "lagrangereg")`).
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' Birkhauser, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' Paul, S. R. (1982). Analysis of proportions of affected foetuses in
#' teratological experiments. *Biometrics*, 38(2), 361-370.
#' \doi{10.2307/2530450}
#'
#' @examples
#' set.seed(1)
#' y <- rnbinom(100, mu = 3, size = 2)
#' fit <- lagrangereg(y ~ 1, data = data.frame(y = y), family = "GPD")
#' class(fit)
#' c(code = fit$convergence, logLik = fit$logLik)
#' update(fit, family = "NB1")$logLik
#'
#' # Rabbit fetus data (Paul, 1982)
#' if (requireNamespace("aod", quietly = TRUE)) {
#'   data("rabbits", package = "aod")
#'   qbd <- lagrangereg(cbind(y, n - y) ~ group, data = rabbits)
#'   print(qbd)
#'   print(qbd$convergence)
#' }
#'
#' @export
lagrangereg <- function(formula,
                        data,
                        family = c("QBD2", "QPD2", "BetaBinomial", "Binomial",
                                   "LKD", "GPD", "NB1", "Poisson"),
                        ...) {
  family <- match.arg(family)
  cl <- match.call()
  # The fitting function is called from the frame of the caller, where the arguments have their values
  fit_call <- cl
  fit_call[[1L]] <- if (family %in% c("QBD2", "QPD2", "BetaBinomial", "Binomial")) {
    quote(lagrangereg::qpdreg)
  } else {
    quote(lagrangereg::lkdreg)
  }
  fit_call$family <- family
  fit <- eval(fit_call, parent.frame())
  fit$call <- cl
  fit
}

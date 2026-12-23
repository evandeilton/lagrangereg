#' Fit a Lagrangian or Quasi-Probability Regression Model
#'
#' Calls [qpdreg()] for the families of bounded counts (`"QBD2"`, `"QPD2"`,
#' `"BetaBinomial"`, `"Binomial"`) and [lkdreg()] for the families of unbounded
#' counts (`"LKD"`, `"GPD"`, `"NB1"`, `"Poisson"`).
#'
#' @details
#' The models, links and estimation are described in [lkdreg()] and
#' [qpdreg()]. The component `call` of the result is the internal call of the
#' fitting function, so that [stats::update()] does not apply to it. The
#' arguments `subset` and `offset` cannot be passed through `...`; an offset can
#' be given as an [stats::offset()] term. Call [lkdreg()] or [qpdreg()]
#' directly when these are needed.
#'
#' @param formula Model formula of the mean submodel, with a
#'   `cbind(successes, failures)` response for bounded counts.
#' @param data Data frame containing the variables. It is required.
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
  bounded <- c("QBD2", "QPD2", "BetaBinomial", "Binomial")
  if (family %in% bounded) {
    qpdreg(formula = formula, data = data, family = family, ...)
  } else {
    lkdreg(formula = formula, data = data, family = family, ...)
  }
}

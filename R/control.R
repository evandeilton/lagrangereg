#' Control Parameters of the `lagrangereg` Optimizers
#'
#' Sets the convergence tolerances, the covariance matrix and the trace of
#' [lkdreg()] and [qpdreg()].
#'
#' @param maxit Maximum number of Newton iterations from each starting value
#'   (default `500L`).
#' @param reltol Convergence tolerance on the log-likelihood scale (default
#'   `1e-10`). Iterations stop when the predicted gain, half the squared Newton
#'   decrement, is below `10 * reltol`.
#' @param gradtol Score tolerance along directions without curvature (default
#'   `1e-8`). Such a direction counts as flat when its score, in units of the
#'   square root of the information, is below `100 * gradtol`.
#' @param vcov.type Type of the covariance matrix of the estimates: `"observed"`
#'   (default), the inverse of the observed information; `"expected"`, the
#'   inverse of the expected information, for [qpdreg()] only (an error in
#'   [lkdreg()]); or `"sandwich"`, the robust estimator described in
#'   [lagrangereg-methods].
#' @param n.threads Not used: the computations run in one thread. The argument is
#'   accepted and ignored.
#' @param trace Logical; if `TRUE`, prints the iterations.
#'
#' @section Convergence codes:
#' [qpdreg()] and [lkdreg()] maximize the log-likelihood by a trust-region Newton
#' method with analytic derivatives from several starting values, and report the
#' type of the solution in the components `convergence` (code) and `message`
#' (text).
#' \describe{
#'   \item{0}{Interior maximum: positive definite information and negligible
#'     predicted gain. Standard errors are available for all parameters.}
#'   \item{1}{Iteration limit reached. Not a maximum.}
#'   \item{2}{Inadmissible starting value. When no start is admissible the fitting
#'     function stops with an error.}
#'   \item{3}{No further progress at a point where stationarity could not be
#'     verified.}
#'   \item{4}{Maximum on a wall of the parameter domain:
#'     \eqn{\phi (1 - \beta) = 1}{phi (1 - beta) = 1} in [lkdreg()] with
#'     `regime = "full"`, or a face of the admissible polytope of
#'     \eqn{(p, s, r)} in [qpdreg()] with identity dispersion links.}
#'   \item{5}{Maximum at a support change of the truncated model, where the
#'     log-likelihood is not differentiable.}
#'   \item{6}{Stationary point with singular information. It includes QPD-II
#'     solutions with \eqn{r = 0} under identity links, where the scores of
#'     \eqn{s} and \eqn{r} are proportional.}
#'   \item{7}{Supremum approached as a parameter runs to its limit, for example
#'     `eta.beta` to \eqn{-\infty}{-Inf} when \eqn{\beta = 0}{beta = 0}, or a
#'     zero-inflation intercept to \eqn{-\infty}{-Inf} when there is no
#'     inflation. Separated data and constant responses also have this code (or
#'     code 6). A linear predictor that reaches the bound of its admissible range
#'     is held there while the other parameters are optimized; `message` tells
#'     whether the log-likelihood still increases across that bound, in which
#'     case the value is not the supremum.}
#' }
#' The codes describe the solution locally; global optimality is not certified. A
#' warning is given for codes 1 and 3.
#'
#' @return A list of class `"lagrangereg.control"` with components `maxit`
#'   (integer), `reltol`, `gradtol` (numeric), `vcov.type` (character),
#'   `n.threads` (integer, at least 1) and `trace` (logical).
#'
#' @examples
#' ctrl <- lagrangereg.control(maxit = 100, vcov.type = "expected")
#' str(unclass(ctrl))
#' set.seed(1)
#' n <- 10
#' y <- rbinom(100, n, rbeta(100, 3, 7))
#' fit <- qpdreg(cbind(y, n - y) ~ 1, control = ctrl)
#' c(code = fit$convergence, logLik = fit$logLik)
#' sqrt(diag(vcov(fit)))
#'
#' @export
lagrangereg.control <- function(maxit = 500L,
                                reltol = 1e-10,
                                gradtol = 1e-8,
                                vcov.type = c("observed", "expected", "sandwich"),
                                n.threads = 1L,
                                trace = FALSE) {
  vcov.type <- match.arg(vcov.type)
  structure(list(
    maxit = as.integer(maxit),
    reltol = as.double(reltol),
    gradtol = as.double(gradtol),
    vcov.type = vcov.type,
    n.threads = max(1L, as.integer(n.threads)),
    trace = isTRUE(trace)
  ), class = "lagrangereg.control")
}

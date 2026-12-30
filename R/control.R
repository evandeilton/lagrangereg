#' Control Parameters of the `lagrangereg` Optimizers
#'
#' Sets the convergence tolerances, the covariance matrix and the trace of
#' [lkdreg()] and [qpdreg()].
#'
#' @param maxit Maximum number of Newton iterations of a full run from a starting
#'   value (default `500L`); a whole number, at least 1. The short runs that rank the
#'   starting values and some runs that continue a solution have limits of their own, so
#'   the component `iterations` of a fit can be larger than a small `maxit`.
#' @param reltol Convergence tolerance on the log-likelihood scale (default
#'   `1e-10`). Iterations stop when the predicted gain, half the squared Newton
#'   decrement, is below `10 * reltol`, or below `100 * reltol` up to rounding when no
#'   step gives further progress.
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
#' @param nstart Number of further starting values (default `0L`); a whole number, at
#'   least 0. The default search starts from the solutions of the submodels and from points
#'   chosen for each model. With `nstart > 0` the same optimizer also runs from `nstart`
#'   points spread around the best solution and around moment estimates, and the best fit
#'   is kept, so that the log-likelihood is never lower than with `nstart = 0`. The points
#'   are a fixed sequence: results are reproducible, `.Random.seed` is neither used nor
#'   changed, and a larger `nstart` adds points to those of a smaller one. The time grows in
#'   proportion to `nstart`.
#' @param trace Logical; if `TRUE`, prints the iterations.
#'
#' @section Convergence codes:
#' [qpdreg()] and [lkdreg()] maximize the log-likelihood by a trust-region Newton
#' method with analytic derivatives from several starting values, and report the
#' type of the solution in the components `convergence` (code) and `message`
#' (text).
#' \describe{
#'   \item{0}{Interior maximum: positive definite information and negligible
#'     predicted gain. Standard errors are available for all parameters. In a truncated
#'     fit of [lkdreg()] they use the curvature of the smooth piece of the log-likelihood
#'     that holds the maximum, without the kinks next to it.}
#'   \item{1}{Iteration limit reached. Not a maximum.}
#'   \item{2}{Inadmissible starting value. When no start is admissible the fitting
#'     function stops with an error.}
#'   \item{3}{No further progress at a point where stationarity could not be
#'     verified.}
#'   \item{4}{Maximum on a wall of the parameter domain:
#'     \eqn{\phi (1 - \beta) = 1}{phi (1 - beta) = 1} in [lkdreg()] with
#'     `regime = "full"`, or a face of the admissible polytope of
#'     \eqn{(p, s, r)} in [qpdreg()] with an identity link for \eqn{s} or
#'     \eqn{r}. The first-order conditions hold: the score is a combination of the
#'     normals of the active faces with nonnegative multipliers. A fit of [qpdreg()]
#'     that reaches a face after the main search also satisfies the second-order
#'     condition: the log-likelihood does not increase along the active faces. A solution with a very
#'     large \eqn{|r|} can have this code and be slightly below a supremum that
#'     the log-likelihood approaches as \eqn{|r|} grows without bound.}
#'   \item{5}{Maximum at a support change of the truncated model, where the
#'     log-likelihood is not differentiable. The one-sided scores satisfy the
#'     conditions for a local maximum. The code is also used where the supports of very
#'     large counts change at closely spaced points, and the log-likelihood has a maximum
#'     over many of them but not within the smooth piece at the solution. The estimates are
#'     not asymptotically normal there, and the covariance matrix is `NA`.}
#'   \item{6}{Stationary point with singular information. Standard errors are `NA`
#'     for the parameters that change along the flat directions. It includes interior
#'     QPD-II solutions with \eqn{r = 0} under an identity link for \eqn{r}, where
#'     the scores of \eqn{s} and \eqn{r} are proportional. The likelihood is even
#'     in \eqn{r} at fixed \eqn{s + r/2}{s + r/2}, so the covariance of the other
#'     coefficients is the one of the model with \eqn{r = 0}. The code does not
#'     imply \eqn{r = 0}: when the log-likelihood increases along a face of the
#'     admissible region as \eqn{|r|} grows without bound, a QPD-II fit with an
#'     identity link for \eqn{r} can end with a very large \eqn{|r|} and this code
#'     or code 4, and its value is slightly below the supremum.}
#'   \item{7}{Supremum approached as a parameter runs to its limit, for example
#'     `eta.beta` to \eqn{-\infty}{-Inf} when \eqn{\beta = 0}{beta = 0}, or a
#'     zero-inflation intercept to \eqn{-\infty}{-Inf} when there is no
#'     inflation, or `eta.beta` to its bound 30 when the log-likelihood increases
#'     as \eqn{\beta \to 1}{beta -> 1}. Codes 0, 5 and 6 are not used for a
#'     solution with a predictor at its bound. Separated data and constant responses also have this code (or
#'     code 6). A linear predictor that reaches the bound of its admissible range
#'     is held there while the other parameters are optimized; the value
#'     reported is the log-likelihood at the bound, at or slightly below the
#'     supremum.}
#' }
#' The codes describe the solution locally; global optimality is not certified, and
#' `nstart` extends the search. A warning is given for codes 1 and 3.
#'
#' @return A list of class `"lagrangereg.control"` with components `maxit`
#'   (integer), `reltol`, `gradtol` (numeric), `vcov.type` (character),
#'   `n.threads` (integer, at least 1), `trace` (logical) and `nstart` (integer).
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
                                trace = FALSE,
                                nstart = 0L) {
  vcov.type <- match.arg(vcov.type)
  check_number(maxit, "maxit", whole = TRUE)
  check_number(reltol, "reltol")
  check_number(gradtol, "gradtol")
  check_number(n.threads, "n.threads", whole = TRUE)
  check_number(nstart, "nstart", whole = TRUE, zero = TRUE)
  if (!is.logical(trace) || length(trace) != 1L || is.na(trace)) {
    stop("`trace` must be TRUE or FALSE.", call. = FALSE)
  }
  structure(list(
    maxit = as.integer(maxit),
    reltol = as.double(reltol),
    gradtol = as.double(gradtol),
    vcov.type = vcov.type,
    n.threads = as.integer(n.threads),
    trace = trace,
    nstart = as.integer(nstart)
  ), class = "lagrangereg.control")
}

# A finite positive number, or zero where `zero` allows it; whole numbers must fit an integer
check_number <- function(x, name, whole = FALSE, zero = FALSE) {
  ok <- is.numeric(x) && length(x) == 1L && is.finite(x) && (x > 0 || (zero && x == 0))
  if (whole) ok <- ok && x == round(x) && x <= .Machine$integer.max
  if (!ok) {
    stop("`", name, "` must be ", if (zero) "0 or ", "one positive ", if (whole) "whole number" else "finite number", ".",
         call. = FALSE)
  }
}

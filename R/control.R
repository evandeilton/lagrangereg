#' Control Parameters for `lagrangereg` Optimizers
#'
#' Auxiliary control function specifying convergence tolerances, covariance
#' estimator type, OpenMP thread count, and verbosity for `lagrangereg()`,
#' `qpdreg()`, and `lkdreg()`.
#'
#' @param maxit Maximum number of Newton-Raphson / EM iterations (default `500L`).
#' @param reltol Relative log-likelihood convergence tolerance (default `1e-10`).
#' @param gradtol Infinity-norm score convergence tolerance (default `1e-8`).
#' @param vcov.type Covariance estimator: `"observed"` (default), `"expected"`,
#'   or `"sandwich"`.
#' @param n.threads Number of OpenMP threads (default `1L`).
#' @param trace Logical; if `TRUE`, prints iteration trace.
#'
#' @return A list of class `"lagrangereg.control"`.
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

#' lagrangereg: Regression Models for Counts Based on Lagrangian and Quasi-Probability Distributions
#'
#' Maximum likelihood regression for counts with the distributions described by
#' Consul and Famoye (2006), evaluated through the package \pkg{lagrangedist}.
#'
#' @details
#' \describe{
#'   \item{Unbounded counts, [lkdreg()]}{Lagrangian Katz, generalized Poisson,
#'     negative binomial of type 1 and Poisson, with submodels for the mean and
#'     the dispersion, optional zero inflation and a truncated form for
#'     underdispersion.}
#'   \item{Bounded counts, [qpdreg()]}{quasi-Polya and quasi-binomial of type
#'     II, beta-binomial and binomial.}
#' }
#' [lagrangereg()] calls one of the two according to the family. Fitted models
#' have the methods of [lagrangereg-methods] and the functions [lrtest()],
#' [local.influence()], [scoring.rules()] and [wormplot()]. The optimizer
#' settings and convergence codes are described in [lagrangereg.control()].
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' Birkhauser, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' @keywords internal
"_PACKAGE"

#' @useDynLib lagrangereg, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats AIC BIC coef confint dbinom dpois fitted glm.fit logLik
#'   model.frame model.matrix model.offset model.response na.omit nobs pchisq
#'   pcauchy plogis qlogis pnorm poisson predict qnorm quantile residuals runif sd terms uniroot vcov
#'   binomial
#' @importFrom graphics abline plot points
NULL

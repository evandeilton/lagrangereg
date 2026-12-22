#' @keywords internal
"_PACKAGE"

#' @useDynLib lagrangereg, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats AIC BIC coef confint dbinom dpois fitted glm.fit logLik
#'   model.frame model.matrix model.offset model.response na.omit nobs pchisq
#'   plogis pnorm poisson predict qnorm residuals runif terms vcov binomial
#' @importFrom graphics abline plot points
NULL

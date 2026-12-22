#' Unified Entry Point for Lagrangian and Quasi-Probability Regression Models
#'
#' Dispatches bounded count families (`"QBD2"`, `"QPD2"`, `"BetaBinomial"`,
#' `"Binomial"`) to [qpdreg()] and unbounded count families (`"LKD"`, `"GPD"`,
#' `"NB1"`, `"Poisson"`) to [lkdreg()].
#'
#' @param formula Model formula for the mean submodel.
#' @param data Optional data frame.
#' @param family Distribution family name.
#' @param ... Additional arguments passed to [qpdreg()] or [lkdreg()].
#'
#' @return An object inheriting from class `"lagrangereg"`.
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

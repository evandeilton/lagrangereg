#' Quasi-Binomial II and Quasi-Polya II Regression for Bounded Counts
#'
#' Fits regression models by maximum likelihood for counts
#' \eqn{Y_i \in \{0, 1, \ldots, n_i\}}{Y_i in {0, 1, ..., n_i}}: quasi-binomial
#' of type II (`"QBD2"`), quasi-Polya of type II (`"QPD2"`), beta-binomial
#' (`"BetaBinomial"`) and binomial (`"Binomial"`), with mean
#' \eqn{E(Y_i) = n_i p_i}{E(Y_i) = n_i p_i}.
#'
#' @details
#' ## Distribution
#' With \eqn{n}{n} trials, mean proportion \eqn{p}{p}, \eqn{q = 1 - p}{q = 1 - p}
#' and dispersion parameters \eqn{s}{s} and \eqn{r}{r}, the quasi-Polya
#' distribution of type II (Consul and Famoye, 2006, Section 4.7) is, as in
#' [lagrangedist::dqpd2()],
#' \deqn{P(y) = {n \choose y} p^{I(y \ge 1)} q^{I(y \le n - 1)}
#'   \frac{A_y B_{n-y}}{\prod_{j=1}^{n-1} (1 + n s + j r)},
#'   \quad y = 0, \ldots, n,}{P(y) = choose(n, y) p^I(y >= 1) q^I(y <= n-1) A_y B_(n-y) / prod_{j=1}^{n-1} (1 + n s + j r),  y = 0, ..., n,}
#' \deqn{A_y = \prod_{j=1}^{y-1} (p + y s + j r), \quad
#'   B_k = \prod_{j=1}^{k-1} (q + k s + j r),}{A_y = prod_{j=1}^{y-1} (p + y s + j r),  B_k = prod_{j=1}^{k-1} (q + k s + j r),}
#' with empty products equal to 1. The mean is \eqn{n p}{n p} for all
#' admissible \eqn{(s, r)}{(s, r)}.
#'
#' | `family` | \eqn{s}{s} | \eqn{r}{r} | distribution |
#' |---|---|---|---|
#' | `"Binomial"` | 0 | 0 | binomial |
#' | `"BetaBinomial"` | 0 | \eqn{e^{\eta_r} > 0}{exp(eta_r) > 0} | beta-binomial with shapes \eqn{p/r}{p/r}, \eqn{q/r}{q/r} |
#' | `"QBD2"` | submodel | 0 | quasi-binomial of type II |
#' | `"QPD2"` | submodel | constant | quasi-Polya of type II |
#'
#' Binomial is nested in the other three families, and beta-binomial and
#' QBD-II are nested in QPD-II.
#'
#' ## Admissible parameters
#' For \eqn{n \ge 2}{n >= 2} and \eqn{m = \min(p, q)}{m = min(p, q)}, the fit
#' uses the parameters that satisfy
#' \deqn{1 + n s + r > 0, \quad 1 + n s + (n - 1) r > 0,}{1 + n s + r > 0,  1 + n s + (n - 1) r > 0,}
#' and, unless \eqn{s \ge 0}{s >= 0} and \eqn{r \ge 0}{r >= 0},
#' \deqn{m + n s + r > 0, \quad m + n s + (n - 1) r > 0, \quad
#'   m + 2 s + r > 0.}{m + n s + r > 0,  m + n s + (n - 1) r > 0,  m + 2 s + r > 0.}
#' These conditions are sufficient for all factors of the mass function to be
#' positive. For QBD-II they hold when \eqn{s > -m/n}{s > -m/n}, a sufficient
#' condition for a valid mass function.
#'
#' ## Submodels and links
#' The mean proportion has
#' \eqn{g(p_i) = x_i^\top \beta + o_i}{g(p_i) = x_i' beta + o_i} with offset
#' \eqn{o_i}{o_i} and \eqn{g}{g} given by `link` (`"cauchit"`:
#' \eqn{p = 1/2 + \arctan(\eta)/\pi}{p = 1/2 + atan(eta)/pi}; `"cloglog"`:
#' \eqn{p = 1 - e^{-e^{\eta}}}{p = 1 - exp(-exp(eta))}). The predictor of
#' \eqn{s}{s} is \eqn{\zeta_i = z_i^\top\delta}{zeta_i = z_i' delta}, from
#' `formula.s`, and `link.s` sets \eqn{s_i}{s_i} as follows, with
#' \eqn{q_i = 1 - p_i}{q_i = 1 - p_i}.
#' \describe{
#'   \item{`"softmin"`}{\eqn{s_i = (m_\tau(p_i)/n_i)(e^{\zeta_i} - 1)}{s_i = (m_tau(p_i)/n_i) (exp(zeta_i) - 1)},
#'     with the smooth minimum
#'     \eqn{m_\tau(p) = (p^{-\tau} + q^{-\tau})^{-1/\tau} \le \min(p, q)}{m_tau(p) = (p^-tau + q^-tau)^(-1/tau) <= min(p, q)},
#'     where \eqn{\tau}{tau} is `tau`. Every real
#'     \eqn{\zeta_i}{zeta_i} gives
#'     \eqn{s_i > -m_\tau(p_i)/n_i}{s_i > -m_tau(p_i)/n_i}.}
#'   \item{`"poly"`}{\eqn{s_i = (p_i q_i/n_i)(e^{\zeta_i} - 1)}{s_i = (p_i q_i/n_i) (exp(zeta_i) - 1)},
#'     the case \eqn{\tau = 1}{tau = 1} of `"softmin"`.}
#'   \item{`"identity"`}{\eqn{s_i = \zeta_i}{s_i = zeta_i}, restricted by the
#'     conditions above.}
#'   \item{`"log"`}{\eqn{s_i = e^{\zeta_i} > 0}{s_i = exp(zeta_i) > 0}.}
#' }
#' `formula.s` needs no constant. Without one, as in `~ 0 + z`, \eqn{\zeta_i = 0}{zeta_i = 0}
#' where all its covariates are 0, which fixes \eqn{s_i = 0}{s_i = 0} there, or
#' \eqn{s_i = 1}{s_i = 1} with `link.s = "log"`.
#'
#' In QPD-II the parameter \eqn{r}{r} is constant, \eqn{r = \eta_r}{r = eta_r}
#' with `link.r = "identity"` and \eqn{r = e^{\eta_r}}{r = exp(eta_r)} with
#' `link.r = "log"`. Beta-binomial always uses the log link for \eqn{r}{r}, so
#' that its coefficient `r:(Intercept)` is \eqn{\log r}{log r}. `link.r`,
#' `link.s` and `formula.s` do not apply to it or to the binomial; a `formula.s`
#' with covariates is then ignored with a warning.
#'
#' ## Symmetry in (s, r)
#' The parameters \eqn{(s, r)}{(s, r)} and \eqn{(s + r, -r)}{(s + r, -r)} give
#' the same distribution. With `link.r = "identity"` the solution with
#' \eqn{r \ge 0}{r >= 0} is reported when the link of \eqn{s}{s} can represent
#' \eqn{s + r}{s + r}: `link.s = "identity"` with a constant in `formula.s`,
#' and `link.s = "log"` with constant \eqn{s}{s} and
#' \eqn{s + r > 0}{s + r > 0}. A maximum at the singular point of these links has
#' \eqn{r = 0}{r = 0} exactly. The other links do not have this symmetry.
#'
#' ## Estimation
#' The log-likelihood is maximized by a trust-region Newton method with
#' analytic score and Hessian, with a logarithmic barrier for solutions on a
#' face of the admissible region under identity links. With
#' `vcov.type = "expected"` the expected Fisher information, computed exactly
#' over the support, gives the covariance matrix.
#'
#' Every model is also started from the fits of its submodels, and the best point
#' found is returned. Up to 1e-8, its log-likelihood is therefore not below that of
#' these submodels fitted with the same data, links and settings: Quasi-Binomial II
#' (\eqn{r = 0}{r = 0}) and Beta-Binomial (\eqn{s = 0}{s = 0}) within QPD-II, a
#' constant dispersion submodel within `formula.s` (when it contains the
#' constant), and Binomial within all families. This does not imply that the
#' global maximum is found.
#'
#' For some samples without one of the counts 0 and `size`, the QPD-II has its
#' maximum on a face of the admissible region (code 4), far from the
#' Quasi-Binomial II fit. When `formula.s` contains the constant, the search also
#' starts from the best points found next to the faces and, with the links
#' `"softmin"`, `"poly"` and `"log"` and `link.r = "identity"`, from the best
#' points with \eqn{r < 0}{r < 0} inside the region.
#'
#' With `link.s = "identity"` the maximum is reported with \eqn{r > 0}{r > 0} and
#' \eqn{m + n s + r}{m + n s + r} at zero. The links `"softmin"`, `"poly"` and
#' `"log"` have \eqn{s > -m/n}{s > -m/n}, so there is no bound for
#' \eqn{r > 0}{r > 0}: with `link.r = "identity"` the maximum has
#' \eqn{r < 0}{r < 0} and \eqn{m + n s + (n - 1) r}{m + n s + (n - 1) r} at zero for
#' at least one row. It is reported with this sign, because the parameters
#' \eqn{(s + r, -r)}{(s + r, -r)} of the same distribution are in general not a
#' member of the model. With `link.r = "log"` these three links do not reach the
#' faces, and their fit can be below that with `link.r = "identity"`. With
#' `link.s = "identity"` and `link.r = "log"`, the solution with
#' `link.r = "identity"` is one of the starts.
#'
#' For other samples the log-likelihood increases along a face without attaining
#' a maximum. The fit then ends with a very large \eqn{|r|}{|r|} and code 6 or 4,
#' or with code 1 or 3 and its warning, and the reported log-likelihood is
#' slightly below the supremum. Code 3 is also used for a point on a face where
#' the first-order conditions of a maximum do not hold up to the tolerance.
#'
#' When `formula` and `formula.s` both contain the constant, and the link of
#' \eqn{s}{s} or of \eqn{r}{r} is the identity, the QPD-II with a constant mean
#' is solved first and its solution is one of the starts, so the fit is not below
#' that of its constant-mean submodel; a warning is given when that submodel
#' cannot be fitted.
#'
#' ## Limitations
#' The global maximum is not guaranteed, mostly for QPD-II models with covariates in
#' `formula.s` or with `link.r = "log"`; the argument `nstart` of [lagrangereg.control()]
#' adds starting values. The QPD-II takes longer to fit than the other
#' families, because the faces of the admissible region are also searched. Its solution is
#' often on a face, along a flat direction or at a limit (codes 4, 6 and 7), where some or
#' all standard errors are `NA`. The expected information, the quantile residuals and
#' [scoring.rules()] sum over the support of each row, so that their time grows in
#' proportion to the number of trials.
#'
#' ## Data
#' The response is a two-column matrix of non-negative integers, successes and
#' failures, up to a relative rounding error of 1e-7; other values are an error,
#' where [stats::glm()] gives a warning for non-integer counts. Proportions with
#' weights are not supported. Rows with zero trials have no effect on the fit and
#' are not counted in `nobs`, as in [stats::glm()].
#'
#' Both submodels share one model frame, so that `subset` and `na.action` select
#' the same rows for them: a missing value in any variable of either formula
#' removes the row. With `na.action = na.exclude`, [fitted()], [residuals()] and
#' [predict()] return `NA` for the removed rows. Unused factor levels are dropped.
#' As in [stats::glm()], data-dependent bases such as [stats::poly()] and
#' `splines::ns()` are computed before `subset` is applied.
#'
#' Each design matrix must be finite and of full column rank in the rows with
#' trials. A column that is a linear combination of others gives an error with its
#' name, where [stats::glm()] reports an `NA` coefficient.
#'
#' In each submodel whose design contains the constant, the search centers the covariates
#' whose mean is more than 10 standard deviations from zero, such as a date or a time
#' stamp. A column that is then almost a combination of the others is replaced in the
#' search by its residual on them. The coefficients, the Hessian and the covariance matrix
#' are returned for the covariates as given.
#'
#' Predictors of \eqn{s}{s} and \eqn{r}{r} on a log-type link are restricted to
#' \eqn{[-10^5, 30]}{[-1e5, 30]}. There is no zero inflation.
#'
#' @param formula Two-sided formula `cbind(successes, failures) ~ ...` of the
#'   mean proportion submodel. It may contain [stats::offset()] terms.
#' @param formula.s One-sided formula of the submodel of \eqn{s}{s} (default
#'   `~ 1`), without [stats::offset()] terms.
#' @param data Optional data frame, list or environment with the variables of
#'   both formulas. Variables that are not in `data` are taken from the
#'   environment of their formula.
#' @param subset Optional subset specification.
#' @param na.action Function applied to the model frame of both formulas when the
#'   data contain `NA`s. The default is the `na.action` setting of [options()],
#'   as in [stats::glm()].
#' @param offset Optional numeric offset of the mean linear predictor.
#' @param family One of `"QBD2"` (default), `"QPD2"`, `"BetaBinomial"` or
#'   `"Binomial"`.
#' @param link Mean link function: `"logit"` (default), `"probit"`, `"cloglog"`
#'   or `"cauchit"`.
#' @param link.s Link of \eqn{s}{s}: `"softmin"` (default), `"poly"`,
#'   `"identity"` or `"log"`.
#' @param link.r Link of \eqn{r}{r} in `"QPD2"`: `"identity"` (default) or
#'   `"log"`.
#' @param tau Positive sharpness parameter of the `"softmin"` link (default
#'   20).
#' @param control Control list created by [lagrangereg.control()], or a list of
#'   its arguments.
#' @param ... Arguments of [lagrangereg.control()], which override those in
#'   `control`. Other arguments are an error.
#'
#' @return
#' An object of class `c("qpdreg", "lagrangereg")`, a list with components
#' \item{call}{the matched call.}
#' \item{family, link, link.s, link.r, tau}{the model settings.}
#' \item{model.type}{`"bounded"`.}
#' \item{coefficients}{list of named numeric vectors `mean`
#'   (\eqn{\beta}{beta}), `dispersion` (\eqn{\delta}{delta}) and `r`
#'   (\eqn{\eta_r}{eta_r}, on the link scale); absent parts have length zero.}
#' \item{par}{all estimates in one vector, with names prefixed `s:` and `r:`.}
#' \item{vcov}{covariance matrix of the type `vcov.type` of
#'   [lagrangereg.control()]; `NA` where the Wald standard error is undefined.}
#' \item{hessian}{observed Hessian of the log-likelihood at `par`.}
#' \item{fisher}{expected Fisher information with `vcov.type = "expected"`, and
#'   an empty matrix otherwise.}
#' \item{cond.hess}{2-norm condition number of the negative Hessian.}
#' \item{fitted.prob}{fitted \eqn{p_i}{p_i}.}
#' \item{fitted.values}{fitted means \eqn{n_i p_i}{n_i p_i}.}
#' \item{s, r}{fitted \eqn{s_i}{s_i} and \eqn{r}{r} for each row; `s` is 0 for
#'   rows without trials.}
#' \item{linear.predictors}{\eqn{g(p_i)}{g(p_i)}, including the offset.}
#' \item{logLik, AIC, BIC}{maximized log-likelihood and information criteria.}
#' \item{df, nobs}{number of parameters and of rows with trials.}
#' \item{iterations}{integer, iterations of the run that gave the solution.}
#' \item{convergence, message}{code (0 to 7) and its description; see
#'   [lagrangereg.control()].}
#' \item{wald}{list used for the covariance matrix: `code`, logical vectors
#'   `affected` (parameters with undefined standard error) and `dropped`
#'   (parameters held fixed in the inversion), `wall.curvature` (matrix, or
#'   `NULL`) and `search` (the solution and its information in centered covariates, or
#'   `NULL`).}
#' \item{y, size, X, Z.s, offset}{successes, trials, design matrices and
#'   offset.}
#' \item{terms, formula, formula.s, model}{terms of the mean submodel, formulas,
#'   and model frame with the variables of both submodels.}
#' \item{na.action}{information on the rows removed for missing values, or
#'   `NULL`.}
#' \item{design}{list with the terms, factor levels and contrasts of the
#'   submodels, used for new data.}
#' \item{control}{the control list used.}
#'
#' @references
#' Consul, P. C. and Famoye, F. (2006). *Lagrangian Probability Distributions*.
#' Birkhauser, Boston. \doi{10.1007/0-8176-4477-6}
#'
#' Paul, S. R. (1982). Analysis of proportions of affected foetuses in
#' teratological experiments. *Biometrics*, 38(2), 361-370.
#' \doi{10.2307/2530450}
#'
#' Gange, S. J., Munoz, A., Saez, M. and Alonso, J. (1996). Use of the
#' beta-binomial distribution to model the effect of policy changes on
#' appropriateness of hospital stays. *Applied Statistics*, 45(3), 371-382.
#' \doi{10.2307/2986094}
#'
#' @seealso [lkdreg()] for unbounded counts; [lagrangereg-methods];
#'   [lrtest()]; [dqbd2()][lagrangedist::dqbd2] and
#'   [dqpd2()][lagrangedist::dqpd2] of the package \pkg{lagrangedist}.
#'
#' @examples
#' # Simulated counts out of n trials
#' set.seed(1)
#' d <- data.frame(x = rnorm(200), n = sample(5:15, 200, replace = TRUE))
#' d$y <- lagrangedist::rqpd2(200, d$n, plogis(-0.5 + 0.6 * d$x), s = 0.02,
#'                            r = 0)
#' bin <- qpdreg(cbind(y, n - y) ~ x, data = d, family = "Binomial")
#' qbd <- qpdreg(cbind(y, n - y) ~ x, data = d)
#' summary(qbd)
#' c(Binomial = bin$convergence, QBD2 = qbd$convergence)
#' lrtest(bin, qbd)
#' predict(qbd, newdata = data.frame(x = c(-1, 0, 1)), type = "prob")
#' predict(qbd, newdata = data.frame(x = c(-1, 0, 1)), size = 10)
#' head(residuals(qbd, type = "quantile", seed = 1))
#'
#' # Affected fetuses in litters of Dutch rabbits under four treatment groups
#' # (Paul, 1982)
#' if (requireNamespace("aod", quietly = TRUE)) {
#'   data("rabbits", package = "aod")
#'   f <- cbind(y, n - y) ~ group
#'   fits <- lapply(c(Binomial = "Binomial", BetaBinomial = "BetaBinomial",
#'                    QBD2 = "QBD2", QPD2 = "QPD2"),
#'                  function(fam) qpdreg(f, data = rabbits, family = fam))
#'   print(sapply(fits, function(m) c(logLik = m$logLik, AIC = m$AIC,
#'                                    code = m$convergence)))
#'   print(summary(fits$QBD2))
#'   print(lrtest(fits$Binomial, fits$BetaBinomial))
#'   print(lrtest(fits$Binomial, fits$QBD2))
#'   new <- data.frame(group = factor(levels(rabbits$group),
#'                                    levels(rabbits$group)))
#'   print(predict(fits$QBD2, newdata = new, type = "prob"))
#' }
#'
#' # Inappropriate days out of the days of hospital stays, Hospital del Mar,
#' # Barcelona, 1988 and 1990 (Gange et al., 1996); loglos is log(los/10)
#' if (requireNamespace("gamlss.data", quietly = TRUE)) {
#'   data("aep", package = "gamlss.data")
#'   f <- cbind(noinap, los - noinap) ~ ward + year + loglos
#'   bb <- qpdreg(f, data = aep, family = "BetaBinomial")
#'   qbd <- qpdreg(f, ~ year, data = aep)
#'   qpd <- qpdreg(f, data = aep, family = "QPD2")
#'   print(c(BetaBinomial = bb$logLik, QBD2 = qbd$logLik, QPD2 = qpd$logLik))
#'   print(c(BetaBinomial = bb$convergence, QBD2 = qbd$convergence,
#'           QPD2 = qpd$convergence))
#'   # Code 7 for QPD2: the predictor of s runs to -Inf, so that s is at the
#'   # lower limit -m_tau(p)/n of the softmin link. This is a supremum on the
#'   # edge of the parameter space, not an interior maximum, and
#'   # s:(Intercept) has no standard error
#'   print(qpd$message)
#'   print(summary(qpd))
#'   r <- residuals(qbd, type = "quantile", seed = 1)
#'   print(summary(r))
#' }
#'
#' @export
qpdreg <- function(formula,
                   formula.s = ~ 1,
                   data,
                   subset,
                   na.action,
                   offset,
                   family = c("QBD2", "QPD2", "BetaBinomial", "Binomial"),
                   link = c("logit", "probit", "cloglog", "cauchit"),
                   link.s = c("softmin", "poly", "identity", "log"),
                   link.r = c("identity", "log"),
                   tau = 20,
                   control = lagrangereg.control(),
                   ...) {
  cl <- match.call()
  caller <- parent.frame()
  family <- match.arg(family)
  link <- match.arg(link)
  link.s <- match.arg(link.s)
  link.r <- match.arg(link.r)
  control <- merge_control(control, list(...))

  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) {
    stop("`tau` must be a positive number.", call. = FALSE)
  }
  formula <- stats::as.formula(formula, caller)
  # The default is a formula of this function, whose environment need not be stored in the fit
  if (missing(formula.s)) environment(formula.s) <- environment(formula)
  formula.s <- stats::as.formula(formula.s, caller)
  use_s <- family %in% c("QBD2", "QPD2") || is_one(formula.s)
  if (!use_s) {
    warning("`formula.s` does not apply to family = \"", family, "\" and is ignored.", call. = FALSE)
  }

  joint <- joint_frame(cl, caller, formula, list(formula.s = if (use_s) formula.s else ~ 1),
                       if (missing(data)) NULL else data)
  mf <- joint$frame
  # The stored formula has the variables in place of `.`, as formula() of a glm, for update()
  if ("." %in% all.vars(formula)) formula <- stats::formula(terms(mf))

  resp <- bounded_response(mf)
  y <- resp$y
  size <- resp$size
  X <- model.matrix(terms(mf), mf)
  m <- length(y)
  px <- ncol(X)
  off <- frame_offset(mf)

  des_s <- joint$designs$formula.s
  Z_s <- des_s$matrix
  ps <- ncol(Z_s)

  # Rows without trials do not enter the likelihood
  has_trials <- size > 0L
  if (!any(has_trials)) stop("All observations have zero trials.")
  check_design(X, "formula", has_trials)
  check_design(Z_s, "formula.s", has_trials)

  # The search centers far covariates: their origin does not affect its conditioning. The solution is written in the
  # coefficients of the designs as given.
  given <- list(X = X, Z.s = Z_s)
  bases <- list(X = search_basis(X, has_trials),
                Z.s = if (family %in% c("QBD2", "QPD2")) search_basis(Z_s, has_trials))
  X <- search_design(X, bases$X)
  Z_s <- search_design(Z_s, bases$Z.s)

  link_code <- switch(link, logit = 0L, probit = 1L, cloglog = 2L, cauchit = 3L)
  link_s_code <- switch(link.s, softmin = 0L, poly = 1L, identity = 2L, log = 3L)

  one <- matrix(1.0, m, 1L)
  const_s <- constant_coef(Z_s)
  use_z <- family %in% c("QBD2", "QPD2") && !(ps == 1L && all(Z_s == 1.0))

  # Fit and engine of the model with the mean design X. mean0: solutions of its constant-mean submodel,
  # as parameter vectors of the model.
  search <- function(X, link.r, mean0 = list()) {
    px <- ncol(X)
    # Rows without trials carry no information and need not fit the constant
    const_x <- constant_coef(X[has_trials, , drop = FALSE])
    # Stage 1 initialization: Binomial GLM + empirical extra-binomial ratio
    bin_fit <- glm.fit(X, cbind(y, size - y), offset = off, family = binomial(link = link))
    beta0 <- unname(coef(bin_fit))
    beta0[is.na(beta0)] <- 0.0
    p0 <- pmin(pmax(bin_fit$fitted.values, 1e-4), 1 - 1e-4)
    phi_eb <- max(0.10, sum(((y - size * p0)^2 / (size * p0 * (1 - p0)))[has_trials]) /
                    max(1, sum(has_trials) - px))

    # A model is given by its family and the use of the covariates of s (z). Each model starts from
    # the solutions of its submodels, so its log-likelihood is never below theirs.
    engine <- function(fam, z) {
      code <- switch(fam, Binomial = 0L, QBD2 = 1L, BetaBinomial = 2L, QPD2 = 3L)
      Z <- if (z) Z_s else one
      # known: maxima of other runs, as from verified(); a run that would end at or below them stops as not valid
      function(par, maxit = control$maxit, warm = FALSE, known = c(-Inf, -Inf)) {
        qpd2_fit_cpp(
          par_init = par, y = y, size = size, X = X, Z_s = Z, offset = off,
          model_code = code, link_code = link_code,
          link_s_code = link_s_code, link_r_code = switch(link.r, identity = 0L, log = 1L),
          tau = as.double(tau),
          maxit = maxit, reltol = control$reltol, gradtol = control$gradtol,
          compute_fisher = (control$vcov.type == "expected"),
          trace = control$trace, top = known[1L], top_limit = known[2L]
        )
      }
    }
    s_zero <- if (link.s == "log") -30.0 else 0.0
    # Coefficients of s with the predictor closest to e, for a log link without a constant in s
    closest <- function(e) unname(qr.coef(qr(Z_s), rep(e, m)))
    r_of <- function(v) if (link.r == "log") log(v) else v
    p_low <- min((pmin(p0, 1 - p0) / size)[has_trials])
    # Moment value of the dispersion predictor from the ratio phi_eb
    s_mom <- if (link.s %in% c("softmin", "poly")) {
      m_bar <- mean(pmin(p0, 1 - p0))
      max(-5.0, min(3.0, log(max(0.05, 1 + (sqrt(phi_eb) - 1) / max(m_bar, 1e-3)))))
    } else if (link.s == "identity") {
      max(-0.85 * p_low, min(2.0, (sqrt(phi_eb) - 1) / mean(size)))
    } else {
      log(max(1e-3, (sqrt(max(1.01, phi_eb)) - 1) / mean(size)))
    }

    # Slopes of either sign added to a constant predictor of s, for up to three covariates of s
    sd_s <- apply(Z_s, 2L, sd)
    vary_s <- which(sd_s > 1e-8)
    slope_starts <- function(par) {
      if (is.null(const_s) || length(vary_s) > 3L) return(list())
      size_of <- if (link.s == "identity") 0.5 * p_low * c(-1, 1) else c(-3, -1, 1, 3)
      out <- list()
      for (j in vary_s) for (e in size_of / sd_s[j]) {
        v <- par
        v[px + seq_len(ps)] <- v[px + seq_len(ps)] - e * mean(Z_s[, j]) * const_s
        v[px + j] <- v[px + j] + e
        out <- c(out, list(v))
      }
      # Log-type links: s near its lower limit on one side of a cut point of the covariate and
      # rising to a moderate dispersion on the other side
      if (link.s != "identity") for (j in vary_s) for (sgn in c(-1, 1)) {
        v0 <- sgn * Z_s[, j]
        # The last two cut points leave only the one or two most extreme values above them
        ends <- sort(unique(v0), decreasing = TRUE)
        ends <- ends[c(TRUE, -diff(ends) > value_tie(v0))]
        ends <- if (length(ends) > 3L) (ends[1:2] + ends[2:3]) / 2 else numeric(0)
        for (cut in c(quantile(v0, c(0.2, 0.5, 0.8), names = FALSE), ends)) {
          low <- if (link.s == "log") -8 else 0
          e <- (if (link.s == "log") 6 else 3) / max(max(v0) - cut, 1e-3 * sd_s[j])
          v <- par
          v[px + seq_len(ps)] <- (low - e * cut) * const_s
          v[px + j] <- v[px + j] + sgn * e
          out <- c(out, list(v))
        }
      }
      out
    }

    # Starts next to the faces for an identity link of s, from a QBD-II solution w: a maximum there can lie
    # far from every solution with r near 0. run: the engine of the model.
    face_starts <- function(w, z, run) {
      k <- if (z) ps else 1L
      up <- if (z) const_s else 1.0
      # Observations with fewer than three trials do not separate r from s
      use <- size >= 3L
      if (link.s != "identity" || is.null(up) || !any(use)) return(list())
      pr <- mean_prob(as.vector(X %*% w[seq_len(px)] + off), link)
      s0 <- as.vector((if (z) Z_s else one) %*% w[px + seq_len(k)])
      low <- pmin(pr$p, pr$q)
      unit <- 1.0 / mean(size[use])
      # Point near the face for a shift a of the midpoint u = s + r / 2 of w, where min(p, q) + size * s + r > 0
      # bounds r by top = (min(p, q) + size * u) / (size / 2 - 1)
      point <- function(a) {
        top <- min(((low + size * (s0 + a)) / (size / 2 - 1.0))[use])
        if (!is.finite(top) || top <= 0.0) return(NULL)
        v <- w
        v[px + seq_len(k)] <- v[px + seq_len(k)] + up * (a - 0.999 * top / 2)
        c(v, r_of(0.999 * top))
      }
      value <- function(a) {
        v <- point(a)
        if (is.null(v)) return(-Inf)
        f <- run(v, maxit = -1L)
        if (isTRUE(f$valid) && is.finite(f$ll)) f$ll else -Inf
      }
      # Shifts: none, then a geometric grid up to 128 / mean(size)
      shifts <- c(0.0, 0.25 * unit * 2^seq(0.0, 9.0, by = 0.5))
      val <- vapply(shifts, value, 0)
      n <- length(val)
      # The two best local maxima over the grid, each refined between its neighbors
      peak <- which(val > -Inf & val >= c(-Inf, val[-n]) & val >= c(val[-1L], -Inf))
      peak <- utils::head(peak[order(-val[peak])], 2L)
      best <- vapply(peak, function(i) {
        lo <- shifts[max(i - 1L, 1L)]
        hi <- shifts[min(i + 1L, n)]
        o <- stats::optimize(value, c(lo, hi), maximum = TRUE, tol = 1e-3 * (hi - lo))
        if (o$objective > val[i]) o$maximum else shifts[i]
      }, 0)
      # Two fixed shifts reach maxima that the profile at the mean coefficients of w does not show
      Filter(Negate(is.null), lapply(c(best, 2.0 * unit, 16.0 * unit), point))
    }

    # Best of the QPD-II fit and the maxima with r < 0, inside the domain or on its face, which can lie far from
    # every solution with r near 0. For s > -min(p, q) / size the bound is min(p, q) + size * s + (size - 1) * r > 0.
    # extra: more starts.
    face_fit <- function(fit, z, extra = list()) {
      k <- if (z) ps else 1L
      up <- if (z) const_s else 1.0
      # Observations with fewer than three trials do not separate r from s, but those with two bound r
      use <- size >= 2L
      if (link.r != "identity" || is.null(up)) return(fit)
      run <- engine("QPD2", z)
      if (!any(size >= 3L)) {
        for (v in extra) fit <- improve_fit(fit, v, run)
        return(fit)
      }
      w <- solve_model("QBD2", z)
      Z <- if (z) Z_s else one
      # Equal observations are evaluated once
      key <- do.call(paste, as.data.frame(cbind(y, size, off, X, Z)[use, , drop = FALSE]))
      count <- tabulate(match(key, unique(key)))
      use <- which(use)[!duplicated(key)]
      y <- y[use]
      n <- size[use]
      X <- X[use, , drop = FALSE]
      Z <- Z[use, , drop = FALSE]
      off <- off[use]
      b <- seq_len(px)
      # Limit of r at the coefficients v of p and s, up to a small slack, and the log-likelihood at (1 - 2^-h) times it
      law <- function(v, slack = 1e-9, h = numeric(0)) {
        qpd2_face_cpp(v, y, n, count, X, Z, off, link_code, link_s_code, as.double(tau), h, slack)
      }
      # Negative log-likelihood on the face
      loss <- function(v) min(-law(v, h = Inf)$ll, 1e10)
      # Starts inside the domain: the two best local maxima over the coefficients in `path`, ordered by the level of
      # s, of the log-likelihood maximized over r. It has a narrow ridge along which the slack of the face decreases
      # as s increases, so r is searched on the geometric scale r = -(1 - 2^-h) * limit.
      inner_starts <- function(path) {
        prof <- vapply(path, function(v) {
          l <- law(v)
          if (!l$ok) return(c(-Inf, 0.0))
          value <- function(h) pmax(law(v, h = as.double(h))$ll, -1e10)
          h <- 0:16
          i <- which.max(value(h))
          o <- stats::optimize(value, h[c(max(i - 1L, 1L), min(i + 1L, 17L))], maximum = TRUE, tol = 0.02)
          c(o$objective, (1.0 - 2^-o$maximum) * l$r)
        }, numeric(2L))
        ll <- prof[1L, ]
        peak <- which(ll > -1e10 & ll >= c(-Inf, ll[-length(ll)]) & ll >= c(ll[-1L], -Inf))
        lapply(utils::head(peak[order(-ll[peak])], 2L), function(i) c(path[[i]], prof[2L, i]))
      }
      # Mean coefficients of w, and p = 1/2, where the faces of the counts 0 and size meet
      base <- list(w)
      if (!is.null(const_x)) base <- c(base, list(c(const_x * binomial(link)$linkfun(0.5), w[-b])))
      # Direction that changes the level of the mean predictor, and units of the coefficients
      up_x <- if (is.null(const_x)) w[b] else const_x
      unit <- apply(abs(cbind(X, Z)), 2L, max)
      unit <- ifelse(unit > 0.0, 0.2 / unit, 1.0)
      starts <- extra
      best <- numeric(0)
      for (v in base) {
        # Geometric grid of size * s, as levels of the predictor of s
        ns <- 2^(-2:13)
        level <- switch(link.s, identity = ns / mean(n), log = log(ns / mean(n)), log1p(ns / law(v)$mean.low))
        at <- function(t) v + c(t[1L] * up_x, t[2L] * up)
        a <- level - mean(Z %*% v[px + seq_len(k)])
        val <- vapply(a, function(u) loss(at(c(0.0, u))), 0)
        # With an identity link of s the starts of the model itself reach these maxima
        if (link.s != "identity") starts <- c(starts, inner_starts(lapply(a, function(u) at(c(0.0, u)))))
        i <- which.min(val)
        if (val[i] >= 1e10) next
        # Maximum on the face over the levels of both predictors, and then over all their coefficients. It can
        # lie where the limits of several observations meet, hence the simplex search after the gradient steps
        step <- if (link.s == "identity") 0.2 * level[i] else 0.2
        o <- stats::optim(c(0.0, a[i]), function(t) loss(at(t)),
                          control = list(maxit = 150L, parscale = c(0.2, step), reltol = 1e-10))
        o$par <- at(o$par)
        if (px + k > 2L) for (method in c("BFGS", "Nelder-Mead")) {
          maxit <- if (method == "BFGS") 50L else 100L * (px + k)
          q <- stats::optim(o$par, loss, method = method,
                            control = list(maxit = maxit, parscale = unit, reltol = 1e-10, ndeps = rep(1e-5, px + k)))
          if (q$value < o$value) o <- q
        }
        if (any(abs(best - o$value) < 1e-6)) next
        best <- c(best, o$value)
        starts <- c(starts, list(c(o$par, law(o$par)$r)))
      }
      # The slack of the face is kept above the rounding error of its terms
      inside <- function(f) {
        r <- law(f$par, 0.0)$r
        if (f$par[px + k + 1L] >= r) return(f)
        move_fit(f, replace(as.vector(f$par), px + k + 1L, r), run)
      }
      for (v in starts) fit <- improve_fit(fit, v, run, inside)
      fit
    }

    solved <- list()
    solve_model <- function(fam, z) {
      key <- paste(fam, z)
      if (is.null(solved[[key]])) solved[[key]] <<- compute_model(fam, z)
      as.vector(solved[[key]]$par)
    }
    compute_model <- function(fam, z) {
      k <- if (z) ps else 1L
      up <- if (z) const_s else 1.0
      b <- seq_len(px)
      starts <- nested <- list()
      if (fam == "Binomial") {
        starts <- list(beta0)
        nested <- list(rep(0.0, px))
      } else if (fam == "BetaBinomial") {
        q <- solve_model("Binomial", FALSE)
        nested <- list(c(q, -30.0))
        num <- sum((y - size * p0)^2 - size * p0 * (1 - p0))
        den <- sum(size^2 * p0 * (1 - p0) - (y - size * p0)^2)
        r_mom <- if (den > 0 && num > 0) num / den else 1e-4
        starts <- lapply(c(max(-6.0, min(2.0, log(max(1e-4, r_mom)))), -3.0), function(e) c(q, e))
      } else if (fam == "QBD2") {
        q <- solve_model("Binomial", FALSE)
        if (z && !is.null(const_s)) {
          w <- solve_model(fam, FALSE)
          nested <- list(c(w[b], w[px + 1L] * const_s))
        }
        if (link.s != "log") {
          nested <- c(nested, list(c(q, rep(0.0, k))))
        } else if (!is.null(up)) {
          nested <- c(nested, list(c(q, s_zero * up)))
        }
        alt <- switch(link.s, identity = c(-0.5 * p_low, 0.02), log = c(-6.0, -3.0), c(-2.0, 0.8))
        starts <- c(if (z) nested, lapply(c(s_mom, alt), function(e) {
          c(q, if (!is.null(up)) e * up else if (link.s == "log") closest(e) else rep(0.0, k))
        }))
        if (link.s == "log" && is.null(up)) starts <- c(starts, list(c(q, rep(0.0, k))))
        if (z && !is.null(const_s)) starts <- c(starts, slope_starts(nested[[1L]]))
      } else {
        w <- solve_model("QBD2", z)
        bb <- solve_model("BetaBinomial", FALSE)
        if (z && !is.null(const_s)) {
          v <- solve_model(fam, FALSE)
          nested <- list(c(v[b], v[px + 1L] * const_s, v[px + 2L]))
        }
        if (length(nested)) {
          near <- if (link.s == "log") -4.0 else 0.0
          bb_start <- c(bb[b], near * const_s, r_of(max(exp(bb[px + 1L]), 0.05)))
          starts <- c(nested, slope_starts(nested[[1L]]), slope_starts(bb_start))
        }
        nested <- c(nested, list(c(w, if (link.r == "log") -30.0 else 0.0)))
        # Solution of the same model with a constant mean
        if (link.s == "identity" && z == use_z) nested <- c(nested, mean0[1L][length(mean0) > 0L])
        if (!is.null(up) || link.s != "log") {
          zero <- if (link.s == "log") s_zero * up else rep(0.0, k)
          nested <- c(nested, list(c(bb[b], zero, r_of(exp(bb[px + 1L])))))
        }
        # The score vanishes along (s, r) = (-1/2, 1) at r = 0, so the start leaves r = 0 that way
        for (e in c(1e-6, 1e-3, 1e-2, 0.1)) {
          v <- w
          if (link.s == "identity" && !is.null(up)) v[px + seq_len(k)] <- v[px + seq_len(k)] - up * e / 2
          starts <- c(starts, list(c(v, r_of(e))))
        }
        starts <- c(starts, face_starts(w, z, engine(fam, z)))
        if (is.null(up) && link.s == "log") {
          for (d in list(w[px + seq_len(k)], closest(-4.0), rep(0.0, k))) {
            starts <- c(starts, list(c(bb[b], d, r_of(exp(bb[px + 1L])))))
            if (link.r == "log") next
            # Laws with r < 0, between r = 0 and the bound min(p, q) + size * s + (size - 1) * r > 0
            top <- min(((pmin(p0, 1 - p0) + size * exp(as.vector(Z_s %*% d))) / (size - 1))[size >= 2L])
            if (is.finite(top)) for (f in c(0.5, 0.9, 0.99)) starts <- c(starts, list(c(bb[b], d, -f * top)))
          }
        }
        if (!is.null(up)) {
          near <- switch(link.s, identity = 1e-3, log = -4.0, 0.05)
          for (e in c(near, if (link.s != "log") -near)) {
            starts <- c(starts, list(c(bb[b], e * up, r_of(exp(bb[px + 1L])))))
          }
        }
      }
      walls <- (fam %in% c("QBD2", "QPD2") && link.s == "identity") || (fam == "QPD2" && link.r == "identity")
      best_fit(starts, nested, engine(fam, z), screen = if (walls) 0L else 6L)
    }
    solve_model(family, use_z)
    plain <- fit <- solved[[paste(family, use_z)]]
    if (family == "QPD2") {
      extra <- mean0
      # With covariates in s, the solution of the model with a constant s is also a start
      if (use_z && !is.null(const_s)) {
        v <- face_fit(solved[[paste(family, FALSE)]], FALSE)
        v <- as.vector(finish(v, engine(family, FALSE), X, one, link.r)$par)
        extra <- c(extra, list(c(v[seq_len(px)], v[px + 1L] * const_s, v[px + 2L])))
      }
      fit <- face_fit(fit, use_z, extra)
    }
    list(fit = fit, plain = plain, run = engine(family, use_z))
  }
  # Final form of a QPD-II fit: r >= 0 where the link of s allows it, and a verified maximum on a wall
  finish <- function(fit, run, X, Z, link.r) {
    k <- ncol(Z)
    if (link.r == "identity") {
      # Coefficients that shift s by a constant for every observation, where the link of s allows it
      shift <- if (link.s == "identity") constant_coef(Z) else if (link.s == "log" && k == 1L && all(Z == 1.0)) 1.0
      if (!is.null(shift)) {
        fit <- nonnegative_r(fit, run, ncol(X) + seq_len(k), ncol(X) + k + 1L, shift, link.s == "log",
                             size = apply(abs(Z), 2L, max))
      }
    }
    if (!fit$convergence %in% c(1L, 3L)) return(fit)
    face_solution(fit, run, function(par) {
      qpd2_walls(par, X[has_trials, , drop = FALSE], Z[has_trials, , drop = FALSE], size[has_trials],
                 off[has_trials], link, link.s, link.r, tau)
    })
  }

  # Fit of the model with the mean design X
  fit_mean <- function(X, link.r) {
    # Rows without trials carry no information and need not fit the constant
    const_x <- constant_coef(X[has_trials, , drop = FALSE])
    # Covariates move the mean coefficients of the QBD-II fit away from a maximum on a face, so the
    # solution of the model with a constant mean is also a start
    mean0 <- list()
    if (family == "QPD2" && (link.s == "identity" || link.r == "identity") && ncol(X) > 1L && !is.null(const_x) &&
        !is.null(const_s)) {
      mean0 <- tryCatch({
        sub <- fit_mean(one, link.r)
        pars <- unique(list(as.vector(sub$plain$par), as.vector(sub$fit$par)))
        lapply(pars, function(v) c(v[1L] * const_x, v[-1L]))
      }, error = function(e) {
        warning("The submodel with a constant mean could not be fitted (", conditionMessage(e),
                "): the log-likelihood of the fit may be below that of this submodel.", call. = FALSE)
        list()
      })
    }
    found <- search(X, link.r, mean0)
    if (family != "QPD2") return(found)
    if (link.s == "identity" && link.r == "log" && !is.null(const_s)) {
      # The identity link of r describes the same laws, and its solution with r > 0 is one more start
      v <- as.vector(fit_mean(X, "identity")$fit$par)
      ir <- length(v)
      if (v[ir] > 0.0) found$fit <- improve_fit(found$fit, replace(v, ir, log(v[ir])), found$run)
      # The solution with a constant mean can be better than its image in the identity link
      for (v in mean0[-1L]) found$fit <- improve_fit(found$fit, v, found$run)
    }
    found$fit <- finish(found$fit, found$run, X, Z_s, link.r)
    found
  }
  found <- fit_mean(X, link.r)
  if (control$nstart > 0L) {
    # Coefficients with steep dispersion predictors replaced by smoother ones
    tame <- function(par) {
      k <- px + if (family %in% c("QBD2", "QPD2")) ps else 0L
      if (link.s != "identity" && k > px) {
        d <- px + seq_len(ps)
        par[d] <- par[d] * min(1.0, 6.0 / max(abs(Z_s %*% par[d])))
      }
      if (length(par) > k && (link.r == "log" || family == "BetaBinomial")) par[k + 1L] <- max(-6.0, par[k + 1L])
      par
    }
    size1 <- max(mean(size), 1.0)
    unit <- c(0.5 * search_unit(X),
              if (family %in% c("QBD2", "QPD2")) (if (link.s == "identity") 0.2 / size1 else 2.0) * search_unit(Z_s),
              if (family %in% c("BetaBinomial", "QPD2")) if (family == "QPD2" && link.r == "identity") 0.3 else 2.0)
    more <- search_more(found$fit, found$run, tame(as.vector(found$plain$par)), unit, tame, control$nstart)
    if (more$ll > found$fit$ll) found$fit <- if (family == "QPD2") finish(more, found$run, X, Z_s, link.r) else more
  }
  fit <- found$fit

  # Predictors in the search coordinates, where the log-likelihood is evaluated
  par_hat <- as.vector(fit$par)
  has_s <- family %in% c("QBD2", "QPD2")
  at <- list(X = seq_len(px), Z.s = if (has_s) px + seq_len(ps))
  eta1 <- as.vector(X %*% par_hat[at$X] + off)
  prob <- mean_prob(eta1, link)
  p_hat <- prob$p
  s_vec <- if (has_s) {
    dispersion_s(as.vector(Z_s %*% par_hat[at$Z.s]), p_hat, prob$q, size, link.s, tau)
  } else {
    rep(0.0, m)
  }
  s_vec[!has_trials] <- 0.0
  r_par_hat <- if (family %in% c("BetaBinomial", "QPD2")) c("(r)" = par_hat[length(par_hat)]) else numeric(0)
  r_vec <- rep(if (!length(r_par_hat)) 0.0 else if (family == "QPD2" && link.r == "identity") r_par_hat[[1L]] else
    exp(r_par_hat[[1L]]), m)

  # The solution in the coefficients of the designs as given
  basis <- joint_basis(bases, at, length(par_hat))
  searched <- NULL
  if (!is.null(basis)) {
    searched <- search_record(fit, bases, basis)
    fit <- given_fit(fit, basis)
  }
  X <- given$X
  Z_s <- given$Z.s
  par_hat <- as.vector(fit$par)
  beta_hat <- stats::setNames(par_hat[at$X], colnames(X))
  delta_hat <- if (has_s) stats::setNames(par_hat[at$Z.s], colnames(Z_s)) else numeric(0)

  par_names <- c(colnames(X),
                 if (length(delta_hat)) paste0("s:", names(delta_hat)),
                 if (length(r_par_hat)) "r:(Intercept)")
  names(par_hat) <- par_names
  hess <- fit$hess
  rownames(hess) <- colnames(hess) <- par_names

  fisher <- fit$fisher
  has_fisher <- nrow(fisher) == length(par_hat)
  if (has_fisher) rownames(fisher) <- colnames(fisher) <- par_names
  wald <- wald_info(fit)
  wald$search <- searched
  warn_not_converged(fit)

  ll <- as.double(fit$ll)
  k <- length(par_hat)

  out <- structure(list(
    call = cl,
    family = family,
    model.type = "bounded",
    link = link,
    link.s = link.s,
    link.r = link.r,
    tau = tau,
    coefficients = list(mean = beta_hat, dispersion = delta_hat, r = r_par_hat),
    par = par_hat,
    vcov = NULL,
    hessian = hess,
    fisher = fisher,
    cond.hess = fit$cond.hess,
    fitted.prob = p_hat,
    fitted.values = size * p_hat,
    s = s_vec,
    r = r_vec,
    linear.predictors = eta1,
    logLik = ll,
    df = k,
    nobs = sum(has_trials),
    AIC = -2 * ll + 2 * k,
    BIC = -2 * ll + log(sum(has_trials)) * k,
    iterations = fit$iterations,
    convergence = fit$convergence,
    message = convergence_message(fit$convergence, fit$at.bound),
    wald = wald,
    y = y,
    size = size,
    X = X,
    Z.s = Z_s,
    offset = off,
    terms = terms(mf),
    design = list(mean = design_info(X, terms(mf), mf)$info, dispersion = des_s$info),
    formula = formula,
    formula.s = formula.s,
    model = mf,
    na.action = attr(mf, "na.action"),
    control = control
  ), class = c("qpdreg", "lagrangereg"))
  out$vcov <- covariance(out, control$vcov.type)
  out
}

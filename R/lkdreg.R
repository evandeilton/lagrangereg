#' Lagrangian Katz (LKD) Regression with Optional Zero Inflation
#'
#' Fits regression models for counts \eqn{Y_i \in \{0, 1, 2, \ldots\}}{Y_i in {0, 1, 2, ...}}
#' by maximum likelihood: Lagrangian Katz (`"LKD"`), generalized Poisson
#' (`"GPD"`), negative binomial of type 1 (`"NB1"`) and Poisson (`"Poisson"`),
#' with a submodel for the mean, a submodel for the dispersion, an optional
#' zero-inflation submodel and, for dispersion below the domain on all
#' non-negative integers, a truncated and normalized mass function.
#'
#' @details
#' ## Distribution
#' The Lagrangian Katz distribution (Consul and Famoye, 2006, Chapter 12) is
#' used with mean parameter \eqn{\mu > 0}{mu > 0}, dispersion
#' \eqn{\phi > 0}{phi > 0} and shape \eqn{\beta}{beta}, as in
#' [lagrangedist::dlkd()]. With
#' \deqn{w = \sqrt{(1 - \beta)/\phi}, \quad a = \mu w, \quad
#'   b = 1 - \beta - w,}{w = sqrt((1 - beta)/phi), a = mu w, b = 1 - beta - w,}
#' the mass function is
#' \deqn{P(y) = \frac{a^{I(y \ge 1)}}{y!}
#'   \prod_{j=1}^{y-1} (a + b y + \beta j)
#'   \exp\{(a + b y)\,\psi(\beta)\},}{P(y) = a^I(y >= 1) / y! * prod_{j=1}^{y-1} (a + b y + beta j) * exp((a + b y) psi(beta)),}
#' for \eqn{y = 0, 1, 2, \ldots}{y = 0, 1, 2, ...}, with
#' \eqn{\psi(\beta) = \log(1 - \beta)/\beta}{psi(beta) = log(1 - beta)/beta},
#' \eqn{\psi(0) = -1}{psi(0) = -1}, and empty products equal to 1. The
#' regression uses \eqn{0 \le \beta < 1}{0 <= beta < 1}: at fixed
#' \eqn{(\mu, \phi)}{(mu, phi)} the mass function is unchanged when
#' \eqn{\beta}{beta} is replaced by
#' \eqn{-\beta/(1 - \beta)}{-beta/(1 - beta)} (Consul and Famoye, 2006,
#' p. 241), so negative values add no distributions.
#'
#' ## Mean, variance and the domain
#' When
#' \deqn{\phi \ge \phi_{\min}(\beta) = \max\{1 - \beta,\; 1/(1 - \beta)\},}{phi >= phi_min(beta) = max(1 - beta, 1/(1 - beta)),}
#' the formula is a mass function on all non-negative integers with
#' \eqn{E(Y) = \mu}{E(Y) = mu} and
#' \eqn{\mathrm{Var}(Y) = \phi\mu}{Var(Y) = phi mu}. Below this bound, which
#' includes every underdispersed case \eqn{\phi < 1}{phi < 1}, the factors of
#' the product are positive only up to
#' \deqn{x_{\max} = \max\{1,\; \lceil (a + \beta)/(-b) \rceil - 1\},}{xmax = max(1, ceiling((a + beta)/(-b)) - 1),}
#' and the model is the mass function restricted to
#' \eqn{\{0, \ldots, t\}}{0, ..., t} and divided by its sum over that set,
#' \eqn{t = \min(x_{\max},}{t = min(xmax,} `t.cap`\eqn{)}{)}. For this
#' truncated distribution **\eqn{\mu}{mu} is not the mean and
#' \eqn{\phi\mu}{phi mu} is not the variance**; the difference is small when
#' \eqn{x_{\max}}{xmax} is far in the upper tail and can be large for small
#' \eqn{\mu}{mu} or \eqn{\phi}{phi}. The component `mu` is the parameter
#' \eqn{\mu_i}{mu_i}; `fitted.values` and the predictions of the response are
#' means of the fitted distribution, summed over the support where it is
#' truncated.
#'
#' ## Families and submodels
#' The linear predictors are, with covariate vectors \eqn{x_i}{x_i},
#' \eqn{z_i}{z_i}, \eqn{v_i}{v_i} from `formula`, `formula.phi` and
#' `formula.zi`, and offset \eqn{o_i}{o_i},
#' \deqn{\log \mu_i = x_i^\top \gamma + o_i.}{log mu_i = x_i' gamma + o_i.}
#'
#' | `family` | dispersion submodel | shape | distribution |
#' |---|---|---|---|
#' | `"Poisson"` | none, \eqn{\phi = 1}{phi = 1} | \eqn{\beta = 0}{beta = 0} | Poisson |
#' | `"NB1"` | \eqn{\log(\phi_i - 1) = z_i^\top\delta}{log(phi_i - 1) = z_i' delta} | \eqn{\beta_i = 1 - 1/\phi_i}{beta_i = 1 - 1/phi_i} (\eqn{b = 0}{b = 0}) | negative binomial, type 1 |
#' | `"GPD"` | \eqn{\log\phi_i = z_i^\top\delta}{log phi_i = z_i' delta} | \eqn{\beta = 0}{beta = 0} | generalized Poisson |
#' | `"LKD"` | \eqn{\log\phi_i = z_i^\top\delta}{log phi_i = z_i' delta} | \eqn{\mathrm{logit}\,\beta = \eta_\beta}{logit beta = eta.beta}, constant | Lagrangian Katz |
#'
#' The NB1 mass function is `dnbinom(y, size = mu/(phi - 1), prob = 1/phi)`.
#' The generalized Poisson has
#' \eqn{\theta = \mu/\sqrt{\phi}}{theta = mu/sqrt(phi)} and
#' \eqn{\lambda = 1 - 1/\sqrt{\phi}}{lambda = 1 - 1/sqrt(phi)} in the
#' notation of Consul and Famoye (2006, Chapter 9). The nesting is: Poisson
#' within every family; GPD within LKD as
#' \eqn{\eta_\beta \to -\infty}{eta.beta -> -Inf}; and NB1 with constant
#' dispersion within LKD as the case
#' \eqn{\phi = 1/(1 - \beta)}{phi = 1/(1 - beta)}. An NB1 model with
#' covariates in `formula.phi` is not nested in an LKD model, whose shape is
#' constant.
#'
#' A submodel needs no constant. Without one, as in `formula.phi = ~ 0 + z`, its predictor
#' is 0 where all its covariates are 0, which fixes \eqn{\phi = 1}{phi = 1} there for
#' `"GPD"` and `"LKD"`, \eqn{\phi = 2}{phi = 2} for `"NB1"` and
#' \eqn{\pi = 1/2}{pi = 1/2} for the inflation part. A single constant column
#' \eqn{c}{c} gives the model of `~ 1` with the coefficient divided by \eqn{c}{c}. With
#' `regime = "full"` and no combination of the dispersion columns that is positive in
#' every row, the only admissible shape is \eqn{\beta = 0}{beta = 0} and the LKD fit is
#' that of the GPD.
#'
#' With `formula.zi` the response follows the mixture (Lambert, 1992)
#' \deqn{P(Y_i = y) = \pi_i I(y = 0) + (1 - \pi_i) P_i(y), \quad
#'   \mathrm{logit}(\pi_i) = v_i^\top \alpha,}{P(Y_i = y) = pi_i I(y = 0) + (1 - pi_i) P_i(y),  logit(pi_i) = v_i' alpha,}
#' where \eqn{P_i}{P_i} is the (possibly truncated) count distribution.
#'
#' ## Regime
#' \describe{
#'   \item{`"auto"`}{An observation is evaluated with the truncated mass
#'     function when \eqn{\phi_i < \phi_{\min}(\beta_i)}{phi_i < phi_min(beta_i)}
#'     or `t.cap` is given, and on all non-negative integers otherwise.}
#'   \item{`"full"`}{The non-truncated model: the parameters of `"GPD"` and
#'     `"LKD"` are restricted to
#'     \eqn{\phi_i (1 - \beta) \ge 1}{phi_i (1 - beta) >= 1}, which excludes
#'     underdispersion, and `t.cap` is not used.}
#'   \item{`"truncated"`}{Every observation of `"GPD"` and `"LKD"` is evaluated
#'     with the truncated form, which coincides with the non-truncated one when
#'     \eqn{\phi_i \ge \phi_{\min}}{phi_i >= phi_min} and `t.cap` is `NULL`.
#'     The likelihood and the fitted distributions are therefore those of
#'     `"auto"`.}
#' }
#' For `"Poisson"` and `"NB1"` the support is truncated only when `t.cap` is
#' given and `regime` is not `"full"`. Unless `regime = "full"`, counts larger
#' than `t.cap` have probability zero, so that such data give an error.
#'
#' ## Estimation
#' The log-likelihood is maximized by a trust-region Newton method with
#' analytic score and Hessian. Zero-inflated models start with a few EM
#' iterations and continue with Newton steps on the observed-data
#' log-likelihood. Starting values come from a Poisson GLM, moment values of
#' the dispersion and the fits of submodels.
#'
#' Every model is also started from the fits of its submodels, and the best point
#' found is returned. Up to 1e-8, its log-likelihood is therefore not below that of
#' these submodels fitted with the same data and settings:
#' \itemize{
#'   \item the same family with constant dispersion, with constant inflation, or
#'     without inflation (when the constant is in the span of the covariates);
#'   \item the full regime, for `regime = "auto"` or `"truncated"` without `t.cap`;
#'   \item GPD within LKD, NB1 within LKD with constant dispersion, and Poisson
#'     within GPD and LKD;
#'   \item Poisson as a limit of NB1, when some combination of the columns of the
#'     dispersion design is positive in every row, as with a constant in their span.
#' }
#' The Poisson is not a member of the NB1 family, which has
#' \eqn{\phi_i > 1}{phi_i > 1}. It is a limit of it if and only if such a combination
#' exists, so that the predictor can go to \eqn{-\infty}{-Inf} in every row. The
#' search for it is numerical: a combination counts as positive when its value in every
#' row is above the rounding error of the sum, 1e-13 of the total size of its terms.
#' When no NB1 law found has a larger log-likelihood than this limit, the convergence
#' code is 7, or 1 or 3 when it is that of the Poisson fit, and
#' \eqn{\phi_i}{phi_i} is 1 in every row up to rounding: `logLik`, the fitted means
#' and the standard errors of the other submodels are those of the Poisson fit, and the
#' dispersion coefficients have no finite estimate and no standard error. Those returned
#' only give the direction in which the predictor goes to \eqn{-\infty}{-Inf}. When no
#' such combination exists, the log-likelihood of the NB1 fit can be below that of the
#' Poisson fit.
#'
#' In the truncated regime, support changes separate many local maxima in small
#' samples. For total counts up to 1000, the search continues from the best point
#' with starts one standard error away along the least determined direction and, for
#' LKD, further toward \eqn{\beta = 1}{beta = 1}. For larger totals it continues
#' only from a maximum at a support change, for at most twice the iterations already
#' used. This does not imply that the global maximum is found.
#'
#' For counts up to 2 the log-likelihood of the truncated LKD can increase all the
#' way to \eqn{\beta \to 1}{beta -> 1}. With \eqn{\varepsilon = \sqrt{1 - \beta}}{e = sqrt(1 - beta)},
#' \eqn{\mu = 2 u \varepsilon}{mu = 2 u e} and
#' \eqn{\phi = 4 \varepsilon^2 (1 + 2 k \varepsilon)}{phi = 4 e^2 (1 + 2 k e)}, the
#' law tends to the one on \eqn{\{0, 1, 2\}}{{0, 1, 2}} with
#' \eqn{P(1) / P(0) = u} and \eqn{P(2) / P(1) = \max(u + k, 0) / 2}{P(2) / P(1) = max(u + k, 0) / 2}.
#' The maximum of this limit law is computed too. When it is above every maximum
#' found at a finite `eta.beta`, the fit has convergence code 7 with
#' `at.bound = TRUE`: `logLik` approaches a supremum that is not attained, and
#' `eta.beta`, the dispersion coefficients and the mean intercept have no finite
#' estimate and no standard error. The probabilities and fitted means are those of
#' the limit law. `logLik` is the log-likelihood at `eta.beta = 30`, slightly
#' below the supremum, and the coefficients reproduce it only at full precision:
#' rounded values of coefficients at a bound do not define the same law.
#'
#' With `t.cap` \eqn{= c}{= c} the truncated LKD also has a limit as
#' \eqn{\beta \to 1}{beta -> 1} with
#' \eqn{\lambda_i = \mu_i \{(1 - \beta) / \phi_i\}^{1/2}}{lambda_i = mu_i sqrt((1 - beta) / phi_i)}
#' fixed: \eqn{P(y)} proportional to
#' \eqn{\Gamma(\lambda_i + y) / \{\Gamma(\lambda_i) y!\}}{gamma(lambda_i + y) / (gamma(lambda_i) y!)},
#' \eqn{y = 0, \dots, c}{y = 0, ..., c}. When `formula.phi` has no constant, the maximum
#' of this law is one of the starting points. It is a supremum that is not attained: a fit
#' that ends there has `eta.beta` near its bound 30 and a `logLik` slightly below it.
#'
#' In a zero-inflated truncated fit a covariate can separate zeros from the positive
#' counts: all observations beyond the most extreme positive count are zeros. The
#' log-likelihood can then increase as the slope of this covariate diverges, and its
#' supremum is not attained. A fit that reaches this limit is reported at the lower bound
#' \eqn{\log \mu = -300}{log mu = -300} of the mean predictor, and some fits also reach
#' the upper bound 30. The convergence code is usually 7; an unfinished search has code
#' 1 or 3, with a warning. Its `logLik` depends on that bound and is not above the
#' supremum; `at.bound` is `TRUE` where it still rises across the bound. The count
#' distribution puts nearly all its probability on a single count at most observations,
#' and the coefficients and `mu` have no interpretation as in a regular fit. The mean
#' coefficients have no Wald standard error; at a support change no parameter has one.
#'
#' In each submodel whose design contains the constant, the search centers the covariates
#' whose mean is more than 10 standard deviations from zero, such as a date or a time
#' stamp, which are then fitted as accurately as centered ones. In a zero-inflated GPD or
#' LKD fit with `regime = "auto"` or `"truncated"` and without `t.cap`, it centers every
#' covariate of `formula`. The coefficients, the Hessian and the covariance matrix are
#' returned for the covariates as given. A column that is
#' then almost a combination of the others, such as the interaction of a factor with a
#' date, is replaced in the search by its residual on them. Where the log-likelihood has
#' several local maxima, or the search does not finish, the solution found can still
#' change with the rounding of the covariates.
#'
#' The predictors are restricted to \eqn{[-300, 30]}{[-300, 30]} for
#' \eqn{\log \mu}{log mu} and for the NB1 dispersion, \eqn{[-30, 30]}{[-30, 30]}
#' for \eqn{\log \phi}{log phi} and `eta.beta`, and \eqn{[-10^5, 10^5]}{[-1e5, 1e5]}
#' for the inflation part. An NB1 predictor below about -37 gives
#' \eqn{\phi = 1}{phi = 1} in double precision. When the dispersion design has no
#' constant, the largest log-likelihood can need such values in some rows and predictors
#' below -300 in others: the search then goes on below -300 if the fit is at this bound
#' or not above the Poisson limit, or if a submodel has its maximum there.
#'
#' With `regime = "auto"` an observation has the truncated distribution exactly
#' when \eqn{\phi < \phi_{\min}(\beta)}{phi < phi_min(beta)}, and a count
#' \eqn{m \ge 2}{m >= 2} is in its support when
#' \eqn{m \le \mu}{m <= mu} or
#' \eqn{\phi > (1 - \beta)[(m - \mu)/\{\beta + (1 - \beta) m\}]^2}{phi > (1 - beta) [(m - mu)/(beta + (1 - beta) m)]^2}.
#' Both comparisons are exact for the values of the parameters in double
#' precision. The log-likelihood is continuous where a count enters the support,
#' with a kink for \eqn{\beta > 0}{beta > 0} and, at \eqn{\beta = 0}{beta = 0},
#' for \eqn{m = 2}{m = 2}.
#'
#' ## Limitations
#' The search does not guarantee the global maximum. A higher local maximum can be missed
#' mostly in small samples with zero inflation and covariates in `formula.zi`, where many
#' solutions separate a group of zeros from the positive counts, in the truncated regime,
#' with `t.cap`, and in LKD and NB1 models whose mean or dispersion submodel has no constant.
#' In such data the solution can also change with the order of the rows or with a shift of a
#' covariate.
#' The argument `nstart` of [lagrangereg.control()] adds starting values: a fit with, for
#' example, `nstart = 50` that has the same log-likelihood is a useful check.
#'
#' In the truncated regime the log-likelihood has kinks where counts enter the support, as
#' described above. The standard errors come from the smooth piece that holds the maximum.
#' When many observations are truncated, the log-likelihood of an LKD fit can fall much
#' faster over a distance of one standard error than this curvature says, mostly for
#' `eta.beta`, and the Wald interval can then be much too wide on that side. The profile
#' likelihood intervals of [`confint(fit, type = "profile")`][confint.lagrangereg()] follow
#' the log-likelihood across the kinks and are preferable for such fits.
#'
#' The time of an LKD fit grows with the size of the counts, and is longer when the
#' dispersion submodel has no constant. With counts of about 1e6 or more the log-likelihood
#' can have very many closely spaced kinks. Most of these fits take seconds, but some take
#' minutes or end without convergence (code 3). A fit ends with code 5 where the smooth
#' piece at the maximum has no maximum of its own, and its standard errors are `NA`.
#'
#' ## Data
#' The response must hold non-negative integers, up to a relative rounding error
#' of 1e-7; other values are an error, where [stats::glm()] gives a warning for
#' non-integer counts.
#'
#' All submodels share one model frame, so that `subset` and `na.action` select
#' the same rows for all of them: a missing value in any variable of any formula
#' removes the row. With `na.action = na.exclude`, [fitted()], [residuals()] and
#' [predict()] return `NA` for the removed rows. Unused factor levels are dropped.
#' As in [stats::glm()], data-dependent bases such as [stats::poly()] and
#' `splines::ns()` are computed before `subset` is applied.
#'
#' Each design matrix must be finite and of full column rank in the rows used. A
#' column that is a linear combination of others gives an error with its name,
#' where [stats::glm()] reports an `NA` coefficient.
#'
#' @param formula Two-sided formula of the log-mean submodel. It may contain
#'   [stats::offset()] terms.
#' @param formula.phi One-sided formula of the dispersion submodel (default
#'   `~ 1`), without [stats::offset()] terms. It does not apply to `"Poisson"`,
#'   which ignores it with a warning.
#' @param formula.zi Optional one-sided formula of the logit zero-inflation
#'   submodel, without [stats::offset()] terms (default `NULL`, no zero
#'   inflation).
#' @param data Optional data frame, list or environment with the variables of
#'   all formulas. Variables that are not in `data` are taken from the
#'   environment of their formula.
#' @param subset Optional subset specification.
#' @param na.action Function applied to the model frame of all formulas when the
#'   data contain `NA`s. The default is the `na.action` setting of [options()],
#'   as in [stats::glm()].
#' @param offset Optional numeric offset of the log-mean linear predictor.
#' @param family One of `"LKD"` (default), `"GPD"`, `"NB1"` or `"Poisson"`.
#' @param regime Support regime: `"auto"` (default), `"full"` or
#'   `"truncated"`; see Details.
#' @param t.cap Optional positive integer, an upper limit of the support; `NULL`
#'   (default) for none.
#' @param control Control list created by [lagrangereg.control()], or a list of
#'   its arguments.
#' @param ... Arguments of [lagrangereg.control()], which override those in
#'   `control`. Other arguments are an error.
#'
#' @return
#' An object of class `c("lkdreg", "lagrangereg")`, a list with components
#' \item{call}{the matched call.}
#' \item{family, regime}{character, as given.}
#' \item{model.type}{`"count"`.}
#' \item{t.cap}{the truncation cap, or `NULL`.}
#' \item{zero.inflated}{logical.}
#' \item{coefficients}{list of named numeric vectors `mean`
#'   (\eqn{\gamma}{gamma}), `dispersion` (\eqn{\delta}{delta}), `shape`
#'   (`eta.beta`, for `"LKD"`) and `zero` (\eqn{\alpha}{alpha}); absent parts
#'   have length zero.}
#' \item{par}{all estimates in one vector, with names prefixed `phi:`,
#'   `shape:` and `zi:`.}
#' \item{vcov}{covariance matrix of the type `vcov.type` of
#'   [lagrangereg.control()], with `NA` where the Wald standard error is undefined.}
#' \item{hessian}{observed Hessian of the log-likelihood at `par`.}
#' \item{cond.hess}{2-norm condition number of the negative Hessian.}
#' \item{fitted.values}{fitted means of the response:
#'   \eqn{(1 - \pi_i)\mu_i}{(1 - pi_i) mu_i}, with the mean of the truncated
#'   distribution in place of \eqn{\mu_i}{mu_i} for truncated observations.}
#' \item{mu, phi, pi}{numeric vectors of fitted
#'   \eqn{\mu_i}{mu_i}, \eqn{\phi_i}{phi_i} and \eqn{\pi_i}{pi_i}.}
#' \item{truncated}{logical vector, `TRUE` for observations whose fitted
#'   distribution has a finite support.}
#' \item{beta}{fitted shape: a scalar for `"LKD"` (0 when the solution of the full
#'   regime is that of the GPD on the wall), a vector for `"NB1"`, 0
#'   otherwise.}
#' \item{linear.predictors}{\eqn{\log \mu_i}{log mu_i}, including the offset.}
#' \item{logLik, AIC, BIC}{maximized log-likelihood and information criteria.}
#' \item{df, nobs}{number of parameters and of observations used.}
#' \item{iterations}{integer, iterations of the run that gave the solution.}
#' \item{convergence, message}{code (0 to 7) and its description; see
#'   [lagrangereg.control()].}
#' \item{at.bound}{logical, `TRUE` when a linear predictor is held at its numerical
#'   bound (code 7): the fit is that of the limiting law, such as the GPD when
#'   `eta.beta` is at its lower bound.}
#' \item{wald}{list used for the covariance matrix: `code`, logical vectors
#'   `affected` (parameters with undefined standard error) and `dropped`
#'   (parameters held fixed in the inversion), `wall.curvature` (matrix, or
#'   `NULL`) and `free` (basis of the directions tangent to the active predictor
#'   bounds, for the zero-inflated truncated fits in centered covariates, or `NULL`) and
#'   `search` (the solution and its information in centered covariates, or `NULL`).}
#' \item{y, X, Z.phi, V.zi, offset}{response, design matrices and offset.}
#' \item{terms, formula, formula.phi, formula.zi, model}{terms of the mean
#'   submodel, formulas, and model frame with the variables of all submodels.}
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
#' Lambert, D. (1992). Zero-inflated Poisson regression, with an application to
#' defects in manufacturing. *Technometrics*, 34(1), 1-14.
#' \doi{10.2307/1269547}
#'
#' Deb, P. and Trivedi, P. K. (1997). Demand for medical care by the elderly: a
#' finite mixture approach. *Journal of Applied Econometrics*, 12(3), 313-336.
#' \doi{10.1002/(SICI)1099-1255(199705)12:3<313::AID-JAE440>3.0.CO;2-G}
#'
#' Cameron, A. C. and Trivedi, P. K. (1986). Econometric models based on count
#' data: comparisons and applications of some estimators and tests. *Journal of
#' Applied Econometrics*, 1(1), 29-53. \doi{10.1002/jae.3950010104}
#'
#' @seealso [qpdreg()] for bounded counts; [lagrangereg-methods];
#'   [lrtest()]; [dlkd()][lagrangedist::dlkd] and
#'   [dzilkd()][lagrangedist::dzilkd] of the package \pkg{lagrangedist}.
#'
#' @examples
#' # Simulated overdispersed counts with a dispersion covariate
#' set.seed(1)
#' d <- data.frame(x = rnorm(500), z = rbinom(500, 1, 0.5))
#' d$y <- lagrangedist::rlkd(500, mu = exp(1 + 0.4 * d$x),
#'                           phi = exp(1.2 + 0.6 * d$z), beta = 0.6)
#' gpd <- lkdreg(y ~ x, ~ z, data = d, family = "GPD")
#' lkd <- lkdreg(y ~ x, ~ z, data = d)
#' summary(lkd)
#' c(GPD = gpd$convergence, LKD = lkd$convergence)
#' lrtest(gpd, lkd)
#' new <- data.frame(x = c(-1, 0, 1), z = 0)
#' predict(lkd, newdata = new, type = "mean")
#' head(residuals(lkd, type = "quantile", seed = 1))
#'
#' # Underdispersed counts: truncated model, mu is not the mean
#' y <- rbinom(200, 1, 0.4)
#' fit <- lkdreg(y ~ 1, family = "GPD", regime = "truncated")
#' c(mu = fit$mu[1], phi = fit$phi[1], logLik = fit$logLik,
#'   code = fit$convergence)
#' c(model.mean = fitted(fit)[1], sample.mean = mean(y))
#'
#' \donttest{
#' # Physician office visits of persons aged 66 and over in the US National
#' # Medical Expenditure Survey of 1987-1988 (Deb and Trivedi, 1997)
#' if (requireNamespace("AER", quietly = TRUE)) {
#'   data("NMES1988", package = "AER")
#'   f <- visits ~ health + chronic + insurance
#'   gp <- lkdreg(f, data = NMES1988, family = "GPD")
#'   zigp <- lkdreg(f, formula.zi = ~ chronic + insurance, data = NMES1988,
#'                  family = "GPD")
#'   zilkd <- lkdreg(f, formula.zi = ~ chronic + insurance, data = NMES1988)
#'   print(summary(zigp))
#'   print(c(GPD = gp$logLik, ZIGPD = zigp$logLik, ZILKD = zilkd$logLik))
#'   # Code 7 for ZILKD means that eta.beta runs to -Inf (beta = 0): the fit is
#'   # the limit given by ZIGPD, and eta.beta has no standard error
#'   print(c(GPD = gp$convergence, ZIGPD = zigp$convergence,
#'           ZILKD = zilkd$convergence))
#'   print(zilkd$message)
#'   print(lrtest(gp, zigp))
#'   new <- data.frame(health = factor("poor", levels(NMES1988$health)),
#'                     chronic = 0:3,
#'                     insurance = factor("yes", levels(NMES1988$insurance)))
#'   print(predict(zigp, newdata = new, type = "zero"))
#'   print(predict(zigp, newdata = new, type = "response"))
#' }
#'
#' # Doctor visits in two weeks, Australian Health Survey 1977-1978
#' # (Cameron and Trivedi, 1986)
#' if (requireNamespace("AER", quietly = TRUE)) {
#'   data("DoctorVisits", package = "AER")
#'   f <- visits ~ gender + age + illness + reduced
#'   pois <- lkdreg(f, data = DoctorVisits, family = "Poisson")
#'   gp <- lkdreg(f, data = DoctorVisits, family = "GPD")
#'   nb <- lkdreg(f, data = DoctorVisits, family = "NB1")
#'   zi <- lkdreg(f, formula.zi = ~ illness, data = DoctorVisits,
#'                family = "GPD")
#'   print(sapply(list(Poisson = pois, GPD = gp, NB1 = nb, ZIGPD = zi),
#'                function(m) c(logLik = m$logLik, AIC = m$AIC,
#'                              code = m$convergence)))
#'   print(lrtest(pois, gp))
#'   r <- residuals(zi, type = "quantile", seed = 1)
#'   print(summary(r))
#' }
#' }
#'
#' @export
lkdreg <- function(formula,
                   formula.phi = ~ 1,
                   formula.zi = NULL,
                   data,
                   subset,
                   na.action,
                   offset,
                   family = c("LKD", "GPD", "NB1", "Poisson"),
                   regime = c("auto", "full", "truncated"),
                   t.cap = NULL,
                   control = lagrangereg.control(),
                   ...) {
  cl <- match.call()
  caller <- parent.frame()
  family <- match.arg(family)
  regime <- match.arg(regime)
  control <- merge_control(control, list(...))
  if (control$vcov.type == "expected") {
    stop("vcov.type = \"expected\" is available for qpdreg() only.", call. = FALSE)
  }

  t.cap <- check_cap(t.cap)
  formula <- stats::as.formula(formula, caller)
  # The default is a formula of this function, whose environment need not be stored in the fit
  if (missing(formula.phi)) environment(formula.phi) <- environment(formula)
  formula.phi <- stats::as.formula(formula.phi, caller)
  has_zi <- !is.null(formula.zi)
  if (has_zi) formula.zi <- stats::as.formula(formula.zi, caller)
  use_phi <- family != "Poisson" || is_one(formula.phi)
  if (!use_phi) {
    warning("`formula.phi` does not apply to family = \"Poisson\" and is ignored.", call. = FALSE)
  }

  submodels <- list(formula.phi = if (use_phi) formula.phi else ~ 1)
  if (has_zi) submodels$formula.zi <- formula.zi
  joint <- joint_frame(cl, caller, formula, submodels, if (missing(data)) NULL else data)
  mf <- joint$frame
  # The stored formula has the variables in place of `.`, as formula() of a glm, for update()
  if ("." %in% all.vars(formula)) formula <- stats::formula(terms(mf))

  y <- count_response(mf)
  X <- model.matrix(terms(mf), mf)
  n <- length(y)
  px <- ncol(X)
  off <- frame_offset(mf)

  des_phi <- joint$designs$formula.phi
  Z_phi <- des_phi$matrix
  pphi <- ncol(Z_phi)

  des_zi <- joint$designs$formula.zi
  V_zi <- if (has_zi) des_zi$matrix else matrix(0.0, nrow = n, ncol = 0L)
  pv <- ncol(V_zi)

  check_design(X, "formula")
  check_design(Z_phi, "formula.phi")
  if (has_zi) check_design(V_zi, "formula.zi")

  cap <- if (is.null(t.cap)) -1L else t.cap
  if (cap >= 0L && regime != "full" && any(y > cap)) {
    stop("The response has counts above `t.cap`, which have probability zero.", call. = FALSE)
  }

  # The search centers far covariates: their origin does not affect its conditioning. The solution is written in the
  # coefficients of the designs as given.
  given <- list(X = X, Z.phi = Z_phi, V.zi = V_zi)
  bases <- list(X = search_basis(X), Z.phi = if (family != "Poisson") search_basis(Z_phi),
                V.zi = if (has_zi) search_basis(V_zi))
  moved <- !all(vapply(bases, is.null, NA))
  # Models whose engine centers the mean design
  splits <- has_zi && family %in% c("GPD", "LKD") && regime != "full" && is.null(t.cap)
  if (splits && moved) bases["X"] <- list(search_basis(X, far = 0.0))
  X <- search_design(X, bases$X)
  Z_phi <- search_design(Z_phi, bases$Z.phi)
  V_zi <- search_design(V_zi, bases$V.zi)
  const_x <- constant_coef(X)

  # In a zero-inflated truncated fit a combination of the covariates can separate zeros from the positive counts,
  # and the predictors then change by hundreds between observations. The engine centers the design D itself, and keeps
  # the solution on its side of the support changes at the rounded predictors of D as well.
  D <- given$X
  origin <- NULL
  separated <- list()
  if (splits && !is.null(const_x)) {
    origin <- centering(D, if (moved) constant_near(D) else const_x)
    if (!is.null(origin)) {
      if (!moved) X <- sweep(X, 2L, origin$center)
      # Very far from the origin this rounding would move the solution: D is then the design of the search
      if (moved && (any(abs(origin$center) > 1e6 * apply(X, 2L, sd)) ||
                    any(bases$X$A != diag(px) - tcrossprod(origin$unit, origin$center)))) {
        D <- X
        origin <- list(center = numeric(px), unit = const_x)
      }
      const_x <- origin$unit
    }
    separated <- separation_starts(y, X, off, const_x)
  }
  in_given <- !is.null(origin) && any(origin$center != 0.0)

  # Poisson regression and the Pearson dispersion supply the starting values. Without a constant the iterations of
  # glm.fit() can diverge for large counts, and the engine of this package gives the coefficients instead
  gamma0 <- tryCatch(
    unname(coef(suppressWarnings(glm.fit(X, y, offset = off, family = poisson())))),
    error = function(e) {
      lkd_fit_cpp(numeric(px), y, X, matrix(1.0, n, 1L), off, 0L, 0L, -1L, 500L, 1e-10, 1e-8, FALSE)$par
    }
  )
  gamma0[is.na(gamma0)] <- 0.0
  mu0 <- pmax(exp(as.vector(X %*% gamma0 + off)), 1e-4)
  phi_p <- max(1e-3, sum((y - mu0)^2 / mu0) / max(1, n - px))

  # A model is given by its family, the use of the covariates of phi (z), the inflation part
  # (v: 0 none, 1 constant, 2 with covariates) and the regime. Each model starts from the
  # solutions of its submodels, so its log-likelihood is never below theirs.
  const_z <- constant_coef(Z_phi)
  # Without a constant, coefficients that make the dispersion predictor positive in every row, if any
  above_z <- if (is.null(const_z)) positive_direction(Z_phi)
  const_v <- if (has_zi) constant_coef(V_zi) else NULL
  one <- matrix(1.0, n, 1L)
  pi0 <- max(0.02, min(0.90, mean(y == 0L) - mean(exp(-mu0))))
  # Starts of a non-constant inflation predictor: the logistic regression of I(y = 0) and, for few
  # covariates, a steep slope of either sign in each one
  zi_starts <- if (has_zi) {
    a <- unname(coef(suppressWarnings(glm.fit(V_zi, as.numeric(y == 0L), family = binomial()))))
    out <- list(pmax(pmin(ifelse(is.na(a), 0.0, a), 10.0), -10.0))
    sdv <- apply(V_zi, 2L, sd)
    vary <- which(sdv > 1e-8)
    if (!is.null(const_v) && length(vary) <= 3L) {
      for (k in vary) for (slope in c(-3.0, 3.0) / sdv[k]) {
        a <- (qlogis(pi0) - slope * mean(V_zi[, k])) * const_v
        a[k] <- a[k] + slope
        out <- c(out, list(a))
      }
      # Counts are all zero beyond the most extreme positive count: a step in the inflation probability there is a
      # separation. Where zeros share the value of that count, a step at the value leaves their probability free
      for (k in vary) for (sgn in c(-1.0, 1.0)) {
        v <- sgn * V_zi[, k]
        cut <- max(v[y > 0L], -Inf)
        if (!is.finite(cut)) next
        tie <- value_tie(v)
        step <- function(at, gap) {
          slope <- 40.0 / max(gap, 1e-3 * sdv[k])
          a <- -slope * at * const_v
          a[k] <- a[k] + sgn * slope
          a <- a * min(1.0, 5e4 / max(abs(V_zi %*% a)))
          list(structure(a, separation = TRUE))
        }
        beyond <- v[v > cut + tie]
        if (length(beyond)) out <- c(out, step((cut + min(beyond)) / 2, min(beyond) - cut))
        if (any(y == 0L & abs(v - cut) <= tie)) {
          # The nearest other value is at -20 or 20: farther out the score vanishes and a limit looks like a maximum
          out <- c(out, step(cut, 2.0 * min(abs(v - cut)[abs(v - cut) > tie])))
        }
      }
    }
    out
  }

  # The same steps across a combination of several covariates. In large samples hardly any half-space holds zeros only
  zi_steps <- if (has_zi && !is.null(const_v) && n <= 2000L && any(y == 0L) && any(y > 0L)) {
    vary <- which(apply(V_zi, 2L, sd) > 1e-8)
    if (length(vary) > 1L && length(vary) <= 6L) {
      lapply(separating_directions(y, V_zi[, vary, drop = FALSE], mu0), function(dir) {
        v <- as.vector(V_zi[, vary, drop = FALSE] %*% dir)
        cut <- max(v[y > 0L])
        beyond <- min(v[v > cut])
        slope <- 40.0 / max(beyond - cut, 1e-3)
        a <- -slope * (cut + beyond) / 2 * const_v
        a[vary] <- a[vary] + slope * dir
        a * min(1.0, 5e4 / max(abs(V_zi %*% a)))
      })
    }
  }
  # Dispersion predictors of the NB1 that leave overdispersion to one side of a cut point of a covariate, down to its
  # one or two most extreme values
  phi_steps <- if (family == "NB1" && !is.null(const_z)) {
    sdz <- apply(Z_phi, 2L, sd)
    vary <- which(sdz > 1e-8)
    unlist(lapply(if (length(vary) <= 3L) vary, function(j) unlist(lapply(c(-1.0, 1.0), function(sgn) {
      v <- sgn * Z_phi[, j]
      ends <- sort(unique(v), decreasing = TRUE)
      ends <- ends[c(TRUE, -diff(ends) > value_tie(v))]
      ends <- if (length(ends) > 3L) (ends[1:2] + ends[2:3]) / 2 else numeric(0)
      lapply(c(quantile(v, c(0.2, 0.5, 0.8), names = FALSE), ends), function(cut) {
        slope <- 4.0 / max(max(v) - cut, 1e-3 * sdz[j])
        d <- (log(max(0.1, phi_p - 1.0)) - 2.0 - slope * cut) * const_z
        replace(d, j, d[j] + sgn * slope)
      })
    }), recursive = FALSE)), recursive = FALSE)
  }

  engine <- function(m, limit = -Inf, tc = cap, low = -300.0) {
    Z <- if (m$z) Z_phi else one
    V <- if (m$v == 2L) V_zi else one
    nc <- px + if (m$fam == "Poisson") 0L else ncol(Z) + (m$fam == "LKD")
    code <- switch(m$fam, Poisson = 0L, GPD = 1L, NB1 = 2L, LKD = 3L)
    reg <- switch(m$regime, auto = 0L, full = 1L, truncated = 2L)
    # Only the fits of the zero-inflated truncated models are reported
    back <- if (m$v > 0L && m$regime != "full" && m$fam %in% c("GPD", "LKD")) origin
    A <- if (is.null(back)) X else D
    # known: maxima of other runs, as from verified(); a run that would end at or below them stops as not valid.
    # EM iterations help only when the inflation part was not fitted jointly with the counts
    function(par, maxit = control$maxit, warm = FALSE, known = c(-Inf, -Inf)) {
      em <- if (!warm && maxit > 0L && isTRUE(attr(par, "em"))) 2L else 0L
      if (m$v == 0L) {
        lkd_fit_cpp(par, y, X, Z, off, code, reg, tc,
                    maxit, control$reltol, control$gradtol, control$trace, limit, known[1L], known[2L], low)
      } else {
        f <- zilkd_fit_cpp(par[seq_len(nc)], par[-seq_len(nc)], y, A, Z, V, off, code, reg, tc,
                           maxit, control$reltol, control$gradtol, em, control$trace, back$center, back$unit,
                           known[1L], known[2L], low)
        # The search goes on from the centered coefficients: they stay exactly on the active bounds
        if (!is.null(back)) f[c("par", "reported")] <- f[c("searched", "par")]
        f
      }
    }
  }
  # Split a parameter vector into its mean, dispersion, shape and inflation blocks
  blocks <- function(par, m) {
    k <- if (m$fam == "Poisson") 0L else if (m$z) pphi else 1L
    b <- if (m$fam == "LKD") px + k + 1L else integer(0)
    at <- px + k + length(b)
    list(g = par[seq_len(px)], d = par[px + seq_len(k)], b = par[b],
         a = if (m$v > 0L) par[(at + 1L):length(par)])
  }
  # Move the dispersion coefficients of a start inside the full domain phi (1 - beta) > 1
  interior <- function(w, m, gap = 0.05) {
    if (m$regime != "full" || !m$fam %in% c("GPD", "LKD")) return(w)
    Z <- if (m$z) Z_phi else one
    wall <- if (m$fam == "LKD") log1p(exp(w$b)) else 0.0
    low <- min(Z %*% w$d) - wall
    if (low < gap) {
      up <- if (m$z) const_z else 1.0
      if (is.null(up) && !is.null(above_z)) {
        # A short step where the predictor grows much more in other rows
        up <- above_z
        gap <- min(gap, 3.0 / max(Z %*% up))
      }
      w$d <- if (is.null(up)) {
        d <- qr.coef(qr(Z), rep(wall + 2 * gap, n))
        ifelse(is.na(d), 0.0, d)
      } else {
        w$d + (gap - low) * up
      }
    }
    w
  }

  # Solution w of a submodel as a point of the truncated GPD or LKD. At eta.beta = -30, for a GPD, beta = 1e-13 changes the
  # term of a count k in the support, near zero, by beta (1 - k / 2), and log(phi) + h changes it by h k / 2: when this
  # excludes an observed count, h = beta and an allowance for the rounding of the predictors keep it in the support. The
  # allowance is doubled where the coefficients are mapped to covariates far from their origin.
  inside_support <- function(w, m) {
    up <- if (!m$z) 1.0 else if (is.null(const_z)) above_z else const_z
    if (m$regime == "full" || !m$fam %in% c("GPD", "LKD") || is.null(up)) return(w)
    valid <- function(w) isTRUE(engine(m)(unlist(w, use.names = FALSE), maxit = 0L)$valid)
    if (valid(w)) return(w)
    Z <- if (m$z) Z_phi else one
    # The term changes with log(mu) at most 2 / sqrt(phi) times as fast as with log(phi)
    size <- abs(Z) %*% abs(w$d) + 2.0 * exp(-(Z %*% w$d) / 2) * (abs(X) %*% abs(w$g) + abs(off))
    for (k in 0:20) {
      inside <- replace(w, "d", list(w$d + (plogis(-30.0) + 2^k * 8.0 * .Machine$double.eps * max(size)) * up))
      if (valid(inside)) return(inside)
    }
    w
  }

  solved <- list()
  solve_model <- function(m) {
    key <- paste(unlist(m), collapse = "/")
    if (is.null(solved[[key]])) solved[[key]] <<- compute_model(m)
    solved[[key]]
  }
  sub_model <- function(m, ...) {
    m2 <- m
    ch <- list(...)
    m2[names(ch)] <- ch
    if (m2$fam %in% c("Poisson", "NB1")) m2$regime <- if (is.null(t.cap)) "auto" else regime
    if (m2$fam == "Poisson") m2$z <- FALSE
    fit <- solve_model(m2)
    first <- if (is.null(fit$first)) fit else fit$first
    structure(blocks(as.vector(first$par), m2), ll = first$ll, best = if (!is.null(fit$first)) blocks(as.vector(fit$par), m2))
  }
  # Starts of the truncated LKD without a constant in the dispersion, at the dispersion coefficients d. A truncated law
  # with phi near 1 is strongly overdispersed only as beta -> 1, where its dispersion index grows like
  # 1 / sqrt(1 - beta) and its mean leaves mu. The log-likelihood is evaluated along eta.beta with the total mean kept
  # at that of the GPD solution w, and its two best local maxima, in decreasing order, are the starts.
  shape_starts <- function(m, w, d, tc) {
    run <- engine(m, tc = tc)
    up <- if (is.null(const_x)) qr.coef(qr(X), rep(1.0, n)) else const_x
    mean_of <- function(g, d, b) {
      eta <- cbind(as.vector(X %*% g + off), as.vector(Z_phi %*% d))
      key <- !duplicated(eta)
      id <- match(paste(eta[, 1L], eta[, 2L]), paste(eta[key, 1L], eta[key, 2L]))
      size <- tabulate(id, sum(key))
      law <- lkd_law_cpp(exp(eta[key, 1L]), exp(eta[key, 2L]), rep(plogis(b), sum(key)), rep(TRUE, sum(key)), tc)
      index <<- sum(size * law$var) / sum(size * law$mean)
      sum(size * law$mean)
    }
    index <- 1.0
    # At most the total of the counts: without the cap, the mean of a solution with counts at the cap can be far above it
    goal <- min(mean_of(w$g, w$d, -30.0), sum(y))
    level <- 0:29
    par <- list()
    val <- rep(-Inf, length(level))
    g <- w$g
    for (i in seq_along(level)) {
      for (k in 1:4) {
        h <- log(goal / mean_of(g, d, level[i]))
        if (!is.finite(h)) break
        g <- g + h * up
        if (abs(h) < 0.02) break
      }
      par[[i]] <- c(g, d, level[i], w$a)
      if (!all(is.finite(g))) break
      f <- run(par[[i]], maxit = -1L)
      if (isTRUE(f$valid) && is.finite(f$ll)) val[i] <- f$ll
      # The dispersion grows with eta.beta, and so does the cost of the laws: stop well past the dispersion of the data
      # once the log-likelihood has fallen
      if (!is.finite(index) || index > 30.0 * max(phi_p, 1.0)) break
      if (i > 2L && index > 3.0 * max(phi_p, 1.0) && max(val) > -Inf && val[i] < val[i - 1L] &&
          max(val) - val[i] > 0.1 * abs(max(val))) break
    }
    peak <- which(val > -Inf & val >= c(-Inf, val[-length(val)]) & val >= c(val[-1L], -Inf))
    par[utils::head(peak[order(-val[peak])], 2L)]
  }
  # Under a cap c the law tends, as beta -> 1 with lambda = mu sqrt((1 - beta) / phi) fixed, to P(y) proportional to
  # gamma(lambda + y) / (gamma(lambda) y!), y = 0, ..., c. Without inflation its log-likelihood is concave in log(lambda), which
  # is linear in all the covariates, and the start is its maximum, placed at a large eta.beta. With inflation the zeros
  # have the weight of the counts, updated in a few steps.
  cap_limit_start <- function(m, w, eta = 26.0) {
    up <- if (is.null(const_x)) qr.coef(qr(X), rep(1.0, n)) else const_x
    both <- qr(cbind(X, Z_phi))
    Q <- qr.Q(both)[, seq_len(both$rank), drop = FALSE] * sqrt(n)
    zero <- if (m$v > 0L) plogis(as.vector((if (m$v == 2L) V_zi else one) %*% w$a)) else rep(0.0, n)
    from <- pmax(y, 1.0)
    log_p <- function(l) (y > 0) * log(l) + lgamma(l + from) - lgamma(l + cap + 1.0) + lfactorial(cap) - lfactorial(y)
    u <- qr.coef(qr(Q), rep(log(mean(y) / (1.0 + log(cap))), n) - off)
    for (k in seq_len(if (m$v > 0L) 5L else 1L)) {
      l <- exp(as.vector(Q %*% u) + off)
      use <- ifelse(y == 0, (1.0 - zero) * exp(log_p(l)) / (zero + (1.0 - zero) * exp(log_p(l))), 1.0)
      # Bounds keep lambda within the range of the gamma functions
      theta <- function(u) pmin(pmax(as.vector(Q %*% u) + off, -30.0), 30.0)
      value <- function(u) -sum(use * log_p(exp(theta(u))))
      score <- function(u) {
        l <- exp(theta(u))
        -as.vector(crossprod(Q, use * ((y > 0) + l * (digamma(l + from) - digamma(l + cap + 1.0)))))
      }
      u <- tryCatch(stats::optim(u, value, score, method = "BFGS", control = list(maxit = 200L, reltol = 1e-12))$par,
                    error = function(e) NULL)
      if (is.null(u)) return(list())
    }
    k <- qr.coef(both, as.vector(Q %*% u))
    k[is.na(k)] <- 0.0
    # log(lambda) = log(mu) - log(phi) / 2 + log(1 - beta) / 2
    list(c(k[seq_len(px)] + 0.5 * eta * up, -2.0 * k[-seq_len(px)], eta, w$a))
  }
  # The full LKD needs phi (1 - beta) >= 1: when no combination of the covariates is positive in every row, only
  # beta = 0 is left, and the maximum is that of the GPD at the lower bound of eta.beta
  gpd_as_lkd <- function(m, g = solve_model(replace(m, "fam", "GPD"))) {
    w <- blocks(as.vector(g$par), replace(m, "fam", "GPD"))
    fit <- engine(m)(c(w$g, w$d, -30.0, w$a), maxit = 0L)
    at <- px + pphi
    fit$convergence <- if (g$convergence == 0L) 7L else g$convergence
    fit$at.bound <- fit$convergence == 7L
    # The law is that of the GPD, with beta exactly 0
    fit$gpd <- TRUE
    fit$iterations <- g$iterations
    fit$affected <- append(as.integer(g$affected), 1L, at)
    fit$dropped <- append(as.integer(g$dropped), 1L, at)
    if (length(g$hess.wall)) {
      # eta.beta is held fixed: its row does not enter the covariance matrix
      fit$hess.wall <- fit$hess
      fit$hess.wall[-(at + 1L), -(at + 1L)] <- g$hess.wall
    }
    fit
  }
  # NB1 without a constant in the dispersion: where the bound -300 of the predictor may restrict the fit, the search
  # goes on below it. The Poisson, where it is a limit, is the point with every predictor at most -300.
  nb1_far <- function(m, fit, starts, nested) {
    pois <- limit <- NULL
    # The bound, in units of -301: the limit is inside in spite of rounding
    reach <- 1e6
    if (!is.null(above_z)) {
      pois <- solve_model(list(fam = "Poisson", z = FALSE, v = m$v, regime = if (is.null(t.cap)) "auto" else regime))
      w <- blocks(as.vector(pois$par), replace(m, "fam", "Poisson"))
      limit <- c(w$g, -300.0 * above_z, w$a)
      reach <- max(reach, Z_phi %*% above_z)
    }
    run <- engine(m, low = -301.0 * reach)
    value <- function(p) {
      f <- run(p, maxit = -1L)
      if (isTRUE(f$valid)) f$ll else -Inf
    }
    top <- if (is.null(limit)) -Inf else value(limit)
    at_bound <- min(Z_phi %*% fit$par[px + seq_len(pphi)]) < -300.0 + 1e-6
    # Next to the limit the fit is replaced by the limit itself
    near <- fit$ll <= top + 1e-8
    # Solutions of submodels that are admissible only below the bound
    outside <- any(vapply(c(starts, nested), function(p) min(Z_phi %*% p[px + seq_len(pphi)]) < -300.0 - 1e-6, NA))
    if (!at_bound && !near && !outside) return(fit)
    starts <- c(list(as.vector(fit$par)), starts)
    if (!is.null(limit)) {
      # Starts near the limit, along directions where one row has the largest predictor and prevails. The rows are those
      # with the largest (y - mu)^2 - y > 0: without a cap a small exp(z'd) there raises the log-likelihood
      ways <- list(above_z)
      if (pphi > 1L) {
        gain <- (y - exp(as.vector(X %*% w$g + off)))^2 - y
        for (i in utils::head(order(-gain), 10L)) if (gain[i] > 0.0) {
          rest <- sweep(Z_phi, 2L, Z_phi[i, ])
          rest <- rest[rowSums(rest != 0.0) > 0.0, , drop = FALSE]
          ways <- c(ways, list(positive_direction(rbind(Z_phi[i, ], rest))))
        }
        ways <- Filter(Negate(is.null), ways)
      }
      for (v in ways) {
        ray <- lapply(2^seq(-10, 8), function(h) c(w$g, -h * v / min(Z_phi %*% v), w$a))
        val <- vapply(ray, value, 0.0)
        # Towards the limit the values are constant up to rounding. Such a plateau gives one start, its first point,
        # where the score is largest
        tie <- 1e-10 * pmax(1.0, abs(val))
        peak <- val > -Inf & val >= pmax(c(-Inf, val[-length(val)]), c(val[-1L], -Inf)) - tie
        starts <- c(starts, ray[peak & !c(FALSE, peak[-length(peak)])])
      }
    }
    far <- best_fit(starts, nested, run, screen = 6L)
    if (far$ll > fit$ll + 1e-8) fit <- far
    if (is.null(limit) || fit$ll > top + 1e-8) return(fit)
    # The limit itself: phi = 1 in every row, and the dispersion coefficients have no finite value
    fit <- run(limit, maxit = 0L)
    fit$convergence <- if (pois$convergence %in% c(1L, 3L)) pois$convergence else 7L
    fit$at.bound <- fit$convergence == 7L
    if (fit$at.bound) {
      fit$message <- "supremum approached as the dispersion predictors go to -Inf: the value is that of the Poisson limit"
    }
    fit$iterations <- pois$iterations
    fit$affected <- append(as.integer(pois$affected), rep(1L, pphi), px)
    fit$dropped <- append(as.integer(pois$dropped), rep(1L, pphi), px)
    fit
  }
  # Where solutions of submodels are below -300, the search is repeated with them moved to this bound and with `best`,
  # the better solution of a submodel. The better fit is returned, and `first` keeps the other, which gives the starts.
  nb1_fit <- function(m, fit, starts, nested, best = NULL) {
    first <- nb1_far(m, fit, starts, nested)
    k <- px + seq_len(pphi)
    low <- lapply(c(starts, nested), as.vector)
    # At the bound too: a submodel held by it ends there up to rounding
    low <- unique(Filter(function(p) min(Z_phi %*% p[k]) < -300.0 + 1e-6, low))
    low <- lapply(low, function(p) {
      d <- p[k] * -300.0 / min(Z_phi %*% p[k])
      # Inside the bound by more than the rounding error of the predictor
      slack <- min(1.0, max(1e-9, 1e-12 * max(abs(Z_phi) %*% abs(d))))
      replace(p, k, d * (1.0 - slack / 300.0))
    })
    if (!length(low) && is.null(best)) return(first)
    # Where rounding leaves no admissible start among them, the fit of the first search stays
    more <- tryCatch(best_fit(c(list(as.vector(fit$par)), low), list(), engine(m), screen = 6L), error = function(e) fit)
    if (more$ll <= first$ll + 1e-8 && is.null(best)) return(first)
    far <- nb1_far(m, more, starts, c(nested, best))
    if (far$ll <= first$ll + 1e-8) return(first)
    far$first <- first
    far
  }
  compute_model <- function(m) {
    if (m$fam == "LKD" && m$regime == "full" && m$z && is.null(const_z) && is.null(above_z)) return(gpd_as_lkd(m))
    starts <- nested <- list()
    best <- NULL
    add <- function(w, em = FALSE, keep = FALSE) {
      s <- structure(unlist(interior(w, m), use.names = FALSE), em = em, keep = keep, base = attr(w, "ll"))
      starts <<- c(starts, list(s))
    }
    nest <- function(w) nested <<- c(nested, list(unlist(inside_support(w, m), use.names = FALSE)))
    up <- if (m$z) const_z else 1.0

    if (m$z && !is.null(const_z)) {
      w <- sub_model(m, z = FALSE)
      w$d <- w$d * const_z
      add(w)
      nest(w)
    }
    if (m$v == 2L && !is.null(const_v)) {
      w <- sub_model(m, v = 1L)
      best <- attr(w, "best")
      if (!is.null(best)) best <- list(unlist(replace(best, "a", list(best$a * const_v)), use.names = FALSE))
      w$a <- w$a * const_v
      add(w)
      nest(w)
    }
    if (m$v > 0L) {
      w <- sub_model(m, v = 0L)
      if (m$v == 1L) {
        nest(c(w[c("g", "d", "b")], list(a = -30.0)))
        for (a in unique(c(qlogis(pi0), if (pi0 > 0.1) -3.0))) add(c(w[c("g", "d", "b")], list(a = a)), em = TRUE)
        if (m$fam == "GPD" && m$regime != "full" && !m$z) {
          for (s in separated) {
            # Worth a run only where the counts agree with the degenerate laws
            f <- engine(m)(s, maxit = -1L)
            if (isTRUE(f$valid) && f$ll > attr(w, "ll")) starts <- c(starts, list(structure(s, keep = TRUE)))
          }
        }
      } else {
        for (a in zi_starts) {
          add(c(w[c("g", "d", "b")], list(a = a)), em = TRUE, keep = isTRUE(attr(a, "separation")))
        }
      }
    }
    if (m$regime != "full" && is.null(t.cap) && m$fam %in% c("GPD", "LKD")) {
      w <- sub_model(m, regime = "full")
      add(w)
      nest(w)
    }
    if (m$fam == "GPD") {
      w <- sub_model(m, fam = "Poisson")
      w$d <- rep(0.0, if (m$z) pphi else 1L)
      nest(w)
      if (!is.null(up)) w$d <- log(phi_p) * up
      add(w)
    } else if (m$fam == "NB1") {
      w <- sub_model(m, fam = "Poisson")
      if (!is.null(up)) {
        w$d <- -30.0 * up
        nest(w)
      } else if (!is.null(above_z)) {
        # The Poisson is the limit where the predictor is very negative in every row, here above its bound -300
        w$d <- -min(30.0, 300.0 / max(Z_phi %*% above_z)) * above_z
        nest(w)
      }
      for (e in c(log(max(0.1, phi_p - 1.0)), -3.0)) {
        # Without a constant, the predictor closest to e
        w$d <- if (is.null(up)) qr.coef(qr(Z_phi), rep(e, n)) else e * up
        add(w)
      }
      if (is.null(up)) {
        w$d <- rep(0.0, pphi)
        add(w)
        # Slopes of either sign in each of several covariates
        if (pphi > 1L && pphi <= 4L) for (j in seq_len(pphi)) for (e in c(-1.0, 1.0) / max(sd(Z_phi[, j]), 1e-8)) {
          w$d <- replace(rep(0.0, pphi), j, e)
          add(w)
        }
      }
    } else if (m$fam == "LKD") {
      w <- sub_model(m, fam = "GPD")
      w$b <- -30.0
      nest(w)
      # With inflation the count model already supplies its best shape as a start; small samples
      # have more local maxima
      for (eb in if (m$v == 0L || n <= 200L) c(-2.5, -0.8, 0.2, 1.2) else c(-2.5, 0.2)) {
        w$b <- eb
        add(w)
      }
      if (m$regime == "full" && m$z && is.null(up)) {
        # The covariates may not move the law off the wall as a constant does: the shape halfway to it is a start
        low <- min(Z_phi %*% w$d)
        if (low < 1e-3) {
          w$d <- w$d + min(0.05, 3.0 / max(Z_phi %*% above_z)) * above_z
          low <- min(Z_phi %*% w$d)
        }
        w$b <- log(expm1(low / 2))
        starts <- c(starts, list(structure(unlist(w, use.names = FALSE), base = attr(w, "ll"))))
      }
      if (m$regime != "full" && m$z && is.null(up)) {
        g <- sub_model(m, fam = "GPD")
        more <- list()
        # Laws with a support below the cap are those without it, and their maximum may not show on the capped profile
        for (tc in unique(c(-1L, cap))) for (d in list(rep(0.0, pphi), g$d)) {
          v <- shape_starts(m, g, d, tc)
          # Expensive runs: only the best start with eta.beta > 0, the others being near the starts above
          if (sum(y) > 1000) v <- utils::head(Filter(function(p) p[px + pphi + 1L] > 0.0, v), 1L)
          more <- c(more, v)
        }
        if (cap >= 0L) more <- c(more, cap_limit_start(m, g))
        starts <- c(starts, lapply(more, function(v) structure(as.vector(v), keep = TRUE)))
      }
      if (!m$z) {
        # NB1 is the LKD with b = 0, that is beta = 1 - 1 / phi
        w <- sub_model(m, fam = "NB1")
        w$b <- max(-30.0, w$d)
        w$d <- log1p(exp(w$b))
        nest(w)
        if (m$regime == "full" && w$b > -30.0) {
          attr(nested[[length(nested)]], "wall") <- px + 1:2
        }
        wall <- w$d
        for (h in c(-0.1, 0.1)) {
          w$d <- wall + h
          add(w)
        }
      }
    }
    if (m$fam == "Poisson" && m$v == 0L) {
      starts <- list(gamma0)
      nested <- list(rep(0.0, px))
    }
    # Truncated LKD laws with support {0, 1, 2} have a limit as beta -> 1
    limit <- NULL
    Z <- if (m$z) Z_phi else one
    has_limit <- m$fam == "LKD" && m$regime != "full" && is.null(t.cap) && m$v == 0L &&
      !is.null(up) && !is.null(const_x) && max(y) == 2
    if (has_limit) {
      limit <- limit_maximum(lapply(starts, as.vector), y, X, Z, off, rep_len(up, ncol(Z)), control)
    }
    onward <- NULL
    if (m$regime != "full" && is.null(t.cap) && m$v == 0L && m$fam %in% c("GPD", "LKD")) {
      onward <- function(fit) {
        # Without truncated laws the log-likelihood is smooth
        d <- fit$par[px + seq_len(if (m$z) pphi else 1L)]
        phi <- exp(if (m$z) as.vector(Z_phi %*% d) else d)
        beta <- if (m$fam == "LKD") plogis(fit$par[length(fit$par)]) else 0.0
        if (!any(lkd_truncated_cpp(phi, rep(beta, length(phi))))) return(list())
        out <- truncated_starts(fit)
        eta <- fit$par[length(fit$par)]
        if (has_limit && sum(y) <= 1000 && eta > 0.0 && eta < 27.0) {
          # Next maximum along the curve log(mu) + s / 2, log(phi) + s, s = log(1 - beta)
          s <- log1p(exp(eta)) - log1p(exp(eta + 3.0))
          out <- c(out, list(as.vector(fit$par) + c(const_x * s / 2, rep_len(up, ncol(Z)) * s, 3.0)))
        }
        out
      }
    }
    run <- engine(m, if (is.null(limit)) -Inf else limit$ll)
    # A few iterations do not rank the starts of a shape far from its maximum
    screen <- if (m$regime == "full" || (m$fam == "LKD" && is.null(up))) 0L else 6L
    fit <- best_fit(starts, nested, run, screen = screen,
                    quick = sum(y) > 1000, onward = onward)
    if (m$fam == "NB1" && m$z && is.null(up)) fit <- nb1_fit(m, fit, starts, nested, best)
    if (has_limit) {
      limit <- limit_maximum(list(as.vector(fit$par)), y, X, Z, off, rep_len(up, ncol(Z)), control, limit)
      free <- engine(m)
      fit <- prefer_limit(fit, limit, function(p, maxit) if (is.null(maxit)) free(p) else free(p, maxit = maxit),
                          px, rep_len(up, ncol(Z)), const_x)
    }
    if (m$fam == "LKD" && m$regime == "full" && m$z && is.null(const_z) && fit$convergence == 3L) {
      # The score of beta is zero at beta = 0 for every phi, and beta > 0 only tightens phi (1 - beta) >= 1:
      # a verified maximum of the GPD on that wall satisfies the first-order conditions of the LKD
      g <- solve_model(replace(m, "fam", "GPD"))
      if (g$convergence == 4L && fit$ll <= g$ll + 1e-8) fit <- gpd_as_lkd(m)
    }
    fit
  }

  # Solution w of the submodel m2 as a point of the model m
  lift <- function(w, m2, m) {
    if (m2$fam == "Poisson" && m$fam != "Poisson") {
      zero <- if (m$fam == "GPD") 0.0 else -30.0
      w$d <- if (!m$z) zero else if (!is.null(const_z)) zero * const_z else if (m$fam == "GPD") rep(0.0, pphi) else {
        -min(30.0, 300.0 / max(Z_phi %*% above_z)) * above_z
      }
    } else if (m$z && !m2$z) {
      w$d <- w$d * const_z
    }
    if (m$v == 2L && m2$v == 1L) w$a <- w$a * const_v
    if (m$fam == "LKD" && m2$fam == "GPD") w$b <- -30.0
    if (m$fam == "LKD" && m2$fam == "NB1") {
      w$b <- max(-30.0, w$d)
      w$d <- log1p(exp(w$b))
    }
    w
  }
  # Submodels of m whose solutions are points of m
  submodels_of <- function(m) {
    up <- if (m$z) const_z else 1.0
    full <- if (m$regime == "full" || !is.null(t.cap)) NULL else "full"
    out <- list(
      if (m$z && !is.null(const_z)) replace(m, "z", FALSE),
      if (m$v == 2L && !is.null(const_v)) replace(m, "v", 1L),
      if (m$fam %in% c("GPD", "LKD") && !is.null(full)) replace(m, "regime", full),
      if (m$fam == "GPD" || (m$fam == "NB1" && (!is.null(up) || !is.null(above_z)))) replace(m, "fam", "Poisson"),
      if (m$fam == "LKD") replace(m, "fam", "GPD"),
      if (m$fam == "LKD" && !m$z) replace(m, "fam", "NB1")
    )
    lapply(Filter(Negate(is.null), out), function(s) {
      if (s$fam %in% c("Poisson", "NB1")) s$regime <- if (is.null(t.cap)) "auto" else regime
      if (s$fam == "Poisson") s$z <- FALSE
      s
    })
  }
  # The solution of solve_model() or a better one. The starts here are steps of the inflation probability across a
  # combination of covariates and steps of the dispersion of the NB1. They follow the complete search of solve_model(),
  # which does not depend on them, also through its submodels.
  extended <- list()
  extend_model <- function(m) {
    key <- paste(unlist(m), collapse = "/")
    if (is.null(extended[[key]])) extended[[key]] <<- compute_extended(m)
    extended[[key]]
  }
  compute_extended <- function(m) {
    fit <- solve_model(m)
    steps_zi <- m$v == 2L && length(zi_steps) > 0L
    steps_phi <- m$fam == "NB1" && m$z && length(phi_steps) > 0L
    # Further starts of the truncated LKD at phi = 1 where the mean or the dispersion has no constant
    shapes <- m$fam == "LKD" && m$regime != "full" && (is.null(const_x) || (m$z && is.null(const_z)))
    # 0 is the supremum of the log-likelihood of counts
    if (!steps_zi && !steps_phi && !shapes || fit$ll > -1e-9) return(fit)
    # The truncated LKD is expensive: its submodels leave the further starts to the other families
    if (m$fam == "LKD" && m$regime != "full" && !identical(m, model)) return(fit)
    if (isTRUE(fit$gpd)) {
      g <- extend_model(replace(m, "fam", "GPD"))
      return(if (g$ll > fit$ll + 1e-8) gpd_as_lkd(m, g) else fit)
    }
    run <- engine(m)
    vec <- function(w) unlist(interior(w, m), use.names = FALSE)
    fits <- list()
    # Runs with few iterations, enough to see whether they can lead to a better point
    try_starts <- function(starts, maxit) {
      for (s in starts) {
        f <- run(s, maxit = min(maxit, control$maxit), known = verified(c(list(fit), fits)))
        if (isTRUE(f$valid) && is.finite(f$ll) && f$ll > fit$ll - 2.0) fits <<- c(fits, list(f))
      }
    }
    # The best of these runs. The first unfinished one close to the fit is followed to its maximum
    take_best <- function() {
      gained <- followed <- FALSE
      for (f in fits[order(-vapply(fits, `[[`, 0, "ll"))]) {
        if (f$convergence == 1L && !followed && f$ll > fit$ll - 0.3) {
          followed <- TRUE
          f <- run(as.vector(f$par), warm = TRUE, known = verified(list(fit)))
        }
        if (!isTRUE(f$valid) || !is.finite(f$ll) || f$ll <= fit$ll + 1e-8) next
        # An end without a verified maximum does not replace one for a negligible gain
        if (f$convergence %in% c(1L, 3L) && !fit$convergence %in% c(1L, 3L) && f$ll < fit$ll + 1e-6) next
        fit <<- f
        gained <- TRUE
      }
      gained
    }
    # The starts among `ws` with the k largest distinct log-likelihoods
    best_of <- function(ws, k) {
      ws <- lapply(ws, vec)
      ll <- vapply(ws, function(p) {
        f <- run(p, maxit = -1L)
        if (isTRUE(f$valid) && is.finite(f$ll)) f$ll else -Inf
      }, 0)
      best <- order(-ll)
      # A start further below the fit hardly ever leads above it
      best <- best[ll[best] > fit$ll - 5.0 & !duplicated(round(ll[best], 6L))]
      ws[utils::head(best, k)]
    }
    # Better solutions of the submodels than those that solve_model() starts from
    for (m2 in submodels_of(m)) {
      e <- extend_model(m2)
      if (e$ll <= solve_model(m2)$ll + 1e-8) next
      w <- lift(blocks(as.vector(e$par), m2), m2, m)
      p <- unlist(inside_support(w, m), use.names = FALSE)
      at <- run(p, maxit = 0L)
      try_starts(c(list(p), if (m$fam == "LKD" && m2$fam == "GPD") {
        lapply(c(-2.5, 0.2), function(b) vec(replace(w, "b", b)))
      }), 25L)
      # The solution of the submodel itself, where a run from it ends lower
      if (isTRUE(at$valid) && at$ll > max(fit$ll, vapply(fits, `[[`, 0, "ll")) + 1e-9) {
        fits <- c(fits, list(at_nested(at, fits)))
      }
    }
    if (steps_zi) {
      from <- lapply(0:1, function(v) blocks(as.vector(solve_model(replace(m, "v", v))$par), replace(m, "v", v)))
      try_starts(best_of(unlist(lapply(zi_steps, function(a) {
        lapply(from, function(w) replace(w, "a", list(a)))
      }), recursive = FALSE), 3L), 6L)
    }
    if (steps_phi) {
      m2 <- list(fam = "Poisson", z = FALSE, v = m$v, regime = m$regime)
      w <- blocks(as.vector(solve_model(m2)$par), m2)
      try_starts(best_of(lapply(phi_steps, function(d) replace(w, "d", list(d))), 3L), 6L)
    }
    if (shapes) {
      # phi = 1 in every row at the mean of the Poisson. The counts enter the support as beta -> 1: the start is the
      # first local maximum over eta.beta
      m2 <- list(fam = "Poisson", z = FALSE, v = m$v, regime = if (is.null(t.cap)) "auto" else regime)
      w <- blocks(as.vector(solve_model(m2)$par), m2)
      top <- list(ll = -Inf)
      for (b in 0:29) {
        p <- c(w$g, rep(0.0, if (m$z) pphi else 1L), b, w$a)
        f <- run(p, maxit = -1L)
        if (!isTRUE(f$valid) || !is.finite(f$ll)) next
        if (f$ll < top$ll) break
        top <- list(ll = f$ll, par = p)
      }
      if (!is.null(top$par)) try_starts(list(top$par), 40L)
    }
    if (steps_zi && m$fam == family) {
      # Where the inflation probability is a step, its boundary has no score and does not turn towards a better one:
      # the search goes on from smoother steps with the same boundary
      smooth <- function(f) {
        at <- length(f$par) - pv + seq_len(pv)
        eta <- abs(as.vector(V_zi %*% f$par[at]))
        if (max(eta) < 30.0) return(list())
        s <- 4.0 / pmax(quantile(eta, c(0.1, 0.3), names = FALSE), 1e-3)
        lapply(s, function(s) replace(as.vector(f$par), at, s * f$par[at]))
      }
      for (k in 1:3) {
        all <- c(list(fit), fits)
        ll <- vapply(all, `[[`, 0, "ll")
        use <- order(-ll)
        use <- utils::head(use[!duplicated(round(ll[use], 2L))], if (k == 1L) 3L else 1L)
        starts <- unlist(lapply(all[use], smooth), recursive = FALSE)
        # The other steps, at the count coefficients of the best fit
        w <- blocks(as.vector(all[[use[1L]]]$par), m)
        starts <- c(starts, best_of(lapply(zi_steps, function(a) replace(w, "a", list(a))), 2L))
        take_best()
        fits <- list()
        try_starts(starts, 40L)
        if (!take_best()) break
      }
    } else {
      take_best()
    }
    fit
  }

  # Only the column 1 is the constant submodel: any other single column has its own predictor
  model <- list(fam = family, z = family != "Poisson" && !(pphi == 1L && all(Z_phi == 1.0)),
                v = if (!has_zi) 0L else if (pv == 1L && all(V_zi == 1.0)) 1L else 2L,
                regime = regime)
  fit <- extend_model(model)
  if (control$nstart > 0L) {
    at_const <- function(Z, e) if (is.null(k <- constant_coef(Z))) rep(0.0, ncol(Z)) else e * k
    # A Poisson mean with the moment dispersion, a moderate shape and the excess of zeros
    eta0 <- if (family == "NB1") log(max(0.1, phi_p - 1.0)) else log(phi_p)
    base <- c(gamma0, if (family != "Poisson") at_const(Z_phi, eta0),
              if (family == "LKD") 0.0, if (has_zi) at_const(V_zi, qlogis(pi0)))
    unit <- c(0.5 * search_unit(X), if (family != "Poisson") 2.0 * search_unit(Z_phi), if (family == "LKD") 3.0,
              if (has_zi) 2.0 * search_unit(V_zi))
    tame <- function(par) {
      b <- blocks(par, model)
      soft <- function(Z, d, top) d * min(1.0, top / max(abs(Z %*% d)))
      if (length(b$d)) b$d <- soft(if (model$z) Z_phi else one, b$d, 10.0)
      if (length(b$b)) b$b <- max(-6.0, min(b$b, 12.0))
      if (has_zi) b$a <- soft(V_zi, b$a, 10.0)
      unlist(b, use.names = FALSE)
    }
    fit <- search_more(fit, engine(model), base, unit, tame, control$nstart)
  }
  if (!moved && !is.null(origin)) {
    fit$par <- fit$reported
    X <- D
  }
  # Predictors in the search coordinates, where the log-likelihood is evaluated
  par_hat <- as.vector(fit$par)
  at <- list(X = seq_len(px), Z.phi = if (family != "Poisson") px + seq_len(pphi),
             V.zi = length(par_hat) - pv + seq_len(pv))
  eta_mu <- as.vector(X %*% par_hat[at$X] + off)
  mu_hat <- exp(eta_mu)
  eta_phi <- if (family != "Poisson") as.vector(Z_phi %*% par_hat[at$Z.phi])
  shape_hat <- if (family == "LKD") c(eta.beta = par_hat[px + pphi + 1L]) else numeric(0)
  pi_vec <- if (has_zi) plogis(as.vector(V_zi %*% par_hat[at$V.zi])) else rep(0.0, n)
  disp <- count_dispersion(family, eta_phi, unname(shape_hat), n)
  phi_vec <- disp$phi
  beta_hat <- if (isTRUE(fit$gpd)) 0.0 else disp$beta

  # Mean of the response under the fitted distribution, with truncation and zero inflation
  outside <- outside_wall(family, regime, Z_phi, par_hat[at$Z.phi], shape_hat)
  law <- count_moments(family, regime, t.cap, mu_hat, phi_vec, beta_hat, pi_vec, outside)

  # The solution in the coefficients of the designs as given
  basis <- joint_basis(bases, at, length(par_hat))
  searched <- NULL
  if (!is.null(basis)) {
    found <- fit
    if (in_given) {
      # The engine wrote the mean submodel in the coefficients as given: back to the search coordinates
      e <- zilkd_fit_cpp(par_hat[-at$V.zi], par_hat[at$V.zi], y, X, Z_phi, V_zi, off, switch(family, GPD = 1L, LKD = 3L),
                         switch(regime, auto = 0L, truncated = 2L), cap, 0L, control$reltol, control$gradtol, 0L, FALSE)
      mean_basis <- joint_basis(bases["X"], at, length(par_hat))
      if (isTRUE(e$valid)) {
        found[c("ll", "grad", "hess")] <- e[c("ll", "grad", "hess")]
      } else {
        found$hess <- crossprod(mean_basis$A, fit$hess %*% mean_basis$A)
      }
      if (length(fit$free)) found$free <- mean_basis$inverse %*% fit$free
    }
    fit <- given_fit(found, basis)
    # These coefficients are on the same side of the support changes as the search
    if (in_given) fit$par[at$X] <- found$reported[at$X]
    searched <- search_record(found, bases, basis)
  }
  X <- given$X
  Z_phi <- given$Z.phi
  V_zi <- given$V.zi
  par_hat <- as.vector(fit$par)
  gamma_hat <- stats::setNames(par_hat[at$X], colnames(X))
  delta_hat <- if (family == "Poisson") numeric(0) else stats::setNames(par_hat[at$Z.phi], colnames(Z_phi))
  alpha_hat <- if (has_zi) stats::setNames(par_hat[at$V.zi], colnames(V_zi)) else numeric(0)

  par_names <- c(colnames(X),
                 if (length(delta_hat)) paste0("phi:", names(delta_hat)),
                 if (length(shape_hat)) "shape:eta.beta",
                 if (length(alpha_hat)) paste0("zi:", names(alpha_hat)))
  names(par_hat) <- par_names
  hess <- fit$hess
  rownames(hess) <- colnames(hess) <- par_names
  wald <- wald_info(fit)
  wald$search <- searched
  warn_not_converged(fit)

  ll <- as.double(fit$ll)
  k <- length(par_hat)

  out <- structure(list(
    call = cl,
    family = family,
    model.type = "count",
    regime = regime,
    t.cap = t.cap,
    zero.inflated = has_zi,
    coefficients = list(mean = gamma_hat, dispersion = delta_hat, shape = shape_hat, zero = alpha_hat),
    par = par_hat,
    vcov = NULL,
    hessian = hess,
    cond.hess = fit$cond.hess,
    fitted.values = law$mean,
    mu = mu_hat,
    phi = phi_vec,
    beta = beta_hat,
    pi = pi_vec,
    truncated = !is.na(law$last),
    linear.predictors = eta_mu,
    logLik = ll,
    df = k,
    nobs = n,
    AIC = -2 * ll + 2 * k,
    BIC = -2 * ll + log(n) * k,
    iterations = fit$iterations,
    convergence = fit$convergence,
    message = if (is.null(fit$message)) convergence_message(fit$convergence, fit$at.bound) else fit$message,
    at.bound = isTRUE(fit$at.bound),
    wald = wald,
    y = y,
    X = X,
    Z.phi = Z_phi,
    V.zi = V_zi,
    offset = off,
    terms = terms(mf),
    design = list(mean = design_info(X, terms(mf), mf)$info, dispersion = des_phi$info,
                  zero = des_zi$info),
    formula = formula,
    formula.phi = formula.phi,
    formula.zi = formula.zi,
    model = mf,
    na.action = attr(mf, "na.action"),
    control = control
  ), class = c("lkdreg", "lagrangereg"))
  out$vcov <- covariance(out, control$vcov.type)
  out
}

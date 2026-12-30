#' Confidence Intervals for `lagrangereg` Fits
#'
#' Wald or profile likelihood intervals for the coefficients of [lkdreg()] and
#' [qpdreg()] fits.
#'
#' @details
#' ## Wald intervals
#' `type = "wald"` gives the result of [stats::confint.default()]: the estimate plus and
#' minus a normal quantile times the standard error from `vcov()`, which is of the type
#' chosen in the fit. A coefficient without a standard error has `NA` limits.
#'
#' ## Profile likelihood intervals
#' The profile log-likelihood \eqn{\ell_p(\theta)}{lp(theta)} of a coefficient is the
#' maximum of the log-likelihood over all the other coefficients of all submodels, with this
#' one fixed at \eqn{\theta}{theta}. With \eqn{\hat\ell}{lmax} the log-likelihood of the fit,
#' `type = "profile"` gives the limits of the connected set of values around the estimate
#' where
#' \deqn{2\{\hat\ell - \ell_p(\theta)\} \le \chi^2_{1, level},}{2 (lmax - lp(theta)) <= qchisq(level, 1),}
#' the values that a likelihood ratio test with one degree of freedom does not reject. The
#' maximization has the regime, cap, links, offset and rows of the fit, and always uses the
#' log-likelihood of the model, whatever `vcov.type` is.
#'
#' In the truncated regime of [lkdreg()] the log-likelihood has kinks where counts enter the
#' support. The profile follows the log-likelihood across them, while the standard error
#' uses only the curvature of the smooth piece that holds the maximum. The two types of
#' interval can then differ much, mostly for `eta.beta`, and the profile interval is
#' preferable. A deviance with kinks need not be monotone on each side of the
#' estimate: from the estimate outward, it is evaluated at steps of about a quarter of the
#' distance to the limit, and the first crossing found is located without derivatives. A
#' region outside the set that lies between two consecutive steps is not detected.
#'
#' As in the fit, the maximization over the other coefficients can end at a local maximum. A
#' value of \eqn{\ell_p}{lp} below the true one can only make the interval too short. At each
#' limit it is therefore computed from several more starting values and from the points found
#' for the other coefficients, and the search goes on outward when a higher value is found. A
#' limit of any coefficient, the intercepts included, can still be too close to the estimate
#' where the profile has several local maxima: with skewed covariates in `formula.phi`,
#' `formula.s` or `formula.zi`, for any number of observations, and in small samples.
#'
#' ## Limits that are not finite or not available
#' A limit is `-Inf` or `Inf` when the deviance is still below the cutoff and has stopped
#' growing at the end of the search, over a change of the coefficient that moves the linear
#' predictor of a typical observation by at least one unit: for separated data, at the limits
#' \eqn{\beta = 0}{beta = 0} of the LKD and \eqn{\phi = 1}{phi = 1} of the NB1, or for a
#' variance component that can be zero on a log scale. It is the end of the parameter space when the deviance is still below the cutoff
#' there, as for \eqn{\log\phi = 0}{log(phi) = 0} in a GPD fit with `regime = "full"`.
#'
#' The parameters \eqn{(s, r)}{(s, r)} and \eqn{(s + r, -r)}{(s + r, -r)} of the QPD-II
#' give the same distribution. Where [qpdreg()] uses this symmetry to report
#' \eqn{r \ge 0}{r >= 0}, the profiles are restricted to \eqn{r \ge 0}{r >= 0} too, and 0
#' is the lower limit of \eqn{r}{r} when it is not rejected.
#'
#' A limit is `NA`, with a warning, when it depends on the numerical bounds of the linear
#' predictors or cannot be computed, as with a covariate whose largest values are hundreds of
#' times the typical ones. This is frequent for fits with convergence code 7 whose
#' coefficients of `formula.phi` or `formula.s` diverge, also for the other coefficients. A
#' warning is also given when the fit has convergence code 1 or 3, and when a log-likelihood
#' above that of the fit is found: the intervals are then those around the higher maximum,
#' which may not contain the estimate, and the model should be fitted again.
#'
#' The chi-square reference distribution is that of a regular model. It does not hold
#' exactly at the edge of the parameter space, at \eqn{\beta = 0}{beta = 0}, at
#' \eqn{r = 0}{r = 0}, or for estimates at a support change.
#'
#' Every limit takes some tens of constrained maximizations. The time grows with the number
#' of coefficients and the size of the counts, and is longest for truncated LKD and for
#' QPD-II fits, which take minutes when coefficients of `formula.s` diverge. The limits of all coefficients are computed together, so that `parm` selects
#' rows of the result and changes neither the limits nor the time.
#'
#' @param object A fitted model of class `"lagrangereg"`.
#' @param parm Coefficients, as names, positions in `coef(object)` or a logical vector; all of
#'   them by default.
#' @param level Confidence level, a number between 0 and 1.
#' @param type `"wald"` (default) or `"profile"`.
#' @param ... Not used. A name close to one of the arguments is an error.
#'
#' @return A matrix with one row per coefficient and the lower and upper limits in its two
#'   columns, named with their probabilities as in [stats::confint()].
#'
#' @references
#' Venzon, D. J. and Moolgavkar, S. H. (1988). A method for computing
#' profile-likelihood-based confidence intervals. *Applied Statistics*, 37(1), 87-94.
#' \doi{10.2307/2347496}
#'
#' @seealso [lrtest()], [lagrangereg-methods]
#'
#' @examples
#' # Underdispersed counts, with a truncated distribution in every row
#' set.seed(3)
#' d <- data.frame(x = rnorm(100))
#' d$y <- lagrangedist::rlkd(100, mu = exp(0.8 + 0.3 * d$x), phi = 0.5, beta = 0,
#'                           truncate = TRUE)
#' fit <- lkdreg(y ~ x, data = d, family = "GPD")
#' confint(fit)
#' confint(fit, type = "profile")
#'
#' # No inflation in the data: the lower limit of its logit is -Inf
#' zi <- lkdreg(y ~ x, formula.zi = ~ 1, data = d, family = "Poisson")
#' confint(zi, "zi:(Intercept)", type = "profile")
#'
#' @export
confint.lagrangereg <- function(object, parm, level = 0.95, type = c("wald", "profile"), ...) {
  check_dots(c("parm", "level", "type"), character(0), ...)
  type <- match.arg(type)
  if (type == "wald") return(stats::confint.default(object, parm, level))
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("`level` must be a number between 0 and 1.", call. = FALSE)
  }
  all <- names(object$par)
  at <- if (missing(parm)) seq_along(all) else coef_positions(parm, all)
  out <- profile_limits(object, at, level)
  # Names of rows and columns as in the Wald intervals
  dimnames(out) <- list(all[at], colnames(stats::confint.default(object, 1L, level)))
  out
}

# Positions of the coefficients `parm`, given as names, whole numbers or logical values, among the names `all`
coef_positions <- function(parm, all) {
  whole <- is.numeric(parm) && !is.object(parm) && all(is.finite(parm)) && all(parm == round(parm)) && all(parm != 0)
  if (!is.character(parm) && !whole && !(is.logical(parm) && !anyNA(parm))) {
    stop("`parm` must hold names, positions (whole numbers other than 0) or logical values.", call. = FALSE)
  }
  if (whole && any(parm < 0) && any(parm > 0)) stop("`parm` cannot mix positive and negative positions.", call. = FALSE)
  if (is.logical(parm) && length(parm) > length(all)) {
    stop("`parm` has more logical values than the model has coefficients.", call. = FALSE)
  }
  at <- if (is.character(parm)) match(parm, all) else seq_along(all)[parm]
  if (anyNA(at)) stop("`parm` has coefficients that are not in the model.", call. = FALSE)
  at
}

# Model of a fit for its profile likelihood, in the coordinates of its search. run(par, a, value, maxit) maximizes with
# a'par = value; blocks holds the positions of the mean, dispersion, shape and inflation coefficients.
profile_model <- function(object) {
  s <- search_form(object)
  ctl <- object$control
  p <- length(s$par)
  px <- ncol(s$X)
  count <- object$model.type == "count"
  basis <- object$wald$search$basis$A
  out <- list(par = as.vector(s$par), A = if (is.null(basis)) diag(p) else basis, X = s$X, offset = s$offset,
              count = count, family = object$family)
  if (count) {
    code <- count_codes(object)
    pz <- if (object$family == "Poisson") 0L else ncol(s$Z.phi)
    pb <- as.integer(object$family == "LKD")
    out$Z <- s$Z.phi
    # A solution below the usual bound of the NB1 predictor keeps the bound at a distance
    low <- if (object$family == "NB1") min(-300.0, 10.0 * min(s$Z.phi %*% s$par[px + seq_len(pz)])) else -300.0
    out$blocks <- list(mean = seq_len(px), dispersion = px + seq_len(pz), shape = px + pz + seq_len(pb),
                       zero = px + pz + pb + seq_len(p - px - pz - pb))
    out$range <- list(mean = c(-300.0, 30.0), dispersion = c(if (object$family == "NB1") low else -30.0, 30.0),
                      shape = c(-30.0, 30.0), zero = c(-1e5, 1e5))
    out$V <- s$V.zi
    out$positive <- s$y > 0
    out$walls <- object$regime == "full" && object$family %in% c("GPD", "LKD")
    out$capped <- !is.null(object$t.cap) && length(out$blocks$shape) > 0L
    out$truncated <- object$regime != "full" && object$family %in% c("GPD", "LKD")
    # Highest log(mu) of the starts away from known solutions: sums over a support without a cap take long for a large mu
    out$top <- max(if (is.null(object$t.cap)) log(max(s$y) + 1.0) + 5.0 else 25.0,
                   s$X %*% s$par[seq_len(px)] + s$offset + 1.0)
    out$run <- function(par, a, value, maxit = ctl$maxit) {
      lkd_profile_cpp(par, a, value, s$y, s$X, s$Z.phi, s$V.zi, s$offset, code$model, code$regime,
                      cap_code(object$t.cap), maxit, ctl$reltol, ctl$gradtol, low)
    }
    return(out)
  }
  code <- bounded_codes(object)
  use <- s$size > 0L
  X <- s$X[use, , drop = FALSE]
  Z <- s$Z.s[use, , drop = FALSE]
  y <- s$y[use]
  size <- s$size[use]
  offset <- s$offset[use]
  out[c("X", "Z", "offset")] <- list(X, Z, offset)
  has_s <- object$family %in% c("QBD2", "QPD2")
  has_r <- object$family %in% c("BetaBinomial", "QPD2")
  ps <- if (has_s) ncol(Z) else 0L
  identity_r <- object$family == "QPD2" && object$link.r == "identity"
  # The laws with r < 0 are those with r > 0 where s can change by a constant
  mirrored <- identity_r && s$par[p] >= 0.0 &&
    ((object$link.s == "identity" && !is.null(constant_coef(Z))) ||
       (object$link.s == "log" && ps == 1L && all(Z == Z[1L])))
  out$blocks <- list(mean = seq_len(px), dispersion = px + seq_len(ps), shape = px + ps + seq_len(as.integer(has_r)),
                     zero = integer(0))
  far <- switch(object$link, cauchit = c(-1e8, 1e8), cloglog = c(-1e4, 30.0), c(-1e4, 1e4))
  # A log-type link takes s to its limit in all rows but those with the smallest values of a covariate only with a steep
  # slope, which takes the predictor of the largest values much further
  steep <- if (has_s) max(apply(abs(Z), 2L, function(z) max(z) / min(z[z > 0.0]))) else 1.0
  low <- 1e5 * min(steep, 1e6)
  out$range <- list(mean = far, dispersion = if (object$link.s == "identity") c(-1e6, 1e6) else c(-low, 30.0),
                    shape = if (!identity_r) c(-1e5, 30.0) else c(if (mirrored) 0.0 else -1e6, 1e6))
  out$link.s <- if (has_s) object$link.s else "none"
  out$identity_r <- identity_r
  out$mirrored <- mirrored
  out$truncated <- out$walls <- FALSE
  out$unit <- 1.0 / mean(size)
  # Mean coefficients closest to p = 1/2, where the identity links of s and r have their largest domain
  if (identical(out$link.s, "identity") || identity_r) {
    half <- binomial(object$link)$linkfun(0.5)
    g <- unname(qr.coef(qr(X), half - offset))
    if (all(is.finite(g))) {
      out$middle <- g
      out$centered <- max(abs(X %*% g + offset - half)) < 1e-8
    }
  }
  out$size <- as.double(size)
  out$link <- object$link
  out$run <- function(par, a, value, maxit = ctl$maxit) {
    qpd2_profile_cpp(par, a, value, y, size, X, Z, offset, code$model, code$link, code$link.s, code$link.r,
                     as.double(object$tau), mirrored, low, maxit, ctl$reltol, ctl$gradtol)
  }
  out
}

# Limits of the profile likelihood intervals of the coefficients `at`, one row for each. Those of all coefficients are
# computed, because the points found for one can extend the interval of another
profile_limits <- function(object, at, level) {
  model <- profile_model(object)
  cut <- stats::qchisq(level, 1)
  if (object$convergence %in% c(1L, 3L)) {
    warning("The fit did not converge (code ", object$convergence, "): the profile is taken around its last point.",
            call. = FALSE)
  }
  top <- list(par = model$par, ll = object$logLik)
  higher <- FALSE
  all <- names(object$par)
  for (round in 1:10) {
    p <- profile_all(model, top, cut)
    if (is.null(p$higher)) break
    # The intervals start again from the better point
    higher <- TRUE
    top <- p$higher
  }
  if (higher) {
    warning(sprintf("Profiling found a log-likelihood %.3g above that of the fit: the fit is not at the maximum. ",
                    top$ll - object$logLik),
            "The intervals are those around the higher maximum.", call. = FALSE)
  }
  out <- if (is.null(p$higher)) p$limits[at, , drop = FALSE] else matrix(NA_real_, length(at), 2L)
  failed <- all[at][rowSums(is.na(out)) > 0]
  if (length(failed)) {
    warning("Some profile limits depend on the numerical bounds of the predictors or could not be computed, ",
            "and are NA: ", paste(failed, collapse = ", "), ".", call. = FALSE)
  }
  out
}

# Gain in the log-likelihood that counts as a higher maximum
higher_gain <- 1e-5

# Profile limits of all coefficients around the point `top`, or `higher`, a better point found on the way
profile_all <- function(model, top, cut) {
  p <- nrow(model$A)
  limits <- matrix(NA_real_, p, 2L)
  walks <- vector("list", p)
  # Points with a deviance below the cutoff, in the columns of `points`
  points <- NULL
  seen <- matrix(0L, p, 2L)
  # Limits where the deviance reaches the cutoff, not an end of the parameter space
  open <- matrix(FALSE, p, 2L)
  for (k in seq_len(p)) {
    walks[[k]] <- profile_walk(model, k, top, cut, check = k == 1L)
    if (is.list(walks[[k]])) return(walks[[k]])
    for (j in 1:2) {
      w <- walks[[k]](c(-1.0, 1.0)[j])
      if (!is.null(w$higher)) return(w)
      limits[k, j] <- w$limit
      open[k, j] <- is.finite(w$limit) && !w$end
      points <- cbind(points, w$points)
    }
  }
  # A point found for one coefficient can lead to a higher part of the profile of another
  for (round in 1:20) {
    moved <- FALSE
    for (k in seq_len(p)) for (j in 1:2) if (open[k, j] && ncol(points) > seen[k, j]) {
      side <- c(-1.0, 1.0)[j]
      new <- points[, seq_len(ncol(points)) > seen[k, j], drop = FALSE]
      seen[k, j] <- ncol(points)
      width <- abs(limits[k, j] - sum(model$A[k, ] * top$par))
      w <- walks[[k]](side, limits[k, j], new, side * (as.vector(model$A[k, ] %*% new) - limits[k, j]) / width)
      if (!is.null(w$higher)) return(w)
      if (!is.null(w$points)) {
        moved <- moved || !isTRUE(abs(w$limit - limits[k, j]) < 1e-6 * width)
        limits[k, j] <- w$limit
        open[k, j] <- is.finite(w$limit) && !w$end
        points <- cbind(points, w$points)
      }
    }
    if (!moved) break
  }
  list(limits = limits)
}

# Function walk(side, limit, from, ahead) that finds a profile limit of coefficient k around the point `top`, or
# `higher`, a better point. With `limit`, a limit found before, the search goes on where the profile from the points in
# the columns of `from`, at the relative distances `ahead` beyond the limit, is higher
profile_walk <- function(model, k, top, cut, check = FALSE) {
  a <- model$A[k, ]
  v0 <- sum(a * top$par)
  block <- names(model$blocks)[vapply(model$blocks, function(b) k %in% b, NA)]
  range <- model$range[[block]]
  M <- switch(block, mean = model$X, dispersion = model$Z, zero = model$V)
  own <- length(model$blocks[[block]]) == 1L
  # A single coefficient has the range of its predictor
  lim <- c(-Inf, Inf)
  if (block == "shape") lim <- range else if (own) {
    off <- if (block == "mean") model$offset else 0.0
    x <- M[, 1L]
    lo <- (range[1L] - off) / x
    hi <- (range[2L] - off) / x
    lim <- c(max(pmin(lo, hi)[x != 0.0]), min(pmax(lo, hi)[x != 0.0]))
  }
  at <- plane_solver(model, k, a)
  dev <- function(s) 2.0 * (top$ll - s$ll)
  start <- list(par = top$par, v = v0, ll = top$ll, valid = TRUE, held = FALSE)
  here <- at(v0, list(start), wide = check)
  if (here$valid && dev(here) < -2.0 * higher_gain) return(list(higher = here))
  if (here$valid) start$hess <- here$hess

  # First step: a quarter of the Wald distance, at most a change of 1 in a predictor on a log scale
  z <- sqrt(cut)
  se <- tryCatch(sqrt(sum(a * solve_information(-start$hess, a))), error = function(e) NA_real_)
  identity <- (block == "dispersion" && identical(model$link.s, "identity")) ||
    (block == "shape" && isTRUE(model$identity_r))
  size <- if (block == "shape") 1.0 else max(abs(M[, match(k, model$blocks[[block]])]))
  most <- if (identity) model$unit else 1.0 / size
  # The change that moves the predictor of most rows by one unit, by which a limit is judged
  typical <- if (block == "shape") 1.0 else {
    x <- abs(M[, match(k, model$blocks[[block]])])
    stats::median(x[x > 0.0])
  }
  bulk <- if (identity) model$unit else 1.0 / typical
  h0 <- if (is.finite(se) && se > 0.0) 0.25 * z * se else most
  if (!identity) h0 <- min(h0, most)
  h_max <- if (block == "shape" && !identity && model$count) 3.0 else Inf

  # Size of a predictor on its way to a limit; one of log(phi) or logit(beta) is there much earlier
  grown <- if (model$count && block %in% c("dispersion", "shape")) 10.0 else 100.0

  points <- NULL
  ended <- FALSE
  keep <- function(s) points <<- cbind(points, as.vector(s$par))

  # Limit on one side. The points inside the interval are certain: a computed profile is never above the true one
  walk <- function(side, limit, from, ahead) {
    end <- if (side < 0) lim[1L] else lim[2L]
    inside <- start
    past <- list(start)
    if (!is.null(limit)) {
      # A few of the points beyond the limit, and the best of all of them once they are moved to it
      some <- function(i, n) i[unique(round(seq(1, length(i), length.out = min(n, length(i)))))]
      use <- which(ahead > 1e-3)
      use <- c(as.list(if (length(use)) some(use[order(ahead[use])], 4L)), list(some(seq_along(ahead), 40L)))
      tried <- lapply(use, function(i) at(limit, lapply(i, function(l) list(par = from[, l], v = NA_real_))))
      tried <- Filter(function(s) isTRUE(s$valid), tried)
      s <- if (length(tried)) tried[[which.max(vapply(tried, `[[`, 0, "ll"))]]
      if (is.null(s) || dev(s) > (1.0 - 1e-4) * cut) return(limit)
      if (dev(s) < -2.0 * higher_gain) return(list(higher = s))
      keep(s)
      inside <- s
      past <- c(past, list(s))
      h0 <- 0.05 * abs(limit - v0)
    }
    h <- h0
    # Distance to the closest point known to be outside the domain, and whether that point is beyond a numerical bound
    room <- Inf
    beyond <- TRUE
    crossed <- Inf
    higher_at <- 0L
    # Limit where the coefficient cannot go beyond the point s, whose deviance is below the cutoff
    edge <- function(s, numerical) {
      ended <<- TRUE
      if (!numerical && has_end(model, block)) return(domain_end(model, block, s$v))
      # A deviance that no longer grows over at least one unit of the predictor of most rows is that of a limit
      gone <- abs(s$v - v0)
      back <- at(s$v - side * max(gone / 2.0, bulk), c(list(s), past), wide = TRUE)
      if (!back$valid) return(NA_real_)
      grows <- dev(s) - dev(back)
      # From behind the estimate the deviance falls first
      if (gone < 2.0 * bulk) grows <- abs(grows)
      if (grows < 1e-3 * cut) side * Inf else NA_real_
    }
    for (step in seq_len(400L)) {
      v <- inside$v + side * min(h, h_max, room / 2.0)
      last <- side * (v - end) >= 0.0
      if (last) v <- end
      if (last && inside$v == end) return(edge(inside, end != 0.0))
      s <- at(v, list(inside))
      if (!s$valid) s <- at(v, past, wide = TRUE)
      if (!s$valid) {
        # No admissible point: the end of the parameter space or of the predictors is before v
        room <- abs(v - inside$v)
        beyond <- s$range
        if (room < 1e-8 * max(abs(inside$v - v0), h0)) return(edge(inside, s$range))
        next
      }
      if (dev(s) < -2.0 * higher_gain) return(list(higher = s))
      if (dev(s) <= cut) {
        keep(s)
        if (s$held) return(edge(s, TRUE))
        rate <- (sqrt(max(dev(s), 0.0)) - sqrt(max(dev(inside), 0.0))) / abs(s$v - inside$v)
        h <- min(2.0 * abs(s$v - inside$v), max(0.25 * z / max(rate, 1e-300), 0.25 * abs(s$v - inside$v)))
        if (is.finite(room)) room <- room - abs(s$v - inside$v)
        inside <- s
        if (room < 1e-8 * max(abs(s$v - v0), h0)) return(edge(s, beyond))
        past <- utils::tail(c(past, list(s)), 3L)
        # A law that stays the same while a predictor grows almost threefold is a limit
        far <- length(past) == 3L && side * s$v * typical > grown
        flat <- if (far) diff(range(vapply(past, `[[`, 0, "ll"))) else Inf
        if (flat < 1e-9 && abs(s$v - v0) > 2.9 * abs(past[[1L]]$v - v0)) return(side * Inf)
        next
      }
      # The deviance crosses the cutoff between `inside` and `outside`
      outside <- s
      before <- inside
      f <- function(s) sqrt(max(dev(s), 0.0)) - z
      fi <- f(inside)
      fo <- f(outside)
      kept <- 0L
      for (i in seq_len(100L)) {
        gap <- abs(outside$v - inside$v)
        if (gap <= 1e-7 * abs(outside$v - v0) || min(-f(inside), f(outside)) < 1e-8) break
        # Regula falsi that halves the weight of an end kept twice (Illinois); every fourth step bisects
        w <- if (i %% 4L == 0L) 0.5 else min(max(fi / (fi - fo), 0.01), 0.99)
        s <- at(inside$v + w * (outside$v - inside$v), list(inside, outside))
        if (!s$valid) return(NA_real_)
        if (dev(s) < -2.0 * higher_gain) return(list(higher = s))
        if (dev(s) <= cut) {
          inside <- s
          fi <- f(s)
          if (kept > 0L) fo <- fo / 2.0
          kept <- 1L
        } else {
          outside <- s
          fo <- f(s)
          if (kept < 0L) fi <- fi / 2.0
          kept <- -1L
        }
      }
      root <- if (-f(inside) < f(outside)) inside else outside
      if (root$held) {
        # The crossing is due to a numerical bound: the limit is that of the deviance where the bound becomes active
        lo <- start
        hi <- root
        for (i in seq_len(20L)) {
          s <- at((lo$v + hi$v) / 2.0, list(lo, hi))
          if (!s$valid) return(NA_real_)
          if (s$held) hi <- s else lo <- s
        }
        return(edge(hi, TRUE))
      }
      # The profile is continuous inside a domain without support changes: a jump there is a maximum that was lost
      limit <- if (!model$truncated && min(-f(inside), f(outside)) > 1e-3) NA_real_ else root$v
      s <- at(root$v, list(root, inside, outside, before, start), wide = TRUE)
      if (dev(s) < -2.0 * higher_gain) return(list(higher = s))
      if (s$valid && dev(s) < cut && (s$ll > root$ll + 1e-7 || dev(s) < (1.0 - 1e-5) * cut)) {
        # The profile is higher than the point outside: the interval goes on, unless it has ended here before
        if (abs(root$v - crossed) <= 1e-6 * abs(root$v - v0)) return(limit)
        crossed <- root$v
        # A profile that rises at every crossing, as in some fits that diverge, has no limit that can be computed
        higher_at <- higher_at + 1L
        if (higher_at > 8L) return(NA_real_)
        keep(s)
        inside <- s
        past <- utils::tail(c(past, list(s)), 3L)
        h <- 0.05 * abs(s$v - v0)
        next
      }
      return(limit)
    }
    NA_real_
  }
  function(side, limit = NULL, from = NULL, ahead = NULL) {
    points <<- NULL
    ended <<- FALSE
    r <- walk(side, limit, from, ahead)
    if (is.list(r)) r else list(limit = r, end = ended, points = points)
  }
}

# TRUE where the domain of the model can end at a finite value of a coefficient of the submodel `block`
has_end <- function(model, block) {
  # With a large r every s is in the domain
  (block == "shape" && isTRUE(model$mirrored)) || (block == "dispersion" &&
    (model$walls || (identical(model$link.s, "identity") && !length(model$blocks$shape))))
}

# Such an end v, found by the search, or NA where the model cannot end there
domain_end <- function(model, block, v) {
  # r >= 0, and phi (1 - beta) >= 1, which leaves a cone Z d >= 0 of dispersion coefficients, end at 0 only
  if (block == "shape" || model$count) return(if (abs(v) < 1e-6) 0.0 else NA_real_)
  # The domain of s is largest at p = 1/2
  if (isTRUE(model$centered)) v else NA_real_
}

# Solution x of info x = a, with directions without information held almost fixed
solve_information <- function(info, a) {
  d <- sqrt(pmax(abs(diag(info)), 1e-12))
  e <- eigen((info + t(info)) / 2.0 / outer(d, d), symmetric = TRUE)
  as.vector(e$vectors %*% (crossprod(e$vectors, a / d) / pmax(abs(e$values), 1e-8))) / d
}

# Domain of the models with linear walls around `par`, as G x + g >= 0 in the variables x = par[at], or their image `x`
# with inverse `back`; a list with one entry for each value of the mean coefficients that is tried
wall_forms <- function(model, par, middle = NULL) {
  b <- model$blocks$dispersion
  if (isTRUE(model$walls)) {
    # Z d >= log(1 + exp(eta.beta)), with this bound as a variable for the LKD
    h <- model$blocks$shape
    if (!length(h)) return(list(list(par = par, at = b, x = par[b], G = model$Z, g = numeric(nrow(model$Z)))))
    low <- log1p(exp(-30.0))
    return(list(list(par = par, at = c(b, h), x = c(par[b], max(log1p(exp(par[h])), low)),
                     G = rbind(cbind(model$Z, -1.0), c(numeric(length(b)), 1.0)), g = c(numeric(nrow(model$Z)), -low),
                     back = function(x) replace(x, length(x), log(expm1(x[length(x)]))),
                     to = function(v) log1p(exp(v)))))
  }
  if (!identical(model$link.s, "identity")) return(list())
  # min(p, q) + n s + r >= 0 for r >= 0, and min(p, q) + n s + (n - 1) r >= 0 for r < 0
  h <- model$blocks$shape
  rows <- model$size > 1
  n <- model$size[rows]
  Z <- n * model$Z[rows, , drop = FALSE]
  one <- rep(1.0, length(n))
  G <- if (!length(h)) Z else if (model$identity_r) rbind(cbind(Z, one), cbind(Z, n - 1.0)) else cbind(Z, one)
  if (length(h) && (!model$identity_r || model$mirrored)) G <- rbind(G, c(numeric(length(b)), 1.0))
  lapply(if (is.null(middle)) 0.0 else c(0.0, 0.5, 0.9, 1.0), function(t) {
    q <- par
    if (t > 0.0) q[model$blocks$mean] <- (1.0 - t) * par[model$blocks$mean] + t * middle
    prob <- mean_prob(as.vector(model$X %*% q[model$blocks$mean] + model$offset), model$link)
    m <- pmin(prob$p, prob$q)[rows]
    form <- list(par = q, at = c(b, h), x = q[c(b, h)], G = G, g = c(m, if (length(h) && model$identity_r) m))
    if (nrow(G) > length(form$g)) form$g <- c(form$g, 0.0)
    if (length(h) && !model$identity_r) {
      form$x[length(form$x)] <- exp(q[h])
      form$back <- function(x) replace(x, length(x), log(x[length(x)]))
      form$to <- exp
    }
    form
  })
}

# Points inside the domain `form` that keep a'par, or NULL where no such point exists: on the way from `par` to an inner
# point of the domain, the closest to `par` first
inner_points <- function(form, par, a) {
  w <- a[form$at]
  v <- sum(a * par) - sum(a[-form$at] * form$par[-form$at])
  x <- form$x
  n <- length(x)
  # The coefficient of a transformed variable is fixed alone
  last <- !is.null(form$to) && w[n] != 0.0
  if (last) v <- form$to(v / w[n]) * w[n]
  N <- diag(n)
  if (any(w != 0.0)) {
    k <- which.max(abs(w))
    N <- diag(n)[, -k, drop = FALSE]
    N[k, ] <- -w[-k] / w[k]
    x[k] <- x[k] + (v - sum(w * x)) / w[k]
  }
  s <- as.vector(form$G %*% x) + form$g
  # G (x + N u / t) + g > 0 with t > 0 is a homogeneous system in (u, t)
  H <- rbind(cbind(form$G %*% N, s), c(numeric(ncol(N)), 1.0))
  u <- if (all(is.finite(H))) positive_direction(unname(H))
  if (is.null(u)) return(NULL)
  y <- x + as.vector(N %*% u[-length(u)]) / u[length(u)]
  sy <- as.vector(form$G %*% y) + form$g
  out <- s < 0.0
  t <- if (any(out)) max(-s[out] / (sy[out] - s[out])) else 0.0
  lapply(c(1e-3, 0.03, 0.2, 0.5, 1.0), function(h) {
    x <- x + (t + (1.0 - t) * h) * (y - x)
    replace(form$par, form$at, if (is.null(form$back)) x else form$back(x))
  })
}

# `par` moved a little into the domain when it lies on a wall, where the search cannot start, or NULL when it does not
off_wall <- function(model, par, a) {
  form <- wall_forms(model, par)
  if (!length(form)) return(NULL)
  # The first rows of G are the walls
  form <- form[[1L]]
  rows <- seq_len(if (model$count) nrow(model$Z) else sum(model$size > 1) * (1L + isTRUE(model$identity_r)))
  slack <- (as.vector(form$G %*% form$x) + form$g)[rows]
  points <- if (length(slack) && isTRUE(min(slack) < 1e-7)) inner_points(form, par, a)
  if (length(points)) points[[1L]]
}

# Function at(v, from, wide) that maximizes the log-likelihood with coefficient k at v, a'par = v, from the known
# solutions `from`; wide = TRUE adds starts far from them
plane_solver <- function(model, k, a) {
  p <- length(a)
  pivot <- which.max(abs(a))
  fixed <- function(b) length(b) == 1L && b == k
  onto <- function(par, v) {
    par[pivot] <- 0.0
    replace(par, pivot, (v - sum(a * par)) / a[pivot])
  }
  # Directions on the plane that change only the coefficients b
  within <- function(b) {
    if (all(a[b] == 0.0)) return(diag(p)[, b, drop = FALSE])
    free <- setdiff(b, pivot)
    N <- diag(p)[, free, drop = FALSE]
    N[pivot, ] <- -a[free] / a[pivot]
    N
  }
  # Directions on the plane that raise every predictor of a submodel
  lift <- function(M, b) {
    if (!length(b) || fixed(b)) return(NULL)
    N <- within(b)
    S <- M %*% N[b, , drop = FALSE]
    u <- constant_coef(S)
    if (is.null(u)) {
      u <- positive_direction(S)
      # One that raises some rows far more than others is a slope and does not set a level
      if (!is.null(u) && min(S %*% u) < 0.1 * max(S %*% u)) u <- NULL
    }
    if (!is.null(u)) as.vector(N %*% u)
  }
  up_mean <- lift(model$X, model$blocks$mean)
  up_disp <- lift(model$Z, model$blocks$dispersion)
  up_zero <- lift(model$V, model$blocks$zero)
  shape <- if (length(model$blocks$shape) && !fixed(model$blocks$shape)) model$blocks$shape
  middle <- model$middle

  # `par` on the plane with the predictors that are on or beyond a numerical bound taken back inside, or NULL when none
  # is: the coefficients of the other rows can then change while a diverging predictor stays at its limit
  drawn <- function(par) {
    out <- NULL
    for (s in list(list("mean", model$X, model$offset), list("dispersion", model$Z, 0.0), list("zero", model$V, 0.0))) {
      b <- model$blocks[[s[[1L]]]]
      if (!length(b) || fixed(b) || !all(is.finite(par))) next
      eta <- as.vector(s[[2L]] %*% par[b]) + s[[3L]]
      lim <- model$range[[s[[1L]]]] * (1.0 - 1e-6)
      if (all(eta > lim[1L] & eta < lim[2L])) next
      N <- within(b)
      S <- s[[2L]] %*% N[b, , drop = FALSE]
      change <- pmin(pmax(eta, 0.95 * lim[1L]), 0.95 * lim[2L]) - eta
      # The other rows keep their predictors
      w <- ifelse(change == 0.0, 1e4, 1.0)
      u <- qr.coef(qr(w * S), w * change)
      if (all(is.finite(u)) && all(abs(S %*% u)[change == 0.0] < 1e-3)) out <- par <- par + as.vector(N %*% u)
    }
    out
  }
  all_drawn <- function(points) Filter(Negate(is.null), lapply(points, drawn))

  move <- function(par, u, t) if (is.null(u)) NULL else par + t * u
  # Change that takes the median predictor of a submodel to `level`
  gap <- function(par, M, b, level) level - stats::median(M %*% par[b])
  # Points close to the edge of the domain that keep the shape
  edges <- function(par) {
    form <- wall_forms(model, par)[[1L]]
    n <- length(form$at)
    s <- as.vector(form$G %*% form$x) + form$g
    if (is.null(up_disp)) return(NULL)
    u <- as.vector(form$G[, -n, drop = FALSE] %*% up_disp[model$blocks$dispersion])
    if (any(u > 0.0)) list(move(par, up_disp, max((-s / u)[u > 0.0]) + 0.01 * model$unit))
  }
  # `par` with the predictor of the submodel b given by one covariate, so steep that only the rows at one end of it, a
  # single one, a few, half or all of them, are within 8 of the largest predictor, as far as the bounds `range` allow.
  # This one is at `level`; with level = NULL the rows of that end have positive and the others negative predictors,
  # also where that end holds all rows before the first one of `other`
  tilted <- function(par, M, b, up, level, range, other = NULL) {
    out <- list()
    if (length(b) < 2L) return(out)
    v <- sum(a * par)
    flat <- onto(replace(par, b, 0.0), v)
    base <- as.vector(M %*% flat[b])
    for (j in seq_along(b)) for (side in c(-1.0, 1.0)) {
      u <- onto(replace(par, b, replace(numeric(length(b)), j, side)), v) - flat
      rise <- as.vector(M %*% u[b])
      x <- sort(unique(rise), decreasing = TRUE)
      n <- length(x)
      if (n < 2L) next
      # Largest slope that the bounds allow
      room <- if (is.null(up)) {
        min((ifelse(rise > 0.0, range[2L], range[1L]) - base)[rise != 0.0] / rise[rise != 0.0])
      } else {
        (if (is.null(level)) min(abs(range)) else min(level) - range[1L]) / (x[1L] - x[n])
      }
      m <- ceiling(c(1, sqrt(n), n / 2))
      if (any(other)) m <- c(m, max(1, sum(x > max(rise[other]))))
      m <- unique(m)
      steep <- if (is.null(level)) 8.0 / (x[m] - x[pmin(2 * m, n)]) else 8.0 / (x[1L] - x[pmin(c(m, n - 1) + 1, n)])
      at <- if (is.null(level)) (x[m] + x[pmin(m + 1, n)]) / 2.0
      for (i in which(is.finite(steep) & !duplicated(steep))) {
        h <- min(steep[i], 0.9 * room)
        q <- flat + h * u
        to <- if (is.null(level)) max(M %*% q[b]) - h * (x[1L] - at[i]) else max(M %*% q[b]) - level
        out <- c(out, if (is.null(up)) list(q) else lapply(to, function(l) move(q, up, -l)))
      }
      # Where the plane fixes the level, the slope takes the end row to it
      if (is.null(up)) {
        h <- (c(level, if (is.null(level)) 2.0) - base[which.max(rise)]) / x[1L]
        for (h in h[is.finite(h) & h > 0.0]) out <- c(out, list(flat + h * u))
      }
    }
    out
  }
  # `q` with r changed so that s + r / 2, on which the spread of the QPD-II depends most, stays that of `par`
  same_spread <- function(q, par) {
    if (is.null(q) || !isTRUE(model$identity_r) || !length(shape) || model$link.s == "identity") return(q)
    level <- function(par) stats::median(exp(pmin(model$Z %*% par[model$blocks$dispersion], 5.0)))
    # s changes by about 0.4 / size times the change of exp(predictor), or by all of it with the log link
    change <- (level(par) - level(q)) * if (model$link.s == "log") 1.0 else 0.4 * model$unit
    replace(q, shape, max(q[shape] + 2.0 * change, min(q[shape], 0.01 * model$unit)))
  }
  # Points around `par` that can lie in the basin of another local maximum
  around <- function(par) {
    out <- list()
    add <- function(q, name = "") if (!is.null(q)) out <<- c(out, stats::setNames(list(q), name))
    for (t in c(-1.0, -0.2, 0.2, 1.0)) if (!identical(model$link.s, "identity")) add(move(par, up_disp, t))
    # Smaller and larger effects of the dispersion covariates around the same mean predictor
    b <- model$blocks$dispersion
    if (!is.null(up_disp) && ncol(model$Z) > 1L) for (h in c(0.0, 0.3, 2.0)) {
      q <- replace(par, b, h * par[b])
      add(move(q, up_disp, gap(q, model$Z, b, stats::median(model$Z %*% par[b]))))
    }
    # Levels of a predictor that is on its way to a limit
    logs <- model$family %in% c("NB1", "QBD2", "QPD2") && !identical(model$link.s, "identity")
    if (logs) for (l in c(-5.0, -2.0, 0.5)) add(move(par, up_disp, gap(par, model$Z, model$blocks$dispersion, l)))
    # A constant predictor of s, where covariates of s can have taken it to a limit in some rows
    if (logs && !model$count && ncol(model$Z) > 1L) for (l in c(-5.0, -2.5)) {
      q <- replace(par, model$blocks$dispersion, 0.0)
      q <- move(q, up_disp, gap(q, model$Z, model$blocks$dispersion, l))
      add(q, "constant")
      if (!is.null(q) && length(shape) && model$identity_r) {
        for (e in c(-0.3, 0.01)) add(replace(q, shape, e * model$unit), "constant")
      }
    }
    # The dispersion of the rows at one end of a covariate, while the others go to a limit
    if (logs || model$truncated) {
      for (q in tilted(par, model$Z, model$blocks$dispersion, up_disp, if (model$count) 0.0 else c(0.0, 3.0),
                      model$range$dispersion)) {
        add(same_spread(q, par), "slope")
      }
    }
    # With a cap an LKD can tend to a law on the ends of the support, where phi and mu diverge together
    if (isTRUE(model$capped) && !is.null(up_disp) && !is.null(up_mean)) for (l in c(12.0, 17.0, 22.0)) {
      q <- move(par, up_disp, gap(par, model$Z, model$blocks$dispersion, 29.0))
      add(move(q, up_mean, gap(q, model$X, model$blocks$mean, l)), "constant")
    }
    # Other effects of the covariates of the mean around the same level
    if (!is.null(up_mean) && ncol(model$X) > 1L) for (h in c(0.0, 0.5, 2.0, 4.0)) {
      q <- replace(par, model$blocks$mean, h * par[model$blocks$mean])
      add(move(q, up_mean, gap(q, model$X, model$blocks$mean, stats::median(model$X %*% par[model$blocks$mean]))))
    }
    # p = 1/2, where the domain of s and r is largest
    if (!is.null(middle)) add(replace(par, model$blocks$mean, middle))
    for (q in tilted(par, model$V, model$blocks$zero, up_zero, NULL, model$range$zero, model$positive)) add(q, "slope")
    # Opposite and no effects of the covariates of the zero inflation, with the same largest predictor
    if (!is.null(up_zero) && ncol(model$V) > 1L) for (h in c(-1.0, 0.0)) {
      q <- replace(par, model$blocks$zero, h * par[model$blocks$zero])
      add(move(q, up_zero, max(model$V %*% par[model$blocks$zero]) - max(model$V %*% q[model$blocks$zero])))
    }
    if (!is.null(up_zero)) for (l in c(-3.0, 0.0)) add(move(par, up_zero, gap(par, model$V, model$blocks$zero, l)))
    if (model$count && length(shape)) {
      # As beta -> 1 the local maxima follow each other at steps of about 1 of its logit
      onward <- if (par[shape] > 1.0 && par[shape] < 27.0) par[shape] + c(-1.0, 1.0, 2.5)
      for (b in c(-30.0, -2.5, -0.8, 0.2, 1.2, 3.0, onward)) {
        q <- replace(par, shape, b)
        add(q)
        # s is the change of log(1 - beta): phi (1 - beta) is kept, or the law as beta -> 1
        s <- log1p(exp(par[shape])) - log1p(exp(b))
        add(move(q, up_disp, -s))
        if (!is.null(up_mean)) add(move(move(q, up_mean, s / 2.0), up_disp, s))
      }
    }
    if (!model$count) {
      if (identical(model$link.s, "identity")) {
        for (t in c(-1.0, -0.2, 0.2, 1.0)) add(move(par, up_disp, t * model$unit))
      }
      if (length(shape)) {
        r <- par[shape]
        levels <- if (model$identity_r) {
          c(c(-1.0, -0.1, 0.01, 0.1, 1.0, 5.0, 15.0) * model$unit, c(0.3, 0.7, 1.5, 4.0, 20.0) * r)
        } else {
          c(c(-6.0, -2.0, 2.0) + r, log(c(0.01, 0.1, 0.4, 1.0, 5.0) * model$unit))
        }
        # Laws with r < 0 and s near -r, a basin of their own under the links with s >= 0
        if (logs && model$identity_r) for (e in c(abs(r), 0.5 * model$unit, 1.5 * model$unit)) if (e > 0.0) {
          l <- if (model$link.s == "log") log(e) else c(-1.0, 0.5)
          for (g in gap(par, model$Z, model$blocks$dispersion, l)) add(move(replace(par, shape, -e), up_disp, g))
        }
        for (e in levels) {
          add(replace(par, shape, e))
          # The law changes little along s + r / 2
          if (model$identity_r && identical(model$link.s, "identity")) {
            add(move(replace(par, shape, e), up_disp, (r - e) / 2.0))
          }
          # The edge of the domain of s for a larger r
          if (identical(model$link.s, "identity") && e > r) for (q in edges(replace(par, shape, e))) add(q)
        }
      }
    }
    out
  }
  # Points moved until the observed counts are inside the support or the law is inside its domain
  repaired <- function(par) {
    out <- unlist(lapply(wall_forms(model, par, middle), inner_points, par = par, a = a), recursive = FALSE)
    for (t in 2^(-6:5)) {
      out <- c(out, list(move(par, up_disp, if (identical(model$link.s, "identity")) t * model$unit else t)))
      if (model$count) out <- c(out, list(move(par, up_mean, t)))
      if (model$count && length(shape)) out <- c(out, list(replace(par, shape, max(-30.0, par[shape] - t))))
    }
    if (!is.null(middle)) for (t in c(0.0, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0)) {
      q <- par
      q[model$blocks$mean] <- (1.0 - t) * par[model$blocks$mean] + t * middle
      out <- c(out, list(q), lapply(2^(-6:3), function(h) move(q, up_disp, h * model$unit)))
      # A larger r widens the domain of s
      if (length(shape)) out <- c(out, lapply(2^(-4:7) * model$unit, function(r) {
        replace(q, shape, if (model$identity_r) r else log(r))
      }))
    }
    Filter(Negate(is.null), out)
  }

  function(v, from, wide = FALSE) {
    point <- function(q) {
      q <- onto(q, v)
      if (!all(is.finite(q))) return(list(valid = FALSE, range = TRUE))
      f <- model$run(q, a, v, 0L)
      f$start <- q
      f
    }
    far_point <- function(q) {
      q <- onto(q, v)
      if (model$count && !isTRUE(max(model$X %*% q[model$blocks$mean] + model$offset) <= model$top)) {
        return(list(valid = FALSE, range = TRUE))
      }
      point(q)
    }
    usable <- function(fits) Filter(function(f) isTRUE(f$valid) && is.finite(f$ll), fits)
    near <- list()
    for (s in from) {
      near <- c(near, list(s$par))
      if (!is.null(s$hess) && !is.na(s$v) && s$v != v && all(is.finite(s$hess))) {
        d <- tryCatch(solve_information(-s$hess, a), error = function(e) NULL)
        if (!is.null(d) && sum(a * d) > 0.0) near <- c(near, list(s$par + d * (v - s$v) / sum(a * d)))
      }
    }
    tried <- lapply(near, point)
    ok <- usable(tried)
    if (!length(ok)) {
      more <- unlist(lapply(near, function(q) repaired(onto(q, v))), recursive = FALSE)
      tried <- c(tried, lapply(more, far_point))
      ok <- usable(c(tried, lapply(all_drawn(c(lapply(near, onto, v = v), more)), far_point)))
    }
    if (!length(ok)) return(list(valid = FALSE, range = all(vapply(tried, function(f) isTRUE(f$range), NA)), v = v))
    ok <- ok[order(-vapply(ok, `[[`, 0, "ll"))]
    ends <- unlist(lapply(utils::head(ok, if (length(from) > 1L) 2L else 1L), function(f) {
      # A solution on a wall is a start only when moved away from it
      starts <- Filter(Negate(is.null), list(f$start, off_wall(model, f$start, a)))
      usable(lapply(starts, function(q) model$run(q, a, v)))
    }), recursive = FALSE)
    best <- ends[[which.max(vapply(ends, `[[`, 0, "ll"))]]
    if (wide && p > 1L) for (i in 1:3) {
      far <- c(around(as.vector(best$par)), if (i == 1L) near)
      # The estimate, moved into the domain where the plane takes it out
      if (i == 1L && !isTRUE(point(from[[length(from)]]$par)$valid)) {
        far <- c(far, repaired(onto(from[[length(from)]]$par, v)))
      }
      if (model$truncated) far <- c(far, truncated_starts(best))
      far <- usable(lapply(far, function(q) {
        q <- onto(q, v)
        inner <- if (all(is.finite(q))) off_wall(model, q, a)
        far_point(if (is.null(inner)) q else inner)
      }))
      # Short runs rank the starts
      far <- lapply(far, function(f) model$run(f$start, a, v, 8L))
      far <- far[order(-vapply(far, `[[`, 0, "ll"))]
      # The best different ones go on: six of all, and four of each kind that leaves a limit, which are slow at first
      ll <- vapply(far, `[[`, 0, "ll")
      different <- function(among, n) {
        out <- integer(0)
        for (j in among) if (length(out) < n && all(abs(c(best$ll, ll[out]) - ll[j]) >= 1e-5)) out <- c(out, j)
        out
      }
      first <- unique(c(different(seq_along(far), 6L), different(which(names(far) == "constant"), 4L),
                        different(which(names(far) == "slope"), 4L)))
      ends <- c(ends, lapply(far[first], function(f) model$run(as.vector(f$par), a, v)))
      top <- ends[[which.max(vapply(ends, `[[`, 0, "ll"))]]
      gain <- top$ll - best$ll
      best <- top
      if (gain < 1e-8) break
    }
    best$par <- as.vector(best$par)
    best$v <- v
    best
  }
}

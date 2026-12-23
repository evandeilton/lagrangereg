# Internal helpers shared by lkdreg() and qpdreg(): selection among starts,
# convergence messages and Wald covariance matrices.

# Text for each convergence code (see lagrangereg.control)
convergence_message <- function(code, at.bound = FALSE) {
  if (code == 7L && isTRUE(as.logical(at.bound))) {
    return(paste("linear predictor held at its numerical bound, where the log-likelihood",
                 "still increases: the value is not the supremum"))
  }
  switch(as.character(code),
    "0" = "interior maximum: positive definite information and negligible predicted gain",
    "1" = "iteration limit reached before convergence",
    "2" = "inadmissible starting value",
    "3" = "no further progress at a point where stationarity could not be verified",
    "4" = "maximum on a wall of the parameter domain",
    "5" = "maximum at a support change, where the log-likelihood is not differentiable",
    "6" = "stationary point with singular information (flat direction)",
    "7" = "supremum approached as a parameter runs to the edge of the parameter space",
    "unknown convergence code"
  )
}

# Best admissible fit; among log-likelihoods tied up to 5e-9 the most informative code wins
pick_fit <- function(fits) {
  fits <- Filter(function(f) isTRUE(f$valid), fits)
  if (!length(fits)) {
    stop("No admissible starting value was found (convergence code 2).", call. = FALSE)
  }
  ll <- vapply(fits, `[[`, 0, "ll")
  code <- vapply(fits, function(f) as.integer(f$convergence), 0L)
  tied <- which(ll >= max(ll) - 5e-9)
  rank <- match(code[tied], c(0L, 7L, 4L, 5L, 6L, 3L, 1L))
  fits[[tied[order(rank, -ll[tied])[1L]]]]
}

# Solution at the optimum e of a submodel. When a fit of the larger model ends at the same maximum
# (log-likelihood within 1e-6 and equal parameters except those without standard errors), its code
# and information describe the point; otherwise stationarity is not verified (code 3).
at_nested <- function(e, fits, wall = NULL) {
  fits <- Filter(function(f) {
    if (!isTRUE(f$valid) || f$ll < e$ll - 1e-6 || f$convergence %in% c(1L, 3L)) return(FALSE)
    keep <- !as.logical(f$affected)
    all(abs(as.vector(f$par) - as.vector(e$par))[keep] < 1e-3)
  }, fits)
  if (!length(fits)) {
    if (!is.null(wall)) return(wall_solution(e, wall))
    e$convergence <- 3L
    return(e)
  }
  f <- fits[[which.max(vapply(fits, `[[`, 0, "ll"))]]
  f$par <- e$par
  f$ll <- e$ll
  f
}

# Optimality of a NB1 solution as a point of the LKD wall c = log(phi) + log(1 - beta) = 0, where it
# maximizes the log-likelihood along the wall. It is a maximum over c >= 0 when score = -mult * dc
# with mult > 0. wall: positions of the log(phi) and eta.beta parameters.
wall_solution <- function(e, wall) {
  g <- as.vector(e$grad)
  b <- plogis(e$par[wall[2L]])
  dc <- numeric(length(g))
  dc[wall] <- c(1.0, -b)
  mult <- -sum(g * dc) / sum(dc^2)
  rest <- (g + mult * dc) / sqrt(pmax(abs(diag(e$hess)), 1e-6))
  e$convergence <- 3L
  if (mult > 0.0 && max(abs(rest)) < 1e-4) {
    e$convergence <- 4L
    e$affected[wall] <- 1L
    # Hessian of the Lagrangian with a large curvature across the wall
    H <- e$hess
    H[wall[2L], wall[2L]] <- H[wall[2L], wall[2L]] - mult * b * (1.0 - b)
    e$hess.wall <- H - 1e6 * max(1.0, abs(diag(H))) * tcrossprod(dc)
  }
  e
}

# Best fit over the starting values, never below the exact nested solutions.
# starts: parameter vectors in the interior; nested: optima of the submodels written as parameter
# vectors of this model; run(par, maxit) calls the engine, and maxit = 0 only evaluates.
# With screen > 0 every start gets that many iterations, and only the three best distinct points
# that have not converged are continued.
# quick, for expensive likelihoods: starts whose submodel (attribute "base", its log-likelihood) is
# more than 5 below the best one are skipped, the others run in the order of their initial
# log-likelihood, and the search ends when two runs reach the same best value. Starts with the
# attribute "keep" always run.
best_fit <- function(starts, nested, run, screen = 0L, quick = FALSE) {
  at <- lapply(nested, run, maxit = 0L)
  ll <- vapply(at, function(f) if (isTRUE(f$valid)) f$ll else -Inf, 0)
  # 0 is the supremum of the log-likelihood of counts: nothing is left to gain
  if (any(ll > -1e-9)) return(at[[which.max(ll)]])
  if (quick) {
    base <- vapply(starts, function(s) max(attr(s, "base"), -Inf), 0)
    known <- is.finite(base)
    starts <- starts[!known | base >= max(base) - 5.0]
    keep <- vapply(starts, function(s) isTRUE(attr(s, "keep")), NA)
    at0 <- vapply(starts, function(s) {
      f <- run(s, maxit = 0L)
      if (isTRUE(f$valid)) f$ll else -Inf
    }, 0)
    fits <- list()
    agreed <- FALSE
    for (k in order(-at0)) {
      if (agreed && !keep[k]) next
      fits <- c(fits, Filter(function(f) isTRUE(f$valid), list(run(starts[[k]]))))
      val <- vapply(fits, `[[`, 0, "ll")
      done <- !vapply(fits, function(f) f$convergence %in% c(1L, 3L), NA)
      agreed <- length(val) > 1L && max(val) >= max(ll, -Inf) - 1e-6 && sum(done & val > max(val) - 1e-6) >= 2L
    }
  } else if (screen > 0L && length(starts) > 3L) {
    fits <- Filter(function(f) isTRUE(f$valid), lapply(starts, run, maxit = screen))
    fits <- fits[order(-vapply(fits, `[[`, 0, "ll"))]
    open <- vapply(fits, function(f) f$convergence %in% c(1L, 3L), NA)
    seen <- numeric(0)
    for (k in which(open)) {
      if (length(seen) == 3L) break
      if (any(abs(seen - fits[[k]]$ll) < 1e-6)) next
      seen <- c(seen, fits[[k]]$ll)
      fits[[k]] <- run(as.vector(fits[[k]]$par), warm = TRUE)
    }
    # An unfinished screening run is not a solution
    fits <- Filter(function(f) f$convergence != 1L || length(fits) == 1L, fits)
  } else {
    fits <- lapply(starts, run)
  }
  if (length(nested)) {
    top <- function(fits) max(-Inf, vapply(fits, function(f) if (isTRUE(f$valid)) f$ll else -Inf, 0))
    for (k in order(-ll)) {
      if (ll[k] <= top(fits) + 1e-9) break
      fits <- c(fits, list(run(nested[[k]])))
      if (ll[k] > top(fits) + 1e-9) {
        # The nested solution itself is the best point known
        fits <- c(fits, list(at_nested(at[[k]], fits, attr(nested[[k]], "wall"))))
      }
    }
  }
  pick_fit(fits)
}

# Coefficients b with M b = 1, or NULL when the constant is not in the column space of M
constant_coef <- function(M) {
  b <- qr.coef(qr(M), rep(1.0, nrow(M)))
  b[is.na(b)] <- 0.0
  if (max(abs(M %*% b - 1.0)) < 1e-8) unname(b) else NULL
}

# Control list updated with the control arguments given in `...`; other arguments are an error
merge_control <- function(control, dots) {
  # A plain list may hold only some of the control parameters
  if (!inherits(control, "lagrangereg.control")) control <- do.call(lagrangereg.control, as.list(control))
  if (!length(dots)) return(control)
  known <- names(formals(lagrangereg.control))
  nm <- names(dots)
  if (is.null(nm)) nm <- rep("", length(dots))
  bad <- !nm %in% known
  if (any(bad)) {
    stop("Unknown argument(s) in `...`: ",
         paste(ifelse(nzchar(nm[bad]), nm[bad], "<unnamed>"), collapse = ", "), ".", call. = FALSE)
  }
  control[nm] <- NULL
  do.call(lagrangereg.control, c(unclass(control), dots))
}

# Success probability and its complement, each computed without cancellation
mean_prob <- function(eta, link) {
  switch(link,
    logit = list(p = plogis(eta), q = plogis(-eta)),
    probit = list(p = pnorm(eta), q = pnorm(-eta)),
    cloglog = list(p = -expm1(-exp(eta)), q = exp(-exp(eta))),
    cauchit = list(p = pcauchy(eta), q = pcauchy(-eta))
  )
}

# Inverse of the information matrix of a fit, with NA for the parameters whose standard error is
# undefined. Parameters at a limit or in a flat direction are fixed before the inversion; on a wall
# the curvature across the wall is added, so the others get the covariance along the wall.
# With `meat`, the cross-product of the observation scores, the result is the sandwich
# info^{-1} meat info^{-1}.
wald_vcov <- function(info, wald, meat = NULL) {
  p <- nrow(info)
  out <- matrix(NA_real_, p, p, dimnames = dimnames(info))
  if (!wald$code %in% c(0L, 4L, 6L, 7L)) return(out)
  if (wald$code == 4L) info <- info + wald$wall.curvature
  keep <- !wald$dropped
  A <- info[keep, keep, drop = FALSE]
  d <- sqrt(abs(diag(A)))
  inv <- tryCatch(chol2inv(chol(A / outer(d, d))) / outer(d, d), error = function(e) NULL)
  if (is.null(inv)) return(out)
  if (!is.null(meat)) {
    inv <- inv %*% meat[keep, keep, drop = FALSE] %*% inv
    inv <- (inv + t(inv)) / 2
  }
  out[keep, keep] <- inv
  out[wald$affected, ] <- NA_real_
  out[, wald$affected] <- NA_real_
  out
}

# Convergence information of an engine fit in the form used by wald_vcov()
wald_info <- function(fit) {
  list(
    code = as.integer(fit$convergence),
    affected = as.logical(fit$affected),
    dropped = as.logical(fit$dropped),
    wall.curvature = if (length(fit$hess.wall)) fit$hess - fit$hess.wall else NULL
  )
}

# Warn when the returned point is not a maximum
warn_not_converged <- function(fit) {
  if (fit$convergence %in% c(1L, 3L)) {
    warning("The optimizer did not converge (code ", fit$convergence, "): ",
            convergence_message(fit$convergence, fit$at.bound), ".", call. = FALSE)
  }
}

# Counts and probabilities of a bounded fit, with y and p replaced by n - y and 1 - p where p is
# within 1e-6 of 1: P(y | n, p, s, r) = P(n - y | n, 1 - p, s, r), and 1 - p keeps its precision
small_tail <- function(object) {
  prob <- mean_prob(object$linear.predictors, object$link)
  m <- prob$q < 1e-6
  list(y = ifelse(m, object$size - object$y, object$y),
       prob = pmax(ifelse(m, prob$q, prob$p), 1e-130), mirrored = m)
}

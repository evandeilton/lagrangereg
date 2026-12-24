# Internal helpers shared by lkdreg() and qpdreg(): selection among starts,
# convergence messages and Wald covariance matrices.

# Text for each convergence code (see lagrangereg.control)
convergence_message <- function(code, at.bound = FALSE) {
  if (code == 7L && isTRUE(as.logical(at.bound))) {
    return(paste("linear predictor held at its numerical bound: the value is the",
                 "log-likelihood there, at or slightly below the supremum"))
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
  # A flat direction in several parameters is a ridge that contains the limits tied with it
  ridge <- vapply(fits[tied], function(f) f$convergence == 6L && sum(f$affected) > 1L, NA)
  rank[ridge] <- 1.5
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

# Largest value among the fits with a verified maximum, codes 0 and 5
verified <- function(fits) {
  ok <- vapply(fits, function(f) f$convergence %in% c(0L, 5L), NA)
  max(-Inf, vapply(fits[ok], `[[`, 0, "ll"))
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
# onward: a function that returns further starts around the best fit, for likelihoods with many local
# maxima; they are run again around each better one.
best_fit <- function(starts, nested, run, screen = 0L, quick = FALSE, onward = NULL) {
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
      fits[[k]] <- run(as.vector(fits[[k]]$par), warm = TRUE, known = verified(fits))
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
  best <- pick_fit(fits)
  # For large totals only a kink, where local maxima are common, is worth more starts. Each of the two
  # runs takes at most the iterations already spent: the search is at most three times as long.
  if (quick && !identical(as.integer(best$convergence), 5L)) onward <- NULL
  if (!is.null(onward)) {
    spent <- max(20L, sum(vapply(fits, function(f) as.integer(f$iterations), 0L)))
    for (k in if (quick) 1L else 1:3) {
      more <- if (quick) lapply(onward(best), run, maxit = spent) else lapply(onward(best), run, known = verified(list(best)))
      more <- Filter(function(f) isTRUE(f$valid), more)
      if (!length(more)) break
      f <- pick_fit(more)
      # A better point where the iterations ran out is followed to its maximum
      if (quick && f$convergence == 1L && f$ll > best$ll + 1e-8) f <- run(as.vector(f$par), warm = TRUE)
      # At equal values the first fit stays: a ridge may lead from it to the edge of the domain
      gain <- f$ll - best$ll
      if (gain > 1e-8 || (gain > -5e-9 && best$convergence %in% c(1L, 3L))) best <- f
      if (gain <= 1e-8) break
    }
  }
  best
}

# Starts around a fit of the truncated law, where support changes separate local maxima:
# the points one standard error away on both sides along the direction with the least information.
truncated_starts <- function(fit) {
  p <- as.vector(fit$par)
  H <- -(fit$hess + t(fit$hess)) / 2
  out <- list()
  if (all(is.finite(H)) && length(p) > 1L) {
    D <- sqrt(pmax(abs(diag(H)), 1e-8 * max(abs(diag(H))), 1e-12))
    e <- eigen(H / outer(D, D), symmetric = TRUE)
    j <- which.min(abs(e$values))
    v <- e$vectors[, j] / D / sqrt(max(abs(e$values[j]), 1e-12))
    # The predictors act on an exponential scale
    v <- v * min(1.0, 2.0 / max(abs(v)))
    out <- list(p + v, p - v)
  }
  out
}

# Maximum of the limit law of the LKD as beta -> 1, for counts up to 2. With e = sqrt(1 - beta),
# mu = 2 u e and phi = 4 e^2 (1 + 2 k e), the truncated law tends as e -> 0 to the law on {0, 1, 2} with
# P(1) / P(0) = u and P(2) / P(1) = max(u + k, 0) / 2, up to terms of order e; log(u) = X g + offset, k = Z d.
# Its maximum is a value that the log-likelihood approaches but does not attain.
# fits: LKD parameter vectors whose laws give starts; best: a maximum already known.
limit_maximum <- function(pars, y, X, Z, offset, up, control, best = NULL) {
  px <- ncol(X)
  pz <- ncol(Z)
  g0 <- NULL
  starts <- list()
  for (p in pars) {
    beta <- plogis(p[px + pz + 1L])
    if (!(beta > 1e-12 && beta < 1.0)) next
    # Exact odds of the law: P(1) / P(0) = mu w e^(b psi), 2 P(2) / P(1) - P(1) / P(0) = (2 b + beta) e^(b psi)
    w <- sqrt((1.0 - beta) / exp(as.vector(Z %*% p[px + seq_len(pz)])))
    b <- 1.0 - beta - w
    bpsi <- b * log1p(-beta) / beta
    g <- qr.coef(qr(X), as.vector(X %*% p[seq_len(px)]) + log(w) + bpsi)
    k <- qr.coef(qr(Z), (2.0 * b + beta) * exp(bpsi))
    if (all(is.finite(g), is.finite(k)) && max(abs(k)) < 1e4) starts <- c(starts, list(list(g, k)))
  }
  if (is.null(best)) {
    # Mean odds, with dispersion slopes of both signs: the maximum may keep the count 2 for few rows only
    odds <- log(max(mean(y > 0), 0.05) / max(mean(y == 0), 0.05))
    g <- qr.coef(qr(X), rep(odds, nrow(X)) - offset)
    if (!all(is.finite(g))) return(NULL)
    starts <- c(starts, list(list(g, up)))
    for (j in which(apply(Z, 2, function(z) diff(range(z)) > 0))) {
      for (slope in c(-100, -10, -1, 1, 10, 100) / sd(Z[, j])) {
        starts <- c(starts, list(list(g, replace(0.0 * up, j, slope))))
      }
    }
  }
  for (s in starts) {
    # The observed counts 2 stay inside the support
    u <- exp(as.vector(X %*% s[[1L]] + offset))
    low <- (u + as.vector(Z %*% s[[2L]]))[y == 2]
    k <- s[[2L]] + up * max(0.0, 0.05 - min(low))
    f <- lkd_limit_cpp(c(s[[1L]], k), y, X, Z, offset, control$maxit, control$reltol, control$gradtol)
    if (isTRUE(f$valid) && (is.null(best) || f$ll > best$ll + 1e-10)) best <- f
  }
  best
}

# LKD parameters at eta.beta = eta of a maximum of the limit law. e uses 1 - beta as the engine rounds it.
limit_point <- function(limit, px, up, mean1, eta = 30.0) {
  e <- sqrt(1.0 - 1.0 / (1.0 + exp(-eta)))
  g <- limit$par[seq_len(px)]
  c(g + mean1 * log(2.0 * e), up * log(4.0 * e^2) + 2.0 * e * limit$par[-seq_len(px)], eta)
}

# Best of a fit and the limit law. When the limit is higher, the fit moves to eta.beta = 30 with code 7. A
# fit without a verified maximum below the limit also has code 7: the log-likelihood goes on increasing.
# Where k diverges, 2 k e is not small at eta.beta = 30, and `run` continues with the LKD itself.
prefer_limit <- function(best, limit, run, px, up, mean1) {
  if (is.null(limit)) return(best)
  regular <- limit$convergence %in% c(0L, 5L, 6L) && max(abs(limit$par[-seq_len(px)])) < 1e3
  if (regular && limit$ll <= best$ll + 1e-8) return(best)
  p <- length(best$par)
  f <- run(limit_point(limit, px, up, mean1), if (regular) 0L else NULL)
  if (regular) {
    # To first order in e the log-likelihood changes by c e along the path: with c > 0 it rises above the
    # limit and has a maximum at a finite eta.beta
    for (eta in c(20.0, 16.0, 12.0)) {
      h <- run(limit_point(limit, px, up, mean1, eta), 0L)
      if (isTRUE(h$valid) && h$ll > limit$ll + 1e-8) {
        h <- run(as.vector(h$par), NULL)
        if (isTRUE(h$valid) && h$ll > best$ll + 1e-8) best <- h
        break
      }
    }
  }
  if (!regular) {
    # The slope of k has not converged: a second start further along its direction
    far <- limit
    far$par[-seq_len(px)] <- 10.0 * limit$par[-seq_len(px)]
    h <- run(limit_point(far, px, up, mean1), NULL)
    if (isTRUE(h$valid) && (!isTRUE(f$valid) || h$ll > f$ll)) f <- h
  }
  if (!regular && best$par[p] > 14.0 && best$par[p] < 30.0) {
    # The same laws at eta.beta = 30, up to the terms that vanish with e
    s <- log1p(exp(best$par[p])) - log1p(exp(30.0))
    h <- run(as.vector(best$par) + c(mean1 * s / 2, up * s, 30.0 - best$par[p]), NULL)
    if (isTRUE(h$valid) && (!isTRUE(f$valid) || h$ll > f$ll)) f <- h
  }
  if (isTRUE(f$valid) && f$ll > best$ll + 1e-8 && abs(f$par[p] - 30.0) < 1e-9) best <- f
  else if (limit$ll <= best$ll + 1e-8 || !best$convergence %in% c(1L, 3L, 6L)) return(best)
  # Along the path log(mu) + s / 2, log(phi) + s, s = log(1 - beta), the dispersion slopes tend to 0
  # and the mean slopes to those of the limit law; 1e-8 is the rounding error of mean1
  smooth <- regular && limit$convergence == 0L
  best$affected <- if (smooth) as.integer(c(abs(mean1) > 1e-8 * max(abs(mean1)), rep(TRUE, length(up) + 1L))) else rep(1L, p)
  best$dropped <- if (smooth) as.integer(seq_len(p) == p) else rep(1L, p)
  best$convergence <- 7L
  best$at.bound <- TRUE
  best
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

# Arguments in the `...` of a method. A name close to one of the arguments `own` of the method is an
# error: edit distance 1, or 2 for names of five or more letters. The arguments `standard` of the base R
# methods of the same generic are accepted, and other names are ignored, as S3 methods do.
check_dots <- function(own, standard = character(0), ...) {
  nm <- names(substitute(list(...)))[-1L]
  for (a in setdiff(nm[nzchar(nm)], c(standard, own))) {
    d <- drop(utils::adist(a, own, ignore.case = TRUE))
    near <- own[d <= ifelse(nchar(own) >= 5L, 2L, 1L) & d < nchar(a)]
    if (length(near)) {
      stop("Unknown argument `", a, "`; did you mean `", near[which.min(utils::adist(a, near))], "`?", call. = FALSE)
    }
  }
  invisible(NULL)
}

# Error when a standard argument asks for a result that the method does not have
not_available <- function(what) stop(what, " not available for these models.", call. = FALSE)

# TRUE when a variable of the predictors is missing in some row of newdata; the response is not needed
missing_predictors <- function(object, newdata) {
  vars <- unique(unlist(lapply(object$design, function(d) {
    if (!is.null(d$terms)) all.vars(stats::delete.response(d$terms))
  })))
  anyNA(newdata[intersect(vars, names(newdata))])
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

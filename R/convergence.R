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
  for (part in intersect(c("par", "reported", "count.par", "alpha", "ll"), names(e))) f[[part]] <- e[[part]]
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

# Slacks c = w + k * s + j * r of the QPD-II, for w = p and q, at the vertices (k, j) of the domain, and their
# gradients J in the parameters. Unlike min(p, q), both forms are smooth at p = 1/2.
qpd2_walls <- function(par, X, Z, size, offset, link, link.s, link.r, tau) {
  b <- seq_len(ncol(X))
  g <- ncol(X) + seq_len(ncol(Z))
  use <- size >= 2L
  X <- X[use, , drop = FALSE]
  Z <- Z[use, , drop = FALSE]
  n <- size[use]
  eta <- as.vector(X %*% par[b]) + offset[use]
  pr <- mean_prob(eta, link)
  zeta <- as.vector(Z %*% par[g])
  scale <- if (link.s %in% c("softmin", "poly")) softmin_scale(pr$p, pr$q, n, link.s, tau) else 0.0
  s <- dispersion_s(zeta, pr$p, pr$q, n, link.s, tau)
  dp <- binomial(link)$mu.eta(eta)
  # Derivatives of s in p and in its predictor
  ds_p <- switch(link.s,
    softmin = ((scale * n / pr$p)^(tau + 1.0) - (scale * n / pr$q)^(tau + 1.0)) / n * expm1(zeta),
    poly = (pr$q - pr$p) / n * expm1(zeta),
    0.0
  )
  ds <- if (link.s == "identity") 1.0 else scale * exp(zeta) + if (link.s == "log") s else 0.0
  r <- par[max(g) + 1L]
  dr <- 1.0
  if (link.r == "log") dr <- r <- exp(r)
  slack <- J <- NULL
  for (v in list(list(n, 1.0), list(n, n - 1.0), list(2.0, 1.0))) for (sgn in c(1.0, -1.0)) {
    slack <- c(slack, (if (sgn > 0) pr$p else pr$q) + v[[1L]] * s + v[[2L]] * r)
    J <- rbind(J, cbind((sgn + v[[1L]] * ds_p) * dp * X, v[[1L]] * ds * Z, v[[2L]] * dr))
  }
  list(slack = slack, J = unname(J), size = 1.0 + n * abs(s) + n * abs(r))
}

# Optimality of a QPD-II fit without a verified maximum as a point where walls c >= 0 of the domain are met: at a
# maximum score = -t(J) mult with mult >= 0, and the Hessian of the Lagrangian is not positive along the walls.
# walls(par): the slacks c and their gradients J.
# Newton steps for these equations, which keep c at its values, come first where they are needed.
face_solution <- function(fit, run, walls) {
  p <- length(fit$par)
  check <- function(e) {
    w <- walls(as.vector(e$par))
    on <- which(w$slack < 1e-7 * w$size)
    on <- on[!duplicated(signif(w$J[on, , drop = FALSE], 10L))]
    unit <- sqrt(pmax(abs(diag(e$hess)), 1e-6))
    g <- as.vector(e$grad) / unit
    mult <- numeric(0)
    while (length(on)) {
      # Least squares on the walls with positive multipliers
      mult <- qr.coef(qr(t(w$J[on, , drop = FALSE]) / unit), -g)
      mult[is.na(mult)] <- 0.0
      if (all(mult > 0.0)) break
      on <- on[-which.min(mult)]
    }
    if (!length(on)) return(NULL)
    J <- w$J[on, , drop = FALSE]
    # The gain across the walls is at most sum(mult * c) to first order
    list(J = J, on = on, mult = mult, rest = max(abs(g + as.vector(crossprod(J, mult)) / unit)),
         slack = w$slack[on], gain = sum(mult * w$slack[on]))
  }
  back <- walls(as.vector(fit$par))$slack
  e <- fit
  for (i in 0:10) {
    k <- if (all(is.finite(e$grad), is.finite(e$hess))) check(e)
    if (is.null(k)) return(fit)
    # Hessian of the Lagrangian, with the curvature of the walls by central differences
    par <- as.vector(e$par)
    H <- e$hess + vapply(seq_len(p), function(j) {
      h <- replace(numeric(p), j, 1e-5 * max(1.0, abs(par[j])))
      d <- walls(par + h)$J[k$on, , drop = FALSE] - walls(par - h)$J[k$on, , drop = FALSE]
      as.vector(crossprod(d, k$mult)) / (2.0 * h[j])
    }, numeric(p))
    if (k$rest < 1e-4 && abs(k$gain) < 1e-6) {
      # Along the walls the log-likelihood must not increase to second order
      unit <- sqrt(pmax(abs(diag(H)), 1e-6))
      Q <- qr(t(k$J) / unit)
      N <- qr.Q(Q, complete = TRUE)[, -seq_len(Q$rank), drop = FALSE]
      A <- crossprod(N, (H / outer(unit, unit)) %*% N)
      if (ncol(N) && max(eigen((A + t(A)) / 2, symmetric = TRUE, only.values = TRUE)$values) > 1e-6) return(fit)
      e$convergence <- 4L
      # No parameter has a standard error on a face, as in the engine
      e$affected <- rep(1L, p)
      # Large curvature across the walls
      e$hess.wall <- H - 1e6 * max(1.0, abs(diag(H))) * crossprod(k$J / sqrt(rowSums(k$J^2)))
      return(e)
    }
    a <- length(k$on)
    K <- rbind(cbind(H, t(k$J)), cbind(k$J, matrix(0.0, a, a)))
    step <- tryCatch(solve(K, c(-e$grad, back[k$on] - k$slack), tol = 1e-30), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) return(fit)
    f <- NULL
    for (h in 2^-(0:8)) {
      f <- move_fit(e, par + h * step[seq_len(p)], run)
      if (isTRUE(f$valid) && f$ll >= fit$ll - 1e-9) break
      f <- NULL
    }
    if (is.null(f)) return(fit)
    e <- f
  }
  fit
}

# Largest values among the fits with a verified maximum, codes 0 and 5, and among those at a limit, code 7
verified <- function(fits) {
  fits <- Filter(function(f) isTRUE(f$valid), fits)
  top <- function(codes) max(-Inf, vapply(Filter(function(f) f$convergence %in% codes, fits), `[[`, 0, "ll"))
  c(top(c(0L, 5L)), top(7L))
}

# Maxima that stop the other runs of the same search. Runs to a limit have the same supremum and different ends, and a
# larger model starts from the best of these ends: such a run stops no other.
regular <- function(fits) c(verified(fits)[1L], -Inf)

# Fits from all starts, where each run knows the regular maxima of the ones before it
run_all <- function(starts, run, ...) {
  fits <- list()
  for (s in starts) {
    f <- run(s, ..., known = regular(fits))
    if (isTRUE(f$valid)) fits <- c(fits, list(f))
  }
  fits
}

# Best fit over the starting values, never below the exact nested solutions.
# starts: parameter vectors in the interior; nested: optima of the submodels written as parameter
# vectors of this model; run(par, maxit) calls the engine; maxit = 0 only evaluates, and maxit = -1 only the
# log-likelihood.
# With screen > 0 every start gets that many iterations, and only the three best distinct points
# that have not converged are continued.
# quick, for expensive likelihoods: starts whose submodel (attribute "base", its log-likelihood) is
# more than 5 below the best one are skipped, the others run in the order of their initial
# log-likelihood, and the search ends when two runs reach the same best value. Starts with the
# attribute "keep" always run.
# onward: a function that returns further starts around the best fit, for likelihoods with many local
# maxima; they are run again around each better one.
best_fit <- function(starts, nested, run, screen = 0L, quick = FALSE, onward = NULL) {
  late <- list()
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
      f <- run(s, maxit = -1L)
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
    fits <- run_all(starts, run, maxit = screen)
    fits <- fits[order(-vapply(fits, `[[`, 0, "ll"))]
    open <- vapply(fits, function(f) f$convergence %in% c(1L, 3L), NA)
    seen <- numeric(0)
    for (k in which(open)) {
      if (length(seen) == 3L) break
      if (any(abs(seen - fits[[k]]$ll) < 1e-6)) next
      seen <- c(seen, fits[[k]]$ll)
      fits[[k]] <- run(as.vector(fits[[k]]$par), warm = TRUE, known = regular(fits))
    }
    # A run that ends below a known maximum returns no solution
    fits <- Filter(function(f) isTRUE(f$valid), fits)
    # An unfinished screening run is not a solution, unless it is all there is
    if (length(fits) > 1L) {
      done <- vapply(fits, function(f) f$convergence != 1L, NA)
      late <- fits[!done]
      fits <- fits[done]
    }
  } else {
    fits <- run_all(starts, run)
  }
  if (length(nested)) {
    top <- function(fits) max(-Inf, vapply(fits, function(f) if (isTRUE(f$valid)) f$ll else -Inf, 0))
    for (k in order(-ll)) {
      if (ll[k] <= top(fits) + 1e-9) break
      fits <- c(fits, list(run(nested[[k]], known = regular(fits))))
      if (ll[k] > top(fits) + 1e-9) {
        # The nested solution itself is the best point known
        fits <- c(fits, list(at_nested(at[[k]], fits, attr(nested[[k]], "wall"))))
      }
    }
  }
  best <- pick_fit(if (length(fits)) fits else late)
  # For large totals only a kink, where local maxima are common, is worth more starts. Each of the two
  # runs takes at most the iterations already spent: the search is at most three times as long.
  if (quick && !identical(as.integer(best$convergence), 5L)) onward <- NULL
  if (!is.null(onward)) {
    spent <- max(20L, sum(vapply(fits, function(f) as.integer(f$iterations), 0L)))
    for (k in if (quick) 1L else 1:3) {
      more <- if (quick) lapply(onward(best), run, maxit = spent) else lapply(onward(best), run, known = regular(list(best)))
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

# Fit f moved to the parameters `par`, with the values and derivatives there. Code 4 becomes
# code 3: the new point is not a verified maximum on a wall.
move_fit <- function(f, par, run) {
  e <- run(par, maxit = 0L)
  f$valid <- e$valid
  for (part in c("par", "ll", "grad", "hess", "fisher", "cond.hess")) f[[part]] <- e[[part]]
  if (f$convergence == 4L) f$convergence <- 3L
  f
}

# Best of a fit and the solution reached from `start`, which can lie on a curved wall of the domain. A run can stop
# short of a maximum there and is repeated from its end while it gains. inside: correction of an end point.
improve_fit <- function(fit, start, run, inside = identity) {
  at <- run(start, maxit = 0L)
  if (!isTRUE(at$valid)) return(fit)
  # A run that cannot end above the fit stops
  f <- run(start, known = rep(fit$ll, 2L))
  for (i in 1:4) {
    # The repeats recover small differences only: they do not reach a fit that is more than 1 above
    if (!isTRUE(f$valid) || !f$convergence %in% c(1L, 3L, 4L) || f$ll < fit$ll - 1.0) break
    g <- run(as.vector(f$par))
    if (!isTRUE(g$valid) || g$ll < f$ll + 1e-7) break
    f <- g
  }
  # The run verifies its start up to 1e-6, and the better of the two points is kept
  if (isTRUE(f$valid) && f$ll < at$ll && f$ll > at$ll - 1e-6) f <- move_fit(f, as.vector(at$par), run)
  if (isTRUE(f$valid)) f <- inside(f)
  if (isTRUE(f$valid) && f$ll > fit$ll + 1e-8) fit <- f
  # Where walls meet, a run can end below its start: that point is better, with its optimality not verified
  if (at$ll > fit$ll + 1e-8) {
    fit <- at
    fit$convergence <- 3L
  }
  fit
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

# Columns that are not constant, up to rounding and in any unit
varying <- function(X) apply(X, 2L, function(v) diff(range(v)) > 1e-10 * max(abs(v)))

# Values of a covariate closer than this are one value. 1e-8 of the range changes a predictor within the bounds
# +-1e5 by at most 2e-3; the second term is the rounding error of values far from their origin.
value_tie <- function(v) max(1e-8 * diff(range(v)), 8.0 * .Machine$double.eps * max(abs(v)))

# Centers of the columns of a design with a constant, and unit with X unit = 1 exactly and zeros in the
# centered columns. NULL when there is nothing to center.
centering <- function(X, const_x) {
  if (is.null(const_x)) return(NULL)
  size <- apply(abs(X), 2L, max)
  # Weights of the constant at rounding level are zeros
  free <- abs(const_x) * size < 1e-8
  move <- free & varying(X)
  if (!any(move)) return(NULL)
  unit <- numeric(ncol(X))
  own <- X[, !free, drop = FALSE]
  unit[!free] <- if (ncol(own) == 1L) 1.0 / own[1L] else qr.coef(qr(own), rep(1.0, nrow(X)))
  if (!all(is.finite(unit)) || max(abs(X %*% unit - 1.0)) > 1e-12) return(NULL)
  list(center = unname(ifelse(move, colMeans(X), 0.0)), unit = unit)
}

# First k points of a fixed sequence that fills the unit cube of dimension d evenly (Roberts' R_d sequence): powers of the
# root g > 1 of g^(d + 1) = g + 1 as rotations. The random number generator of the session is not used.
fill_points <- function(k, d) {
  g <- 2.0
  for (i in 1:60) g <- (1.0 + g)^(1.0 / (d + 1.0))
  (0.5 + outer(seq_len(k), g^-seq_len(d))) %% 1.0
}

# Best of a fit and of n further runs. The starts are a fixed sequence, the first ones of a longer search being those of
# a shorter one, spread around the best point so far and around the point `base` in turn. unit: scale of each parameter;
# tame(par): the parameters with predictors that are steps replaced by smoother ones.
search_more <- function(fit, run, base, unit, tame, n) {
  Z <- stats::qnorm(fill_points(n, length(unit)))
  for (i in seq_len(n)) {
    from <- if (i %% 2L == 1L) tame(as.vector(fit$par)) else base
    move <- unit * Z[i, ] * c(0.3, 1.0, 3.0)[(i - 1L) %/% 2L %% 3L + 1L]
    # An inadmissible start moves towards the center
    for (h in 0:9) {
      start <- from + 2^-h * move
      ok <- run(start, maxit = -1L)
      ok <- isTRUE(ok$valid) && is.finite(ok$ll)
      if (ok) break
    }
    if (!ok) next
    f <- run(start, known = verified(list(fit)))
    if (!isTRUE(f$valid) || !is.finite(f$ll)) next
    gain <- f$ll - fit$ll
    if (gain > 1e-8 || (gain > -5e-9 && fit$convergence %in% c(1L, 3L) && f$convergence != 1L)) fit <- f
  }
  fit
}

# Scale of the coefficients of a design in a search: 1 for a change of 1 in the predictor over one standard deviation
search_unit <- function(X) {
  s <- apply(X, 2L, sd)
  size <- apply(abs(X), 2L, max)
  ifelse(is.finite(s) & s > 1e-8 * size, 1.0 / s, 1.0 / pmax(size, 1e-300))
}

# Directions of half-spaces of the covariates V that hold zeros and no positive count.
# With an inflation probability of 1 there, each zero i gains about in proportion to its mean mu[i]: the sets with
# the largest total means are found over directions that fill the sphere, and then over directions near the best ones.
separating_directions <- function(y, V, mu, count = 8L) {
  d <- ncol(V)
  U <- sweep(sweep(V, 2L, colMeans(V)), 2L, apply(V, 2L, sd), "/")
  zero <- which(y == 0L)
  found <- list(dir = matrix(0.0, 0L, d), key = character(0), gain = numeric(0))
  look <- function(N) {
    N <- N / sqrt(rowSums(N^2))
    P <- U %*% t(N)
    top <- apply(P[y > 0L, , drop = FALSE], 2L, max)
    on <- P[zero, , drop = FALSE] > rep(top + 1e-6, each = length(zero))
    gain <- colSums(on * mu[zero])
    key <- apply(on, 2L, function(v) paste(which(v), collapse = " "))
    all <- list(dir = rbind(found$dir, N), key = c(found$key, key), gain = c(found$gain, gain))
    keep <- order(-all$gain)
    keep <- utils::head(keep[!duplicated(all$key[keep]) & all$gain[keep] > 0.0], count)
    found <<- list(dir = all$dir[keep, , drop = FALSE], key = all$key[keep], gain = all$gain[keep])
  }
  N <- stats::qnorm(fill_points(100L * d, d))
  look(N)
  for (h in c(0.2, 0.05)) {
    if (!length(found$gain)) break
    near <- N[seq_len(20L * d), , drop = FALSE]
    look(do.call(rbind, lapply(seq_along(found$gain), function(i) sweep(h * near, 2L, found$dir[i, ], "+"))))
  }
  # Back to the units of V
  lapply(seq_along(found$gain), function(i) found$dir[i, ] / apply(V, 2L, sd))
}

# Starts of the zero-inflated truncated GPD, as (mean coefficients, log(phi), logit(pi)): a slope close to the
# bound -300 of the mean predictor gives P(0) = 1 to the zeros that a covariate separates from the positive counts.
separation_starts <- function(y, X, offset, const_x) {
  vary <- which(varying(X))
  if (length(vary) > 3L) return(list())
  out <- list()
  for (j in vary) for (sgn in c(-1.0, 1.0)) {
    v <- sgn * X[, j]
    # Values closer than `tie` are the same covariate value
    tie <- 1e-8 * diff(range(v))
    cut <- min(v[y > 0L], Inf)
    if (!is.finite(cut) || !any(v < cut - tie)) next
    top <- which.max(v)
    # Between the last count of the law at the largest mean and the next one
    high <- log(max(y[v > v[top] - tie], 1) + 0.5) - offset[top]
    slope <- (high + 270.0) / (v[top] - min(v))
    # Even odds of the counts 0 and 1 halfway between the two sides of the separation
    even <- high - slope * (v[top] - (cut + max(v[v < cut - tie])) / 2)
    if (even > -1.0) next
    # At small means the law has support {0, 1} with log{P(1) / P(0)} = log(mu) + log(w) + w - 1, w = phi^(-1/2)
    w <- uniroot(function(w) log(w) + w - 1.0 + even, c(1.0, 2.0 - even), tol = 1e-8)$root
    zeros <- mean(y[v >= cut - tie] == 0)
    g <- (high - slope * v[top]) * const_x
    g[j] <- g[j] + sgn * slope
    out <- c(out, list(c(g, -2.0 * log(w), qlogis(max(0.02, min(0.98, zeros))))))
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

# The representative with r >= 0 of a QPD-II fit, by P(y | p, s, r) = P(y | p, s + r, -r): an exact change of
# coordinates, without a new search. A singular solution (code 6) at r = 0 up to rounding is moved to r = 0.
# is, ir: positions of the coefficients of s and of r; shift: change of the former that adds 1 to s, or to
# exp(par[is]) with `log_s`; size: largest absolute value in each column of the design of s;
# run(par, maxit = 0L) evaluates the model.
nonnegative_r <- function(fit, run, is, ir, shift, log_s, size) {
  p <- as.vector(fit$par)
  r <- p[ir]
  if (r == 0.0) return(fit)
  slack <- 1e-10 * max(1.0, abs(fit$ll))
  # The fit at s + h, r1
  move <- function(h, r1) {
    q <- p
    q[is] <- if (log_s) log(max(exp(p[is]) + h, 0.0)) else p[is] + h * shift
    q[ir] <- r1
    if (!all(is.finite(q))) return(NULL)
    e <- run(q, maxit = 0L)
    if (!isTRUE(e$valid) || e$ll < fit$ll - slack) return(NULL)
    for (k in c("par", "ll", "grad", "hess", "fisher", "cond.hess")) fit[[k]] <- e[[k]]
    fit
  }
  if (fit$convergence == 6L) {
    # The log-likelihood is even in r at fixed s + r / 2: with negative curvature along (s, r) = (-1/2, 1) at
    # r = 0, and a value not below the solution, this point is the maximum
    f <- move(r / 2, 0.0)
    if (!is.null(f)) {
      v <- replace(numeric(length(p)), ir, 1.0)
      v[is] <- if (log_s) -0.5 * exp(-f$par[is]) else -0.5 * shift
      if (sum(v * (f$hess %*% v)) < 0.0) return(f)
    }
  }
  if (r > 0.0) return(fit)
  f <- move(r, -r)
  if (is.null(f)) return(fit)
  # s + r mixes both coordinates: the coefficients of s that move with r share its flag
  # unless their contribution to the constant is at rounding level
  both <- c(is[abs(shift) * size > 1e-8], ir)
  if (any(as.logical(fit$affected)[both])) f$affected[both] <- 1L
  if (any(as.logical(fit$dropped)[both])) f$dropped[ir] <- 1L
  if (length(fit$hess.wall)) {
    # Jacobian of the old coordinates in the new ones: s = s' + r', r = -r'
    J <- diag(length(p))
    J[ir, ir] <- -1.0
    J[is, ir] <- if (log_s) exp(-p[is]) else shift
    if (log_s) J[is, is] <- exp(f$par[is] - p[is])
    f$hess.wall <- crossprod(J, fit$hess.wall %*% J)
  }
  f
}

# Coefficients b with M b = 1, or NULL when the constant is not in the column space of M
constant_coef <- function(M) {
  b <- qr.coef(qr(M), rep(1.0, nrow(M)))
  b[is.na(b)] <- 0.0
  if (max(abs(M %*% b - 1.0)) < 1e-8) unname(b) else NULL
}

# Coefficients v with min(Z v) = 1, or NULL when no combination of the columns is positive in every row up to rounding.
# While the margin is too small for hull_point(), the space is stretched along its solution. Z v proves what is returned.
positive_direction <- function(Z) {
  if (any(rowSums(abs(Z)) == 0.0)) return(NULL)
  unit <- apply(abs(Z), 2L, max)
  valid <- function(v) {
    low <- as.vector(Z %*% v)
    # Positive beyond the rounding error of the sum
    if (all(is.finite(low)) && all(low > 1e-13 * as.vector(abs(Z) %*% abs(v)))) {
      v <- v / min(low)
      if (all(is.finite(v))) v
    }
  }
  A <- sweep(Z, 2L, unit, "/")
  M <- diag(ncol(Z))
  for (k in 1:8) {
    S <- A %*% M
    # Where no combination exists, q is rounding noise and stretching along it can take a row to 0
    if (!all(is.finite(S)) || any(rowSums(abs(S)) == 0.0)) break
    q <- hull_point(S)
    v <- valid(as.vector(M %*% q) / unit)
    # A column of one sign is such a combination too, found directly when its values differ by many orders of magnitude
    if (k == 1L) for (j in seq_len(ncol(Z))) {
      if (is.null(v)) v <- valid(replace(numeric(ncol(Z)), j, sign(Z[1L, j]) / unit[j]))
    }
    if (!is.null(v)) return(v)
    size <- sqrt(sum(q^2))
    if (!is.finite(size) || size == 0.0) break
    M <- M + 999.0 * (M %*% q) %*% t(q) / size^2
  }
  NULL
}

# With unit rows a_i of Z, the q = sum(l_i a_i), l >= 0, that minimizes |q|^2 + (1 - sum(l))^2. At this point
# a_i q >= 1 - sum(l), which is 0 only where no combination is positive in every row (Gordan's theorem).
hull_point <- function(Z) {
  # The squares of the entries of a very small row would underflow
  big <- apply(abs(Z), 1L, max)
  tiny <- big < 1e-100
  Z[tiny, ] <- Z[tiny, , drop = FALSE] / big[tiny]
  A <- unname(rbind(t(unique(Z / sqrt(rowSums(Z^2)))), 1.0))
  b <- c(numeric(ncol(Z)), 1.0)
  # Nonnegative least squares by active sets (Lawson and Hanson)
  l <- numeric(ncol(A))
  on <- integer(0)
  for (i in seq_len(200L)) {
    w <- as.vector(crossprod(A, b - A %*% l))
    w[on] <- -Inf
    if (max(w) < 1e-12) break
    on <- c(on, which.max(w))
    repeat {
      s <- qr.coef(qr(A[, on, drop = FALSE], tol = 1e-14), b)
      s[is.na(s)] <- 0.0
      if (all(s > 0.0)) break
      out <- s <= 0.0
      step <- min((l[on] / (l[on] - s))[out], 1.0)
      l[on] <- l[on] + step * (s - l[on])
      drop <- out & l[on] <= 1e-14
      if (!any(drop)) drop[which(out)[1L]] <- TRUE
      l[on[drop]] <- 0.0
      on <- on[!drop]
      if (!length(on)) break
    }
    if (length(on)) l[on] <- s
  }
  as.vector(A[-nrow(A), , drop = FALSE] %*% l)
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

# TRUE for the rows of newdata with a missing value in the model frame of some submodel, such as a covariate or the
# NaN of a transformation; the response is not needed. A submodel whose variables are not all available counts by those
# in newdata.
missing_predictors <- function(object, newdata) {
  out <- rep(FALSE, nrow(newdata))
  for (d in object$design) if (!is.null(d$terms)) {
    tt <- stats::delete.response(d$terms)
    frame <- tryCatch(suppressWarnings(model.frame(tt, newdata, na.action = stats::na.pass, xlev = d$xlevels)),
                      error = function(e) NULL)
    if (is.null(frame) || nrow(frame) != nrow(newdata)) frame <- newdata[intersect(all.vars(tt), names(newdata))]
    if (length(frame)) out <- out | !stats::complete.cases(frame)
  }
  out
}

# Rows of new data that `na.action` keeps, given the rows `absent` with missing values. The rows that
# na.exclude() removes are kept, because their values are padded with NA.
kept_rows <- function(absent, na.action) {
  rows <- seq_along(absent)
  if (!any(absent)) return(rows)
  out <- match.fun(na.action)(data.frame(row = ifelse(absent, NA, rows)))
  if (nrow(out) == length(rows) || inherits(attr(out, "na.action"), "exclude")) rows else out$row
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
  if (!is.null(wald$free)) {
    # Covariance N (N' info N)^{-1} N' on the tangent space of the active predictor bounds
    N <- wald$free
    A <- crossprod(N, info %*% N)
    d <- sqrt(abs(diag(A)))
    A <- A / outer(d, d)
    if (!all(is.finite(A)) || min(eigen(A, symmetric = TRUE, only.values = TRUE)$values) < 1e-9) return(out)
    B <- N %*% (chol2inv(chol(A)) / outer(d, d))
    out[] <- if (is.null(meat)) tcrossprod(B, N) else B %*% crossprod(N, meat %*% N) %*% t(B)
    out[] <- (out + t(out)) / 2
    out[wald$affected, ] <- NA_real_
    out[, wald$affected] <- NA_real_
    return(out)
  }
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
    wall.curvature = if (length(fit$hess.wall)) fit$hess - fit$hess.wall else NULL,
    free = if (length(fit$free)) fit$free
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

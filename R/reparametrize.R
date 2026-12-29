# Internal helpers for the coordinates of the search: designs with centered covariates, and the solution written in
# the coefficients of the covariates as given.

# With X unit = 1 and unit zero in the centered columns, X - 1 m' = X A for A = I - unit m': an exact linear change
# of the coefficients, g = A b, with the same predictors. A column that is then almost a combination of the
# preceding ones is replaced by its residual on them, which is a change of the same form.

# Coefficients b with M b = 1: a constant column, or else columns that are not far from zero relative to their spread,
# since the others would enter with weights at rounding level
constant_near <- function(M) {
  size <- apply(abs(M), 2L, max)
  spread <- apply(M, 2L, function(v) diff(range(v)))
  one <- which(spread == 0.0 & size > 0.0)
  if (length(one)) return(replace(numeric(ncol(M)), one[1L], 1.0 / M[1L, one[1L]]))
  near <- spread > 1e-3 * size
  if (any(near) && !all(near)) {
    b <- constant_coef(M[, near, drop = FALSE])
    if (!is.null(b)) return(replace(numeric(ncol(M)), near, b))
  }
  constant_coef(M)
}

# Search coordinates of the design M, from the rows `use`: the matrix A and its inverse, or NULL where nothing changes.
# Only columns with a mean beyond `far` standard deviations are centered: a centered dummy variable would hide which
# coefficient is without information when its group has a law at the limit.
search_basis <- function(M, use = rep(TRUE, nrow(M)), far = 10.0) {
  p <- ncol(M)
  if (p == 1L) return(NULL)
  M <- unname(M[use, , drop = FALSE])
  A <- inverse <- diag(p)
  hold <- rep(FALSE, p)
  origin <- centering(M, constant_near(M))
  if (!is.null(origin)) {
    origin$center[abs(origin$center) <= far * apply(M, 2L, stats::sd)] <- 0.0
    if (all(origin$center == 0.0)) origin <- NULL
  }
  if (!is.null(origin)) {
    # The inverse is exact, because unit and center have no column in common
    A <- A - tcrossprod(origin$unit, origin$center)
    inverse <- inverse + tcrossprod(origin$unit, origin$center)
    hold <- origin$unit != 0.0
  }
  S <- M %*% A
  # Columns that hold the constant come first
  ord <- order(!hold)
  # Squared residual of each column on the preceding ones, relative to its square: the information along it
  rest <- tryCatch(diag(chol(stats::cov2cor(crossprod(S[, ord, drop = FALSE]))))^2, error = function(e) 0.0)
  for (k in if (min(rest) < 1e-6) seq_len(p)[-1L]) {
    j <- ord[k]
    before <- ord[seq_len(k - 1L)]
    size <- sqrt(colMeans(S^2))
    size[size == 0.0] <- 1.0
    q <- qr(sweep(S[, before, drop = FALSE], 2L, size[before], "/"), tol = 1e-14)
    if (mean(qr.resid(q, S[, j] / size[j])^2) >= 1e-6) next
    b <- qr.coef(q, S[, j] / size[j])
    # Weights at rounding level are zeros
    b[is.na(b) | abs(b) < 1e-8] <- 0.0
    move <- replace(numeric(p), before, b * size[j] / size[before])
    A[, j] <- A[, j] - as.vector(A %*% move)
    inverse <- inverse + tcrossprod(move, inverse[j, ])
    S <- M %*% A
  }
  if (identical(A, diag(p))) NULL else list(A = A, inverse = inverse)
}

# The design M in the search coordinates of its basis
search_design <- function(M, basis) {
  if (is.null(basis)) return(M)
  S <- M %*% basis$A
  dimnames(S) <- dimnames(M)
  S
}

# Basis of all p parameters from those of the submodels, `at` giving their positions; the other parameters do not
# change. NULL where no submodel changes.
joint_basis <- function(bases, at, p) {
  bases <- Filter(Negate(is.null), bases)
  if (!length(bases)) return(NULL)
  A <- inverse <- diag(p)
  for (i in names(bases)) {
    A[at[[i]], at[[i]]] <- bases[[i]]$A
    inverse[at[[i]], at[[i]]] <- bases[[i]]$inverse
  }
  list(A = A, inverse = inverse)
}

# Fit with the parameters g = A b of the covariates as given, from a fit in the search coordinates b. The flat and
# unbounded directions are those of b: a coefficient g is affected where some b in it is.
given_fit <- function(fit, basis) {
  back <- function(H) {
    if (!length(H)) return(H)
    H <- crossprod(basis$inverse, H %*% basis$inverse)
    (H + t(H)) / 2
  }
  fit$par <- as.vector(basis$A %*% as.vector(fit$par))
  if (length(fit$grad)) fit$grad <- as.vector(crossprod(basis$inverse, as.vector(fit$grad)))
  for (part in c("hess", "fisher", "hess.wall")) fit[[part]] <- back(fit[[part]])
  if (length(fit$free)) fit$free <- basis$A %*% fit$free
  fit$cond.hess <- condition_2(fit$hess)
  fit$affected <- as.integer((basis$A != 0.0) %*% as.integer(fit$affected) > 0)
  fit
}

# 2-norm condition number
condition_2 <- function(H) {
  if (!all(is.finite(H))) return(NA_real_)
  d <- svd(H, 0L, 0L)$d
  max(d) / min(d)
}

# What the covariance matrix needs of a fit in the search coordinates, where the information matrix is well
# conditioned. bases: those of the designs; basis: that of all the parameters.
search_record <- function(fit, bases, basis) {
  wald <- wald_info(fit)
  # The coefficients without a standard error are marked after the change of coordinates
  wald$affected[] <- FALSE
  list(bases = bases, basis = basis, par = as.vector(fit$par), hessian = fit$hess, fisher = fit$fisher, wald = wald)
}

# Fit object in the coordinates of its search
search_form <- function(object) {
  s <- object$wald$search
  if (is.null(s)) return(object)
  for (k in c("par", "hessian", "fisher", "wald")) object[[k]] <- s[[k]]
  for (k in names(s$bases)) object[[k]] <- search_design(object[[k]], s$bases[[k]])
  object
}

# Covariance matrix V of the search coordinates written in the coefficients of the covariates as given
given_vcov <- function(V, object) {
  s <- object$wald$search
  if (is.null(s)) return(V)
  # Parameters held fixed have no variance; the coefficients that depend on them are not defined
  held <- s$wald$dropped & is.na(diag(V))
  if (!all(held) && !anyNA(V[!held, !held])) V[held, ] <- V[, held] <- 0.0
  V <- s$basis$A %*% tcrossprod(V, s$basis$A)
  V <- (V + t(V)) / 2
  V[object$wald$affected, ] <- V[, object$wald$affected] <- NA_real_
  dimnames(V) <- dimnames(object$hessian)
  V
}

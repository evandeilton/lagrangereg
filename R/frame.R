# Internal helpers that turn the formulas and data of a fit into one model frame, design matrices
# and integer responses.

# Terms of a submodel and its variables on all rows of the data. They are looked up in `data` (NULL
# when it is not given) and then in the environment of the submodel formula.
submodel_variables <- function(formula, what, data, response) {
  if (is.null(data)) data <- environment(formula)
  if (length(formula) == 3L) formula <- formula[-2L]
  # `.` stands for the variables of the data that are not in the response
  if ("." %in% all.vars(formula) && is.list(data)) {
    data <- as.data.frame(data)
    data <- data[setdiff(names(data), response)]
  }
  tt <- terms(formula, data = data)
  if (!is.null(attr(tt, "offset"))) {
    stop("offset() is supported in the mean formula only, not in `", what, "`.", call. = FALSE)
  }
  # Without variables the frame has no columns; its number of rows is that of the mean submodel
  if (length(attr(tt, "variables")) == 1L) return(list(terms = tt, frame = NULL))
  frame <- model.frame(tt, data, na.action = stats::na.pass)
  list(terms = attr(frame, "terms"), frame = frame)
}

# Model frame of the mean formula with the variables of the submodels as further columns, so that
# `subset` and `na.action` select the same rows for all of them. `call` is the matched call of the
# fitting function, `envir` the frame of its caller and `submodels` a named list of formulas.
# Returns the frame and the design of each submodel.
joint_frame <- function(call, envir, formula, submodels, data) {
  if (length(formula) != 3L) stop("`formula` must have a response.", call. = FALSE)
  subs <- Map(submodel_variables, submodels, names(submodels),
              MoreArgs = list(data = data, response = all.vars(formula[[2L]])))
  extra <- list()
  for (k in names(subs)) {
    v <- as.list(subs[[k]]$frame)
    if (length(v)) extra <- c(extra, stats::setNames(v, paste0(k, ":", names(v))))
  }
  mf_call <- as.list(call)
  mf_call <- mf_call[names(mf_call) %in% c("data", "subset", "na.action", "offset")]
  if ("data" %in% names(mf_call)) {
    # The value of `data` is used: its expression could give other rows when evaluated again
    envir <- new.env(parent = envir)
    assign(".data", data, envir = envir)
    mf_call$data <- quote(.data)
  }
  mf_call <- as.call(c(quote(stats::model.frame), list(formula = formula), mf_call,
                       list(drop.unused.levels = TRUE), extra))
  mf <- eval(mf_call, envir)
  if (!nrow(mf)) {
    stop("No observations are left after `subset` and the removal of missing values.", call. = FALSE)
  }

  # model.frame() names a further column "(name)". It gets the name of its variable, unless the
  # frame has a different variable of that name, and equal columns are kept once.
  tags <- if (length(extra)) paste0("(", names(extra), ")")
  designs <- lapply(stats::setNames(nm = names(subs)), function(k) {
    vars <- names(subs[[k]]$frame)
    at <- vapply(vars, function(v) {
      tag <- paste0("(", k, ":", v, ")")
      if (!v %in% names(mf)) {
        names(mf)[names(mf) == tag] <<- v
      } else if (identical(mf[[v]], mf[[tag]])) {
        mf[[tag]] <<- NULL
      } else {
        return(tag)
      }
      v
    }, "")
    sub <- mf[unname(at)]
    names(sub) <- vars
    tt <- subs[[k]]$terms
    attr(sub, "terms") <- tt
    design_info(model.matrix(tt, sub), tt, sub)
  })
  if (length(tags)) {
    # The terms of the mean submodel describe its own variables only
    tt <- attr(mf, "terms")
    classes <- attr(tt, "dataClasses")
    attr(tt, "dataClasses") <- classes[!names(classes) %in% tags]
    attr(mf, "terms") <- tt
  }
  list(frame = mf, designs = designs)
}

# TRUE when the right-hand side of a formula is the constant 1
is_one <- function(formula) {
  rhs <- formula[[length(formula)]]
  is.numeric(rhs) && rhs == 1
}

# Stop unless a design matrix has columns, finite values and full column rank in the rows `use`.
# The rank tolerance is that of glm.fit().
check_design <- function(M, what, use = rep(TRUE, nrow(M))) {
  if (!ncol(M)) stop("`", what, "` has no terms: a submodel needs at least one coefficient.", call. = FALSE)
  bad <- colSums(!is.finite(M)) > 0
  if (any(bad)) {
    stop("Missing or non-finite values in the design matrix of `", what, "`: ",
         paste(colnames(M)[bad], collapse = ", "), ".", call. = FALSE)
  }
  q <- qr(M[use, , drop = FALSE], tol = 1e-11)
  if (q$rank < ncol(M)) {
    stop("The design matrix of `", what, "` is rank deficient. Linear combinations of other columns: ",
         paste(colnames(M)[q$pivot[(q$rank + 1L):ncol(M)]], collapse = ", "),
         ". Remove these terms.", call. = FALSE)
  }
}

# Offset of the mean submodel, zero when there is none
frame_offset <- function(mf) {
  off <- model.offset(mf)
  if (is.null(off)) return(rep(0.0, nrow(mf)))
  if (!all(is.finite(off))) stop("Missing or non-finite values in the offset.", call. = FALSE)
  as.double(off)
}

# Integer counts. The tolerance for rounding errors is relative, as in dpois().
as_counts <- function(y, what) {
  if (!all(is.finite(y))) stop("Missing or non-finite values in the ", what, ".", call. = FALSE)
  k <- round(y)
  if (any(abs(y - k) > 1e-7 * pmax(1, abs(y)))) stop("Non-integer values in the ", what, ".", call. = FALSE)
  if (any(k < 0)) stop("Negative values in the ", what, ".", call. = FALSE)
  if (any(k > .Machine$integer.max)) {
    stop("Values above ", .Machine$integer.max, " in the ", what, ".", call. = FALSE)
  }
  as.integer(k)
}

# Response of an unbounded count model
count_response <- function(mf) {
  y <- model.response(mf)
  if (is.matrix(y) && ncol(y) == 1L) y <- y[, 1L]
  if (is.matrix(y) || !(is.numeric(y) || is.logical(y))) {
    stop("The response must be a numeric vector of counts; for cbind(successes, failures) use ",
         "one of the families of qpdreg().", call. = FALSE)
  }
  as_counts(y, "response")
}

# Successes and trials of a bounded count model
bounded_response <- function(mf) {
  resp <- model.response(mf)
  if (!is.matrix(resp) || ncol(resp) != 2L || !(is.numeric(resp) || is.logical(resp))) {
    stop("Response must be specified as cbind(successes, failures).", call. = FALSE)
  }
  if (any(resp[, 2L] <= -0.5, na.rm = TRUE)) {
    stop("Negative number of failures: the successes exceed the trials.", call. = FALSE)
  }
  y <- as_counts(resp[, 1L], "number of successes")
  size <- as_counts(y + as.double(as_counts(resp[, 2L], "number of failures")), "number of trials")
  list(y = y, size = size)
}

# Upper limit of the support as an integer, or NULL
check_cap <- function(t.cap) {
  if (is.null(t.cap)) return(NULL)
  if (!is.numeric(t.cap) || length(t.cap) != 1L || !is.finite(t.cap) || t.cap < 1 || t.cap != round(t.cap) ||
      t.cap > .Machine$integer.max) {
    stop("`t.cap` must be NULL or a positive integer.", call. = FALSE)
  }
  as.integer(t.cap)
}

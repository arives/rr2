# lme keeps fitted values and residuals in observation order, with one
# column per nesting level. The first column excludes all random effects.
lme_response <- function(m) m$fitted[, 1] + m$residuals[, 1]

# The "std" attribute already accounts for the fitted variance function.
lme_sd <- function(m) rep_len(attr(m$residuals, "std"), nrow(m$residuals))

# Match each correlation block by group label, preserving order within
# groups even when the observation rows are interleaved.
lme_blocks <- function(m) {
  cs <- m$modelStruct$corStruct
  if (is.null(cs)) return(list())
  V <- nlme::corMatrix(cs)
  if (!is.list(V)) V <- list(V)
  groups <- m$groups[[ncol(m$groups)]]
  if (length(V) == 1L) return(list(list(idx = seq_along(groups), V = V[[1]])))
  if (!all(names(V) %in% groups)) {
    # The residual grouping can be finer than the random-effect grouping.
    form <- nlme::getGroupsFormula(cs)
    groups <- nlme::getGroups(lme_data(m), form, level = length(nlme::getGroupsFormula(cs, asList = TRUE)))
  }
  idx <- split(seq_along(groups), as.character(groups))[names(V)]
  if (length(idx) != length(V) || any(lengths(idx) != vapply(V, nrow, integer(1))) ||
      sum(lengths(idx)) != nrow(m$groups)) stop("Cannot align lme correlation groups.")
  Map(function(i, v) list(idx = i, V = v), idx, V)
}

lme_error_var <- function(m) {
  if (inherits(m, c("lm", "gls"))) return(gls_error_var(m))
  r <- m$residuals[, ncol(m$residuals)]
  sd <- lme_sd(m)
  for (block in lme_blocks(m)) {
    i <- block$idx
    r[i] <- sd[i] * conditional_errors(block$V, r[i] / sd[i])
  }
  var(r)
}

lme_resid_var <- function(m) {
  if (inherits(m, "lm")) return(gls_scaled_var(m))
  if (inherits(m, "gls")) {
    w <- attr(m$modelStruct$varStruct, "weights")
    return(if (is.null(w)) m$sigma^2 else m$sigma^2 * mean(1 / w^2))
  }
  mean(lme_sd(m)^2)
}

lme_data <- function(m) {
  data <- m$data
  if (is.null(data)) data <- eval(m$call$data, envir = environment(m$terms))
  i <- match(rownames(m$fitted), rownames(data))
  if (anyNA(i) || ".rr2_y" %in% names(data)) stop("Cannot identify the original lme data. Supply bootstrap.")
  data[i, , drop = FALSE]
}

# Simulate new random coefficients independently at each nesting level.
# pdMatrix returns covariances relative to the residual variance.
lme_generator <- function(m) {
  re <- m$modelStruct$reStruct
  Z <- model.matrix(re, lme_data(m), contrast = m$contrasts)
  term <- rep(names(re), attr(Z, "ncols"))
  effects <- lapply(names(re), function(g) {
    group <- factor(m$groups[[g]])
    U <- chol(nlme::pdMatrix(re[[g]])) * m$sigma
    design <- Z[, term == g, drop = FALSE]
    function() {
      b <- matrix(rnorm(nlevels(group) * ncol(U)), ncol = ncol(U)) %*% U
      rowSums(design * b[group, , drop = FALSE])
    }
  })
  blocks <- lapply(lme_blocks(m), function(b) list(idx = b$idx, U = chol(b$V)))
  mu <- m$fitted[, 1]
  sd <- lme_sd(m)
  function() {
    y <- mu
    for (effect in effects) y <- y + effect()
    e <- rnorm(length(y))
    for (b in blocks) e[b$idx] <- crossprod(b$U, e[b$idx])
    as.numeric(y + sd * e)
  }
}

lme_refitter <- function(m) {
  data <- lme_data(m)
  cl <- m$call
  cl[[1]] <- quote(nlme::lme)
  cl$method <- m$method
  f <- stats::formula(m$terms)
  f[[2]] <- quote(.rr2_y)
  cl$fixed <- f
  cl$data <- quote(.rr2_data)
  cl$subset <- NULL
  function(y) {
    data$.rr2_y <- y
    eval(cl, list(.rr2_data = data), enclos = environment(f))
  }
}

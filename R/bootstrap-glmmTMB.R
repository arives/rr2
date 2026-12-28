tmb_generator <- function(m) {
  keep <- tmb_keep(m)
  function() {
    y <- stats::simulate(m)[[1]]
    if (NROW(y) != length(keep)) stop("Cannot align simulated glmmTMB responses.")
    if (is.matrix(y)) y <- y[, 1] / rowSums(y)
    as.numeric(y[keep])
  }
}

# Refitting the stored call preserves random effects, dispersion and
# zero inflation. Use a separate response column so transformed outcomes
# and cbind(successes, trials - successes) do not overwrite predictors.
tmb_refitter <- function(m) {
  cl <- m$call
  f <- stats::formula(m)
  env <- environment(f)
  mf <- model.frame(m)
  y0 <- model.response(mf)
  keep <- tmb_keep(m)
  rows <- rownames(mf)
  if (is.null(cl$data) || "." %in% all.names(f)) {
    stop("Supply bootstrap for glmmTMB fits without explicit data and predictors.")
  }
  data <- as.data.frame(eval(cl$data, envir = env))
  i <- match(rows, rownames(data))
  if (anyNA(i) || any(c(".rr2_y", ".rr2_w", ".rr2_o") %in% names(data))) {
    stop("Cannot identify the original glmmTMB data. Supply bootstrap.")
  }
  data <- data[i, , drop = FALSE]
  cl[[1]] <- quote(glmmTMB::glmmTMB)
  cl$REML <- is_reml_fit(m)
  cl$data <- quote(.rr2_data)
  cl$subset <- NULL
  f[[2]] <- quote(.rr2_y)
  cl$formula <- f
  cl$family <- quote(.rr2_family)
  cl$ziformula <- stats::formula(m, component = "zi")
  cl$dispformula <- stats::formula(m, component = "disp")
  if (!is.null(cl$weights)) {
    data$.rr2_w <- stats::model.weights(mf)
    cl$weights <- quote(.rr2_w)
  }
  if (!is.null(cl$offset)) {
    data$.rr2_o <- mf[["(offset)"]]
    cl$offset <- quote(.rr2_o)
  }
  if (is.factor(y0)) y0 <- as.numeric(y0) - 1
  design <- c("X", "Xzi", "Xdisp", "XS", "XziS", "XdispS", "Z", "Zzi", "Zdisp",
              "offset", "zioffset", "dispoffset", "weights", "size")
  # A two-column response can add names to trial totals on refit.
  # Check the row identities separately from the numeric design.
  inputs <- function(fit) lapply(fit$obj$env$data[design], unname)
  original <- inputs(m)
  function(y) {
    response <- y0
    if (is.matrix(response)) {
      n <- rowSums(response)[keep]
      k <- round(y * n)
      response[keep, ] <- cbind(k, n - k)
    } else {
      response[keep] <- y
    }
    data$.rr2_y <- response
    fit <- eval(cl, list(.rr2_data = data, .rr2_family = family(m)), enclos = env)
    if (!identical(rownames(model.frame(fit)), rows) ||
        !isTRUE(all.equal(original, inputs(fit)))) {
      stop("The glmmTMB design changed during refitting. Supply bootstrap.")
    }
    fit
  }
}

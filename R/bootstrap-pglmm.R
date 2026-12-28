# simulate.pglmm_compare returns data order, whereas Y, X and the trial
# counts are in tip order. na.exclude can also restore omitted rows.
pglmm_generator <- function(m) {
  if (isTRUE(m$bayes)) stop("Supply bootstrap for Bayesian fits.")
  if (!is.null(m$prior.weights) && !pglmm_trials(m) && m$family != "gaussian" &&
      any(m$prior.weights != 1)) stop("Supply bootstrap for non-Gaussian prior weights other than trials.")
  rows <- fit_rows(m)
  function() {
    sim <- stats::simulate(m, nsim = 1, re.form = NA)
    idx <- match(rows, rownames(sim))
    if (length(idx) != nrow(m$X) || anyNA(idx)) stop("Cannot align the rows of the phyr simulation.")
    y <- sim[idx, 1]
    if (pglmm_trials(m) && is.null(m$prior.weights)) y <- y / pglmm_size(m)
    as.numeric(y)
  }
}

pglmm_refitter <- function(m) {
  cl <- m$call
  if (isTRUE(m$bayes) || is.null(cl) || !is.null(cl$random.effects)) {
    stop("Automatic phyr refits require a stored formula-based frequentist fit. Supply bootstrap.")
  }
  f <- stats::formula(m)
  rows <- fit_rows(m)
  idx <- match(rows, rownames(m$data))
  if (length(idx) != nrow(m$X) || anyNA(idx)) stop("Cannot identify the fitted rows in phyr data.")
  data <- m$data[idx, , drop = FALSE]
  if (any(c(".rr2_y", ".rr2_size") %in% names(data))) stop("Reserved bootstrap column name in data.")
  cl$data <- quote(.rr2_data)
  cl$REML <- is_reml_fit(m)
  cl$subset <- NULL
  # formula() includes the offset, including one supplied outside the formula.
  cl$offset <- NULL
  if (".pglmm_weights" %in% names(data)) cl$weights <- quote(.pglmm_weights)
  if (".pglmm_samp_var" %in% names(data)) cl$samp_var <- quote(.pglmm_samp_var)
  if (inherits(m, "pglmm_compare")) {
    cl[[1]] <- quote(phyr::pglmm_compare)
    cl$phy <- m$phy
    if (!is.null(m$sp_var)) data[[m$sp_var]] <- NULL
  } else {
    cl[[1]] <- quote(phyr::pglmm)
  }
  if (is.null(cl$ziformula)) {
    cl$family <- if (m$family == "binomial") binomial(link = pglmm_link(m)) else m$family
  }
  counts <- pglmm_trials(m) && is.null(m$prior.weights) && any(pglmm_size(m) != 1)
  if (counts) data$.rr2_size <- pglmm_size(m)
  f[[2]] <- if (counts) quote(cbind(.rr2_y, .rr2_size - .rr2_y)) else quote(.rr2_y)
  cl$formula <- f
  function(y) {
    data$.rr2_y <- if (counts) round(y * data$.rr2_size) else y
    fit <- eval(cl, list(.rr2_data = data), enclos = environment(f))
    if (!isTRUE(all.equal(as.numeric(m$X), as.numeric(fit$X))) ||
        !identical(fit_rows(fit), rows) || !isTRUE(all.equal(pglmm_offset(m), pglmm_offset(fit)))) {
      stop("The phyr design changed during refitting. Supply bootstrap.")
    }
    fit
  }
}

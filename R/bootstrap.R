#' Bootstrap confidence intervals for total or partial R2
#'
#' Simulate a response from the full fitted model, refit both models to
#' that same response, and repeat the original R2 comparison.
#' @inheritParams R2
#' @param phy Fitted tree for \code{phylolm} and logistic \code{phyloglm}
#'   simulations. Use the same tree for the full and reduced fits.
#' @param nsim Number of bootstrap replicates, at least two.
#' @param level Confidence level between zero and one.
#' @param seed Optional integer seed. If supplied, restore the caller's
#'   random number state on exit.
#' @param ... Arguments passed to \code{\link{R2}} for the original fits and
#'   each replicate, such as \code{sigma2_d}, \code{lik}, \code{resid} or
#'   \code{pred}.
#' @param bootstrap Optional function of \code{(mod, mod.r)} returning a list
#'   of two refitted models for one simulated response, in the same order.
#'   Return \code{NULL} as the second element for an automatic baseline.
#'   Use this to specify a different simulation or refitting procedure.
#' @return A list with \code{intervals} (estimate, percentile limits and
#'   number of finite draws by measure), \code{draws} (one row per attempt),
#'   \code{failures} and \code{warnings} (messages indexed by attempt),
#'   \code{level} and \code{nsim}. Failed estimates are \code{NA}. Limits
#'   require at least two finite estimates.
#' @details This is a parametric bootstrap conditional on the fitted design.
#'   Mixed models draw new random effects. Each replicate re-estimates the
#'   full and reduced parameters, including any automatic baseline.
#'   Automatic refits retain each model's ML or REML setting. The same
#'   likelihood checks as in \code{\link{R2_lik}} apply to the original
#'   comparison and every replicate. Measures unavailable in the original
#'   comparison are omitted from the bootstrap.
#'   Percentile intervals are approximate and can have poor coverage near a
#'   boundary. Inspect failures and warnings before interpreting them.
#'   Use many replicates for inference. The example uses few for speed.
#'
#' \strong{Automatic refits.} For \code{lm} and \code{glm} the design,
#'   offset and positive prior weights are kept. Binomial weights count
#'   trials. For two-column binomial counts with additional group weights,
#'   supply \code{bootstrap} to preserve the original grouping.
#'   Gaussian simulations use the fitted residual standard deviation.
#'   Other GLMs need a family simulator. For \code{lmer} and \code{glmer},
#'   use unconditional simulations and \code{lme4::refit}. Remove zero-weight
#'   rows and empty binomial groups before bootstrapping mixed models.
#'   For \code{lme4::glmer.nb}, rr2 calls \code{glmer.nb} on each simulated
#'   response to re-estimate shape. This uses the fitted design, weights,
#'   offsets and quadrature order with default optimization settings.
#'   Use a custom bootstrap for special fitting controls or random terms
#'   that cannot be reconstructed from the fitted model frame.
#'   A user-fixed negative binomial shape stays fixed.
#'   Automatic refits stop if only the full model estimates its shape,
#'   as when the reduced model comes from \code{update()}.
#'   The ML refits of REML \code{lmer} fits
#'   for likelihood R2 are expected and not listed in \code{warnings}.
#'
#'   For \code{nlme::lme} simulate new random coefficients at each level
#'   and within-group errors with the fitted variance and correlation.
#'   For \code{phylolm} and \code{gls}, Gaussian draws use the fitted
#'   covariance. Automatic \code{phylolm} refits require the fitted tree
#'   even for likelihood R2 alone. A mismatch gives a warning. Supply a
#'   custom bootstrap for \code{model = "GC"} or \code{input_error}.
#'   Logistic \code{phyloglm} uses \code{phylolm::rbinTrait}.
#'   For \code{binaryPGLMM} each draw includes a new phylogenetic effect.
#'   Keep the original data for \code{gls} and any objects referenced by
#'   the fitting calls available and unchanged.
#'
#'   For \code{glmmTMB} use \code{simulate} and refit the original
#'   components on the fitted rows. Keep the original data available and
#'   list predictors explicitly. For \code{MASS::glm.nb} each refit
#'   estimates its own negative binomial shape.
#'
#'   Formula-based frequentist phyr fits require stored calls and
#'   \code{simulate(mod, re.form = NA)} support. For binomial models,
#'   counts and proportions with trial weights can be used together.
#'   Supply \code{bootstrap} for other non-Gaussian phyr prior weights,
#'   custom random-effect lists or Bayesian fits. A parametric bootstrap
#'   confidence interval and a Bayesian posterior interval have different
#'   interpretations.
#'
#'   With a custom function, simulate once per call and preserve row names
#'   and the design in both refits. Errors and detected nonconvergence
#'   exclude the replicate. Finite estimates from fits with warnings are
#'   retained. The function stops if every attempt fails.
#' @examples
#' m <- lm(mpg ~ wt + hp, data = mtcars)
#' R2_boot(m, update(m, . ~ wt), nsim = 20, seed = 7)$intervals
#' @seealso \code{\link{R2}}, \code{\link{R2_compare}}
#' @export
R2_boot <- function(mod, mod.r = NULL, nsim = 999, level = 0.95, seed = NULL,
                    phy = NULL, ..., bootstrap = NULL) {
  if (!is.numeric(nsim) || length(nsim) != 1 || !is.finite(nsim) ||
      nsim < 2 || nsim != floor(nsim)) stop("nsim must be an integer of at least two.")
  if (!is.numeric(level) || length(level) != 1 || !is.finite(level) ||
      level <= 0 || level >= 1) stop("level must be between zero and one.")
  if (!is.null(seed)) {
    old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit(if (is.null(old)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else assign(".Random.seed", old, envir = .GlobalEnv))
    set.seed(seed)
  }
  estimate <- R2(mod, mod.r, phy = phy, ...)
  if (!length(estimate) || any(!is.finite(estimate))) {
    stop("Choose measures with finite estimates in the original comparison.")
  }
  if (is.null(bootstrap)) {
    # Likelihood alone uses stored log-likelihoods, but automatic simulation
    # and refitting still need the original phylolm covariance.
    if (identical(names(estimate), "R2_lik")) {
      for (m in list(mod, mod.r)) check_fitted_tree(m, phy)
    }
    draw <- paired_refits(mod, mod.r, phy)
  } else {
    if (!is.function(bootstrap)) stop("bootstrap must be a function.")
    draw <- function() bootstrap(mod, mod.r)
  }

  draws <- matrix(NA_real_, nsim, length(estimate), dimnames = list(NULL, names(estimate)))
  failures <- warnings <- rep(NA_character_, nsim)
  for (i in seq_len(nsim)) {
    notes <- character()
    result <- tryCatch(withCallingHandlers({
      fits <- draw()
      if (!is.list(fits) || length(fits) != 2 || is.null(fits[[1]]) ||
          is.null(fits[[2]]) != is.null(mod.r)) {
        stop("Return both refits in a list, preserving the baseline.")
      }
      for (fit in fits) check_refit(fit)
      ans <- R2(fits[[1]], fits[[2]], phy = phy, ...)
      ans[names(estimate)]
    }, warning = function(w) {
      # The original comparison already reports these expected refits.
      if (!inherits(w, c("rr2_ml_refit", "rr2_nb_baseline", "rr2_nb_shape"))) notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage")), error = identity)
    if (length(notes)) warnings[i] <- paste(unique(notes), collapse = "\n")
    if (inherits(result, "error")) {
      failures[i] <- conditionMessage(result)
    } else {
      ok <- is.finite(result)
      draws[i, ok] <- result[ok]
      if (!all(ok)) failures[i] <- paste("Unavailable or non-finite", paste(names(estimate)[!ok], collapse = ", "))
    }
  }
  used <- colSums(is.finite(draws))
  if (!any(used > 0)) stop("All bootstrap attempts failed. First failure: ", failures[1])
  if (any(used < nsim) || any(!is.na(warnings))) {
    warning(sum(!is.na(failures)), " of ", nsim, " attempts had failed estimates and ",
            sum(!is.na(warnings)), " generated warnings. Inspect failures and warnings.")
  }
  limits <- vapply(seq_along(estimate), function(j) {
    if (used[j] < 2) return(c(NA_real_, NA_real_))
    quantile(draws[, j], c(1 - level, 1 + level) / 2, na.rm = TRUE, names = FALSE)
  }, numeric(2))
  intervals <- data.frame(measure = names(estimate), estimate = as.numeric(estimate),
                          lower = limits[1, ], upper = limits[2, ], used = unname(used),
                          stringsAsFactors = FALSE)
  list(intervals = intervals, draws = draws, failures = failures, warnings = warnings,
       level = level, nsim = nsim)
}

# The response passed between the simulator and both refitters is a vector
# in full-model row order. Binomial responses are always proportions here.
# See response_generator() and response_refitter() for each model class.
fit_rows <- function(m) comparison_data(m)$rows

paired_refits <- function(mod, mod.r, phy) {
  # The default simulators combine group weights and trial counts. A
  # refit to those pooled draws would change the original likelihood.
  if (length(binomial_group_weights(mod)) || length(binomial_group_weights(mod.r))) {
    stop("Supply bootstrap for repeated binomial groups with extra weights.")
  }
  if (conditional_shape(mod, mod.r)) {
    stop("Estimate theta in both fits or supply bootstrap for a fixed-shape baseline.")
  }
  generate <- response_generator(mod, phy)
  full <- response_refitter(mod, phy)
  if (is.null(mod.r)) return(function() list(full(generate()), NULL))
  reduced <- response_refitter(mod.r, phy)
  rows <- fit_rows(mod)
  target <- fit_rows(mod.r)
  if (is.null(rows) || is.null(target)) stop("Row names are required for paired refits.")
  order <- match(target, rows)
  if (anyNA(order)) stop("Cannot align observations for bootstrap refits.")
  function() {
    y <- generate()
    list(full(y), reduced(y[order]))
  }
}

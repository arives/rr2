#' Transform a phylogeny based on a phylolm model
#'
#' Using a fitted phylolm model to transform branch lengths of a phylogeny
#'
#' @param phylolmMod A fitted phylolm model.
#' @param phy A phylogeny with class 'phylo'.
#' @return A transformed phylogeny restricted to the tips in the fit.
#'   For non-ultrametric OU models the tree alone excludes the tip
#'   multipliers used for prediction. Measurement error is also separate.
#' @export
#'
transf_phy <- function(phylolmMod, phy) {
  phylolm_transform(phylolmMod, phy)$tree
}

# Keep the tip multipliers as well as the branch lengths. phylolm reports
# OU diffusion variance, whereas the transformed tree has unit stationary
# variance. Measurement error is already on the response variance scale.
fitted_tree <- function(m, phy) {
  if (!inherits(phy, "phylo")) stop("Supply the fitted phylogeny as phy.")
  tips <- names(m$y)
  if (is.null(tips)) tips <- rownames(m$X)
  if (anyDuplicated(phy$tip.label) || !all(tips %in% phy$tip.label)) {
    stop("phy must have unique tip labels matching the fitted observations.")
  }
  if (!is.null(tips) && length(tips) < length(phy$tip.label)) {
    phy <- ape::drop.tip(phy, setdiff(phy$tip.label, tips))
  }
  if (length(phy$tip.label) != length(m$y)) stop("phy must match the fitted observations.")

  phy
}

phylolm_transform <- function(m, phy) {
  phy <- fitted_tree(m, phy)
  params <- NULL
  ou <- m$model %in% c("OUrandomRoot", "OUfixedRoot")
  if (!m$model %in% c("BM", "trend")) {
    key <- switch(m$model, OUrandomRoot = , OUfixedRoot = "alpha", EB = "rate", m$model)
    params <- stats::setNames(list(m$optpar), key)
  }
  tr <- phylolm::transf.branch.lengths(phy, model = m$model, parameters = params)
  tr$variance <- if (ou) m$sigma2 / (2 * m$optpar) else m$sigma2
  tr$error <- if (is.null(m$sigma2_error)) 0 else m$sigma2_error
  tr
}

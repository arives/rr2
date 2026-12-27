#' @importFrom utils tail
#' @importFrom phyr pglmm_predicted_values
#' @importFrom stats anova binomial family glm lm logLik model.frame model.matrix model.response optim pchisq pnorm poisson quantile reorder rnorm sd sigma update var na.omit fitted predict dnorm qnorm resid 
#' @importMethodsFrom Matrix t %*% crossprod diag tcrossprod solve determinant update
NULL

#' Invert logit function
#'
#' Convert numeric values between 0 and 1.
#'
#' @param x A numeric vector.
#' @export
inv.logit <- function(x) {
    1/(1 + exp(-x))
}

#' Partial R2
#'
#' Get partial R2 by comparing a model and its reduced model.
#'
#' @param mod A linear regression model.
#' @param mod.r A reduced model based on \code{mod}.
#' @return Partial R2. It can be negative if the reduced fit has a smaller residual sum of squares.
#' @export
partialR2 <- function(mod, mod.r) {
    check_comparison(mod, mod.r)
    anova.full <- anova(mod)
    anova.reduced <- anova(mod.r)
    
    sse.full <- tail(anova.full$`Sum Sq`, 1)
    sse.reduced <- tail(anova.reduced$`Sum Sq`, 1)
    
    return((sse.reduced - sse.full)/sse.reduced)
}

#' Adjusted partial R2
#'
#' Get adjusted partial R2 by comparing a model and its reduced model.
#'
#' @param mod A linear regression model.
#' @param df.f Residual degrees of freedom of \code{mod}.
#' @param mod.r A reduced model based on \code{mod}.
#' @param df.r Residual degrees of freedom of reduced \code{mod.r}.
#' @return A list with R2 and adjusted R2. The adjusted value can be negative.
#' @export
partialR2adj <- function(mod, df.f = stats::df.residual(mod),
                         mod.r, df.r = stats::df.residual(mod.r)) {
    check_comparison(mod, mod.r)
    anova.full <- anova(mod)
    anova.reduced <- anova(mod.r)
    
    sse.full <- tail(anova.full$`Sum Sq`, 1)
    sse.reduced <- tail(anova.reduced$`Sum Sq`, 1)
    
    R2 <- 1 - sse.full/sse.reduced
    
    R2.adj <- 1 - (sse.full/df.f)/(sse.reduced/df.r)
    
    return(list(R2 = R2, R2.adj = R2.adj))
}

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

#' Phylogenetic GLM for binary data
#'
#' Fitting phylogenetic generalized linear models for binary data (0 and 1).
#'
#' @param formula Regression formula.
#' @param data Data frame with one row per tip. Use tip labels as row
#'   names. With default sequential row names, tree order is assumed
#'   when these names do not match the labels.
#' @param phy Phylogenetic tree of type phylo with branch lengths.
#' @param s2.init Initial variance values for random terms, default is 0.1.
#' @param B.init Initial coefficient values for fixed terms, if not provided, will use those from \code{lm}.
#' @param tol.pql Tolerance value, default is 10^-6.
#' @param maxit.pql The number of iterations, default is 200.
#' @param maxit.reml The number of iterations for optim, default is 100.
#' @return A large list with class as \code{binaryPGLMM}.
#' @export
#'
binaryPGLMM <- function(formula, data = list(), phy, s2.init = 0.1, B.init = NULL, 
    tol.pql = 10^-6, maxit.pql = 200, maxit.reml = 100) {
    
    # Helper function for \code{binaryPGLMM}
    
    # par = s2, tinvW = invW, tH = H, tVphy = Vphy, tX = X save(s2, invW, H, Vphy, X,
    # file = 'pglmm.reml.RData')
    
    pglmm.reml <- function(par, tinvW, tH, tVphy, tX) {
        n <- dim(tX)[1]
        p <- dim(tX)[2]
        ss2 <- abs(Re(par))
        Cd <- ss2 * tVphy
        V <- tinvW + Cd
        LL <- 10^10
        if (sum(is.infinite(V)) == 0) {
            if (all(eigen(V)$values > 0)) {
                invV <- solve(V)
                logdetV <- determinant(V)$modulus[1]
                if (is.infinite(logdetV)) {
                  cholV <- chol(V)
                  logdetV <- 2 * sum(log(diag(chol(V))))
                }
                LL <- logdetV + t(tH) %*% invV %*% tH + determinant(t(tX) %*% invV %*% tX)$modulus[1]
            }
        }
        return(LL)
    }
    
    
    if (!inherits(phy, "phylo")) 
        stop("Object 'phy' is not of class 'phylo'.")
    if (is.null(phy$edge.length)) 
        stop("The tree has no branch lengths.")
    if (is.null(phy$tip.label)) 
        stop("The tree has no tip labels.")
    phy <- reorder(phy, "postorder")
    n <- length(phy$tip.label)
    mf <- model.frame(formula = formula, data = data)
    if (nrow(mf) != length(phy$tip.label)) 
        stop("Number of rows of the design matrix does not match with length of the tree.")
    if (anyDuplicated(phy$tip.label)) stop("The tree must have unique tip labels.")
    idx <- match(phy$tip.label, rownames(mf))
    if (anyNA(idx)) {
        if (!identical(rownames(mf), as.character(seq_len(n)))) {
            stop("Data row names must match the tip labels.")
        }
        warning("No tip labels in data, assuming rows are in tree order.")
        rownames(mf) <- phy$tip.label
    } else {
        mf <- mf[idx, , drop = FALSE]
    }
    X <- model.matrix(attr(mf, "terms"), data = mf)
    y <- model.response(mf)
    if (sum(!(y %in% c(0, 1)))) {
        stop("PGLMM.binary requires a binary response (dependent variable).")
    }
    if (var(y) == 0) {
        stop("The response (dependent variable) is always 0 or always 1.")
    }
    p <- ncol(X)
    Vphy <- ape::vcv(phy)
    Vphy <- Vphy/max(Vphy)
    Vphy <- Vphy/exp(determinant(Vphy)$modulus[1]/n)
    
    if (!is.null(B.init) & length(B.init) != p) {
        warning("B.init not correct length, so computed B.init using glm()")
    }
    if (is.null(B.init) | (!is.null(B.init) & length(B.init) != p)) {
        B.init <- t(matrix(glm(formula = formula, data = data, family = "binomial")$coefficients, 
            ncol = p))
    }
    B.init <- matrix(B.init, ncol = 1)
    B <- B.init
    s2 <- s2.init
    b <- matrix(0, nrow = n)
    beta <- rbind(B, b)
    mu <- stats::plogis(X %*% B)
    XX <- cbind(X, diag(1, nrow = n, ncol = n))
    C <- s2 * Vphy
    est.s2 <- s2
    est.B <- B
    oldest.s2 <- 10^6
    oldest.B <- matrix(10^6, nrow = length(est.B))
    iteration <- 0
    exitflag <- 0
    rcondflag <- 0
    while (((crossprod(est.s2 - oldest.s2) > tol.pql^2) | 
            (crossprod(est.B - oldest.B)/length(B) > tol.pql^2)) & 
           (iteration <= maxit.pql)) {
        iteration <- iteration + 1
        oldest.s2 <- est.s2
        oldest.B <- est.B
        est.B.m <- B
        oldest.B.m <- matrix(10^6, nrow = length(est.B))
        iteration.m <- 0
        while ((crossprod(est.B.m - oldest.B.m)/length(B) > tol.pql^2) & 
               (iteration.m <= maxit.pql)) {
            iteration.m <- iteration.m + 1
            oldest.B.m <- est.B.m
            invW <- diag(as.vector((mu * (1 - mu))^-1))
            V <- invW + C
            if (any(!is.finite(V)) || rcond(V) < 10^-10) {
                rcondflag <- rcondflag + 1
                B <- 0 * B.init + 0.001
                b <- matrix(0, nrow = n)
                beta <- rbind(B, b)
                mu <- stats::plogis(X %*% B)
                oldest.B.m <- matrix(10^6, nrow = length(est.B))
                invW <- diag(as.vector((mu * (1 - mu))^-1))
                V <- invW + C
            }
            invV <- solve(V)
            Z <- X %*% B + b + (y - mu)/(mu * (1 - mu))
            denom <- t(X) %*% invV %*% X
            num <- t(X) %*% invV %*% Z
            B <- as.matrix(solve(denom, num))
            b <- C %*% invV %*% (Z - X %*% B)
            beta <- rbind(B, b)
            mu <- stats::plogis(XX %*% beta)
            est.B.m <- B
        }
        H <- Z - X %*% B
        opt <- optim(fn = pglmm.reml, par = s2, tinvW = invW, tH = H, tVphy = Vphy, 
            tX = X, method = "BFGS", control = list(factr = 1e+12, maxit = maxit.reml))
        s2 <- abs(opt$par)
        C <- s2 * Vphy
        est.s2 <- s2
        est.B <- B
    }
    convergeflag <- "converged"
    if (iteration >= maxit.pql | rcondflag >= 3) {
        convergeflag <- "Did not converge; try increasing maxit.pql or starting with B.init values of .001"
    }
    converge.test.s2 <- (crossprod(est.s2 - oldest.s2))^0.5
    converge.test.B <- (crossprod(est.B - oldest.B))^0.5/length(est.B)
    invW <- diag(as.vector((mu * (1 - mu))^-1))
    V <- invW + C
    invV <- solve(V)
    Z <- X %*% B + b + (y - mu)/(mu * (1 - mu))
    denom <- t(X) %*% invV %*% X
    num <- t(X) %*% invV %*% Z
    B <- solve(denom, num)
    b <- C %*% invV %*% (Z - X %*% B)
    beta <- rbind(B, b)
    mu <- stats::plogis(XX %*% beta)
    H <- Z - X %*% B
    B.cov <- solve(t(X) %*% invV %*% X)
    B.se <- as.matrix(diag(B.cov))^0.5
    B.zscore <- B/B.se
    B.pvalue <- 2 * pnorm(abs(B/B.se), lower.tail = FALSE)
    LL <- opt$value
    lnlike.cond.reml <- -0.5 * (n - p) * log(2 * pi) + 
      0.5 * determinant(t(X) %*% X)$modulus[1] - 0.5 * LL
    LL0 <- pglmm.reml(par = 0, tinvW = invW, tH = H, tVphy = Vphy, tX = X)
    lnlike.cond.reml0 <- -0.5 * (n - p) * log(2 * pi) + 0.5 * determinant(t(X) %*% 
        X)$modulus[1] - 0.5 * LL0
    P.H0.s2 <- pchisq(2 * (lnlike.cond.reml - lnlike.cond.reml0), df = 1, lower.tail = F)/2
    
    results <- list(formula = formula, B = B, B.se = B.se, B.cov = B.cov, B.zscore = B.zscore, 
        B.pvalue = B.pvalue, s2 = s2, P.H0.s2 = P.H0.s2, mu = mu, b = b, B.init = B.init, 
        X = X, y = y, phy = phy, data = data, H = H, VCV = Vphy, V = V, convergeflag = convergeflag, 
        iteration = iteration, converge.test.s2 = converge.test.s2, converge.test.B = converge.test.B, 
        rcondflag = rcondflag)
    class(results) <- "binaryPGLMM"
    
    results
}

# Intercept-only fits on the observations actually used by lm, glm and
# lme4. Use the weights in the model frame: for cbind(successes, failures)
# glm itself multiplies these weights by the numbers of trials.
null_model <- function(mod) {
  mf <- model.frame(mod)
  y <- model.response(mf)
  w <- stats::model.weights(mf)
  o <- stats::model.offset(mf)
  if (inherits(mod, c("glm", "glmerMod"))) {
    return(stats::glm(y ~ 1, weights = w, offset = o, family = family(mod)))
  }
  stats::lm(y ~ 1, weights = w, offset = o)
}

# Response on the scale of fitted probabilities.
glm_response <- function(mod) {
  y <- model.response(model.frame(mod))
  if (is.matrix(y) && ncol(y) == 2) y <- y[, 1] / rowSums(y)
  if (is.factor(y)) y <- as.numeric(y) - 1
  as.vector(y)
}

# Helpers for models fitted by phyr::pglmm() and phyr::pglmm_compare() ----

is_pglmm <- function(mod) {
  inherits(mod, c("pglmm", "communityPGLMM", "pglmm_compare"))
}

pglmm_has_null <- function(mod) {
  is.null(mod$samp_var) &&
    mod$family %in% c("gaussian", "binomial", "poisson", "nbinomial", "Gamma", "gamma")
}

pglmm_link <- function(mod) {
  link <- attr(mod$family, "link")
  if (!is.null(link)) return(link)
  switch(mod$family, binomial = , beta = , betabinomial = ,
         zeroinflated.binomial = , zeroinflatedbinomial1 = "logit",
         gaussian = "identity", "log")
}

pglmm_trials <- function(mod) {
  mod$family %in% c("binomial", "betabinomial", "zeroinflated.binomial", "zeroinflatedbinomial1")
}

pglmm_size <- function(mod) {
  size <- mod$size
  if (is.null(size) && isTRUE(mod$bayes)) size <- mod$inla.model$.args$Ntrials
  if (is.null(size)) 1 else as.vector(size)
}

# phyr stores successes in Y and trials in size. The fitted mean is a
# probability, including for proportions fitted with weights.
pglmm_response <- function(mod) {
  y <- as.vector(mod$Y)
  if (pglmm_trials(mod)) y <- y / pglmm_size(mod)
  y
}

# Sparse Bayesian fits keep fitted means in a one-column data frame and
# the offset in the fixed-effects formula.
pglmm_mu <- function(mod) {
  if (is.data.frame(mod$mu)) mod$mu[[1]] else as.vector(mod$mu)
}

pglmm_offset <- function(mod) {
  if (!is.null(mod$offset)) return(as.vector(mod$offset))
  if (isTRUE(mod$bayes) && !is.null(attr(stats::terms(mod$formula), "offset"))) {
    return(stats::model.offset(model.frame(mod$formula, data = mod$data)))
  }
  NULL
}

# The residual fraction of an intercept-only model is one, even when
# there is no lm/glm equivalent to fit for a likelihood comparison.
pglmm_constant_baseline <- function(mod) {
  o <- pglmm_offset(mod)
  is.null(o) || all(o == o[1])
}

# Older Bayesian fits use INLA family names.
pglmm_zi_family <- function(mod) {
  switch(mod$family,
         zeroinflated.poisson = , zeroinflatedpoisson1 = "poisson",
         zeroinflated.nbinomial = , zeroinflatednbinomial1 = "nbinomial",
         zeroinflated.binomial = , zeroinflatedbinomial1 = "binomial",
         NULL)
}

pglmm_extended_resid <- function(mod) {
  is_pglmm(mod) && (mod$family %in% c("beta", "betabinomial") || !is.null(pglmm_zi_family(mod)))
}

pglmm_resid_problem <- function(mod, mod.r) {
  if (pglmm_has_null(mod)) return(NULL)
  if (!is.null(mod$samp_var)) {
    return("R2_resid is unavailable with known sampling variances. Use phyr::pglmm_heterogeneity(mod) to summarize heterogeneity.")
  }
  if (!pglmm_extended_resid(mod)) {
    return("There is no R2_resid method for this pglmm model.")
  }
  for (m in list(mod, mod.r)) {
    if (!is_pglmm(m) || is.null(pglmm_zi_family(m))) next
    # A fitted zero coefficient does not turn a varying model into a
    # constant one. Check the specification as well as the probabilities.
    zi <- m[["zi"]]
    if (!is.null(m$ziformula) || length(zi) > 1) {
      return("R2_resid requires constant zero inflation in both models.")
    }
    if (length(zi) != 1 || !is.finite(zi) || zi < 0 || zi >= 1) {
      return("R2_resid requires a zero-inflation probability in [0, 1).")
    }
  }
  if (is.null(mod.r) && !pglmm_constant_baseline(mod)) {
    return("Supply mod.r for R2_resid with a varying offset.")
  }
  NULL
}

# Keep the link, offset and weights of the full model in the null model.
# Binomial trial counts already include the weights.
pglmm_null_model <- function(mod) {
  if (!pglmm_has_null(mod)) stop("Supply mod.r for this pglmm model.")
  y <- as.vector(mod$Y)
  names(y) <- rownames(mod$X)
  fam <- mod$family
  w <- mod$prior.weights
  if (is.null(w) || pglmm_trials(mod)) w <- rep(1, length(y))
  o <- pglmm_offset(mod)
  if (is.null(o)) o <- rep(0, length(y))
  if (fam == "gaussian") return(stats::lm(y ~ 1, weights = w, offset = o))
  if (fam == "nbinomial") {
    offset <- stats::offset
    return(MASS::glm.nb(y ~ 1 + offset(o), weights = w))
  }
  if (fam == "binomial") {
    size <- pglmm_size(mod)
    if (any(size != 1)) y <- cbind(y, size - y)
    f <- stats::binomial(link = pglmm_link(mod))
  } else if (fam == "poisson") {
    f <- stats::poisson()
  } else {
    f <- stats::Gamma(link = "log")
  }
  stats::glm(y ~ 1, weights = w, offset = o, family = f)
}

# Reject comparisons on different data before R can recycle a shorter
# response. A pglmm_compare fit may have reordered the rows by tip label.
pglmm_reduced <- function(mod, mod.r) {
  if (is.null(mod.r)) return(pglmm_null_model(mod))
  trials <- pglmm_trials(mod)
  if (is_pglmm(mod.r)) {
    fam <- mod.r$family
    link <- pglmm_link(mod.r)
    y <- pglmm_response(mod.r)
    w <- if (trials) pglmm_size(mod.r) else mod.r$prior.weights
    rows <- rownames(mod.r$X)
  } else if (inherits(mod.r, "lm")) {
    fam <- family(mod.r)$family
    if (grepl("^Negative Binomial", fam)) fam <- "nbinomial"
    link <- family(mod.r)$link
    y <- glm_response(mod.r)
    w <- if (inherits(mod.r, "glm")) mod.r$prior.weights else mod.r$weights
    rows <- rownames(model.frame(mod.r))
  } else {
    stop("mod.r must be a pglmm, pglmm_compare, lm or glm model.")
  }
  if (tolower(fam) != tolower(mod$family) || link != pglmm_link(mod)) {
    stop("mod and mod.r must have the same family and link.")
  }
  n <- nrow(mod$X)
  if (length(y) != n) stop("mod and mod.r must use the same observations.")
  idx <- seq_len(n)
  if (!is.null(rownames(mod$X)) && !is.null(rows)) {
    idx <- match(rownames(mod$X), rows)
    if (anyNA(idx) || anyDuplicated(idx)) stop("mod and mod.r must use the same observations.")
  }
  same <- function(x, z, default = 1) {
    value <- function(a) if (is.null(a)) rep(default, n) else rep_len(as.numeric(a), n)
    isTRUE(all.equal(value(x), value(z)[idx], tolerance = 1e-12))
  }
  if (!same(pglmm_response(mod), y)) stop("mod and mod.r must have the same response.")
  if (!same(if (trials) pglmm_size(mod) else mod$prior.weights, w)) {
    stop("mod and mod.r must have the same weights or numbers of trials.")
  }
  if (!same(mod$samp_var, mod.r$samp_var, 0)) stop("mod and mod.r must have the same sampling variances.")
  mod.r
}

# Neither a working likelihood nor a restricted likelihood is the ML
# likelihood of the response required by R2_lik().
pglmm_lik_problem <- function(mod) {
  if (!is_pglmm(mod)) return(NULL)
  if (isTRUE(mod$bayes)) return("R2_lik is not defined for pglmm(bayes = TRUE).")
  if (mod$family != "gaussian" && !identical(mod$method, "Laplace")) {
    return("R2_lik requires a likelihood. Refit PQL models with method = 'Laplace'.")
  }
  if (isTRUE(mod$REML)) return("Refit pglmm models with REML = FALSE for R2_lik.")
  NULL
}

# The distribution-specific variance sigma2_d of R2_resid() for a family and
# link (from the response y and the fitted means mu): the variance of the
# working residuals ("s2w"), or for binomial models with the logit link, the
# options "NS" and "rNS". Families with the log link (poisson, negative
# binomial, Gamma) have the working residuals (y - mu) / mu.
glm_sig2e <- function(y, mu, family, link, sigma2_d) {
  if (family == "binomial") {
    if (sigma2_d == "s2w") {
      g <- stats::make.link(link)
      return(stats::var((y - mu) / g$mu.eta(g$linkfun(mu))))
    }
    if (link == "probit" && sigma2_d == "NS") return(1)
    if (link != "logit") stop("Use sigma2_d = 's2w' for this link.")
    if (sigma2_d == "NS") return(pi^2 / 3)
    return(0.8768809 * pi^2 / 3)
  }
  if (link == "log") return(stats::var((y - mu) / mu))
  if (family == "poisson") {
    g <- stats::make.link(link)
    return(stats::var((y - mu) / g$mu.eta(g$linkfun(mu))))
  }
  stop("There is no R2_resid method for this family and link.")
}

# The variance of the random effects of a pglmm_compare fit of a non-gaussian
# family, on the scale of the linear predictor: the phylogenetic variance
# times the geometric mean of the diagonal of the covariance matrix of the
# species (as for binaryPGLMM), plus the variance of the observation-level
# term 1|obs, if any (as for glmer, where the variances of all the random
# terms are added). phyr >= 1.4.0 no longer keeps the covariance matrix
# (vcv.phy): its diagonal is then the root-to-tip distances, standardized as
# by phyr (mean equal to the scale factor of the phylogenetic term).
pglmm_compare_ranef_var <- function(mod) {
  s2 <- mod$s2n
  is.obs <- if (is.null(names(s2))) rep(FALSE, length(s2)) else names(s2) == "1|obs"
  s2.phy <- s2[!is.obs][1]
  s2.obs <- sum(s2[is.obs])
  phyV <- mod$vcv.phy[[1]]
  if (!is.null(phyV)) {
    d <- diag(as.matrix(phyV))
  } else {
    phy <- mod$phy
    d <- ape::node.depth.edgelength(phy)[seq_along(phy$tip.label)]
    sf <- mod$scale_factors
    sf <- if (!is.null(sf) && !is.null(names(sf)) && any(!names(sf) %in% "1|obs")) {
      sf[!names(sf) %in% "1|obs"][1]
    } else {
      1
    }
    d <- d / mean(d) * sf
  }
  as.numeric(exp(mean(log(s2.phy * d))) + s2.obs)
}

# Variance for an average level of each term, as in phyr. For slopes
# multiply by the mean square of the covariate. The order of s2r followed
# by s2n need not be that of random.effects or scale_factors.
pglmm_ranef_var <- function(mod) {
  s2 <- c(mod$s2r, mod$s2n)
  re <- mod$random.effects
  if (is.null(names(s2))) {
    nested <- lengths(re) != 3
    re <- c(re[!nested], re[nested])
  } else {
    re <- re[names(s2)]
  }
  if (length(re) != length(s2)) stop("Cannot match the random terms to their variances.")
  # Sparse INLA fits keep empty entries in random.effects. Recover
  # slope covariates from the parsed terms and the data used for the fit.
  if (!is.null(mod$bayes_sparse)) {
    x <- lapply(names(s2), function(nm) {
      lhs <- mod$re_terms[[nm]]$lhs
      if (nm == "1|obs" || identical(lhs, "1")) return(1)
      if (is.null(lhs) || is.null(mod$data[[lhs]])) stop("Missing covariate for random term ", nm)
      mod$data[[lhs]]
    })
    names(x) <- names(s2)
  } else {
    if (any(lengths(re) == 0)) stop("Cannot match the random terms to their variances.")
    x <- lapply(re, function(term) if (length(term) == 1) 1 else term[[1]])
  }
  sf <- mod$scale_factors
  if (is.null(sf)) {
    # Older phyr models store the covariance matrices themselves.
    sf <- vapply(re, function(term) {
      V <- term[[min(length(term), 3)]]
      if (is.list(V)) V <- V[[1]]
      if (is.null(V)) 1 else mean(diag(V))
    }, numeric(1))
  } else if (!is.null(names(s2))) {
    sf <- sf[names(s2)]
  }
  s2 <- s2 * sf
  mx2 <- vapply(x, function(z) mean(z^2), numeric(1))
  v <- sum(s2 * mx2)

  # A correlated intercept and slope contribute 2 cov(b0,b1) mean(x).
  rho <- mod$spatial$cor
  for (nm in names(rho)) {
    slope <- sub("^1[+]", "", nm)
    intercept <- sub("^[^|]*", "1", slope)
    covar <- rho[[nm]] * sqrt(s2[[intercept]] * s2[[slope]])
    v <- v + 2 * covar * mean(x[[slope]])
  }
  v
}

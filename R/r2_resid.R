#' Calculate R2_resid
#'
#' Calculate partial and total R2s for LMM, GLMM, PGLS, and PGLMM using R2_resid, an extension of ordinary least-squares (OLS) R2s. For LMMs and GLMMs, R2_resid is related to the method proposed by Nakagawa and Schielzeth (2013).
#' 

#' @param mod A model fitted with \code{lm}, \code{glm}, \code{lmer},
#'   \code{glmer}, \code{phylolm}, phylogenetic \code{gls},
#'   \code{pglmm}, \code{pglmm_compare} or \code{rr2::binaryPGLMM}.
#'   GLMs and \code{glmer} models must use the binomial or Poisson family.
#' @inheritParams R2
#' @return A numeric residual R2.
#' @export
#'
#' @details For a measure of residual variation \eqn{S}, the partial R2 is
#' \deqn{R^2_{resid} = 1 - S_f / S_r,}
#' where the subscripts denote the full and reduced models. Omit
#' \code{mod.r} to compare with an intercept-only model.
#'
#' \strong{Gaussian mixed models.} For \code{lmer} and community
#' \code{pglmm} models, \eqn{S} is the residual variance. For a reduced
#' \code{lm} it is the residual sum of squares divided by the sample size.
#' Use maximum likelihood when the fixed effects differ.
#'
#' \strong{Phylogenetic regression.} For \code{phylolm} and phylogenetic
#' \code{gls}, scale the variance by the total branch length of the
#' transformed tree divided by its number of tips. Gaussian
#' \code{pglmm_compare} models add the scaled phylogenetic variance to the
#' independent residual variance. Only \code{phylolm} needs \code{phy}.
#'
#' \strong{Generalized mixed models.} For GLMs, GLMMs and non-Gaussian
#' PGLMMs use the fraction
#' \deqn{S = \sigma_d^2 / (\sigma_x^2 + \sigma_b^2 + \sigma_d^2).}
#' Here \eqn{\sigma_x^2} is the variance of the fixed linear predictor,
#' including any offset, and \eqn{\sigma_b^2} is the random-effect variance.
#' For \code{glmer} use the mean diagonal of \eqn{ZGZ^T}. For community
#' \code{pglmm} models, each variance is multiplied by the mean diagonal of
#' its standardized covariance matrix and, for slopes, the mean squared
#' covariate. Include the cross term for correlated intercepts and slopes.
#' This average-level convention can differ from averaging over observations
#' when diagonal entries vary and groups are unbalanced. For non-Gaussian
#' \code{pglmm_compare} and \code{binaryPGLMM} models use the geometric
#' mean of the phylogenetic diagonal. Observation-level variance is added
#' separately.
#'
#' The default \code{"s2w"} uses the variance of working residuals,
#' \eqn{g'(\mu)(y-\mu)}, where \eqn{g} is the link function. For grouped
#' binomial data, \eqn{y} is a proportion. For a logit link, \code{"NS"}
#' uses \eqn{\pi^2/3} and \code{"rNS"} uses \eqn{0.8768809\pi^2/3}.
#' For probit, \code{"NS"} uses one. Use \code{"s2w"} for complementary
#' log-log links and for Poisson, negative binomial and Gamma phyr fits.
#'
#' \strong{Extensions for phyr models.} Beta, beta-binomial and constant
#' zero-inflation fits extend the working-residual approach of Ives (2019).
#' For each observation let \eqn{m} be the response mean and \eqn{D} its
#' derivative with respect to the conditional linear predictor. Use
#' proportions for grouped responses. The default \code{"s2w"} uses the
#' sample variance of \eqn{(y-m)/D}. The optional \code{"delta"} takes the
#' geometric mean across observations of \eqn{Var(Y)/D^2}, a first-order
#' approximation using the fitted distribution. Use the same method for
#' the full and reduced models. Neither choice assigns a separate share of
#' explained variance to dispersion or to extra zeros.
#'
#' For beta and beta-binomial models with logit link, \eqn{D=m(1-m)}.
#' The conditional variance for beta data is \eqn{D/(1+\phi)}, where
#' \eqn{\phi} is the fitted precision. For beta-binomial proportions,
#' multiply this variance by \eqn{(n+\phi)/n} for \eqn{n} trials.
#'
#' For zero-inflated Poisson, negative binomial or binomial models, let
#' \eqn{q} be one minus the constant probability of an extra zero, and
#' \eqn{u} and \eqn{V} the mean and variance of the conditional distribution.
#' Then \eqn{m=qu} and \eqn{Var(Y)=qV+q(1-q)u^2}. For counts with log link,
#' \eqn{D=qu}. For binomial proportions with logit link, \eqn{D=qu(1-u)}.
#' Models with a separate predictor for zero inflation have no common
#' single-predictor scale here. Use \code{\link{R2_pred}} or, for maximum
#' likelihood fits, \code{\link{R2_lik}} with an explicit reduced model.
#'
#' With a constant baseline the reduced residual fraction is one. These
#' families require an explicit reduced fit when the offset varies.
#' Residual R2 is unavailable for models with known sampling variances.
#' Use \code{phyr::pglmm_heterogeneity(mod)} to summarize heterogeneity.
#'
#' @examples 
#' library(ape)
#' library(phylolm)
#' library(lme4)
#' library(nlme)
#' library(phyr)
#' 
#' set.seed(12345)
#' p1 <- 10
#' nsample <- 10
#' n <- p1 * nsample
#' 
#' d <- data.frame(x1 = 0, x2 = 0, u1 = rep(1:p1, each = nsample),
#'                 u2 = rep(1:p1, times = nsample))
#' d$u1 <- as.factor(d$u1)
#' d$u2 <- as.factor(d$u2)
#' 
#' b1 <- 1
#' b2 <- -1
#' sd1 <- 1.5
#' 
#' d$x1 <- rnorm(n = n)
#' d$x2 <- rnorm(n = n)
#' d$y.lmm <- b1 * d$x1 + b2 * d$x2 + 
#'   rep(rnorm(n = p1, sd = sd1), each = nsample) +
#'   rep(rnorm(n = p1, sd = sd1), times = nsample) + 
#'   rnorm(n = n)
#' 
#' prob <- inv.logit(b1 * d$x1 + rep(rnorm(n = p1, sd = sd1), each = nsample))
#' d$y.glmm <- rbinom(n = n, size = 1, prob = prob)
#' 
#' # LMM with two fixed and two random effects ----
#' z.f <- lmer(y.lmm ~ x1 + x2 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' z.x <- lmer(y.lmm ~ x1 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' z.v <- lmer(y.lmm ~ 1 + (1 | u2), data = d, REML = FALSE)
#' z.0 <- lm(y.lmm ~ 1, data = d)
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # GLMM with one fixed and one random effect ----
#' z.f <- glmer(y.glmm ~ x1 + (1 | u1), data = d, family = 'binomial')
#' z.x <- glmer(y.glmm ~ 1 + (1 | u1), data = d, family = 'binomial')
#' z.v <- glm(y.glmm ~ x1, data = d, family = 'binomial')
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # The partial contribution of x1 in a Gaussian community model
#' m <- pglmm(y.lmm ~ x1 + x2 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' m.r <- pglmm(y.lmm ~ x2 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' R2_resid(m, m.r)
#'
#' # Beta regression with a site intercept in versions of phyr with beta models
#' if (utils::packageVersion("phyr") >= "1.9.9") {
#'   d$b <- plogis(d$y.glmm + d$x1 + d$x2)
#'   m <- pglmm(b ~ x1 + (1 | u1), data = d, family = "beta", REML = FALSE)
#'   R2_resid(m)
#'   R2_resid(m, sigma2_d = "delta")
#' }
#'
#' # PGLS with a single fixed effect ----
#' n <- 100
#' d <- data.frame(x = array(0, dim = n), y = 0)
#' 
#' b1 <- 1.5
#' signal <- 0.7
#' 
#' phy <- compute.brlen(rtree(n = n), method = 'Grafen', power = 1)
#' phy.x <- compute.brlen(phy, method = 'Grafen', power = .0001)
#' 
#' # Generate random data
#' x <- rTraitCont(phy.x, model = 'BM', sigma = 1)
#' e <- signal ^ 0.5 * rTraitCont(phy, model = 'BM', sigma = 1) +
#'   (1 - signal) ^ 0.5 * rnorm(n = n)
#' d$x <- x[match(names(e), names(x))]
#' d$y <- b1 * x + e
#' rownames(d) <- phy$tip.label
#' d$sp <- phy$tip.label
#' 
#' z.x <- pglmm_compare(y ~ 1, phy = phy, data = d, REML=FALSE)
#' z.f <- pglmm_compare(y ~ x, phy = phy, data = d, REML=FALSE)
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' z.x <- phylolm(y ~ 1, phy = phy, data = d, model = 'lambda')
#' z.f <- phylolm(y ~ x, phy = phy, data = d, model = 'lambda')
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_resid(z.f, z.x, phy = phy)
#' R2_resid(z.f, z.v, phy = phy)
#' R2_resid(z.f, phy = phy)
#' 
#' # This also works for models fit with gls() in {nlme}
#' z.f <- gls(y ~ x, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.x <- gls(y ~ 1, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # But note that you need to define weights for gls() with non-ultrametric trees;
#' # if not, you will get a error "Matrix is not block-diagonal"
#' 
#' phy.nu <- rtree(n = n)
#' 
#' # Generate random data
#' e <- signal ^ 0.5 * rTraitCont(phy.nu, model = 'BM', sigma = 1) +
#'   (1 - signal) ^ 0.5 * rnorm(n = n)
#' d$x <- x[match(names(e), names(x))]
#' d$y <- b1 * x + e
#' rownames(d) <- phy.nu$tip.label
#' d$sp <- phy.nu$tip.label
#' 
#' weights <- diag(vcv.phylo(phy.nu))
#' z.x <- gls(y ~ 1,data = d,
#'          correlation = corPagel(1, phy.nu, form = ~sp),
#'          weights=varFixed(~weights), method = "ML")
#' z.f <- gls(y ~ x,data = d,
#'          correlation = corPagel(1, phy.nu, form = ~sp),
#'          weights=varFixed(~weights), method = "ML")
#' z.v <- lm(y ~ x, weights = 1/weights, data = d)
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # PGLMM with one fixed effect ----
#' 
#' n <- 100
#' b1 <- 1.5
#' signal <- 2
#' 
#' phy <- compute.brlen(rtree(n = n), method = 'Grafen', power = 1)
#' phy.x <- compute.brlen(phy, method = 'Grafen', power = .0001)
#' 
#' # Generate random data
#' x <- rnorm(n)
#' d <- data.frame(x = x, y = 0)
#' 
#' e <- signal * rTraitCont(phy, model = 'BM', sigma = 1)
#' e <- e[match(phy$tip.label, names(e))]
#' 
#' d$y <- rbinom(n = n, size = 1, prob = inv.logit(b1 * d$x + e))
#' rownames(d) <- phy$tip.label
#' 
#' # Use the function pglmm_compare in {phyr}.
#' z.f <- pglmm_compare(y ~ x, data = d, family = "binomial", phy = phy)
#' z.x <- pglmm_compare(y ~ 1, data = d, family = "binomial", phy = phy)
#' z.v <- glm(y ~ x, data = d, family = 'binomial')
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' @author Anthony R. Ives
#' @references Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for regression models. Journal of Open Source Software. DOI:10.21105/joss.01028
#' 
#' Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages 234-251. DOI:10.1093/sysbio/syy060
#' 
#' Ives A. R., Garland T., Jr. 2014. Phylogenetic regression for binary dependent variables. In: Garamszegi LZ editor. Modern Phylogenetic Comparative Methods and Their Application in Evolutionary Biology. Berlin Heidelberg, Springer-Verlag, p. 231-261.
#' 
#' Nakagawa S., Schielzeth H. 2013. A general and simple method for obtaining R2 from generalized linear mixed-effects models. Methods in Ecology and Evolution, 4:133-142.
#' 
#' Nakagawa S., Johnson P. C. D., Schielzeth H. 2017. The coefficient of determination R2 and intra-class correlation coefficient from generalized linear mixed-effects models revisited and expanded. Journal of the Royal Society Interface, 14.
#' 
R2_resid <- function(mod = NULL, mod.r = NULL, sigma2_d = c("s2w", "NS", "rNS", "delta"), phy = NULL) {
    check_comparison(mod, mod.r)
    if (class(mod)[1] == "merModLmerTest") 
        class(mod) <- "lmerMod"
    
    if (!is.element(class(mod)[1], c("lm", "glm", "lmerMod", "glmerMod", "phylolm", "gls", "pglmm", "communityPGLMM", "pglmm_compare", "binaryPGLMM"))) {
        stop("mod must be class one of classes lm, glm, lmerMod, glmerMod, phylolm, gls, pglmm, communityPGLMM, pglmm_compare, binaryPGLMM.")
    }
    
    sigma2_d <- match.arg(sigma2_d)
    if (sigma2_d == "delta" && !pglmm_extended_resid(mod)) {
      stop("The delta approximation is unavailable for this model.")
    }

    if (class(mod)[1] == "lm") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (!is.element(class(mod.r)[1], c("lm"))) {
            stop("mod.r must be class lm.")
        }
        return(R2_resid.lm(mod, mod.r))
    }
    
    if (class(mod)[1] == "glm") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (!is.element(class(mod.r)[1], c("glm"))) {
            stop("mod.r must be class glm.")
        }
        if (family(mod)$family != family(mod.r)$family || family(mod)$link != family(mod.r)$link) {
            stop("Sorry, but mod and mod.r must be from the same family of distributions with the same link.")
        }
        if (!is.element(family(mod)[[1]], c("binomial", "poisson"))) {
            stop("Sorry, but R2_resid only works for family = binomial or poisson.")
        }
        
        return(R2_resid.glm(mod, mod.r, sigma2_d = sigma2_d))
    }
    
    if (class(mod)[1] == "lmerMod") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (class(mod.r)[1] == "merModLmerTest") 
            class(mod.r) <- "lmerMod"
        if (!is.element(class(mod.r)[1], c("lmerMod", "lm"))) {
            stop("mod.r must be class lmerMod or lm.")
        }
        return(R2_resid.lmerMod(mod, mod.r))
    }
    
    if (class(mod)[1] == "glmerMod") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (!is.element(class(mod.r)[1], c("glmerMod", "glm"))) {
            stop("mod.r must be class glmerMod or glm.")
        }
        if (family(mod)$family != family(mod.r)$family || family(mod)$link != family(mod.r)$link) {
            stop("Sorry, but mod and mod.r must be from the same family of distributions with the same link.")
        }
        if (!is.element(family(mod)[[1]], c("binomial", "poisson"))) {
            stop("Sorry, but R2_resid only works for family = binomial or poisson.")
        }
        
        return(R2_resid.glmerMod(mod, mod.r, sigma2_d = sigma2_d))
    }
    
    if (class(mod)[1] == "phylolm") {
       if (!is.object(mod.r)) {
        y <- mod$y
        mod.r <- lm(y ~ 1)
      }
      if (!is.element(class(mod.r)[1], c("phylolm", "lm"))) {
        stop("mod.r must be class phylolm or lm.")
      }
      return(R2_resid.phylolm(mod, mod.r, phy))
    }
    
    if (class(mod)[1] == "gls") {
      if (!is.object(mod.r)) {
        y <- mod$fitted + mod$residuals
        mod.r <- lm(y ~ 1)
      }
      if (!is.element(class(mod.r)[1], c("gls", "lm"))) {
        stop("mod.r must be class gls or lm.")
      }
      
      if(is.element(class(mod$modelStruct$corStruct)[1], c("corBrownian", "corMartins", "corGrafen", "corPagel", "corBlomberg"))){
        return(R2_resid.gls.phylo(mod, mod.r))
      }else{
        stop("There is no R2_resid method for nlme models that are not phylogenetic.")
      }
    }
    
    if (is_pglmm(mod)) {
      problem <- pglmm_resid_problem(mod, mod.r)
      if (!is.null(problem)) stop(problem)
      if (is.null(mod.r) && !pglmm_has_null(mod)) {
        return(1 - glm_resid_fraction(mod, sigma2_d))
      }
      return(R2_resid.pglmm(mod, pglmm_reduced(mod, mod.r), sigma2_d))
    }

    if (class(mod)[1] == "binaryPGLMM") {
        if (!is.object(mod.r)) {
            y <- mod$y
            if(any(y < 0 | y > 1)){
              mod.r <- glm(cbind(y, mod$size-y) ~ 1, family = "binomial")
            }else{
              mod.r <- glm(y ~ 1, family = "binomial")
            }
         }
        if (!is.element(class(mod.r)[1], c("binaryPGLMM", "glm"))) {
            stop("mod.r must be class binaryPGLMM or glm.")
        }
        
        return(R2_resid.binaryPGLMM(mod, mod.r, sigma2_d = sigma2_d))
    }
}

R2_resid.lm <- function(mod = NULL, mod.r = NULL) {
    1 - (stats::deviance(mod) / stats::nobs(mod)) / (stats::deviance(mod.r) / stats::nobs(mod.r))
}

R2_resid.glm <- function(mod, mod.r, sigma2_d) {
  1 - glm_resid_fraction(mod, sigma2_d) / glm_resid_fraction(mod.r, sigma2_d)
}

R2_resid.lmerMod <- function(mod = NULL, mod.r = NULL) {
    sigma2.r <- if (inherits(mod.r, "lm")) {
      stats::deviance(mod.r) / stats::nobs(mod.r)
    } else {
      stats::sigma(mod.r)^2
    }
    1 - stats::sigma(mod)^2 / sigma2.r
}

R2_resid.glmerMod <- R2_resid.glm

R2_resid.phylolm <- function(mod = NULL, mod.r = NULL, phy = NULL) {
    
    X <- mod$X
    n <- dim(X)[1]
    
    if (!mod$model %in% c("lambda", "OUrandomRoot", "OUfixedRoot", "BM", "kappa", 
        "delta", "EB", "trend")) {
        stop("Evolution model not supported yet.")
    }
    
    phy.f <- transf_phy(mod, phy)
    
    scal <- sum(phy.f$edge.length)/n
    sigma2 <- mod$sigma2
    
    if (inherits(mod.r, "phylolm")) {
        if (!mod.r$model %in% c("lambda", "OUrandomRoot", "OUfixedRoot", "BM", "kappa", 
            "delta", "EB", "trend")) {
            stop("Evolution model not supported yet.")
        }
        
        X.r <- mod.r$X
        p.r <- dim(X.r)[2]
        
        phy.r <- transf_phy(mod.r, phy)
        
        scal.r <- sum(phy.r$edge.length)/n
        sigma2.r <- mod.r$sigma2
    }
    
    if (inherits(mod.r, "lm")) {
        X.r <- model.matrix(mod.r)
        p.r <- dim(X.r)[2]
        scal.r <- 1
        sigma2.r <- (n - p.r)/n * stats::sigma(mod.r)^2
    }
    
    R2_resid <- 1 - (scal * sigma2)/(scal.r * sigma2.r)
    return(R2_resid)
}

R2_resid.gls.phylo <- function(mod = NULL, mod.r = NULL) {
  
  n <- mod$dims$N
  
  cormatrix <- nlme::corMatrix(mod$modelStruct$corStruct)
  if(length(cormatrix)>1) {
    cormatrix <- Matrix::bdiag(cormatrix)
    cormatrix <- as.matrix(cormatrix)
  }
  
  if(!is.null(attr(mod$modelStruct$varStruct, 'weights'))){
    VCVdiag <- 1/attr(mod$modelStruct$varStruct, 'weights')
    VCV.f <- diag(VCVdiag) %*% cormatrix %*% diag(VCVdiag)
    phy.f <- ape::vcv2phylo(VCV.f)
  }else{
    phy.f <- ape::vcv2phylo(cormatrix)
  }
  
  scal <- sum(phy.f$edge.length)/n
  sigma2 <- mod$sigma^2
  
  if (inherits(mod.r, "gls")) {
    
    cormatrix.r <- nlme::corMatrix(mod.r$modelStruct$corStruct)
    if(length(cormatrix.r)>1) {
      cormatrix.r <- Matrix::bdiag(cormatrix.r)
      cormatrix.r <- as.matrix(cormatrix.r)
    }
    if(!is.null(attr(mod.r$modelStruct$varStruct, 'weights'))){
      VCVdiag <- 1/attr(mod.r$modelStruct$varStruct, 'weights')
      VCV.r <- diag(VCVdiag) %*% cormatrix.r %*% diag(VCVdiag)
      phy.r <- ape::vcv2phylo(VCV.r)
    }else{
      phy.r <- ape::vcv2phylo(cormatrix.r)
    }
    
    scal.r <- sum(phy.r$edge.length)/n
    sigma2.r <- mod.r$sigma^2
  }
  
  if (inherits(mod.r, "lm")) {
    X.r <- model.matrix(mod.r)
    p.r <- dim(X.r)[2]
    scal.r <- 1
    sigma2.r <- (n - p.r)/n * stats::sigma(mod.r)^2
  }
  
  R2_resid <- 1 - (scal * sigma2)/(scal.r * sigma2.r)
  return(R2_resid)
}

R2_resid.pglmm <- function(mod, mod.r, sigma2_d) {
  if (mod$family == "gaussian") {
    return(1 - pglmm_resid_var(mod) / pglmm_resid_var(mod.r))
  }
  R2_resid.glm(mod, mod.r, sigma2_d)
}

# As for lmer, use the residual variance. For pglmm_compare the phylogenetic
# term is part of the PGLS error, scaled by the total branch length per tip.
pglmm_resid_var <- function(mod) {
  if (inherits(mod, "lm")) return(stats::deviance(mod) / stats::nobs(mod))
  if (isTRUE(mod$REML)) warning("The model was fitted with REML.")
  s2 <- as.numeric(mod$s2resid)
  if (inherits(mod, "pglmm_compare")) {
    s2 <- s2 + mod$s2n[1] * sum(mod$phy$edge.length) / nrow(mod$X)
  }
  as.numeric(s2)
}

# As for glmer, the variance of the fixed part is var(X beta). Including
# the fitted random effects here would count their variation twice.
glm_resid_fraction <- function(mod, sigma2_d) {
  if (inherits(mod, "binaryPGLMM")) {
    y <- as.vector(mod$y)
    mu <- as.vector(mod$mu)
    eta <- as.vector(mod$X %*% mod$B)
    fam <- "binomial"
    link <- "logit"
    s2 <- as.numeric(mod$s2) * exp(mean(log(diag(mod$VCV))))
  } else if (inherits(mod, "glmerMod")) {
    y <- glm_response(mod)
    mu <- lme4::getME(mod, "mu")
    eta <- as.vector(model.matrix(mod) %*% lme4::fixef(mod))
    o <- stats::model.offset(model.frame(mod))
    if (!is.null(o)) eta <- eta + o
    fam <- family(mod)$family
    link <- family(mod)$link
    # mean(diag(Z G Z')) includes slopes and their covariances.
    LtZt <- lme4::getME(mod, "Lambdat") %*% lme4::getME(mod, "Zt")
    s2 <- sum(LtZt^2) / length(y)
  } else if (inherits(mod, "glm")) {
    y <- glm_response(mod)
    mu <- as.vector(mod$fitted.values)
    eta <- as.vector(mod$linear.predictors)
    keep <- mod$prior.weights > 0
    y <- y[keep]
    mu <- mu[keep]
    eta <- eta[keep]
    fam <- family(mod)$family
    link <- family(mod)$link
    s2 <- 0
  } else {
    y <- pglmm_response(mod)
    mu <- pglmm_mu(mod)
    eta <- as.vector(mod$X %*% mod$B)
    o <- pglmm_offset(mod)
    if (!is.null(o)) eta <- eta + o
    fam <- mod$family
    link <- pglmm_link(mod)
    s2 <- if (inherits(mod, "pglmm_compare")) pglmm_compare_ranef_var(mod) else pglmm_ranef_var(mod)
  }
  if (pglmm_extended_resid(mod)) {
    sig2e <- pglmm_sig2e(mod, y, mu, sigma2_d)
  } else {
    sig2e <- glm_sig2e(y, mu, fam, link, sigma2_d)
  }
  sig2e / (var(eta) + s2 + sig2e)
}

R2_resid.binaryPGLMM <- R2_resid.glm

# Variance of the working residuals or the geometric mean of the
# observation-specific delta approximations on the same predictor scale.
pglmm_sig2e <- function(mod, y, mu, sigma2_d) {
  if (!sigma2_d %in% c("s2w", "delta")) {
    stop("Use sigma2_d = 's2w' or 'delta' for this family.")
  }
  # mu is the conditional mean (a probability for grouped binomial
  # data). With constant zero inflation the overall mean and its
  # derivative with respect to the linear predictor both scale by q.
  base <- pglmm_zi_family(mod)
  q <- if (is.null(base)) 1 else 1 - mod$zi
  derivative <- if (pglmm_link(mod) == "logit") mu * (1 - mu) else mu
  if (any(!is.finite(derivative) | derivative <= 0)) {
    stop("The fitted mean is on the boundary. Cannot compute R2_resid.")
  }
  if (sigma2_d == "s2w") return(var((y - q * mu) / (q * derivative)))

  if (is.null(base)) {
    phi <- mod$phi
    if (length(phi) != 1 || is.na(phi) || phi <= 0) stop("A positive precision phi is required.")
    # For beta-binomial proportions this form includes the binomial
    # limit phi = Inf.
    scale <- 1 / (1 + phi)
    if (mod$family == "betabinomial") {
      n <- pglmm_size(mod)
      scale <- (1 + (n - 1) * scale) / n
    }
    delta <- scale / derivative
  } else {
    # The variance of the mixture is q Var(Y | component) + q (1-q) mu^2.
    # Divide by (q * derivative)^2 before taking the geometric mean.
    delta <- switch(base,
      poisson = 1 / mu,
      nbinomial = {
        theta <- mod$theta
        if (length(theta) != 1 || is.na(theta) || theta <= 0) stop("A positive theta is required.")
        1 / mu + 1 / theta
      },
      binomial = 1 / (pglmm_size(mod) * derivative)
    )
    delta <- (delta + mod$zi * (mu / derivative)^2) / q
  }
  exp(mean(log(delta)))
}

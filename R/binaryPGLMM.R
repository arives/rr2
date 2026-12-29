#' Phylogenetic generalized linear mixed model for binary data
#'
#' Fit a logistic regression with a phylogenetic random effect. This is
#' \code{ape::binaryPGLMM} modified to return the components needed by
#' \code{\link{R2_resid}} and \code{\link{R2_pred}}.
#'
#' @param formula Regression formula with a response of 0 and 1. Offsets are unsupported.
#' @param data Data frame with one row per tip. Use tip labels as row
#'   names. With default sequential row names, tree order is assumed
#'   when these names do not match the labels.
#' @param phy Phylogenetic tree of class \code{phylo} with branch lengths.
#' @param s2.init Initial variance of the phylogenetic random effect.
#' @param B.init Initial fixed-effect coefficients. By default they are
#'   taken from \code{glm(family = "binomial")}.
#' @param tol.pql Convergence tolerance for the coefficients and variance.
#' @param maxit.pql Maximum number of PQL iterations.
#' @param maxit.reml Maximum number of iterations of \code{optim} for the
#'   variance in each PQL step.
#' @return A list of class \code{binaryPGLMM}. The main components are
#'   \item{B, B.se, B.zscore, B.pvalue}{Fixed-effect coefficients, their
#'     standard errors and approximate Wald tests.}
#'   \item{s2}{Variance of the phylogenetic random effect, multiplying
#'     \code{VCV}.}
#'   \item{P.H0.s2}{P value of an approximate likelihood ratio test of
#'     \code{s2 = 0}, using the likelihood of the working model.}
#'   \item{mu, b}{Fitted probabilities and random effects in tree order.}
#'   \item{VCV}{Phylogenetic covariance matrix, scaled to a determinant of one.}
#'   \item{optim_code, optim_message}{Status code and message from the final
#'     variance optimization. A zero code indicates success.}
#'   \item{convergeflag}{\code{"converged"} or a message.}
#' @details The model is fitted by penalized quasi-likelihood, with REML
#'   for the variance. It has no likelihood that \code{\link{R2_lik}} could
#'   use. Rows of \code{data} are matched to the tree and the returned
#'   components follow the postorder tree in \code{phy}. To compare with a
#'   model without the phylogeny, use a binomial \code{glm} as the reduced
#'   model.
#' @references Ives A. R., Garland T., Jr. 2014. Phylogenetic regression for binary dependent variables. In: Garamszegi LZ editor. Modern Phylogenetic Comparative Methods and Their Application in Evolutionary Biology. Berlin Heidelberg, Springer-Verlag, p. 231-261.
#' @seealso \code{\link{R2}}, \code{phylolm::phyloglm} for a phylogenetic
#'   logistic regression that supports likelihood R2
#' @export
#' @examples
#' set.seed(1)
#' phy <- ape::compute.brlen(ape::rtree(60), method = "Grafen")
#' d <- data.frame(x = rnorm(60), row.names = phy$tip.label)
#' effect <- ape::rTraitCont(phy, sigma = 3)[phy$tip.label]
#' d$y <- rbinom(60, 1, inv.logit(d$x + effect))
#' m <- binaryPGLMM(y ~ x, d, phy)
#' m$convergeflag
#' cbind(estimate = m$B[, 1], se = m$B.se[, 1])
#'
#' # Contributions of the predictor and of the phylogeny
#' R2(m, binaryPGLMM(y ~ 1, d, phy))
#' R2(m, glm(y ~ x, data = d, family = binomial()))
binaryPGLMM <- function(formula, data = list(), phy, s2.init = 0.1, B.init = NULL,
    tol.pql = 10^-6, maxit.pql = 200, maxit.reml = 100) {

    if (length(maxit.pql) != 1 || !is.finite(maxit.pql) || maxit.pql < 1)
        stop("maxit.pql must be at least one.")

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
    if (!is.null(stats::model.offset(mf)))
        stop("binaryPGLMM does not support offsets.")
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
           (iteration < maxit.pql)) {
        iteration <- iteration + 1
        oldest.s2 <- est.s2
        oldest.B <- est.B
        est.B.m <- B
        oldest.B.m <- matrix(10^6, nrow = length(est.B))
        iteration.m <- 0
        while ((crossprod(est.B.m - oldest.B.m)/length(B) > tol.pql^2) &
               (iteration.m < maxit.pql)) {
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
    if (opt$convergence != 0) {
        convergeflag <- paste(c("Variance optimization failed with code", opt$convergence,
                                opt$message), collapse = " ")
    } else if (rcondflag >= 3 ||
               crossprod(est.s2 - oldest.s2) > tol.pql^2 ||
               crossprod(est.B - oldest.B) / p > tol.pql^2 ||
               crossprod(est.B.m - oldest.B.m) / p > tol.pql^2) {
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
        optim_code = opt$convergence, optim_message = opt$message,
        iteration = iteration, converge.test.s2 = converge.test.s2, converge.test.B = converge.test.B,
        rcondflag = rcondflag)
    class(results) <- "binaryPGLMM"

    results
}

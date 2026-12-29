community_example <- function() {
  set.seed(4)
  n <- 60
  phy <- ape::rcoal(n, tip.label = paste0("t", 1:n))
  C <- ape::vcv(phy)
  x <- rnorm(n)
  u <- as.vector(t(chol(C / max(C))) %*% rnorm(n, sd = 0.7))
  dc <- data.frame(x = x, g = 0.5 * x + u + rnorm(n, sd = 0.5), b = rbinom(n, 1, plogis(0.5 * x + u)),
                   k = rbinom(n, 4, plogis(0.5 * x + u)), y = rpois(n, exp(0.5 + 0.5 * x + u)),
                   row.names = phy$tip.label)
  dc$site <- factor(rep(1:10, each = 6))
  dc$nk <- 4 - dc$k
  list(phy = phy, data = dc)
}

family_example <- function(zero_inflated = FALSE) {
  set.seed(107)
  d <- data.frame(site = factor(rep(1:20, each = 8)), x = rnorm(160))
  eta <- 0.6 * d$x + rnorm(20, sd = 0.7)[d$site]
  p <- plogis(eta)
  d$b <- rbeta(nrow(d), 8 * p, 8 * (1 - p))
  d$n <- rep(3:10, 20)
  d$k <- rbinom(nrow(d), d$n, d$b)

  d$counts <- rpois(nrow(d), exp(0.8 + eta))
  d$nb <- rnbinom(nrow(d), mu = exp(1 + eta), size = 3)
  zeros <- runif(nrow(d)) < 0.3
  if (zero_inflated) d[zeros, c("counts", "nb", "k")] <- 0
  d
}

# Different phyr builds can have the same version number.
has_phyr_simulation <- function() {
  method <- utils::getS3method("simulate", "communityPGLMM", optional = TRUE, envir = asNamespace("phyr"))
  !is.null(method) && "re.form" %in% names(formals(method))
}

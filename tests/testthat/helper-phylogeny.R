# Direct calculation with one solve per observation, for comparison.
tip_errors <- function(V, r) {
  vapply(seq_along(r), function(i) {
    r[i] - V[i, -i] %*% solve(V[-i, -i], r[-i])
  }, numeric(1))
}

# Small, reproducible tree and responses in a different order. Reusing a fixture
# must not depend on which other tests have run first.
tree_example <- function() {
  set.seed(14)
  phy <- ape::rtree(55)
  d <- data.frame(x = rnorm(55), y = rnorm(55), row.names = sample(phy$tip.label))
  d$y <- d$x + ape::rTraitCont(phy)[rownames(d)]
  d$z <- rbinom(55, 1, plogis(d$y))
  list(phy = phy, data = d)
}

# Comparing phylogenetic models

Can shared ancestry improve predictions of flower size even when two
models have exactly the same predictors? The `phylolm` package includes
flower diameters and a phylogeny for 25 species of Euphorbiaceae.
Following the data supplied with that package, use the natural log of
diameter in millimetres. See [Davis et
al. (2007)](https://doi.org/10.1126/science.1135260) for the study
behind the data.

## Match observations to the tree

``` r

library(rr2)
data("flowerTree", package = "phylolm")
data("flowerSize", package = "phylolm")

tips <- flowerTree$tip.label
stopifnot(!anyDuplicated(tips), setequal(tips, rownames(flowerSize)))
flowers <- flowerSize[tips, , drop = FALSE]
range(flowers$flower_diameter_mm)
```

    ## [1]   0.7 305.0

![Tree of 25 species beside a log-scale dot plot of their flower
diameters. The largest flowers are concentrated together on the
tree.](phylogeny_files/figure-html/tree-1.png)

Each tip represents one species. Keep the species labels as row names
even if the data are sorted later. With omitted observations, fit both
models to the same retained species. rr2 can prune extra tips from the
supplied tree.

## Change only the covariance

Both models estimate an intercept. The reduced model treats species as
independent. The full model assumes a Brownian covariance, so related
species share some of their residual variation.

``` r

independent <- lm(log_transformed_size ~ 1, data = flowers)
brownian <- phylolm::phylolm(log_transformed_size ~ 1, data = flowers,
                             phy = flowerTree, model = "BM", REML = FALSE)
score <- R2(brownian, independent, phy = flowerTree)
score
```

    ##    R2_lik  R2_resid   R2_pred 
    ## 0.5956804 0.6603391 0.7468704

The prediction error variance is about 25% of that for the independent
model. The difference comes from how the model uses other species’
residuals to predict each focal species. No trait predictor was added.
This comparison alone cannot identify an evolutionary mechanism.

## Reproduce prediction R² for a small tree

For each species, remove its residual and predict it using the others
and the Brownian covariance matrix. The fitted coefficients stay fixed.
This direct calculation makes the conditioning step explicit.

``` r

V <- ape::vcv(flowerTree)[tips, tips]
errors <- flowers$log_transformed_size - unname(coef(brownian)[1])
conditional <- vapply(seq_along(tips), function(i) {
  predicted <- V[i, -i] %*% solve(V[-i, -i], errors[-i])
  errors[i] - as.numeric(predicted)
}, numeric(1))

manual <- 1 - var(conditional) / var(resid(independent))
stopifnot(isTRUE(all.equal(manual, score[["R2_pred"]])))
manual
```

    ## [1] 0.7468704

## Supply the tree used in the fit

A `phylolm` object does not store its tree. Without `phy`,
[`R2()`](https://arives.github.io/rr2/reference/R2.md) returns the
likelihood measure only. A tree with the right tip labels in the wrong
places would give wrong values, so rr2 recomputes the log-likelihood of
the fit and warns if the supplied tree does not reproduce it.

``` r

wrong_tree <- flowerTree
wrong_tree$tip.label <- rev(wrong_tree$tip.label)
R2_pred(brownian, independent, phy = wrong_tree)
```

    ## Warning in check_fitted_tree(m, phy): phy does not reproduce the log-likelihood
    ## of the phylolm fit. Supply the tree used to fit both models.

    ## [1] -0.2626815

## Ask whether the model could produce these data

The bootstrap simulates flower sizes from the fitted Brownian model on
the same tree and repeats the comparison.

``` r

b <- R2_boot(brownian, independent, phy = flowerTree, nsim = 500, seed = 7)
b$intervals
```

    ##    measure  estimate       lower     upper used
    ## 1   R2_lik 0.5956804 -0.23638751 0.4757473  500
    ## 2 R2_resid 0.6603391 -0.03866469 0.5595857  500
    ## 3  R2_pred 0.7468704 -0.27973132 0.6016704  500

All three estimates lie **above** their intervals. This is no error in
the calculation. The draws show which R² values are typical when the
Brownian model is true. In this run, 0 of the 500 draws reach the
observed likelihood R². The real flowers show a stronger contrast than
this model usually generates.

Standardized differences between sister lineages help to find the
reason. Under Brownian motion they are independent draws from one normal
distribution.

``` r

log_size <- setNames(flowers$log_transformed_size, tips)
contrasts <- ape::pic(log_size, ape::multi2di(flowerTree))
round(sort(abs(contrasts) / sqrt(mean(contrasts^2)), decreasing = TRUE)[1:4], 2)
```

    ##   29   26   43   35 
    ## 3.46 1.81 1.81 1.10

One contrast is much larger than the others. It separates the lineage
with the giant flowers in the figure from its relatives. A constant rate
of Brownian evolution describes such a jump poorly. Report this misfit
along with the R² values, and do not use the interval as a measure of
their uncertainty.

## Limits of this comparison

For a new clade, hold out that clade and refit the model to assess
generalization. The calculation above uses parameters estimated on the
full tree. For other evolutionary models or fits with measurement error,
use [`R2_pred()`](https://arives.github.io/rr2/reference/R2_pred.md)
with the original tree so rr2 can reconstruct the fitted covariance.

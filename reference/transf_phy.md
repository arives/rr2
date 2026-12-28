# Transform a phylogeny based on a phylolm model

Rescale the branch lengths of a phylogeny according to the fitted
evolutionary model, such as Pagel's lambda or Ornstein-Uhlenbeck.

## Usage

``` r
transf_phy(phylolmMod, phy)
```

## Arguments

- phylolmMod:

  A model fitted by
  [`phylolm::phylolm`](https://rdrr.io/pkg/phylolm/man/phylolm.html).

- phy:

  The phylogeny of class `phylo` used in the fit.

## Value

A transformed phylogeny restricted to the tips in the fit. For
non-ultrametric OU models the tree alone excludes the tip multipliers
used for prediction. Measurement error is also separate.

## Details

[`R2_resid`](https://arives.github.io/rr2/reference/R2_resid.md) and
[`R2_pred`](https://arives.github.io/rr2/reference/R2_pred.md) apply
this transformation themselves. Supply the original tree to them. Fits
with `model = "GC"` or `input_error` are not supported.

## Examples

``` r
data("flowerTree", package = "phylolm")
data("flowerSize", package = "phylolm")
m <- phylolm::phylolm(log_transformed_size ~ 1, data = flowerSize,
                      phy = flowerTree, model = "OUrandomRoot")
m$optpar # estimate of alpha
#> [1] 0.0009370055
ou_tree <- transf_phy(m, flowerTree)

# Compare the relative branch lengths. The estimate of alpha is small,
# so the recent branches become only slightly longer.
old <- par(mfrow = c(1, 2))
ape::plot.phylo(flowerTree, show.tip.label = FALSE, main = "Original")
ape::plot.phylo(ou_tree, show.tip.label = FALSE, main = "OU")

par(old)
```

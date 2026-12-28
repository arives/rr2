# Building the rr2 documentation

From the package root, with the package dependencies, **pkgdown**, **knitr**,
**rmarkdown** and Pandoc installed, run

```r
pkgdown::build_site(preview = FALSE)
source("pkgdown/check-site.R")
pkgdown::preview_site()
```

The build runs the reference examples and the articles in
`vignettes/articles/`. Install **glmmTMB** to run the zero-inflation
examples. The site sources and generated `docs/` directory are excluded
from the R package. Only the sources are versioned.

Edit the model support table in `README.Rmd`. The model support article
reads that section directly. After installing the local version of rr2,
regenerate the GitHub README with `rmarkdown::render("README.Rmd")`.

The site uses relative links for local preview. Once a public address
is available, set `url` in `_pkgdown.yml` and add that address to the
`URL` field of `DESCRIPTION`. Until then pkgdown reports a missing URL
during the site metadata check.

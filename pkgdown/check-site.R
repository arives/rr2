# pkgdown can finish building a reference page containing a failed example.
local({
  pages <- list.files("docs", pattern = "\\.html$", recursive = TRUE, full.names = TRUE)
  required <- c("docs/index.html", "docs/reference/index.html", "docs/articles/models.html",
                "docs/articles/simulation.html")
  stopifnot(all(required %in% pages))
  for (file in pages) {
    page <- xml2::read_html(file)
    errors <- xml2::xml_find_all(page, "//pre//span[@class='error']")
    if (length(errors)) stop("Example failed in ", file, ".")
    links <- xml2::xml_find_all(page, "//a/@href | //img/@src | //script/@src | //link/@href")
    paths <- sub("[?#].*$", "", xml2::xml_text(links))
    paths <- paths[nzchar(paths) & !grepl("^([[:alpha:]][[:alnum:]+.-]*:|//)", paths)]
    targets <- ifelse(startsWith(paths, "/"), paste0("docs", paths),
                      file.path(dirname(file), paths))
    missing <- targets[!file.exists(utils::URLdecode(targets))]
    if (length(missing)) stop("Broken link in ", file, " to ", missing[1])
  }
  message("Checked examples and local links in ", length(pages), " pages.")
})

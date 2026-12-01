## Writes pkgdown/index.md, the website's home page: README.md with the "Key features" cards of
## pkgdown/key-features.md put in at the marker the README holds for them. The cards are on the
## website only, because GitHub strips their styling, so the README stays the one source of the home
## page's text. Run from the package's root after editing either file:
##
##   Rscript dev/update-site-home.R
##
## tests/testthat/test-docs.R checks that pkgdown/index.md is up to date.

marker <- "<!-- key features: the website's home page puts its feature cards here (dev/update-site-home.R) -->"
readme <- readLines("README.md", encoding = "UTF-8", warn = FALSE)
at <- which(readme == marker)
if (length(at) != 1L) stop("README.md must hold the key-features marker once", call. = FALSE)
cards <- readLines(file.path("pkgdown", "key-features.md"), encoding = "UTF-8", warn = FALSE)
notice <- c("<!-- Generated from README.md and pkgdown/key-features.md by dev/update-site-home.R:",
            "     edit those, not this file. -->", "")
home <- c(notice, readme[seq_len(at - 1L)], cards, readme[-seq_len(at)])
writeLines(enc2utf8(home), file.path("pkgdown", "index.md"), useBytes = TRUE)
cat("wrote pkgdown/index.md\n")

# Precompute the slow vignettes.
#
# Each vignettes/<name>.Rmd.orig is the source of a vignette whose models
# take too long to fit during R CMD check on CRAN. This script knits it to
# vignettes/<name>.Rmd, which holds the code together with its output, so
# building the vignette (on CRAN, or for the pkgdown site) only formats
# text. Figures are written to vignettes/figures/.
#
# Edit the .Rmd.orig files, never the generated .Rmd files. Rerun this
# script, from the package root and with the current version of
# flexCountReg installed, after changing a .Rmd.orig file and before each
# release:
#
#   Rscript vignettes/precompile.R
#
# To knit only some of them, name them:
#
#   Rscript vignettes/precompile.R smooth-effects tidymodels
#
# Articles in vignettes/articles/ are not part of the CRAN package (see
# .Rbuildignore); pkgdown knits them when it builds the website, so they
# need no precomputing.

slow <- c(
  "latent-class-regression",
  "smooth-effects",
  "tidymodels",
  "testing-for-excess-zeros",
  "prediction-for-panel-data",
  "finite-mixture-getting-started",
  "distribution-parameter-regression",
  "choosing-a-count-distribution",
  "random-parameters-and-panels",
  "predictions-and-effects",
  "zeros-hurdles-and-sampling",
  "diagnosing-count-models",
  "inference-prediction-and-comparison"
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  unknown <- setdiff(args, slow)
  if (length(unknown) > 0) {
    stop("Not a precomputed vignette: ", paste(unknown, collapse = ", "))
  }
  slow <- args
}

if (!file.exists("vignettes/precompile.R")) {
  stop("Run this script from the package root.")
}
message("Using flexCountReg ", utils::packageVersion("flexCountReg"),
        " from ", dirname(find.package("flexCountReg")))

old_wd <- setwd("vignettes")
on.exit(setwd(old_wd), add = TRUE)
dir.create("figures", showWarnings = FALSE)

for (v in slow) {
  message("Knitting ", v, " ...")
  # Remove this vignette's old figures so that renamed chunks leave no
  # stale files behind.
  old_figs <- list.files("figures", pattern = paste0("^", v, "-"),
                         full.names = TRUE)
  unlink(old_figs)
  # fig.cap = "" stops knitr from captioning each figure "plot of chunk
  # <label>" (chunks that set fig.cap keep their caption).
  knitr::opts_chunk$set(fig.path = paste0("figures/", v, "-"),
                        dev = "png", dpi = 96, fig.cap = "")
  t <- system.time(
    knitr::knit(paste0(v, ".Rmd.orig"), paste0(v, ".Rmd"),
                envir = new.env(parent = globalenv()), quiet = TRUE)
  )
  knitr::opts_chunk$restore()
  message(sprintf("  done in %.0f s", t[["elapsed"]]))
}

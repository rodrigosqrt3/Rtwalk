# Precompute the vignettes whose experiments take several minutes.
#
# Each `<name>.Rmd.orig` is knitted into a static `<name>.Rmd` (with figures in
# `vignettes/figures/`), which is what R CMD build and CRAN see. Run this
# script from the package root after changing the sampler or the vignettes:
#
#   Rscript vignettes/precompile.R
#
# Set the environment variable RTWALK_VIGNETTE_CACHE to keep the knitr cache
# outside the package directory.

pkgload::load_all(".")

old_wd <- setwd("vignettes")
on.exit(setwd(old_wd))

# Note: "native_targets" compiles C++ and reports timings. Knit it against an
# installed, optimised build (R CMD INSTALL with -O2, no `-O0` in your
# ~/.R/Makevars), not against load_all(): library(Rtwalk) from that library.
for (name in c("reproducing_christen_fox", "sampler_comparison",
               "penalised_twalk", "native_targets", "ecosystem")) {
  source_file <- paste0(name, ".Rmd.orig")
  if (file.exists(source_file)) {
    knitr::knit(source_file, paste0(name, ".Rmd"))
  }
}

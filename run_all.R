# Build the annual index, sample three independent chains and fit the regime models.
source("R/00_fintech_index.R", encoding = "UTF-8")
rscript <- file.path(R.home("bin"), "Rscript")
for (chain in 1:3) stopifnot(system2(rscript, c("R/02_tvp_favar.R", chain)) == 0)
for (f in c("R/04_gepu_risk.R", "R/05_robust_figures.R")) source(f, encoding = "UTF-8")

# =============================================================================
# run_all.R  -  run every script in order (each prints its workbook check)
# Total runtime: about 5-10 minutes (bootstrap, 1,000 populations, 9,880 sets).
# =============================================================================
scripts <- c("01_rng_generator.R", "02_hoq.R", "03_topsis.R", "04_rq1_bootstrap.R",
             "05_rq2.R", "06_rq3.R", "07_crossval.R")
for (s in scripts) {
  cat("\n==============================", s, "==============================\n")
  source("00_params.R")
  .lib_depth <- 0
  source(s)
}
cat("\nDone. Outputs are in", normalizePath(OUT_DIR), "\n")

# =============================================================================
# 04_rq1_bootstrap.R  -  RQ1: HoQ weight stability ('Bootstrap HoQ')
#
# Nonparametric bootstrap, B = 10,000, mulberry32 seed 20261124.
# Each replicate resamples the 38,400 FDA records with replacement
# (multinomial over the 17 FDA-coded WHAT categories; one uniform per record,
# category = first k with u < cumulative share k), recomputes the WHAT
# weights and runs the full HoQ chain (Steps 1-14). Difficulty scores and the
# fixed Time/Cost WHAT weights (0.25 each) are held constant.
# Percentiles use type 7 (= Excel PERCENTILE.INC).
# Runtime: about 1-2 minutes (384 million uniforms, compiled C++).
# =============================================================================
source("00_params.R")
use_lib("01_rng_generator.R")
use_lib("02_hoq.R")

run_bootstrap <- function(inp, B = BOOT_B, seed = BOOT_SEED, conf = CONF) {
  N   <- sum(inp$counts)
  cum <- cumsum(inp$counts / N)
  K   <- boot_counts(seed, B, N, cum)                       # B x 17 counts
  W   <- t(apply(K, 1, function(k)
           hoq_chain(what_weights(k, inp$fixed_w), inp)$final))
  colnames(W) <- inp$how_ids
  base <- hoq_chain(what_weights(inp$counts, inp$fixed_w), inp)$final
  rk   <- t(apply(W, 1, function(w) rank(-w, ties.method = "min")))
  base_rank <- rank(-base, ties.method = "min")
  a <- (1 - conf) / 2
  data.frame(how = names(base), baseline_w = base, baseline_rank = base_rank,
             boot_mean = colMeans(W), boot_sd = apply(W, 2, sd),
             ci_low  = apply(W, 2, quantile, a,     type = 7),
             ci_high = apply(W, 2, quantile, 1 - a, type = 7),
             rank_mean = colMeans(rk),
             rank_ci_low  = apply(rk, 2, quantile, a,     type = 7),
             rank_ci_high = apply(rk, 2, quantile, 1 - a, type = 7),
             p_same_rank  = colMeans(sweep(rk, 2, base_rank, "==")),
             row.names = NULL)
}

if (is_main()) {
  inp <- read_hoq_inputs()
  t0 <- Sys.time(); bs <- run_bootstrap(inp); print(Sys.time() - t0)
  bs <- bs[order(bs$baseline_rank, bs$how), ]
  print(head(bs, 10), digits = 6)

  wb <- rd("Bootstrap HoQ", "A5:H39")
  names(wb) <- c("how", "desc", "base_w", "base_rank", "boot_mean", "boot_sd", "ci_low", "ci_high")
  m <- merge(bs, wb, by = "how")
  cat("Max |boot mean - 'Bootstrap HoQ'!E5:E39|:",
      signif(max(abs(m$boot_mean.x - as.numeric(m$boot_mean.y))), 3), "\n")
  cat("Max |boot SD   - 'Bootstrap HoQ'!F5:F39|:",
      signif(max(abs(m$boot_sd.x - as.numeric(m$boot_sd.y))), 3), "\n")
  write.csv(bs, file.path(OUT_DIR, "rq1_bootstrap.csv"), row.names = FALSE)
}

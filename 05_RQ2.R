# =============================================================================
# 05_rq2.R  -  RQ2 / RH2: CC separation, HoQ vs equal weights
#   Part A  live dataset: per-group spread, paired tests  ('RQ2 Findings ...')
#   Part B  1,000 regenerated populations + near-ties    ('RQ2 Population Replicates')
#   Part C  Figures A (histogram) and B (groups)          (praxis Figs 4-6 / 4-7)
#   Part D  score-distribution fit: mean, SD, between-company share (ICC),
#           pooled chi-square                              ('RH2 Score Distribution Fit')
# Spread of a pair = |CC_A - CC_B|. Gain = mean HoQ spread / mean equal spread - 1.
# Runtime: Part B about 1-3 minutes.
# =============================================================================
source("00_params.R")
use_lib("01_rng_generator.R")
use_lib("02_hoq.R")
use_lib("03_topsis.R")

GROUPS <- c("T2\u2013T2", "T1\u2013T1", "T1\u2013T2", "All")
sel <- function(pw, g) if (g == "All") rep(TRUE, nrow(pw)) else pw$group == g

group_summary <- function(pw) {
  do.call(rbind, lapply(GROUPS, function(g) {
    d <- pw[sel(pw, g), ]
    eq <- mean(abs(d$eq_gap)); ho <- mean(abs(d$hoq_gap))
    data.frame(group = g, n_pairs = nrow(d), eq_mean = eq, hoq_mean = ho,
               delta = ho - eq, ratio = ho / eq - 1,
               reversal_share = mean(d$concordance == "discordant"),
               near_hoq = sum(abs(d$hoq_gap) < NEAR_TIE),
               near_eq  = sum(abs(d$eq_gap)  < NEAR_TIE))
  }))
}

live_tests <- function(pw, g = "T2\u2013T2") {
  d <- pw[sel(pw, g), ]; dd <- abs(d$hoq_gap) - abs(d$eq_gap); n <- length(dd)
  tt <- t.test(abs(d$hoq_gap), abs(d$eq_gap), paired = TRUE)
  inc <- sum(d$pct_change_mag > 0, na.rm = TRUE); dec <- sum(d$pct_change_mag < 0, na.rm = TRUE)
  c(n = n, mean_hoq = mean(abs(d$hoq_gap)), mean_eq = mean(abs(d$eq_gap)),
    change_mean = mean(abs(d$hoq_gap)) / mean(abs(d$eq_gap)) - 1,
    median_hoq = median(abs(d$hoq_gap)), median_eq = median(abs(d$eq_gap)),
    increased = inc, decreased = dec,
    increased_gt10 = sum(d$pct_change_mag > RH2_THRESHOLD, na.rm = TRUE),
    reversals = sum(d$concordance == "discordant"),
    median_pair_change = median(d$pct_change_mag, na.rm = TRUE),
    mean_diff = mean(dd), sd_diff = sd(dd), t = unname(tt$statistic), p_t = unname(tt$p.value),
    p_sign = 2 * pbinom(min(inc, dec), inc + dec, 0.5),
    cohen_d = mean(dd) / sd(dd), ci_low = tt$conf.int[1], ci_high = tt$conf.int[2])
}

run_populations <- function(cfg, w_hoq, n = POP_N, base = POP_SEED_BASE) {
  out <- vector("list", n)
  for (p in seq_len(n)) {
    pop <- generate_population(cfg, base + 2 * p - 1, base + 2 * p)
    gs  <- group_summary(pairwise_cc(pop$scores, cfg$is_t1, w_hoq))
    out[[p]] <- cbind(pop = p, gs)
    if (p %% 100 == 0) cat("  population", p, "of", n, "\n")
  }
  do.call(rbind, out)
}

summarise_populations <- function(reps, live_gs) {
  q <- function(x, pr) unname(quantile(x, pr, type = 7))
  do.call(rbind, lapply(GROUPS, function(g) {
    r <- reps[reps$group == g, ]; l <- live_gs[live_gs$group == g, ]
    dn <- r$near_hoq - r$near_eq
    data.frame(group = g, live_ratio = l$ratio, median = median(r$ratio),
               min = min(r$ratio), max = max(r$ratio), p5 = q(r$ratio, .05), p95 = q(r$ratio, .95),
               share_gt_threshold = mean(r$ratio > RH2_THRESHOLD), share_gt0 = mean(r$ratio > 0),
               live_pctile = mean(r$ratio <= l$ratio), median_delta = median(r$delta),
               median_eq_gap = median(r$eq_mean), median_hoq_gap = median(r$hoq_mean),
               median_reversal = median(r$reversal_share),
               near_live_hoq = l$near_hoq, near_live_eq = l$near_eq,
               near_median_hoq = median(r$near_hoq), near_median_eq = median(r$near_eq),
               near_p5_hoq = q(r$near_hoq, .05), near_p95_hoq = q(r$near_hoq, .95),
               near_p5_eq = q(r$near_eq, .05), near_p95_eq = q(r$near_eq, .95),
               near_median_diff = median(dn), share_hoq_fewer = mean(dn < 0),
               share_equal = mean(dn == 0), share_hoq_more = mean(dn > 0),
               near_live_pctile = mean(r$near_hoq <= l$near_hoq))
  }))
}

# ---- Figures (Times New Roman, no in-image title; the caption goes in Word) -----
fig_a <- function(reps, live_ratio, file) {
  r <- reps[reps$group == GROUPS[1], ]
  brks <- seq(-0.12, 0.26, by = 0.02)
  r$band <- ifelse(r$ratio >= RH2_THRESHOLD, "At or above 10%", "Below 10%")
  med <- median(r$ratio)
  p <- ggplot(r, aes(ratio, fill = band)) +
    geom_histogram(breaks = brks, colour = "white") +
    scale_fill_manual(values = c("Below 10%" = "#C5E0B4", "At or above 10%" = "#70AD47"), name = NULL) +
    geom_vline(xintercept = RH2_THRESHOLD, colour = "#C00000", linetype = "dashed", linewidth = 1) +
    geom_vline(xintercept = med, colour = "#1E4620", linewidth = 1) +
    geom_vline(xintercept = live_ratio, colour = "#BF9000", linewidth = 1) +
    scale_x_continuous(labels = scales::percent, breaks = seq(-0.12, 0.26, 0.04)) +
    labs(x = "Gain in mean CC spread, HoQ vs equal weights (2% bins)",
         y = "Number of populations",
         caption = sprintf("Red dashed: RH2 threshold 10%%; dark green: median %+.1f%%; gold: study dataset %+.1f%%",
                           100 * med, 100 * live_ratio)) +
    theme_minimal(base_family = "Times New Roman", base_size = 12) +
    theme(legend.position = "bottom")
  ggsave(file, p, width = 9, height = 4.5, dpi = 200)
}

fig_b <- function(ps, file) {
  ps$x <- seq_len(nrow(ps))
  ps$label <- sprintf("%s\nNear-ties (Equal \u2192 HoQ)\nStudy: %d \u2192 %d (%+d)\nPop. median: %g \u2192 %g; median \u0394 %+g",
                      ps$group, ps$near_live_eq, ps$near_live_hoq, ps$near_live_hoq - ps$near_live_eq,
                      ps$near_median_eq, ps$near_median_hoq, ps$near_median_diff)
  ps$col <- ifelse(ps$x == 1, "primary", "other")
  p <- ggplot(ps) +
    geom_linerange(aes(x = x, ymin = p5, ymax = p95, colour = col), linewidth = 9, lineend = "round") +
    scale_colour_manual(values = c(primary = "#375623", other = "#A6A6A6"), guide = "none") +
    geom_hline(yintercept = RH2_THRESHOLD, colour = "#C00000", linetype = "dashed", linewidth = 1) +
    geom_point(aes(x, median), shape = 21, fill = "white", colour = "#1F3864", size = 3.5) +
    geom_point(aes(x, live_ratio), shape = 23, fill = "#BF9000", colour = "#BF9000", size = 3) +
    geom_text(aes(x, p5 - 0.01, label = label), vjust = 1, family = "Times New Roman", size = 3.2) +
    scale_y_continuous(labels = scales::percent, limits = c(-0.30, 0.35)) +
    scale_x_continuous(breaks = NULL, limits = c(0.5, nrow(ps) + 0.5)) +
    labs(x = NULL, y = "Gain in mean CC spread (HoQ vs equal weights)",
         caption = "Bar: 5th-95th percentile of populations; circle: median; diamond: study dataset; dashed: 10% threshold") +
    theme_minimal(base_family = "Times New Roman", base_size = 12)
  ggsave(file, p, width = 10, height = 4.5, dpi = 200)
}

# ---- Part D: score distribution fit ------------------------------------------------
score_probs <- function(m) {                      # P(score = 1..5 | firm mean m)
  cdf <- pbeta(c(0.2, 0.4, 0.6, 0.8), AB_SUM * m, AB_SUM * (1 - m))
  diff(c(0, cdf, 1))
}
theory_tier <- function(mu) {
  f <- function(m) dbeta(m, KAPPA * mu, KAPPA * (1 - mu))
  E <- function(g) integrate(function(mm) sapply(mm, g) * f(mm), 0, 1, rel.tol = 1e-10)$value
  p  <- sapply(1:5, function(k) E(function(m) score_probs(m)[k]))
  mc <- function(m) sum(1:5 * score_probs(m))
  vc <- function(m) sum((1:5)^2 * score_probs(m)) - mc(m)^2
  mean_s <- E(mc); sb <- E(function(m) mc(m)^2) - mean_s^2; sw <- E(vc)
  list(p = p, mean = mean_s, sd = sqrt(sb + sw), sigma_b = sb, sigma_w = sw, icc = sb / (sb + sw),
       latent_icc = (AB_SUM + 1) / (AB_SUM + 1 + KAPPA))
}
fit_tier <- function(S, mu) {
  k <- nrow(S); n <- ncol(S); x <- as.numeric(S)
  msb <- n * sum((rowMeans(S) - mean(S))^2) / (k - 1)
  msw <- sum((S - rowMeans(S))^2) / (k * (n - 1))
  sb  <- (msb - msw) / n
  th  <- theory_tier(mu)
  obs <- tabulate(x, 5); expd <- th$p * length(x)
  chi <- sum((obs - expd)^2 / expd)
  data.frame(mean_gen = mean(x), mean_theo = th$mean, sd_gen = sd(x), sd_theo = th$sd,
             sigma_b_gen = sb, sigma_b_theo = th$sigma_b, sigma_w_gen = msw, sigma_w_theo = th$sigma_w,
             icc_gen = sb / (sb + msw), icc_theo = th$icc, latent_icc = th$latent_icc,
             chisq = chi, df = 4, p_chisq = pchisq(chi, 4, lower.tail = FALSE),
             note = "pooled chi-square ignores within-firm correlation; indicative only")
}

if (is_main()) {
  cfg <- read_config(); live <- generate_population(cfg, SEED_T1, SEED_T2)
  inp <- read_hoq_inputs(); hq <- hoq_chain(what_weights(inp$counts, inp$fixed_w), inp)

  # Part A
  pw <- pairwise_cc(live$scores, cfg$is_t1, hq$base)
  live_gs <- group_summary(pw); print(live_gs, digits = 4)
  lt <- sapply(GROUPS[1:3], function(g) live_tests(pw, g)); print(round(lt, 6))
  write.csv(live_gs, file.path(OUT_DIR, "rq2_live_groups.csv"), row.names = FALSE)
  write.csv(lt, file.path(OUT_DIR, "rq2_live_tests.csv"))

  # Part B
  t0 <- Sys.time(); reps <- run_populations(cfg, hq$base); print(Sys.time() - t0)
  ps <- summarise_populations(reps, live_gs); print(t(ps), quote = FALSE)
  wb_rep <- rd_num("RQ2 Population Replicates", "E32:I1031")   # T2-T2 block E:I
  cat("Max |T2-T2 ratio - 'RQ2 Population Replicates'!H32:H1031|:",
      signif(max(abs(reps$ratio[reps$group == GROUPS[1]] - wb_rep[, 4])), 3), "\n")
  write.csv(reps, file.path(OUT_DIR, "rq2_population_replicates.csv"), row.names = FALSE)
  write.csv(ps, file.path(OUT_DIR, "rq2_population_summary.csv"), row.names = FALSE)

  # Part C
  fig_a(reps, live_gs$ratio[1], file.path(OUT_DIR, "fig_rq2_histogram.png"))
  fig_b(ps, file.path(OUT_DIR, "fig_rq2_groups_neartie.png"))

  # Part D
  fit <- rbind(cbind(tier = "Tier 2", fit_tier(live$scores[!cfg$is_t1, ], cfg$mu[!cfg$is_t1][1])),
               cbind(tier = "Tier 1", fit_tier(live$scores[cfg$is_t1, ],  cfg$mu[cfg$is_t1][1])))
  print(t(fit), quote = FALSE)
  write.csv(fit, file.path(OUT_DIR, "rh2_score_fit.csv"), row.names = FALSE)
}

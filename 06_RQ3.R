# =============================================================================
# 06_rq3.R  -  RQ3 / RH3: top-rank stability under CTQ weight uncertainty
#   Part A  full enumeration: all C(40,3) = 9,880 sets (secondary) and the
#           C(32,3) = 4,960 Tier 2-only subset (primary)  ('RQ3 Full Enumeration')
#   Part B  five worked examples, 10,000 draws each       ('RH3 ...' tabs)
#
# Per draw (q, t, c) ~ Dirichlet(2,2,2): w_j = base_j * (q fQ_j + t fT_j + c fC_j),
# renormalised (Eq 9-14); then 3-alternative TOPSIS (Eq 20-26).
# Baseline = equal CTQ shares (1/3 each), which returns the HoQ base weights.
# Flip = draw whose rank-1 company differs from the baseline winner.
# Retention = 1 - flip rate.
# Closed form: with vector normalisation, r_ij does not depend on w, and since
# w_j > 0, PIS_j = w_j max_i r_ij and NIS_j = w_j min_i r_ij, so
#   (S+_i)^2 = sum_j w_j^2 (r_ij - max r_j)^2   ->  one matrix product per set.
# Runtime: Part A about 1-3 minutes.
# =============================================================================
source("00_params.R")
use_lib("01_rng_generator.R")
use_lib("02_hoq.R")
use_lib("03_topsis.R")

# CC of the 3 alternatives under every row of W (draws x criteria)
cc_many <- function(X, W) {
  R  <- sweep(X, 2, sqrt(colSums(X^2)), "/")
  W2 <- W^2
  dp <- sweep(-R, 2, apply(R, 2, max), "+")^2   # (max r_j - r_ij)^2
  dm <- sweep(R, 2, apply(R, 2, min), "-")^2    # (r_ij - min r_j)^2
  Sp <- sqrt(W2 %*% t(dp)); Sm <- sqrt(W2 %*% t(dm))
  Sm / (Sp + Sm)                                 # draws x 3
}

set_stability <- function(X, W, w_base) {
  cc0 <- cc_many(X, matrix(w_base, 1))[1, ]
  win <- which.max(cc0)
  cc  <- cc_many(X, W)
  top <- max.col(cc, ties.method = "first")
  srt <- sort(cc0, decreasing = TRUE)
  c(winner = unname(win), margin = unname(srt[1] - srt[2]),
    retained = sum(top == win), retention = mean(top == win))
}

wilcoxon_vs <- function(x, mu = RH3_THRESHOLD) {
  d <- round(x - mu, 9); d <- d[d != 0]; r <- rank(abs(d))
  n <- length(d); V <- sum(r[d > 0]); EV <- n * (n + 1) / 4
  tie <- table(abs(d)); varV <- n * (n + 1) * (2 * n + 1) / 24 - sum(tie^3 - tie) / 48
  z <- (V - EV) / sqrt(varV)
  c(n_nonzero = n, V = V, EV = EV, varV = varV, z = z, p_one_tailed = pnorm(z, lower.tail = FALSE))
}

summarise_retention <- function(x) {
  q <- function(p) unname(quantile(x, p, type = 7))
  c(n_sets = length(x), median = median(x), mean_descriptive = mean(x),
    p5 = q(.05), p95 = q(.95), min = min(x),
    count_100 = sum(x == 1), share_100 = mean(x == 1),
    share_90_to_lt100 = mean(x >= 0.9 & x < 1), share_ge70 = mean(x >= RH3_THRESHOLD),
    count_below70 = sum(x < RH3_THRESHOLD), wilcoxon_vs(x))
}

hist_bins <- function(x) {
  lab <- c("under 20%", "20-30%", "30-40%", "40-50%", "50-60%", "60-70%",
           "70-80%", "80-90%", "90-99.9%", "exactly 100%")
  b <- ifelse(x == 1, 10, pmax(1, pmin(9, floor(round(x * 1000) / 100))))
  factor(lab[b], levels = lab)
}

fig_rh3 <- function(x, legend, file) {
  d <- as.data.frame(table(bin = hist_bins(x)))
  d$lab <- sprintf("%s (%.1f%%)", format(d$Freq, big.mark = ","), 100 * d$Freq / length(x))
  d$lab[d$Freq == 0] <- ""
  p <- ggplot(d, aes(bin, Freq)) +
    geom_col(fill = "#1F5C7A", width = 0.7) +
    geom_text(aes(label = lab), vjust = -0.4, family = "Times New Roman", size = 3.3) +
    geom_vline(xintercept = 6.5, colour = "#C00000", linetype = "dashed", linewidth = 1) +
    scale_y_continuous(labels = scales::comma, expand = expansion(mult = c(0, 0.1))) +
    labs(x = "Retention (share of CTQ scenarios keeping the baseline winner)",
         y = "Number of sets", caption = paste0(legend, "; red dashed line: RH3 threshold (70%)")) +
    theme_minimal(base_family = "Times New Roman", base_size = 12)
  ggsave(file, p, width = 9, height = 5.5, dpi = 200)
}

if (is_main()) {
  cfg <- read_config(); live <- generate_population(cfg, SEED_T1, SEED_T2)
  inp <- read_hoq_inputs(); hq <- hoq_chain(what_weights(inp$counts, inp$fixed_w), inp)
  S <- live$scores; storage.mode(S) <- "double"

  # ---- Part A: full enumeration ---------------------------------------------
  D <- dirichlet2(RQ3_DRAW_SEED, RQ3_DRAWS)                 # 1,000 x 3 (Q, T, C)
  wb_D <- rd_num("RQ3 Tier 2 Sample", "T5:V1004")
  cat("Max |Dirichlet draws - 'RQ3 Tier 2 Sample'!T5:V1004|:", signif(max(abs(D - wb_D)), 3), "\n")
  W <- ctq_weights_many(hq$base, hq$fractions, D)

  sets <- t(combn(N_FIRM, 3))
  t0 <- Sys.time()
  res <- t(apply(sets, 1, function(s) set_stability(S[s, ], W, hq$base)))
  print(Sys.time() - t0)
  out <- data.frame(set = seq_len(nrow(sets)),
                    A = rownames(S)[sets[, 1]], B = rownames(S)[sets[, 2]], C = rownames(S)[sets[, 3]],
                    tier2_only = apply(sets, 1, function(s) all(!cfg$is_t1[s])))
  out$winner    <- rownames(S)[sets[cbind(seq_len(nrow(sets)), res[, "winner"])]]
  out$margin    <- res[, "margin"]; out$retained <- res[, "retained"]
  out$flips     <- RQ3_DRAWS - out$retained; out$retention <- res[, "retention"]

  smry <- cbind(tier2_primary   = summarise_retention(out$retention[out$tier2_only]),
                all40_secondary = summarise_retention(out$retention))
  print(signif(smry, 6))
  wb_ret <- rd_num("RQ3 Full Enumeration", "J61:J9940")[, 1]
  cat("Max |retention - 'RQ3 Full Enumeration'!J61:J9940|:", signif(max(abs(out$retention - wb_ret)), 3), "\n")
  write.csv(out, file.path(OUT_DIR, "rq3_full_enumeration_sets.csv"), row.names = FALSE)
  write.csv(smry, file.path(OUT_DIR, "rq3_full_enumeration_summary.csv"))
  fig_rh3(out$retention[out$tier2_only], "Tier 2-only sets (n = 4,960)", file.path(OUT_DIR, "fig_rh3_tier2.png"))
  fig_rh3(out$retention, "All 40-company sets (n = 9,880)", file.path(OUT_DIR, "fig_rh3_all40.png"))

  # ---- Part B: worked examples (10,000 draws, seed 20260917 on each tab) -----
  D10 <- dirichlet2(RH3_WORKED_SEED, RH3_WORKED_N)
  W10 <- ctq_weights_many(hq$base, hq$fractions, D10)
  wk <- do.call(rbind, lapply(names(RH3_WORKED_SETS), function(k) {
    s <- RH3_WORKED_SETS[[k]]; r <- set_stability(S[s, ], W10, hq$base)
    data.frame(example = k, set = paste(s, collapse = ", "), winner = s[r[["winner"]]],
               baseline_margin = r[["margin"]], retained = r[["retained"]],
               retention = r[["retention"]])
  }))
  print(wk, row.names = FALSE)
  cat("Check: compare 'retention' with the stability share on each 'RH3 ...' tab.\n")
  write.csv(wk, file.path(OUT_DIR, "rh3_worked_examples.csv"), row.names = FALSE)
}

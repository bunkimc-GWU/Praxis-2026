# =============================================================================
# 07_crossval.R  -  Cross-validation ('CV Inputs', 'CV Weights', 'CV TOPSIS',
#                   'CV Summary')
#
# 5 repeated random holdouts. Each rep draws 2,260 Test records by simple
# random sampling without replacement from the 38,400 FDA records (seeded
# descending Fisher-Yates shuffle, mulberry32, seeds 20261121-20261125; Test =
# first 2,260 shuffled positions); the other 36,140 are Train.
# Train and Test counts -> WHAT weights -> HoQ chain -> final w_j -> TOPSIS.
# The stored split in 'FDA DATA'!L:P is used; the regenerated split is checked.
# =============================================================================
source("00_params.R")
use_lib("01_rng_generator.R")
use_lib("02_hoq.R")
use_lib("03_topsis.R")

read_fda_records <- function() {
  d <- rd("FDA DATA", "K2:P38401")
  names(d) <- c("category", paste0("rep", 1:5))
  d
}

cv_counts <- function(cat_vec, keys) as.numeric(table(factor(cat_vec, levels = keys)))

cv_compare <- function(w_train, w_test) {
  r1 <- rank(-w_train, ties.method = "min"); r2 <- rank(-w_test, ties.method = "min")
  c(max_abs_dw = max(abs(w_train - w_test)), mean_abs_dw = mean(abs(w_train - w_test)),
    spearman = cor(r1, r2), kendall_tau_b = cor(w_train, w_test, method = "kendall"),
    max_rank_shift = max(abs(r1 - r2)))
}

if (is_main()) {
  inp  <- read_hoq_inputs()
  keys <- unlist(rd("CV Inputs", "B5:B21"))           # FDA DATA category keys, W01-W17
  fda  <- read_fda_records()
  cfg  <- read_config(); live <- generate_population(cfg, SEED_T1, SEED_T2)

  rows <- list(); pair_rows <- list()
  for (r in 1:5) {
    test_idx <- fy_test_idx(CV_SEEDS[r], nrow(fda), CV_TEST_N)
    stored   <- which(fda[[paste0("rep", r)]] == "Test")
    cat(sprintf("Rep %d: regenerated Test set matches 'FDA DATA' column %s: %s\n",
                r, LETTERS[11 + r], setequal(test_idx, stored)))
    is_test <- seq_len(nrow(fda)) %in% stored
    w_tr <- hoq_chain(what_weights(cv_counts(fda$category[!is_test], keys), inp$fixed_w), inp)
    w_te <- hoq_chain(what_weights(cv_counts(fda$category[is_test],  keys), inp$fixed_w), inp)
    rows[[r]] <- c(rep = r, cv_compare(w_tr$final, w_te$final))

    # TOPSIS: 780 pairs under Train vs Test weights (base weights, as in RQ2)
    p_tr <- pairwise_cc(live$scores, cfg$is_t1, w_tr$base)
    p_te <- pairwise_cc(live$scores, cfg$is_t1, w_te$base)
    pair_rows[[r]] <- c(rep = r,
      max_abs_dCC  = max(abs(c(p_tr$hoq_A - p_te$hoq_A, p_tr$hoq_B - p_te$hoq_B))),
      spread_cor   = cor(abs(p_tr$hoq_gap), abs(p_te$hoq_gap)),
      winner_flips = sum(sign(p_tr$hoq_gap) != sign(p_te$hoq_gap)),
      near_ties_train = sum(abs(p_tr$hoq_gap) < NEAR_TIE),
      near_ties_test  = sum(abs(p_te$hoq_gap) < NEAR_TIE))
  }
  panelA <- as.data.frame(do.call(rbind, rows)); panelB <- as.data.frame(do.call(rbind, pair_rows))
  print(panelA, digits = 6); print(panelB, digits = 6)
  wbA <- rd_num("CV Summary", "B6:F10")
  cat("Max |Panel A - 'CV Summary'!B6:F10| (Kendall column uses tau-b here):",
      signif(max(abs(as.matrix(panelA[, -1]) - wbA)), 3), "\n")
  write.csv(panelA, file.path(OUT_DIR, "cv_weight_stability.csv"), row.names = FALSE)
  write.csv(panelB, file.path(OUT_DIR, "cv_topsis_pairs.csv"), row.names = FALSE)
}

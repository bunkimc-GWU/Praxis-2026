# =============================================================================
# 03_topsis.R  -  TOPSIS (Eq 17-26) and the live comparisons
#   * TOPSIS_HoQ / TOPSIS_Equal Weight / TOPSIS_CTQ Weight (Config!A3:A5)
#   * Kendall tab (rank agreement HoQ vs Equal vs CTQ)
#   * 'Pairwise Comparison Results': all C(40,2) = 780 pairs, each solved as a
#     3-alternative TOPSIS (pair + anchor) under HoQ and equal weights
# All criteria are benefit criteria (higher score = better).
# =============================================================================
source("00_params.R")
use_lib("01_rng_generator.R")
use_lib("02_hoq.R")

# Vector-normalised TOPSIS. X: alternatives x criteria, w: criteria weights.
topsis <- function(X, w) {
  N <- sweep(X, 2, sqrt(colSums(X^2)), "/")       # Eq 17
  V <- sweep(N, 2, w, "*")                        # Eq 18
  pis <- apply(V, 2, max); nis <- apply(V, 2, min)
  sp <- sqrt(rowSums(sweep(V, 2, pis)^2))
  sm <- sqrt(rowSums(sweep(V, 2, nis)^2))
  cc <- sm / (sp + sm)
  data.frame(alt = rownames(X), S_plus = sp, S_minus = sm, CC = cc,
             rank = rank(-cc, ties.method = "min"))
}

equal_weights <- function() rep(1 / N_HOW, N_HOW)

# Anchor rule (selects Comp22 in the live data): the Tier 2 company whose
# average score is closest to the Tier 2 average.
pick_anchor <- function(S, is_t1) {
  t2 <- which(!is_t1); a <- rowMeans(S[t2, , drop = FALSE])
  rownames(S)[t2][which.min(abs(a - mean(a)))]
}

tier_group <- function(ta, tb) {          # "T1-T1", "T1-T2", "T2-T2" (en dash)
  a <- ifelse(ta, 1, 2); b <- ifelse(tb, 1, 2)
  paste0("T", pmin(a, b), "\u2013T", pmax(a, b))
}

# Vectorised 3-alternative TOPSIS for many pairs at once:
# rows of A and B are the two companies of each pair, z is the anchor row.
cc_pairs <- function(A, B, z, w) {
  Z  <- matrix(z, nrow(A), length(z), byrow = TRUE)
  W  <- matrix(w, nrow(A), length(w), byrow = TRUE)
  nn <- sqrt(A^2 + B^2 + Z^2)
  VA <- A / nn * W; VB <- B / nn * W; VZ <- Z / nn * W
  P  <- pmax(VA, VB, VZ); Q <- pmin(VA, VB, VZ)
  cc <- function(V) { sp <- sqrt(rowSums((V - P)^2)); sm <- sqrt(rowSums((V - Q)^2)); sm / (sp + sm) }
  cbind(A = cc(VA), B = cc(VB))
}

# All 780 pairs, CC under HoQ base weights and equal weights
pairwise_cc <- function(S, is_t1, w_hoq, anchor = pick_anchor(S, is_t1)) {
  firms <- rownames(S); pr <- t(combn(seq_along(firms), 2))
  A <- S[pr[, 1], , drop = FALSE]; B <- S[pr[, 2], , drop = FALSE]
  storage.mode(A) <- "double"; storage.mode(B) <- "double"
  z <- as.numeric(S[anchor, ])
  h <- cc_pairs(A, B, z, w_hoq); e <- cc_pairs(A, B, z, equal_weights())
  d <- data.frame(A = firms[pr[, 1]], B = firms[pr[, 2]],
                  hoq_A = h[, 1], hoq_B = h[, 2], eq_A = e[, 1], eq_B = e[, 2])
  d$hoq_gap <- d$hoq_A - d$hoq_B
  d$eq_gap  <- d$eq_A - d$eq_B
  d$pct_change_mag <- ifelse(d$eq_gap == 0, NA, (abs(d$hoq_gap) - abs(d$eq_gap)) / abs(d$eq_gap))
  d$concordance <- ifelse(d$hoq_gap == 0 | d$eq_gap == 0, "tied",
                          ifelse(sign(d$hoq_gap) == sign(d$eq_gap), "concordant", "discordant"))
  d$group <- tier_group(is_t1[pr[, 1]], is_t1[pr[, 2]])
  d$delta_abs_gap <- abs(d$hoq_gap) - abs(d$eq_gap)
  attr(d, "anchor") <- anchor
  d
}

if (is_main()) {
  cfg <- read_config(); live <- generate_population(cfg, SEED_T1, SEED_T2)
  inp <- read_hoq_inputs(); hq <- hoq_chain(what_weights(inp$counts, inp$fixed_w), inp)
  S <- live$scores; storage.mode(S) <- "double"

  # ---- Live 3-alternative example -----------------------------------------
  X <- S[LIVE_ALTS, ]
  res <- list(HoQ = topsis(X, hq$base), Equal = topsis(X, equal_weights()),
              CTQ = topsis(X, hq$final))
  for (k in names(res)) { cat("\nTOPSIS", k, "\n"); print(res[[k]], digits = 6) }
  wb <- rbind(HoQ   = rd_num("TOPSIS_HoQ", "D28:D30")[, 1],
              Equal = rd_num("TOPSIS_Equal Weight", "D28:D30")[, 1],
              CTQ   = rd_num("TOPSIS_CTQ Weight", "D28:D30")[, 1])
  cat("\nMax |CC - workbook| (HoQ, Equal, CTQ):",
      signif(sapply(names(res), function(k) max(abs(res[[k]]$CC - wb[k, ]))), 3), "\n")

  # ---- Kendall tau between rankings ------------------------------------------
  cat("Kendall tau HoQ vs Equal:", cor(res$HoQ$CC, res$Equal$CC, method = "kendall"),
      " HoQ vs CTQ:", cor(res$HoQ$CC, res$CTQ$CC, method = "kendall"), "\n")

  # ---- 780 pairs -------------------------------------------------------------
  pw <- pairwise_cc(S, cfg$is_t1, hq$base)
  cat("Anchor:", attr(pw, "anchor"), "\n")
  wbp <- rd_num("Pairwise Comparison Results", "C2:F781")
  cat("Max |pairwise CC - 'Pairwise Comparison Results'!C2:F781|:",
      signif(max(abs(as.matrix(pw[, 3:6]) - wbp)), 3), "\n")
  near <- aggregate(cbind(hoq = abs(hoq_gap) < NEAR_TIE, eq = abs(eq_gap) < NEAR_TIE) ~ group,
                    data = pw, FUN = sum)
  cat("Near-ties (|gap| < ", NEAR_TIE, ") by group:\n", sep = ""); print(near)
  write.csv(pw, file.path(OUT_DIR, "pairwise_780.csv"), row.names = FALSE)
  write.csv(do.call(rbind, lapply(names(res), function(k) cbind(weights = k, res[[k]]))),
            file.path(OUT_DIR, "topsis_live.csv"), row.names = FALSE)
}

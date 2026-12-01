# =============================================================================
# 02_hoq.R  -  House of Quality weights (HOQ tab, Steps 1-14)
#
# Inputs read from the workbook:
#   FDA violation counts W01-W17 ............ 'FDA Record Summary'!A4:C20
#   Fixed Time/Cost WHAT weights W18-W25 .... HOQ!H26:H33 (0.25 each)
#   Relationship matrix (25 WHATs x 35 HOWs)  HOQ!I9:AQ33 (= Config!F53:AN77)
#   Difficulty scores D_j ................... HOQ!I38:AQ38
#   CTQ shares (Quality, Time, Cost) ........ HOQ!C2, E2, G2
#
# Steps (no roof / correlation-matrix adjustment):
#   1  P_raw_j  = sum_i w_i * R_ij
#   2  P_norm_j = P_raw_j / sum(P_raw)
#   3  P_diff_j = P_norm_j * D_j          (higher difficulty -> higher weight)
#   4  w_base_j = P_diff_j / sum(P_diff)  (HOQ row 40; TOPSIS_HoQ weights)
#   5-8  Q/T/C contributions: sum over the Q (W01-W17), T (W18-W21) and
#        C (W22-W25) rows of w_i * R_ij
#   9-11 fractions  f_Q, f_T, f_C = contribution / total
#   12 multiplier_j = sQ*f_Q + sT*f_T + sC*f_C
#   13 CTQ_base_j   = w_base_j * multiplier_j
#   14 w_final_j    = CTQ_base_j / sum(CTQ_base)     (HOQ row 58)
# Note: 'Basement Calc Methodology'!F4 says higher difficulty REDUCES priority;
# the workbook formula (and this code) multiplies by difficulty, which
# INCREASES it. Keep the praxis wording consistent with the formula.
# =============================================================================
source("00_params.R")

read_hoq_inputs <- function() {
  fda <- rd("FDA Record Summary", "A4:C20")
  names(fda) <- c("what_id", "category", "count")
  fda$count <- as.numeric(fda$count)
  list(
    what_ids = unlist(rd("HOQ", "A9:A33")),
    how_ids  = unlist(rd("HOQ", "I7:AQ7")),
    counts   = setNames(fda$count, fda$what_id),
    fixed_w  = rd_num("HOQ", "H26:H33")[, 1],
    R        = rd_num("HOQ", "I9:AQ33"),
    D        = rd_num("HOQ", "I38:AQ38")[1, ],
    shares   = c(Q = rd_num("HOQ", "C2:C2")[1, 1],
                 T = rd_num("HOQ", "E2:E2")[1, 1],
                 C = rd_num("HOQ", "G2:G2")[1, 1]))
}

# WHAT weights: Quality WHATs = FDA count shares; Time/Cost WHATs fixed
what_weights <- function(counts, fixed_w) c(counts / sum(counts), fixed_w)

hoq_chain <- function(w_what, inp) {
  R <- inp$R
  iQ <- 1:N_Q; iT <- (N_Q + 1):(N_Q + 4); iC <- (N_Q + 5):N_WHAT
  raw   <- colSums(w_what * R)                       # Step 1
  norm  <- raw / sum(raw)                            # Step 2
  diffw <- norm * inp$D                              # Step 3
  base  <- diffw / sum(diffw)                        # Step 4
  contQ <- colSums(w_what[iQ] * R[iQ, , drop = FALSE])
  contT <- colSums(w_what[iT] * R[iT, , drop = FALSE])
  contC <- colSums(w_what[iC] * R[iC, , drop = FALSE])
  tot   <- contQ + contT + contC                     # Step 8 (= raw)
  fr    <- cbind(Q = contQ / tot, T = contT / tot, C = contC / tot)
  final <- ctq_weights(base, fr, inp$shares)         # Steps 12-14
  names(base) <- inp$how_ids; names(final) <- inp$how_ids; rownames(fr) <- inp$how_ids
  dom <- apply(cbind(contQ, contT, contC), 1, function(x)
    if (x[1] >= x[2] && x[1] >= x[3]) "Quality" else if (x[2] >= x[3]) "Time" else "Cost")
  list(raw = raw, norm = norm, base = base, fractions = fr, final = final, dominant = dom)
}

# Steps 12-14 for any CTQ share vector s = (sQ, sT, sC)
ctq_weights <- function(base, fr, s) {
  u <- base * (s[1] * fr[, 1] + s[2] * fr[, 2] + s[3] * fr[, 3])
  u / sum(u)
}
# Vectorised over many CTQ draws (rows of S): returns draws x HOWs matrix
ctq_weights_many <- function(base, fr, S) {
  M <- S %*% t(fr)                       # draws x HOWs multipliers
  U <- sweep(M, 2, base, "*")
  U / rowSums(U)
}

if (is_main()) {
  inp <- read_hoq_inputs()
  hq  <- hoq_chain(what_weights(inp$counts, inp$fixed_w), inp)
  wb_base  <- rd_num("HOQ", "I40:AQ40")[1, ]
  wb_final <- rd_num("HOQ", "I58:AQ58")[1, ]
  cat("Max |w_base - HOQ!I40:AQ40| :", signif(max(abs(hq$base - wb_base)), 3), "\n")
  cat("Max |w_final - HOQ!I58:AQ58|:", signif(max(abs(hq$final - wb_final)), 3), "\n")
  out <- data.frame(how = names(hq$base), raw = hq$raw, norm = hq$norm,
                    difficulty = inp$D, w_base = hq$base,
                    f_Q = hq$fractions[, 1], f_T = hq$fractions[, 2],
                    f_C = hq$fractions[, 3], w_final = hq$final,
                    rank_final = rank(-hq$final, ties.method = "min"),
                    dominant = hq$dominant)
  write.csv(out, file.path(OUT_DIR, "hoq_weights.csv"), row.names = FALSE)
  print(head(out[order(out$rank_final), c("how", "w_final", "rank_final")], 10))
}

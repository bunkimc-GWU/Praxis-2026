# =============================================================================
# 01_rng_generator.R  -  Seeded random streams and the two-stage score model
#
# The random numbers come from mulberry32 (32-bit), not from R's
# Mersenne Twister. To reproduce the workbook exactly, the same generator is
# compiled here with Rcpp. The same algorithm (run in Excel) reproduces
#   * Config!F8:AN47 scores (0 of 1,400 differ) and firm means AS8:AS47,
#   * the 1,000 RQ3 Dirichlet draws ('RQ3 Tier 2 Sample'!T5:V1004),
#   * the CV Test/Train split ('FDA DATA'!L:P, rep 1 = 2,260 of 2,260),
#   * the RQ1 bootstrap means ('Bootstrap HoQ'!E5:E39, to ~1e-10).
#
# Algorithms
#   uniform   : mulberry32, u = state-hash / 2^32
#   normal    : Box-Muller, returns R*cos first and caches R*sin for next call
#   gamma(k)  : Marsaglia-Tsang (2000); k < 1 uses gamma(k+1) * U^(1/k)
#   beta(a,b) : X/(X+Y), X ~ gamma(a), Y ~ gamma(b)  (X drawn first)
#   gamma(2)  : for the Dirichlet CTQ draws, -log(U1*U2)
#   score     : MIN(5, 1 + INT(5x))
# Draw order per firm: m_i first, then H01..H35. Tier 1 firms (rows 1-8) use
# the Tier 1 seed, Tier 2 firms (rows 9-40) the Tier 2 seed.
# =============================================================================
source("00_params.R")

if (!exists("mb32_unif")) Rcpp::sourceCpp(code = '
#include <Rcpp.h>
#include <cmath>
#include <cstdint>
#include <vector>
#include <algorithm>
using namespace Rcpp;

struct Mb32 {
  uint32_t a; bool has; double spare;
  Mb32(double seed) : a((uint32_t)(int64_t)seed), has(false), spare(0.0) {}
  double u() {
    a += 0x6D2B79F5u;
    uint32_t t = a;
    t = (t ^ (t >> 15)) * (t | 1u);
    t ^= t + (t ^ (t >> 7)) * (t | 61u);
    return (double)(t ^ (t >> 14)) / 4294967296.0;
  }
  double n() {
    if (has) { has = false; return spare; }
    double u1 = u(), u2 = u();
    double R = std::sqrt(-2.0 * std::log(u1));
    spare = R * std::sin(2.0 * M_PI * u2); has = true;
    return R * std::cos(2.0 * M_PI * u2);
  }
  double gam(double k) {
    if (k < 1.0) { double g = gam(k + 1.0); double uu = u(); return g * std::pow(uu, 1.0 / k); }
    double d = k - 1.0 / 3.0, c = 1.0 / std::sqrt(9.0 * d);
    for (;;) {
      double x, v;
      do { x = n(); v = 1.0 + c * x; } while (v <= 0.0);
      v = v * v * v;
      double uu = u();
      if (uu < 1.0 - 0.0331 * x * x * x * x) return d * v;
      if (std::log(uu) < 0.5 * x * x + d * (1.0 - v + std::log(v))) return d * v;
    }
  }
  double beta(double p, double q) { double x = gam(p), y = gam(q); return x / (x + y); }
};

// Uniform stream (for checking against the JavaScript output)
// [[Rcpp::export]]
NumericVector mb32_unif(double seed, int n) {
  Mb32 g(seed); NumericVector out(n);
  for (int i = 0; i < n; i++) out[i] = g.u();
  return out;
}

// Two-stage Beta scores for one population.
// tier_mu: mean of each firm tier distribution, alpha/(alpha+beta)
// is_t1  : TRUE for Tier 1 firms (use seed_t1), FALSE for Tier 2 (seed_t2)
// [[Rcpp::export]]
List gen_scores(double seed_t1, double seed_t2, NumericVector tier_mu,
                LogicalVector is_t1, double kappa, double ab_sum, int n_crit) {
  int nf = tier_mu.size();
  Mb32 g1(seed_t1), g2(seed_t2);
  IntegerMatrix S(nf, n_crit); NumericVector m(nf);
  for (int i = 0; i < nf; i++) {
    Mb32 &g = is_t1[i] ? g1 : g2;
    double mu = tier_mu[i];
    double mi = g.beta(kappa * mu, kappa * (1.0 - mu));
    m[i] = mi;
    for (int j = 0; j < n_crit; j++) {
      double x = g.beta(ab_sum * mi, ab_sum * (1.0 - mi));
      int s = 1 + (int)std::floor(5.0 * x); if (s > 5) s = 5;
      S(i, j) = s;
    }
  }
  return List::create(_["scores"] = S, _["m"] = m);
}

// Dirichlet(2,2,2) CTQ draws: each component -log(U1*U2), order Q, T, C
// [[Rcpp::export]]
NumericMatrix dirichlet2(double seed, int n) {
  Mb32 g(seed); NumericMatrix D(n, 3);
  for (int i = 0; i < n; i++) {
    double x[3], s = 0;
    for (int k = 0; k < 3; k++) { double a = g.u(); double b = g.u(); x[k] = -std::log(a * b); s += x[k]; }
    for (int k = 0; k < 3; k++) D(i, k) = x[k] / s;
  }
  return D;
}

// General Dirichlet via Marsaglia-Tsang gamma (use only if alpha != 2)
// [[Rcpp::export]]
NumericMatrix dirichlet_mt(double seed, int n, NumericVector alpha) {
  Mb32 g(seed); int K = alpha.size(); NumericMatrix D(n, K);
  for (int i = 0; i < n; i++) {
    double s = 0; std::vector<double> x(K);
    for (int k = 0; k < K; k++) { x[k] = g.gam(alpha[k]); s += x[k]; }
    for (int k = 0; k < K; k++) D(i, k) = x[k] / s;
  }
  return D;
}

// Bootstrap: B multinomial resamples of N records over categories with
// cumulative probabilities cum (one uniform per record; category = first k
// with u < cum[k]). Returns a B x K matrix of counts.
// [[Rcpp::export]]
IntegerMatrix boot_counts(double seed, int B, int N, NumericVector cum) {
  Mb32 g(seed); int K = cum.size(); IntegerMatrix out(B, K);
  for (int b = 0; b < B; b++)
    for (int r = 0; r < N; r++) {
      double uu = g.u(); int k = 0;
      while (k < K - 1 && uu >= cum[k]) k++;
      out(b, k) += 1;
    }
  return out;
}

// Fisher-Yates (descending) shuffle of 0..N-1; Test = first n_test positions.
// Returns 1-based record indices of the Test set.
// [[Rcpp::export]]
IntegerVector fy_test_idx(double seed, int N, int n_test) {
  Mb32 g(seed); std::vector<int> a(N);
  for (int i = 0; i < N; i++) a[i] = i;
  for (int i = N - 1; i > 0; i--) {
    int j = (int)std::floor(g.u() * (i + 1));
    std::swap(a[i], a[j]);
  }
  IntegerVector out(n_test);
  for (int i = 0; i < n_test; i++) out[i] = a[i] + 1;
  return out;
}
)

# ---- Read the firm/tier set-up from Config -----------------------------------
read_config <- function() {
  cfg <- rd("Config", "A8:E47")
  names(cfg) <- c("firm", "tier", "dist", "alpha", "beta")
  cfg$alpha <- as.numeric(cfg$alpha); cfg$beta <- as.numeric(cfg$beta)
  cfg$mu    <- cfg$alpha / (cfg$alpha + cfg$beta)
  cfg$is_t1 <- cfg$tier == "Tier 1"
  cfg
}

# ---- Generate one 40-company population ---------------------------------------
generate_population <- function(cfg, seed_t1, seed_t2) {
  g <- gen_scores(seed_t1, seed_t2, cfg$mu, cfg$is_t1, KAPPA, AB_SUM, N_HOW)
  S <- g$scores
  dimnames(S) <- list(cfg$firm, sprintf("H%02d", 1:N_HOW))
  list(scores = S, m = setNames(g$m, cfg$firm))
}

# ---- Run and verify against the workbook --------------------------------------
if (is_main()) {
  cfg  <- read_config()
  live <- generate_population(cfg, SEED_T1, SEED_T2)

  wb_scores <- rd_num("Config", "F8:AN47")
  wb_m      <- rd_num("Config", "AS8:AS47")[, 1]
  cat("Score cells that differ from Config!F8:AN47:",
      sum(live$scores != wb_scores), "of", length(wb_scores), "\n")
  cat("Max |m_i - Config!AS8:AS47|:", signif(max(abs(live$m - wb_m)), 3), "\n")

  write.csv(live$scores, file.path(OUT_DIR, "scores_live.csv"))
  write.csv(data.frame(firm = names(live$m), m_i = live$m),
            file.path(OUT_DIR, "firm_means_live.csv"), row.names = FALSE)
}

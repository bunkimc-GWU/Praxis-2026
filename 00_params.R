# =============================================================================
# 00_params.R  -  Study parameters
# Praxis: HoQ-weighted TOPSIS for 503B outsourcing-facility supplier selection

# Every seed and constant below is documented on 'Simulation Parameters'.
# =============================================================================

# ---- Paths ------------------------------------------------------------------
WB_PATH <- "HOQ and TOPSIS 22.xlsm"   # workbook (inputs are read from it)
OUT_DIR <- "output"                   # CSV / PNG outputs
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ---- Packages ---------------------------------------------------------------
# install.packages(c("readxl", "Rcpp", "ggplot2", "scales"))
# Rcpp needs a C++ compiler (Rtools on Windows, Xcode CLT on macOS).
suppressPackageStartupMessages({
  library(readxl)
  library(Rcpp)
  library(ggplot2)
})

# ---- Model size -------------------------------------------------------------
N_WHAT  <- 25     # customer needs W01-W25 (HOQ rows 9-33)
N_Q     <- 17     # FDA-coded Quality WHATs W01-W17
N_HOW   <- 35     # technical characteristics H01-H35
N_FIRM  <- 40     # Comp1-Comp40
N_T1    <- 8      # Tier 1 = Comp1-Comp8, Tier 2 = Comp9-Comp40

# ---- Two-stage Beta score generator (Config!F8:AN47) ------------------------
SEED_T1 <- 20261201   # 'Simulation Parameters'!B12
SEED_T2 <- 20261202   # 'Simulation Parameters'!B13
KAPPA   <- 30         # stage-1 firm-mean concentration (B14)
AB_SUM  <- 7          # stage-2 within-firm concentration alpha+beta (B15)

# ---- RQ1 bootstrap ----------------------------------------------------------
BOOT_SEED <- 20261124   # 'Simulation Parameters'!B10
BOOT_B    <- 10000
CONF      <- 0.95

# ---- RQ2 --------------------------------------------------------------------
RH2_THRESHOLD <- 0.10           # >10% more CC separation than equal weights
NEAR_TIE      <- 0.01           # |CC gap| < 0.01 counts as a near-tie
POP_N         <- 1000           # regenerated 40-company populations
POP_SEED_BASE <- 20270000       # pop p: T1 seed = base+2p-1, T2 seed = base+2p

# ---- RQ3 --------------------------------------------------------------------
RH3_THRESHOLD   <- 0.70
DIR_ALPHA       <- c(Q = 2, T = 2, C = 2)
RQ3_DRAW_SEED   <- 777001       # 1,000 common Dirichlet draws
RQ3_DRAWS       <- 1000
RH3_WORKED_SEED <- 20260917     # 10,000 draws on each RH3 worked-example tab
RH3_WORKED_N    <- 10000
RH3_WORKED_SETS <- list(
  "T2 Mean"    = c("Comp14", "Comp16", "Comp22"),
  "T2 Typical" = c("Comp28", "Comp29", "Comp37"),
  "Best"       = c("Comp21", "Comp36", "Comp40"),
  "Worst"      = c("Comp13", "Comp14", "Comp26"),
  "Flip"       = c("Comp27", "Comp31", "Comp34"))

# ---- Cross-validation -------------------------------------------------------
CV_SEEDS  <- 20261121:20261125  # Fisher-Yates seeds, reps 1-5
CV_TEST_N <- 2260               # Test records per rep (of 38,400)

# ---- Live 3-alternative example (Config!A3:A5) ------------------------------
LIVE_ALTS <- c("Comp1", "Comp3", "Comp22")   # Comp22 = anchor

# ---- Script helpers -----------------------------------------------------------
# use_lib("02_hoq.R") loads another script's functions without running its
# checks/outputs; is_main() is TRUE only when a script is run directly.
.lib_depth <- if (exists(".lib_depth")) .lib_depth else 0
use_lib <- function(file) {
  .lib_depth <<- .lib_depth + 1
  on.exit(.lib_depth <<- .lib_depth - 1)
  source(file, local = FALSE)
}
is_main <- function() .lib_depth == 0
rd <- function(sheet, range) {          # read a block of cells, no headers
  suppressMessages(read_excel(WB_PATH, sheet, range = range,
                              col_names = FALSE, .name_repair = "minimal"))
}
rd_num <- function(sheet, range) {      # numeric matrix
  m <- as.matrix(rd(sheet, range)); storage.mode(m) <- "double"; m
}

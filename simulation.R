# =============================================================================
# Real-time Item Parameter Drift (IPD) monitoring in CD-CAT
# simulation.R -- self-contained Monte Carlo simulation (OUT-OF-CONTROL)
# -----------------------------------------------------------------------------
# This script reproduces the full simulation pipeline for detecting item
# parameter drift (IPD) in cognitive-diagnostic computerized adaptive testing
# (CD-CAT) under the DINA model. Everything is generated IN MEMORY -- no
# external data files are read.
#
# Pipeline per replication:
#   1. Generate examinee attribute profiles, a Q-matrix, and a pre-calibrated
#      item bank; inject drift into a subset of items.
#   2. Administer a CD-CAT (attribute-targeted first items, PWKL item
#      selection, MPI exposure control).
#   3. Re-calibrate item parameters in sequential batches (CMLE with a Laplace
#      (x+1)/(n+2) correction) and form standardized residuals.
#   4. Monitor each item with several control charts:
#        - EWLS drift estimate + CUSUM       (univariate s, g; multivariate)
#        - EWMA drift estimate + CUSUM       (univariate s, g; multivariate)
#        - Fixed-k CUSUM, k = 1 and k = 2.5  (univariate s, g; multivariate)
#        - Likelihood-ratio test (LRT) benchmark, df = 2
#   5. Summarize Type I error (FWER), detection power, and average detection
#      delay (ADD).
#
# NOTE ON K: this script is written for a general number of attributes K using
# the (K+3)-column-per-replication item-bank layout [id, s, g, q_1..q_K]. The
# examinee generator (Binomial(K,0.5) mastery level, equal probability within
# level) and the Q-matrix generator (items spanning 1..(K-1) measured
# attributes) both generalize across K. Set K in the PARAMETERS block.
# =============================================================================

rm(list = ls())

# -- CRAN packages only ------------------------------------------------------
library(MASS)      # statistical utilities
library(gtools)    # permutations() for enumerating latent classes
library(Hotelling) # multivariate testing utilities
library(tidyr)
library(dplyr)
library(reshape2)

# =============================================================================
# PARAMETERS
# =============================================================================
K          <- 4          # number of attributes
N          <- 8000       # number of examinees per replication
M          <- 120        # number of items in the bank
D          <- 12         # number of drifted items (D/3 each: s-, g-, sg-drift)
L          <- 30         # test length (items administered per examinee)
lambda     <- 0.5        # decay parameter for EWLS / EWMA weights
sim_number <- 100        # number of Monte Carlo replications

# Batch re-calibration schedule
n_re       <- 500        # min. exposures on an item before first re-calibration
n_batches  <- 150        # re-calibrate every n_batches exposures thereafter
n_ts       <- 1          # evaluate the charts every n_ts points in the series
max_steps  <- 50         # max monitoring time points stored per item

# Drift configuration
IPD_size      <- "large"        # "small" = .05, "medium" = .10, "large" = .15
drift_pattern <- "abrupt"       # "abrupt" (step) / "gradual" (linear ramp) /
                                # "decelerating" (fast onset, then saturation)
drift_start   <- 1000           # examinee index after which drift is present
                                # (the paper uses 1000; smaller values speed up
                                #  the smoke test below)

# Reproducibility
set.seed(20250101)
seed_examinee <- 202512   # examinee-profile generation
seed_itembank <- 20250805 # item-bank (s, g) generation
seed_drift    <- 123093   # drift-item selection

# -- Control limits (h) ------------------------------------------------------
# These are the calibrated 95th-percentile control limits (alpha_FWER = .05)
# for the DEFAULT configuration above (K = 4, lambda = 0.5, n_batches = 150).
# If you change K, lambda, n_batches, N, M, or L, RE-RUN control_limits.R and
# paste the new h values here.
h_s_ewls <- 55.66;  h_g_ewls <- 69.23   # univariate EWLS  (s, g)
h_s_ewma <- 55.59;  h_g_ewma <- 69.08   # univariate EWMA  (s, g)
h_s_f1   <- 19.83;  h_g_f1   <- 27.80   # univariate fixed-k, k = 1   (s, g)
h_s_f25  <- 4.09;   h_g_f25  <- 11.30   # univariate fixed-k, k = 2.5 (s, g)
h_m_ewls <- 76.88                        # multivariate EWLS
h_m_ewma <- 76.61                        # multivariate EWMA
h_m_f1   <- 29.96                        # multivariate fixed-k, k = 1
h_m_f25  <- 13.46                        # multivariate fixed-k, k = 2.5

# -----------------------------------------------------------------------------
# SMOKE-TEST preset -- uncomment this block to verify the script runs quickly
# (a few minutes). It shrinks the problem but exercises every code path,
# including re-calibration and drift detection.
# -----------------------------------------------------------------------------
# K <- 4; N <- 1200; M <- 24; D <- 6; L <- 12; sim_number <- 2
# n_re <- 100; n_batches <- 80; drift_start <- 400
# IPD_size <- "large"; drift_pattern <- "abrupt"

# Map IPD size label -> drift magnitude (additive shift in s and/or g)
delta <- switch(IPD_size, small = 0.05, medium = 0.10, large = 0.15,
                stop("IPD_size must be 'small', 'medium', or 'large'"))

target_r <- L / M         # target item-exposure rate

# =============================================================================
# LOCAL FUNCTION DEFINITIONS
# (copied from the source scripts so no non-CRAN package is required)
# =============================================================================

# Ideal-response (eta) indicator under the DINA model.
ETA <- function(N, alpha, Q) {
  J <- nrow(Q)
  if (N == 1) {                         # single examinee: alpha, eta are vectors
    eta <- numeric(J)
    for (j in 1:J) {
      e <- 1; K <- ncol(Q)
      for (k in 1:K) e <- e * (alpha[k]^Q[j, k])
      eta[j] <- e
    }
  } else {                              # multiple examinees: matrices
    eta <- matrix(NA, N, J)
    for (i in 1:N) for (j in 1:J) {
      e <- 1; K <- ncol(Q)
      for (k in 1:K) e <- e * (alpha[i, k]^Q[j, k])
      eta[i, j] <- e
    }
  }
  eta
}

# DINA item-response probability.
P_DINA <- function(N, slip, guess, eta) {
  J <- length(slip)
  if (N == 1) {
    p <- numeric(J)
    for (j in 1:J) p[j] <- ((1 - slip[j])^eta[j]) * (guess[j]^(1 - eta[j]))
  } else {
    p <- matrix(NA, N, J)
    for (i in 1:N) for (j in 1:J)
      p[i, j] <- ((1 - slip[j])^eta[i, j]) * (guess[j]^(1 - eta[i, j]))
  }
  p
}

# Joint likelihood of a response vector/matrix given item probabilities.
Xi_likelihood <- function(N, J, p, X) {
  if (N == 1) {
    l <- numeric(J)
    for (j in 1:J) l[j] <- (p[j]^X[j]) * ((1 - p[j])^(1 - X[j]))
    like <- prod(l)
  } else {
    like <- numeric(N); l <- matrix(NA, N, J)
    for (i in 1:N) {
      for (j in 1:J) l[i, j] <- (p[i, j]^X[i, j]) * ((1 - p[i, j])^(1 - X[i, j]))
      like[i] <- prod(l[i, ])
    }
  }
  like
}

# Simulate dichotomous responses from the DINA model.
response_gen <- function(N, slip, guess, eta) {
  n.items <- length(slip); n.subjects <- N
  p <- P_DINA(N, slip, guess, eta)
  if (n.subjects == 1) {
    resp <- numeric(n.items)
    for (j in 1:n.items) resp[j] <- as.numeric(p[j] > runif(1))
  } else {
    resp <- matrix(NA, nrow = n.subjects, ncol = n.items)
    for (i in 1:n.subjects) for (j in 1:n.items)
      resp[i, j] <- as.numeric(p[i, j] > runif(1))
  }
  resp
}

# EAP estimate of the attribute profile (each attribute thresholded at 0.5).
EAP_estimation <- function(itembank, response, K) {
  J <- nrow(itembank)
  alpha_all <- gtools::permutations(n = 2, r = K, v = c(0, 1), repeats.allowed = TRUE)
  like <- numeric(nrow(alpha_all))
  for (w in 1:nrow(alpha_all)) {
    alpha.trial <- alpha_all[w, ]
    eta0 <- ETA(1, alpha.trial, itembank[, 4:(3 + K), drop = FALSE])
    p0 <- numeric(J)
    for (m in 1:J) p0[m] <- ((1 - itembank[m, 2])^eta0[m]) * (itembank[m, 3]^(1 - eta0[m]))
    like[w] <- Xi_likelihood(1, J, p0, response)
  }
  prior <- rep(1 / nrow(alpha_all), nrow(alpha_all))
  post  <- (prior * like) / sum(prior * like)
  KS_EAP <- numeric(K)
  for (kk in 1:K) {
    EAP_kk <- sum(alpha_all[, kk] * post)
    KS_EAP[kk] <- as.numeric(EAP_kk > 0.5)
  }
  KS_EAP
}

# Response probability of each unused item under every latent class.
LCprob <- function(K, unused_items) {
  alpha_all <- gtools::permutations(n = 2, r = K, v = c(0, 1), repeats.allowed = TRUE)
  Lclass <- apply(alpha_all, 1, function(x) paste(x, collapse = ""))
  LCprob <- matrix(NA, nrow = nrow(unused_items), ncol = length(Lclass))
  colnames(LCprob) <- Lclass
  for (qq in 1:nrow(unused_items)) {
    for (aa in 1:nrow(alpha_all)) {
      eta_3 <- ETA(1, alpha_all[aa, ], unused_items[qq, 4:(3 + K), drop = FALSE])
      LCprob[qq, aa] <- P_DINA(1, unused_items[qq, 2], unused_items[qq, 3], eta_3)
    }
  }
  LCprob
}

# Posterior-Weighted Kullback-Leibler (PWKL) index for item selection.
PWKLest <- function(K, unused_items, KS_estimate) {
  LC_prob   <- LCprob(K, unused_items)
  alpha_all <- gtools::permutations(n = 2, r = K, v = c(0, 1), repeats.allowed = TRUE)
  point.est <- paste(KS_estimate, collapse = "")
  prior     <- rep(1 / nrow(alpha_all), nrow(alpha_all))
  PWKL_est  <- numeric(nrow(LC_prob))
  for (jjj in 1:nrow(LC_prob)) {
    res <- sum(log(LC_prob[jjj, point.est] / LC_prob[jjj, ]) *
                 LC_prob[jjj, point.est] * prior)
    PWKL_est[jjj] <- res + sum(log((1 - LC_prob[jjj, point.est]) / (1 - LC_prob[jjj, ])) *
                                 (1 - LC_prob[jjj, point.est]) * prior)
  }
  PWKL_est
}

# Attribute-wise correct classification rate.
ACCR <- function(alpha_true, alpha_estimated) {
  K <- ncol(alpha_true)
  sapply(1:K, function(k) mean(alpha_true[, k] == alpha_estimated[, k]))
}

# Likelihood-ratio test benchmark (H0: no drift), df = 2 (s and g).
LRT <- function(response, examinees, params_old, params_new) {
  N <- length(response)
  eta00 <- ETA(N, examinees, params_old[, 4:(3 + K), drop = FALSE])
  P_old <- P_DINA(N, params_old[, 2], params_old[, 3], eta00)
  P_new <- P_DINA(N, params_new[1],  params_new[2],  eta00)
  epsilon <- 1e-10
  P_old <- pmin(pmax(P_old, epsilon), 1 - epsilon)
  P_new <- pmin(pmax(P_new, epsilon), 1 - epsilon)
  loglik_old <- sum(dbinom(response, size = 1, prob = P_old, log = TRUE))
  loglik_new <- sum(dbinom(response, size = 1, prob = P_new, log = TRUE))
  LRT_stat <- 2 * (loglik_new - loglik_old)
  list(LRT = LRT_stat, p = pchisq(LRT_stat, df = 2, lower.tail = FALSE))
}

# =============================================================================
# IN-MEMORY DATA GENERATION
# =============================================================================

# --- Examinee attribute profiles --------------------------------------------
# Mastery LEVEL (number of mastered attributes) ~ Binomial(K, 0.5); within a
# level, all profiles with that many mastered attributes are equally likely.
KS_0 <- matrix(NA, nrow = N, ncol = K * sim_number)
set.seed(seed_examinee)
for (s in 1:sim_number) {
  for (j in 1:N) {
    n_mastered <- rbinom(1, K, 0.5)
    profile <- integer(K)
    if (n_mastered > 0) profile[sample(K, n_mastered)] <- 1L
    KS_0[j, ((K * s) - (K - 1)):(K * s)] <- profile
  }
}

# --- Q-matrix ---------------------------------------------------------------
# Items measure between 1 and (K-1) attributes. Enumerate every such q-vector,
# replicate to fill M items, then shuffle item order. The full set of
# single-attribute items is always included, so the attribute-targeted
# first-item stage can always find an item for every attribute.
all_q <- do.call(rbind, lapply(1:(K - 1), function(cc) {
  combs <- utils::combn(K, cc)
  t(apply(combs, 2, function(idx) { v <- integer(K); v[idx] <- 1L; v }))
}))
set.seed(seed_itembank)
reps    <- ceiling(M / nrow(all_q))
Q_pool  <- do.call(rbind, replicate(reps, all_q, simplify = FALSE))[1:M, , drop = FALSE]
Q_matrix <- Q_pool[sample(nrow(Q_pool)), , drop = FALSE]  # shuffle item order

# --- Pre-calibrated item bank -----------------------------------------------
# Each replication has its own (s, g); slip and guess ~ Uniform(.05, .25).
# Layout per replication: (K+3) columns = [item_id, slip, guess, q_1..q_K].
id_width <- max(3, nchar(M))
pre_itembank <- matrix(NA, nrow = M, ncol = (K + 3) * sim_number)
for (s in 1:sim_number) {
  items <- cbind(
    item_id  = as.numeric(paste0(s, sprintf(paste0("%0", id_width, "d"), 1:M))),
    slipping = round(runif(M, .05, .25), 3),
    guessing = round(runif(M, .05, .25), 3),
    Q_matrix
  )
  pre_itembank[, ((s * (K + 3)) - (K + 2)):(s * (K + 3))] <- items
}

# --- Drift injection --------------------------------------------------------
# D drifted items per replication: D/3 with s-drift (slip - delta), D/3 with
# g-drift (guess + delta), D/3 with sg-drift (both). Only items whose slip
# exceeds delta are eligible for a slip decrease.
itembank_drifted <- pre_itembank
position_record  <- matrix(NA, nrow = 3 * sim_number, ncol = D / 3)
set.seed(seed_drift)
for (s in 1:sim_number) {
  col_s <- (s * (K + 3)) - (K + 1)   # slipping column of this replication block
  col_g <- (s * (K + 3)) - K         # guessing column of this replication block

  eligible_s <- which(itembank_drifted[, col_s] > delta)
  n_rows_s   <- sample(eligible_s, D / 3)              # s-drift items
  position_record[(s * 3) - 2, ] <- n_rows_s

  remaining  <- setdiff(eligible_s, n_rows_s)
  n_rows_sg  <- sample(remaining, D / 3)               # sg-drift items
  position_record[s * 3, ]       <- n_rows_sg

  remaining2 <- setdiff(1:M, c(n_rows_s, n_rows_sg))
  n_rows_g   <- sample(remaining2, D / 3)              # g-drift items
  position_record[(s * 3) - 1, ] <- n_rows_g

  itembank_drifted[n_rows_s,  col_s] <- itembank_drifted[n_rows_s,  col_s] - delta
  itembank_drifted[n_rows_g,  col_g] <- itembank_drifted[n_rows_g,  col_g] + delta
  itembank_drifted[n_rows_sg, col_s] <- itembank_drifted[n_rows_sg, col_s] - delta
  itembank_drifted[n_rows_sg, col_g] <- itembank_drifted[n_rows_sg, col_g] + delta
}
IPD      <- itembank_drifted   # fully-drifted item bank
position  <- position_record   # rows: 1 = s-only, 2 = g-only, 3 = sg (double)

# =============================================================================
# RESULT CONTAINERS
# =============================================================================
item_usage <- matrix(0, nrow = M, ncol = 2 * sim_number)  # id + exposure count
n_points   <- matrix(0, nrow = M, ncol = 2 * sim_number)  # length of each series

# Detection time recorders (0 = never alarmed). Odd cols = item id, even = time.
mk <- function() matrix(0, nrow = M, ncol = 2 * sim_number)
s_ewls <- mk(); g_ewls <- mk(); m_ewls <- mk()
s_ewma <- mk(); g_ewma <- mk(); m_ewma <- mk()
s_f1   <- mk(); g_f1   <- mk(); m_f1   <- mk()
s_f25  <- mk(); g_f25  <- mk(); m_f25  <- mk()
LRT_d  <- matrix(0, nrow = M, ncol = 3 * sim_number)      # id, p-value, time

# Per-replication summaries
alpha_ewls <- matrix(0, nrow = sim_number, ncol = 3)      # FWER: s, g, multi
alpha_ewma <- matrix(0, nrow = sim_number, ncol = 3)
alpha_f1   <- matrix(0, nrow = sim_number, ncol = 3)
alpha_f25  <- matrix(0, nrow = sim_number, ncol = 3)

power_colnames <- c("S_on_Sonly", "S_on_Double", "G_on_Gonly", "G_on_Double",
                    "M_on_Sonly", "M_on_Gonly", "M_on_Double")
power_ewls <- matrix(0, sim_number, 7, dimnames = list(NULL, power_colnames))
power_ewma <- matrix(0, sim_number, 7, dimnames = list(NULL, power_colnames))
power_f1   <- matrix(0, sim_number, 7, dimnames = list(NULL, power_colnames))
power_f25  <- matrix(0, sim_number, 7, dimnames = list(NULL, power_colnames))

add_colnames <- paste0("ADD_", power_colnames)
add_ewls <- matrix(NA, sim_number, 7, dimnames = list(NULL, add_colnames))
add_ewma <- matrix(NA, sim_number, 7, dimnames = list(NULL, add_colnames))
add_f1   <- matrix(NA, sim_number, 7, dimnames = list(NULL, add_colnames))
add_f25  <- matrix(NA, sim_number, 7, dimnames = list(NULL, add_colnames))

LRT_result   <- matrix(0, nrow = sim_number, ncol = 2)   # Type I error, power
KS_estimation <- matrix(NA, nrow = N, ncol = K * sim_number)
ACCR_KS       <- matrix(NA, nrow = sim_number, ncol = K)

# =============================================================================
# SIMULATION
# =============================================================================
for (nn in 1:sim_number) {

  # Item-bank slices for this replication
  blk <- ((nn * (K + 3)) - (K + 2)):(nn * (K + 3))
  pre_items <- pre_itembank[, blk]
  IPD_items <- IPD[, blk]
  pos       <- position[((nn * 3) - 2):(nn * 3), ]

  n_po <- n_points[, ((nn * 2) - 1):(nn * 2)]
  n_po[, 1] <- pre_items[, 1]

  for (mat in c("s_ewls","g_ewls","m_ewls","s_ewma","g_ewma","m_ewma",
                "s_f1","g_f1","m_f1","s_f25","g_f25","m_f25")) {
    tmp <- get(mat); tmp[, (nn * 2) - 1] <- pre_items[, 1]; assign(mat, tmp)
  }
  LRT_d[, (nn * 3) - 2] <- pre_items[, 1]

  # Monitoring time-series arrays (item x time x [s,g] x replication)
  est_paras <- array(NA, dim = c(M, max_steps, 2, sim_number))
  est_paras[, 1, 1, nn] <- pre_items[, 2]   # baseline slip at t0
  est_paras[, 1, 2, nn] <- pre_items[, 3]   # baseline guess at t0
  n_po[, 2] <- 1

  SE_paras   <- array(NA, dim = c(M, max_steps, 2, sim_number))  # std. residuals
  CUSUM_ewls <- array(NA, dim = c(M, max_steps, 2, sim_number))
  CUSUM_ewma <- array(NA, dim = c(M, max_steps, 2, sim_number))
  CUSUM_f1   <- array(NA, dim = c(M, max_steps, 2, sim_number))
  CUSUM_f25  <- array(NA, dim = c(M, max_steps, 2, sim_number))
  MCUSUM_ewls <- array(NA, dim = c(M, max_steps, sim_number))
  MCUSUM_ewma <- array(NA, dim = c(M, max_steps, sim_number))
  MCUSUM_f1   <- array(NA, dim = c(M, max_steps, sim_number))
  MCUSUM_f25  <- array(NA, dim = c(M, max_steps, sim_number))
  LRT_ts      <- array(NA, dim = c(M, max_steps, 2, sim_number)) # [stat, p]

  item_usage[, (2 * nn) - 1] <- pre_items[, 1]

  # Sufficient statistics for CMLE re-calibration (per item):
  # n1: eta=0 & wrong; n2: eta=0 & right; n3: eta=1 & wrong; n4: eta=1 & right
  para_est_n <- cbind(item_ID = pre_items[, 1],
                      n1 = 0, n2 = 0, n3 = 0, n4 = 0)

  resp_list <- matrix(NA, nrow = N, ncol = M)   # responses for the LRT
  colnames(resp_list) <- pre_items[, 1]

  # ------------------------------------------------------------------
  # CD-CAT administration, examinee by examinee
  # ------------------------------------------------------------------
  for (j in 1:N) {
    set.seed(321 + nn + j)

    # Present drift after `drift_start` examinees, following the chosen pattern.
    if (j <= drift_start) {
      item_pool <- pre_items
    } else if (drift_pattern == "abrupt") {          # step change
      item_pool <- IPD_items
    } else if (drift_pattern == "gradual") {         # linear ramp to full drift
      progress <- min(1.0, (j - drift_start) / (N - drift_start))
      item_pool <- pre_items
      item_pool[, 2] <- pre_items[, 2] + progress * (IPD_items[, 2] - pre_items[, 2])
      item_pool[, 3] <- pre_items[, 3] + progress * (IPD_items[, 3] - pre_items[, 3])
    } else if (drift_pattern == "decelerating") {    # fast onset then saturation
      progress <- min(1.0, 1 - (1 - (j - drift_start) / (N - drift_start))^2)
      item_pool <- pre_items
      item_pool[, 2] <- pre_items[, 2] + progress * (IPD_items[, 2] - pre_items[, 2])
      item_pool[, 3] <- pre_items[, 3] + progress * (IPD_items[, 3] - pre_items[, 3])
    } else {
      stop("drift_pattern must be 'abrupt', 'gradual', or 'decelerating'")
    }

    KS_0j <- KS_0[j, ((K * nn) - (K - 1)):(K * nn), drop = FALSE]

    # 1. Attribute-targeted first items: one item per attribute, no repeats.
    first_items    <- matrix(NA, nrow = K, ncol = ncol(item_pool))
    first_items_id <- c()
    for (ii in 1:K) {
      elig <- which(item_pool[, ii + 3] == 1 & !(item_pool[, 1] %in% first_items_id))
      sub  <- item_pool[elig, , drop = FALSE]
      first_items[ii, ] <- sub[sample(1:nrow(sub), 1), , drop = FALSE]
      first_items_id <- c(first_items_id, first_items[ii, 1])
    }

    used_items <- item_pool[which(item_pool[, 1] %in% first_items_id), ]
    matched <- item_usage[, (2 * nn) - 1] %in% used_items[, 1]
    item_usage[matched, 2 * nn] <- item_usage[matched, 2 * nn] + 1

    eta      <- ETA(1, KS_0j, used_items[, 4:(3 + K), drop = FALSE])
    response <- response_gen(1, used_items[, 2], used_items[, 3], eta)

    # 2. Adaptive selection until the test length L is reached.
    while (length(used_items[, 1]) < L) {
      KS_estimation[j, ((K * nn) - (K - 1)):(K * nn)] <-
        EAP_estimation(used_items[, 1:(3 + K), drop = FALSE], response, K)

      unused_items <- item_pool[!item_pool[, 1] %in% used_items[, 1], ]

      # MPI exposure control: down-weight over-exposed items.
      n_j   <- item_usage[, 2 * nn]
      f_exp <- pmax(0.00001, (target_r - (n_j / N)) / target_r)
      f_exp_unused <- f_exp[which(!(item_pool[, 1] %in% used_items[, 1]))]

      PWKL <- PWKLest(K, unused_items[, 1:(3 + K), drop = FALSE],
                      KS_estimation[j, ((K * nn) - (K - 1)):(K * nn)])
      MPI  <- f_exp_unused * PWKL

      sel_id   <- unused_items[which.max(MPI), 1]
      sel_item <- unused_items[which(unused_items[, 1] %in% sel_id), , drop = FALSE]

      used_items <- rbind(used_items, sel_item)
      matched_new <- item_usage[, (2 * nn) - 1] %in% sel_id
      item_usage[matched_new, 2 * nn] <- item_usage[matched_new, 2 * nn] + 1

      eta_next  <- ETA(1, KS_0j, sel_item[, 4:(3 + K), drop = FALSE])
      resp_next <- response_gen(1, sel_item[, 2], sel_item[, 3], eta_next)
      response  <- c(response, resp_next)
    }

    KS_estimation[j, ((K * nn) - (K - 1)):(K * nn)] <-
      EAP_estimation(used_items[, 1:(3 + K), drop = FALSE], response, K)

    # 3. Accumulate sufficient statistics and store responses for the LRT.
    eta_n <- ETA(1, KS_0j, used_items[, 4:(3 + K), drop = FALSE])
    item_resp_eta <- cbind(id = used_items[, 1], response, eta_n)
    for (vv in 1:nrow(used_items)) {
      col_index <- 2 + item_resp_eta[vv, 2] + 2 * item_resp_eta[vv, 3]
      hit <- para_est_n[, 1] %in% item_resp_eta[vv, 1]
      para_est_n[hit, col_index] <- para_est_n[hit, col_index] + 1
    }
    resp_list[j, match(used_items[, 1], colnames(resp_list))] <- response

    # ------------------------------------------------------------------
    # 4. Batch re-calibration and drift monitoring
    # ------------------------------------------------------------------
    for (id in unique(used_items[, 1])) {
      e <- which(item_pool[, 1] == id)
      current_count <- item_usage[e, 2 * nn]
      if (current_count >= n_re && (current_count - n_re) %% n_batches == 0) {

        # CMLE with Laplace (x+1)/(n+2) correction
        n_j1 <- para_est_n[e, 4] + para_est_n[e, 5]   # # mastered
        n_j0 <- para_est_n[e, 2] + para_est_n[e, 3]   # # non-mastered
        slip_mle_t  <- round((para_est_n[e, 4] + 1) / (n_j1 + 2), 3)
        guess_mle_t <- round((para_est_n[e, 3] + 1) / (n_j0 + 2), 3)

        n_po[e, 2] <- n_po[e, 2] + 1
        curr_idx <- n_po[e, 2]; tt <- curr_idx - 1

        est_paras[e, curr_idx, 1, nn] <- slip_mle_t
        est_paras[e, curr_idx, 2, nn] <- guess_mle_t

        # Standardized residuals vs. the in-control baseline (t0).
        var_s <- (est_paras[e, 1, 1, nn] * (1 - est_paras[e, 1, 1, nn])) / n_j1
        var_g <- (est_paras[e, 1, 2, nn] * (1 - est_paras[e, 1, 2, nn])) / n_j0
        et_s <- (slip_mle_t  - est_paras[e, 1, 1, nn]) / sqrt(var_s)
        et_g <- (guess_mle_t - est_paras[e, 1, 2, nn]) / sqrt(var_g)
        gamma_t <- c(et_s, et_g)
        SE_paras[e, tt, 1, nn] <- et_s
        SE_paras[e, tt, 2, nn] <- et_g

        # -- LRT benchmark ------------------------------------------------
        resp     <- resp_list[1:j, match(id, colnames(resp_list))]
        row_exam <- which(!is.na(resp))
        resp_0   <- resp[row_exam]
        examinees_KS <- KS_0[row_exam, ((K * nn) - (K - 1)):(K * nn), drop = FALSE]
        params_new <- cbind(slip_mle_t, guess_mle_t)
        params_old <- item_pool[which(item_pool[, 1] %in% id), , drop = FALSE]
        lrt0 <- LRT(resp_0, examinees_KS, params_old, params_new)
        LRT_ts[e, tt, 1, nn] <- lrt0$LRT
        LRT_ts[e, tt, 2, nn] <- lrt0$p

        # -- EWLS drift estimate (ridge-regularized) + CUSUM -------------
        weights <- (1 - lambda)^((tt - 1):0)
        X <- cbind(1, 1:tt); W <- diag(weights); ridge <- 1e-4
        inv_part <- solve(t(X) %*% W %*% X + ridge * diag(ncol(X)))
        beta_s <- inv_part %*% t(X) %*% W %*% SE_paras[e, 1:tt, 1, nn]
        beta_g <- inv_part %*% t(X) %*% W %*% SE_paras[e, 1:tt, 2, nn]
        delta_s_ewls <- beta_s[1] + beta_s[2] * tt
        delta_g_ewls <- beta_g[1] + beta_g[2] * tt

        prev_s <- if (tt == 1) 0 else CUSUM_ewls[e, tt - 1, 1, nn]
        prev_g <- if (tt == 1) 0 else CUSUM_ewls[e, tt - 1, 2, nn]
        CUSUM_ewls[e, tt, 1, nn] <- max(0, prev_s + delta_s_ewls * (et_s - delta_s_ewls / 2))
        CUSUM_ewls[e, tt, 2, nn] <- max(0, prev_g + delta_g_ewls * (et_g - delta_g_ewls / 2))

        delta_vec  <- c(delta_s_ewls, delta_g_ewls)
        prev_mc    <- if (tt == 1) 0 else MCUSUM_ewls[e, tt - 1, nn]
        MCUSUM_ewls[e, tt, nn] <- max(0, prev_mc + sum(delta_vec * gamma_t) - 0.5 * sum(delta_vec^2))

        # -- EWMA drift estimate + CUSUM ---------------------------------
        w_norm <- weights / sum(weights)
        if (tt == 1) {
          delta_s_ewma <- et_s; delta_g_ewma <- et_g
        } else {
          delta_s_ewma <- sum(SE_paras[e, 1:tt, 1, nn] * w_norm)
          delta_g_ewma <- sum(SE_paras[e, 1:tt, 2, nn] * w_norm)
        }
        prev_s0 <- if (tt == 1) 0 else CUSUM_ewma[e, tt - 1, 1, nn]
        prev_g0 <- if (tt == 1) 0 else CUSUM_ewma[e, tt - 1, 2, nn]
        CUSUM_ewma[e, tt, 1, nn] <- max(0, prev_s0 + delta_s_ewma * (et_s - delta_s_ewma / 2))
        CUSUM_ewma[e, tt, 2, nn] <- max(0, prev_g0 + delta_g_ewma * (et_g - delta_g_ewma / 2))

        delta_vec_e <- c(delta_s_ewma, delta_g_ewma)
        prev_mc_e   <- if (tt == 1) 0 else MCUSUM_ewma[e, tt - 1, nn]
        MCUSUM_ewma[e, tt, nn] <- max(0, prev_mc_e + sum(delta_vec_e * gamma_t) - 0.5 * sum(delta_vec_e^2))

        # -- Fixed-k CUSUM (k = 1, delta = 2; k = 2.5, delta = 5) --------
        prev_f1_s <- if (tt == 1) 0 else CUSUM_f1[e, tt - 1, 1, nn]
        prev_f1_g <- if (tt == 1) 0 else CUSUM_f1[e, tt - 1, 2, nn]
        CUSUM_f1[e, tt, 1, nn] <- max(0, prev_f1_s + (-et_s - 2 / 2))  # slip decreases
        CUSUM_f1[e, tt, 2, nn] <- max(0, prev_f1_g + ( et_g - 2 / 2))  # guess increases

        prev_f25_s <- if (tt == 1) 0 else CUSUM_f25[e, tt - 1, 1, nn]
        prev_f25_g <- if (tt == 1) 0 else CUSUM_f25[e, tt - 1, 2, nn]
        CUSUM_f25[e, tt, 1, nn] <- max(0, prev_f25_s + (-et_s - 5 / 2))
        CUSUM_f25[e, tt, 2, nn] <- max(0, prev_f25_g + ( et_g - 5 / 2))

        eta_t <- sqrt(et_s^2 + et_g^2)     # overall deviation magnitude
        prev_mcf1  <- if (tt == 1) 0 else MCUSUM_f1[e, tt - 1, nn]
        prev_mcf25 <- if (tt == 1) 0 else MCUSUM_f25[e, tt - 1, nn]
        MCUSUM_f1[e, tt, nn]  <- max(0, prev_mcf1  + eta_t - 1.0)
        MCUSUM_f25[e, tt, nn] <- max(0, prev_mcf25 + eta_t - 2.5)

        # -- Record first alarm time for each chart ----------------------
        current_p <- LRT_ts[e, tt, 2, nn]
        if (current_p < 0.05 && LRT_d[e, (nn * 3) - 1] == 0) {
          LRT_d[e, (nn * 3) - 1] <- current_p
          LRT_d[e, nn * 3]       <- tt
        }

        if (tt >= n_ts && tt %% n_ts == 0) {
          flag <- function(cusum, h) cusum > h
          if (flag(CUSUM_ewls[e, tt, 1, nn], h_s_ewls) && s_ewls[e, nn * 2] == 0) s_ewls[e, nn * 2] <- tt / n_ts
          if (flag(CUSUM_ewls[e, tt, 2, nn], h_g_ewls) && g_ewls[e, nn * 2] == 0) g_ewls[e, nn * 2] <- tt / n_ts
          if (flag(MCUSUM_ewls[e, tt, nn],   h_m_ewls) && m_ewls[e, nn * 2] == 0) m_ewls[e, nn * 2] <- tt / n_ts

          if (flag(CUSUM_ewma[e, tt, 1, nn], h_s_ewma) && s_ewma[e, nn * 2] == 0) s_ewma[e, nn * 2] <- tt / n_ts
          if (flag(CUSUM_ewma[e, tt, 2, nn], h_g_ewma) && g_ewma[e, nn * 2] == 0) g_ewma[e, nn * 2] <- tt / n_ts
          if (flag(MCUSUM_ewma[e, tt, nn],   h_m_ewma) && m_ewma[e, nn * 2] == 0) m_ewma[e, nn * 2] <- tt / n_ts

          if (flag(CUSUM_f1[e, tt, 1, nn], h_s_f1) && s_f1[e, nn * 2] == 0) s_f1[e, nn * 2] <- tt / n_ts
          if (flag(CUSUM_f1[e, tt, 2, nn], h_g_f1) && g_f1[e, nn * 2] == 0) g_f1[e, nn * 2] <- tt / n_ts
          if (flag(MCUSUM_f1[e, tt, nn],   h_m_f1) && m_f1[e, nn * 2] == 0) m_f1[e, nn * 2] <- tt / n_ts

          if (flag(CUSUM_f25[e, tt, 1, nn], h_s_f25) && s_f25[e, nn * 2] == 0) s_f25[e, nn * 2] <- tt / n_ts
          if (flag(CUSUM_f25[e, tt, 2, nn], h_g_f25) && g_f25[e, nn * 2] == 0) g_f25[e, nn * 2] <- tt / n_ts
          if (flag(MCUSUM_f25[e, tt, nn],   h_m_f25) && m_f25[e, nn * 2] == 0) m_f25[e, nn * 2] <- tt / n_ts
        }
      }
    }
    if (j %% 500 == 0) cat(sprintf("replication %d / %d, examinee %d / %d\n", nn, sim_number, j, N))
  }

  # ------------------------------------------------------------------
  # Per-replication evaluation
  # ------------------------------------------------------------------
  ACCR_KS[nn, ] <- round(ACCR(KS_0[, ((K * nn) - (K - 1)):(K * nn)],
                              KS_estimation[, ((K * nn) - (K - 1)):(K * nn)]), 3)
  n_points[, ((nn * 2) - 1):(nn * 2)] <- n_po

  M_null        <- M - D
  pos_all_drift <- c(pos[1:3, ])
  pos_s_only    <- c(pos[1, ])
  pos_g_only    <- c(pos[2, ])
  pos_double    <- c(pos[3, ])
  time_col      <- nn * 2

  # LRT Type I error and power
  LRT_result[nn, 1] <- round(length(which(LRT_d[-pos_all_drift, nn * 3] != 0)) / M_null, 3)
  LRT_result[nn, 2] <- round(length(which(LRT_d[ pos_all_drift, nn * 3] != 0)) / D,      3)

  # FWER: did ANY non-drifted item raise a false alarm in this replication?
  fw <- function(mat) as.numeric(any(mat[-pos_all_drift, time_col] > 0))
  alpha_ewls[nn, ] <- c(fw(s_ewls), fw(g_ewls), fw(m_ewls))
  alpha_ewma[nn, ] <- c(fw(s_ewma), fw(g_ewma), fw(m_ewma))
  alpha_f1[nn, ]   <- c(fw(s_f1),   fw(g_f1),   fw(m_f1))
  alpha_f25[nn, ]  <- c(fw(s_f25),  fw(g_f25),  fw(m_f25))

  # Detection power on each drift subtype
  pw <- function(sm, gm, mm) round(c(
    mean(sm[pos_s_only, time_col] > 0), mean(sm[pos_double, time_col] > 0),
    mean(gm[pos_g_only, time_col] > 0), mean(gm[pos_double, time_col] > 0),
    mean(mm[pos_s_only, time_col] > 0), mean(mm[pos_g_only, time_col] > 0),
    mean(mm[pos_double, time_col] > 0)), 3)
  power_ewls[nn, ] <- pw(s_ewls, g_ewls, m_ewls)
  power_ewma[nn, ] <- pw(s_ewma, g_ewma, m_ewma)
  power_f1[nn, ]   <- pw(s_f1,   g_f1,   m_f1)
  power_f25[nn, ]  <- pw(s_f25,  g_f25,  m_f25)

  # Average detection delay (mean alarm time among detected drifted items)
  mean_pos <- function(x) { v <- x[x > 0]; if (length(v) == 0) NA else round(mean(v), 3) }
  ad <- function(sm, gm, mm) c(
    mean_pos(sm[pos_s_only, time_col]), mean_pos(sm[pos_double, time_col]),
    mean_pos(gm[pos_g_only, time_col]), mean_pos(gm[pos_double, time_col]),
    mean_pos(mm[pos_s_only, time_col]), mean_pos(mm[pos_g_only, time_col]),
    mean_pos(mm[pos_double, time_col]))
  add_ewls[nn, ] <- ad(s_ewls, g_ewls, m_ewls)
  add_ewma[nn, ] <- ad(s_ewma, g_ewma, m_ewma)
  add_f1[nn, ]   <- ad(s_f1,   g_f1,   m_f1)
  add_f25[nn, ]  <- ad(s_f25,  g_f25,  m_f25)
}

# =============================================================================
# OVERALL SUMMARY
# =============================================================================
fwer_summary <- data.frame(
  method = c("EWLS", "EWMA", "Fixed_k1", "Fixed_k25"),
  FWER_s = c(mean(alpha_ewls[,1]), mean(alpha_ewma[,1]), mean(alpha_f1[,1]), mean(alpha_f25[,1])),
  FWER_g = c(mean(alpha_ewls[,2]), mean(alpha_ewma[,2]), mean(alpha_f1[,2]), mean(alpha_f25[,2])),
  FWER_m = c(mean(alpha_ewls[,3]), mean(alpha_ewma[,3]), mean(alpha_f1[,3]), mean(alpha_f25[,3]))
)

power_summary <- data.frame(
  method = c("EWLS", "EWMA", "Fixed_k1", "Fixed_k25"),
  rbind(colMeans(power_ewls), colMeans(power_ewma),
        colMeans(power_f1),   colMeans(power_f25))
)
colnames(power_summary) <- c("method", power_colnames)

add_summary <- data.frame(
  method = c("EWLS", "EWMA", "Fixed_k1", "Fixed_k25"),
  rbind(colMeans(add_ewls, na.rm = TRUE), colMeans(add_ewma, na.rm = TRUE),
        colMeans(add_f1,   na.rm = TRUE), colMeans(add_f25,  na.rm = TRUE))
)
colnames(add_summary) <- c("method", add_colnames)

lrt_summary <- data.frame(
  method       = "LRT (df=2)",
  Type_I_error = round(mean(LRT_result[, 1]), 3),
  Power        = round(mean(LRT_result[, 2]), 3)
)

cat("\n=========================================================\n")
cat(sprintf("K = %d | N = %d | M = %d | D = %d | L = %d\n", K, N, M, D, L))
cat(sprintf("IPD_size = %s (delta = %.2f) | drift_pattern = %s | reps = %d\n",
            IPD_size, delta, drift_pattern, sim_number))
cat("=========================================================\n\n")
cat("=== FWER (Type I error rate) ===\n");                    print(fwer_summary,  row.names = FALSE)
cat("\n=== Detection power (averaged across replications) ===\n"); print(power_summary, row.names = FALSE)
cat("\n=== Average detection delay (ADD) ===\n");             print(add_summary,   row.names = FALSE)
cat("\n=== LRT benchmark ===\n");                             print(lrt_summary,   row.names = FALSE)

# Write essential summaries only (not the large per-step recordings).
out_dir <- file.path(".", "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(fwer_summary,  file.path(out_dir, "FWER_summary.csv"),  row.names = FALSE)
write.csv(power_summary, file.path(out_dir, "Power_summary.csv"), row.names = FALSE)
write.csv(add_summary,   file.path(out_dir, "ADD_summary.csv"),   row.names = FALSE)
write.csv(lrt_summary,   file.path(out_dir, "LRT_summary.csv"),   row.names = FALSE)
cat(sprintf("\nSummaries written to %s\n", normalizePath(out_dir)))

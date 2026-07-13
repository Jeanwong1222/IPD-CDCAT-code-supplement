# =============================================================================
# Real-time Item Parameter Drift (IPD) monitoring in CD-CAT
# control_limits.R -- Monte Carlo calibration of the 12 control limits (h)
# -----------------------------------------------------------------------------
# This script runs the SAME CD-CAT + batch re-calibration + charting pipeline
# as simulation.R, but entirely IN-CONTROL: no drift is ever injected. For each
# replication it records the maximum value attained by each of the 12 monitoring
# statistics, then sets each control limit h to the 95th percentile of those
# per-replication maxima (family-wise error rate alpha_FWER = .05).
#
# The 12 statistics are:
#   univariate   EWLS s, EWLS g, EWMA s, EWMA g,
#                fixed-k(k=1) s, fixed-k(k=1) g, fixed-k(k=2.5) s, fixed-k(k=2.5) g
#   multivariate EWLS, EWMA, fixed-k(k=1), fixed-k(k=2.5)
#
# Run this FIRST, then paste the printed h values into simulation.R.
# Everything is generated in memory -- no external data files are read.
# =============================================================================

rm(list = ls())

# -- CRAN packages only ------------------------------------------------------
library(MASS)
library(gtools)
library(Hotelling)
library(tidyr)
library(dplyr)
library(reshape2)

# =============================================================================
# PARAMETERS  (must match the configuration you will use in simulation.R)
# =============================================================================
K          <- 4          # number of attributes
N          <- 8000       # number of examinees per replication
M          <- 120        # number of items in the bank
L          <- 30         # test length
lambda     <- 0.5        # decay parameter for EWLS / EWMA weights
sim_number <- 100        # number of in-control replications

n_re       <- 500        # min. exposures before first re-calibration
n_batches  <- 150        # re-calibrate every n_batches exposures thereafter
n_ts       <- 1          # evaluate the charts every n_ts points in the series
max_steps  <- 50         # max monitoring time points stored per item

alpha_fwer <- 0.05       # family-wise error rate -> h = (1 - alpha_fwer) quantile

# Reproducibility
set.seed(20250101)
seed_examinee <- 202512
seed_itembank <- 20250805

# -----------------------------------------------------------------------------
# SMOKE-TEST preset -- uncomment to verify the script runs quickly (minutes).
# -----------------------------------------------------------------------------
# K <- 4; N <- 1200; M <- 24; L <- 12; sim_number <- 2
# n_re <- 100; n_batches <- 80

target_r <- L / M

# =============================================================================
# LOCAL FUNCTION DEFINITIONS (copied from the source scripts; CRAN-only)
# =============================================================================
ETA <- function(N, alpha, Q) {
  J <- nrow(Q)
  if (N == 1) {
    eta <- numeric(J)
    for (j in 1:J) { e <- 1; K <- ncol(Q); for (k in 1:K) e <- e * (alpha[k]^Q[j, k]); eta[j] <- e }
  } else {
    eta <- matrix(NA, N, J)
    for (i in 1:N) for (j in 1:J) { e <- 1; K <- ncol(Q); for (k in 1:K) e <- e * (alpha[i, k]^Q[j, k]); eta[i, j] <- e }
  }
  eta
}

P_DINA <- function(N, slip, guess, eta) {
  J <- length(slip)
  if (N == 1) {
    p <- numeric(J); for (j in 1:J) p[j] <- ((1 - slip[j])^eta[j]) * (guess[j]^(1 - eta[j]))
  } else {
    p <- matrix(NA, N, J); for (i in 1:N) for (j in 1:J) p[i, j] <- ((1 - slip[j])^eta[i, j]) * (guess[j]^(1 - eta[i, j]))
  }
  p
}

Xi_likelihood <- function(N, J, p, X) {
  if (N == 1) {
    l <- numeric(J); for (j in 1:J) l[j] <- (p[j]^X[j]) * ((1 - p[j])^(1 - X[j])); like <- prod(l)
  } else {
    like <- numeric(N); l <- matrix(NA, N, J)
    for (i in 1:N) { for (j in 1:J) l[i, j] <- (p[i, j]^X[i, j]) * ((1 - p[i, j])^(1 - X[i, j])); like[i] <- prod(l[i, ]) }
  }
  like
}

response_gen <- function(N, slip, guess, eta) {
  n.items <- length(slip); n.subjects <- N; p <- P_DINA(N, slip, guess, eta)
  if (n.subjects == 1) {
    resp <- numeric(n.items); for (j in 1:n.items) resp[j] <- as.numeric(p[j] > runif(1))
  } else {
    resp <- matrix(NA, n.subjects, n.items)
    for (i in 1:n.subjects) for (j in 1:n.items) resp[i, j] <- as.numeric(p[i, j] > runif(1))
  }
  resp
}

EAP_estimation <- function(itembank, response, K) {
  J <- nrow(itembank)
  alpha_all <- gtools::permutations(n = 2, r = K, v = c(0, 1), repeats.allowed = TRUE)
  like <- numeric(nrow(alpha_all))
  for (w in 1:nrow(alpha_all)) {
    eta0 <- ETA(1, alpha_all[w, ], itembank[, 4:(3 + K), drop = FALSE])
    p0 <- numeric(J); for (m in 1:J) p0[m] <- ((1 - itembank[m, 2])^eta0[m]) * (itembank[m, 3]^(1 - eta0[m]))
    like[w] <- Xi_likelihood(1, J, p0, response)
  }
  prior <- rep(1 / nrow(alpha_all), nrow(alpha_all)); post <- (prior * like) / sum(prior * like)
  sapply(1:K, function(kk) as.numeric(sum(alpha_all[, kk] * post) > 0.5))
}

LCprob <- function(K, unused_items) {
  alpha_all <- gtools::permutations(n = 2, r = K, v = c(0, 1), repeats.allowed = TRUE)
  Lclass <- apply(alpha_all, 1, function(x) paste(x, collapse = ""))
  LCprob <- matrix(NA, nrow(unused_items), length(Lclass)); colnames(LCprob) <- Lclass
  for (qq in 1:nrow(unused_items)) for (aa in 1:nrow(alpha_all)) {
    eta_3 <- ETA(1, alpha_all[aa, ], unused_items[qq, 4:(3 + K), drop = FALSE])
    LCprob[qq, aa] <- P_DINA(1, unused_items[qq, 2], unused_items[qq, 3], eta_3)
  }
  LCprob
}

PWKLest <- function(K, unused_items, KS_estimate) {
  LC_prob <- LCprob(K, unused_items)
  alpha_all <- gtools::permutations(n = 2, r = K, v = c(0, 1), repeats.allowed = TRUE)
  point.est <- paste(KS_estimate, collapse = ""); prior <- rep(1 / nrow(alpha_all), nrow(alpha_all))
  PWKL_est <- numeric(nrow(LC_prob))
  for (jjj in 1:nrow(LC_prob)) {
    res <- sum(log(LC_prob[jjj, point.est] / LC_prob[jjj, ]) * LC_prob[jjj, point.est] * prior)
    PWKL_est[jjj] <- res + sum(log((1 - LC_prob[jjj, point.est]) / (1 - LC_prob[jjj, ])) *
                                 (1 - LC_prob[jjj, point.est]) * prior)
  }
  PWKL_est
}

# =============================================================================
# IN-MEMORY DATA GENERATION (in-control -- no drift)
# =============================================================================

# Examinee attribute profiles: mastery level ~ Binomial(K, 0.5); equal
# probability within a level.
KS_0 <- matrix(NA, nrow = N, ncol = K * sim_number)
set.seed(seed_examinee)
for (s in 1:sim_number) for (j in 1:N) {
  n_mastered <- rbinom(1, K, 0.5); profile <- integer(K)
  if (n_mastered > 0) profile[sample(K, n_mastered)] <- 1L
  KS_0[j, ((K * s) - (K - 1)):(K * s)] <- profile
}

# Q-matrix: items measure 1..(K-1) attributes; every single-attribute item is
# present, then replicate/trim to M and shuffle item order.
all_q <- do.call(rbind, lapply(1:(K - 1), function(cc) {
  combs <- utils::combn(K, cc)
  t(apply(combs, 2, function(idx) { v <- integer(K); v[idx] <- 1L; v }))
}))
set.seed(seed_itembank)
reps    <- ceiling(M / nrow(all_q))
Q_pool  <- do.call(rbind, replicate(reps, all_q, simplify = FALSE))[1:M, , drop = FALSE]
Q_matrix <- Q_pool[sample(nrow(Q_pool)), , drop = FALSE]

# Pre-calibrated item bank: (K+3) columns per replication [id, s, g, q_1..q_K].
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

# =============================================================================
# SIMULATION (in-control) -- record per-replication maxima of the 12 statistics
# =============================================================================
# Columns of Max_hs:
#  1 s_ewls  2 g_ewls  3 s_ewma  4 g_ewma  5 s_f1  6 g_f1  7 s_f25  8 g_f25
#  9 m_ewls 10 m_ewma 11 m_f1   12 m_f25
Max_hs <- matrix(0, nrow = sim_number, ncol = 12)

item_usage <- matrix(0, nrow = M, ncol = 2 * sim_number)
n_points   <- matrix(0, nrow = M, ncol = 2 * sim_number)
KS_estimation <- matrix(NA, nrow = N, ncol = K * sim_number)

for (nn in 1:sim_number) {
  blk <- ((nn * (K + 3)) - (K + 2)):(nn * (K + 3))
  pre_items <- pre_itembank[, blk]

  n_po <- n_points[, ((nn * 2) - 1):(nn * 2)]; n_po[, 1] <- pre_items[, 1]

  est_paras <- array(NA, dim = c(M, max_steps, 2, sim_number))
  est_paras[, 1, 1, nn] <- pre_items[, 2]
  est_paras[, 1, 2, nn] <- pre_items[, 3]
  n_po[, 2] <- 1

  SE_paras   <- array(NA, dim = c(M, max_steps, 2, sim_number))
  CUSUM_ewls <- array(0, dim = c(M, max_steps, 2, sim_number))
  CUSUM_ewma <- array(0, dim = c(M, max_steps, 2, sim_number))
  CUSUM_f1   <- array(0, dim = c(M, max_steps, 2, sim_number))
  CUSUM_f25  <- array(0, dim = c(M, max_steps, 2, sim_number))
  MCUSUM_ewls <- array(0, dim = c(M, max_steps, sim_number))
  MCUSUM_ewma <- array(0, dim = c(M, max_steps, sim_number))
  MCUSUM_f1   <- array(0, dim = c(M, max_steps, sim_number))
  MCUSUM_f25  <- array(0, dim = c(M, max_steps, sim_number))

  item_usage[, (2 * nn) - 1] <- pre_items[, 1]
  para_est_n <- cbind(item_ID = pre_items[, 1], n1 = 0, n2 = 0, n3 = 0, n4 = 0)

  for (j in 1:N) {
    set.seed(321 + nn + j)
    item_pool <- pre_items                      # in-control: bank never drifts
    KS_0j <- KS_0[j, ((K * nn) - (K - 1)):(K * nn), drop = FALSE]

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

    while (length(used_items[, 1]) < L) {
      KS_estimation[j, ((K * nn) - (K - 1)):(K * nn)] <-
        EAP_estimation(used_items[, 1:(3 + K), drop = FALSE], response, K)
      unused_items <- item_pool[!item_pool[, 1] %in% used_items[, 1], ]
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

    eta_n <- ETA(1, KS_0j, used_items[, 4:(3 + K), drop = FALSE])
    item_resp_eta <- cbind(id = used_items[, 1], response, eta_n)
    for (vv in 1:nrow(used_items)) {
      col_index <- 2 + item_resp_eta[vv, 2] + 2 * item_resp_eta[vv, 3]
      hit <- para_est_n[, 1] %in% item_resp_eta[vv, 1]
      para_est_n[hit, col_index] <- para_est_n[hit, col_index] + 1
    }

    for (id in unique(used_items[, 1])) {
      e <- which(item_pool[, 1] == id)
      current_count <- item_usage[e, 2 * nn]
      if (current_count >= n_re && (current_count - n_re) %% n_batches == 0) {
        n_j1 <- para_est_n[e, 4] + para_est_n[e, 5]
        n_j0 <- para_est_n[e, 2] + para_est_n[e, 3]
        slip_mle_t  <- round((para_est_n[e, 4] + 1) / (n_j1 + 2), 3)
        guess_mle_t <- round((para_est_n[e, 3] + 1) / (n_j0 + 2), 3)

        n_po[e, 2] <- n_po[e, 2] + 1; curr_idx <- n_po[e, 2]; tt <- curr_idx - 1
        est_paras[e, curr_idx, 1, nn] <- slip_mle_t
        est_paras[e, curr_idx, 2, nn] <- guess_mle_t

        var_s <- (est_paras[e, 1, 1, nn] * (1 - est_paras[e, 1, 1, nn])) / n_j1
        var_g <- (est_paras[e, 1, 2, nn] * (1 - est_paras[e, 1, 2, nn])) / n_j0
        et_s <- (slip_mle_t  - est_paras[e, 1, 1, nn]) / sqrt(var_s)
        et_g <- (guess_mle_t - est_paras[e, 1, 2, nn]) / sqrt(var_g)
        gamma_t <- c(et_s, et_g)
        SE_paras[e, tt, 1, nn] <- et_s; SE_paras[e, tt, 2, nn] <- et_g

        # EWLS drift estimate (ridge) + CUSUM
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
        delta_vec <- c(delta_s_ewls, delta_g_ewls)
        prev_mc   <- if (tt == 1) 0 else MCUSUM_ewls[e, tt - 1, nn]
        MCUSUM_ewls[e, tt, nn] <- max(0, prev_mc + sum(delta_vec * gamma_t) - 0.5 * sum(delta_vec^2))

        # EWMA drift estimate + CUSUM
        w_norm <- weights / sum(weights)
        if (tt == 1) { delta_s_ewma <- et_s; delta_g_ewma <- et_g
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

        # Fixed-k CUSUM (k = 1, delta = 2; k = 2.5, delta = 5)
        prev_f1_s <- if (tt == 1) 0 else CUSUM_f1[e, tt - 1, 1, nn]
        prev_f1_g <- if (tt == 1) 0 else CUSUM_f1[e, tt - 1, 2, nn]
        CUSUM_f1[e, tt, 1, nn] <- max(0, prev_f1_s + (-et_s - 2 / 2))
        CUSUM_f1[e, tt, 2, nn] <- max(0, prev_f1_g + ( et_g - 2 / 2))
        prev_f25_s <- if (tt == 1) 0 else CUSUM_f25[e, tt - 1, 1, nn]
        prev_f25_g <- if (tt == 1) 0 else CUSUM_f25[e, tt - 1, 2, nn]
        CUSUM_f25[e, tt, 1, nn] <- max(0, prev_f25_s + (-et_s - 5 / 2))
        CUSUM_f25[e, tt, 2, nn] <- max(0, prev_f25_g + ( et_g - 5 / 2))
        eta_t <- sqrt(et_s^2 + et_g^2)
        prev_mcf1  <- if (tt == 1) 0 else MCUSUM_f1[e, tt - 1, nn]
        prev_mcf25 <- if (tt == 1) 0 else MCUSUM_f25[e, tt - 1, nn]
        MCUSUM_f1[e, tt, nn]  <- max(0, prev_mcf1  + eta_t - 1.0)
        MCUSUM_f25[e, tt, nn] <- max(0, prev_mcf25 + eta_t - 2.5)
      }
    }
    if (j %% 500 == 0) cat(sprintf("replication %d / %d, examinee %d / %d\n", nn, sim_number, j, N))
  }
  n_points[, ((nn * 2) - 1):(nn * 2)] <- n_po

  # Per-replication maxima of each statistic (in-control)
  Max_hs[nn, 1] <- max(CUSUM_ewls[, , 1, nn], na.rm = TRUE)
  Max_hs[nn, 2] <- max(CUSUM_ewls[, , 2, nn], na.rm = TRUE)
  Max_hs[nn, 3] <- max(CUSUM_ewma[, , 1, nn], na.rm = TRUE)
  Max_hs[nn, 4] <- max(CUSUM_ewma[, , 2, nn], na.rm = TRUE)
  Max_hs[nn, 5] <- max(CUSUM_f1[, , 1, nn],   na.rm = TRUE)
  Max_hs[nn, 6] <- max(CUSUM_f1[, , 2, nn],   na.rm = TRUE)
  Max_hs[nn, 7] <- max(CUSUM_f25[, , 1, nn],  na.rm = TRUE)
  Max_hs[nn, 8] <- max(CUSUM_f25[, , 2, nn],  na.rm = TRUE)
  Max_hs[nn, 9]  <- max(MCUSUM_ewls[, , nn], na.rm = TRUE)
  Max_hs[nn, 10] <- max(MCUSUM_ewma[, , nn], na.rm = TRUE)
  Max_hs[nn, 11] <- max(MCUSUM_f1[, , nn],   na.rm = TRUE)
  Max_hs[nn, 12] <- max(MCUSUM_f25[, , nn],  na.rm = TRUE)
}

# =============================================================================
# CONTROL LIMITS: 95th percentile of the per-replication maxima
# =============================================================================
h <- apply(Max_hs, 2, function(col) as.numeric(quantile(col, 1 - alpha_fwer)))
names(h) <- c("h_s_ewls", "h_g_ewls", "h_s_ewma", "h_g_ewma",
              "h_s_f1",   "h_g_f1",   "h_s_f25",  "h_g_f25",
              "h_m_ewls", "h_m_ewma", "h_m_f1",   "h_m_f25")

cat("\n=========================================================\n")
cat(sprintf("Control limits (alpha_FWER = %.2f), K = %d, lambda = %.2f, n_batches = %d\n",
            alpha_fwer, K, lambda, n_batches))
cat("=========================================================\n")
for (nm in names(h)) cat(sprintf("%-10s = %10.4f\n", nm, h[nm]))
cat("\nPaste these 12 values into the control-limit block of simulation.R.\n")

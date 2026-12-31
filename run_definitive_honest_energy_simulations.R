# ==============================================================================
# Script: run_definitive_honest_energy_simulations.R
# Title : Final Publication Benchmark for Honest Adaptive DISCO
# Outputs:
#   1) definitive_simulation_results_v3.csv  (Full grid: 0.1..2.0, M=20)
#   2) subgrid_sensitivity_results_v3.csv    (Sub-grid: 0.1..0.9, M=9, d=10, n=60)
# ==============================================================================
options(repos = c(CRAN = "https://cloud.r-project.org"))

required_pkgs <- c("dplyr", "tidyr", "readr", "energy", "mvtnorm", "furrr", "future", "parallel")
new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(energy)
  library(mvtnorm)
  library(furrr)
  library(future)
  library(parallel)
})

RNGkind(kind = "L'Ecuyer-CMRG")
set.seed(110)

# ==============================================================================
# 1. CONTROL PANEL
# ==============================================================================
TEST_MODE <- FALSE # برای اجرای نهایی مقاله روی FALSE بگذار

if (TEST_MODE) {
  SIM_REPS     <- 50
  N_PERM       <- 99
  B_SPLITS     <- 15
  SAMPLE_SIZES <- c(30, 60)
  DIM_LIST     <- c(10)
} else {
  SIM_REPS     <- 1000 # برای دقت بالاتر می‌توانی 2000 بگذاری (زمان دو برابر می‌شود)
  N_PERM       <- 499  # R+1 = 500 (دقیق روی آستانه‌های 0.05 و 0.01)
  B_SPLITS     <- 50
  SAMPLE_SIZES <- c(30, 60, 100)
  DIM_LIST     <- c(10, 50)
}

ALPHA_FULL <- seq(0.1, 2.0, by = 0.1) # M = 20
ALPHA_SUB  <- seq(0.1, 0.9, by = 0.1) # M = 9 (شرط گشتاور قضیه 2 برای کوشی برقرار است)

# ==============================================================================
# 2. FAST MATRIX-BASED DISCO ENGINE
# ==============================================================================
disco_stat_from_dist <- function(D_a, group_int, k, total_sum = sum(D_a)) {
  N <- nrow(D_a)
  n_vec <- tabulate(group_int, nbins = k)
  W2 <- 0
  for (j in seq_len(k)) {
    idx <- which(group_int == j)
    W2 <- W2 + sum(D_a[idx, idx]) / n_vec[j]
  }
  if (W2 <= 0) return(0)
  B2 <- total_sum / N - W2
  ((N - k) / (k - 1)) * (B2 / W2)
}

make_perm_indicator <- function(group_int, k, R) {
  N <- length(group_int)
  n_vec <- tabulate(group_int, nbins = k)
  inv_sqrt_n <- 1 / sqrt(n_vec)
  G <- matrix(0, nrow = N, ncol = k * R)
  rows <- seq_len(N)
  for (r in seq_len(R)) {
    g_r <- group_int[sample.int(N)]
    G[cbind(rows, (r - 1L) * k + g_r)] <- inv_sqrt_n[g_r]
  }
  G
}

disco_perm_stats_fast <- function(D_a, G, N, k, R, total_sum = sum(D_a)) {
  W2 <- colSums(matrix(colSums(G * (D_a %*% G)), nrow = k, ncol = R))
  out <- ((N - k) / (k - 1)) * ((total_sum / N - W2) / W2)
  out[W2 <= 0] <- 0
  out
}

perm_pval <- function(f_obs, f_perm) {
  tol <- 1e-12 * max(1, abs(f_obs))
  (1 + sum(f_perm >= f_obs - tol)) / (length(f_perm) + 1)
}

# دقیقاً مطابق فرمول مقاله
cauchy_combine <- function(p_vec, R_perm) {
  p_tilde <- pmin(p_vec, 1 - 1 / (R_perm + 1))
  t_stat  <- mean(tan((0.5 - p_tilde) * pi))
  min(1, max(0, 0.5 - atan(t_stat) / pi))
}

# تجمیع‌کننده کاملاً معتبر در نمونه محدود تحت هر وابستگی
median_combine <- function(p_vec) {
  min(1, 2 * median(p_vec))
}

verify_disco_equivalence <- function() {
  set.seed(1)
  X_chk <- matrix(rnorm(60 * 5), ncol = 5)
  g_chk <- factor(rep(1:3, each = 20))
  D_chk <- as.matrix(dist(X_chk))
  for (a in c(0.2, 0.5, 1.0, 1.7, 2.0)) {
    ref <- energy::disco(X_chk, factors = g_chk, index = a, R = 0)$statistic
    fst <- disco_stat_from_dist(D_chk^a, as.integer(g_chk), k = 3L)
    if (abs(ref - fst) > 1e-10) {
      stop(sprintf("Mismatch at alpha=%.1f: ref=%.12f, fast=%.12f", a, ref, fst))
    }
  }
  cat(">>> Verified: Fast DISCO engine matches energy::disco to < 1e-10.\n")
}

# ==============================================================================
# 3. DATA GENERATOR
# ==============================================================================
generate_multivariate_data <- function(k = 4L, n = 30L, d = 10L, dgm,
                                       delta = 0, scale_mult = 1,
                                       mix_prob = 0.15, jump = 0) {
  n_sig <- if (d == 10L) 2L else 4L
  data_list <- vector("list", k)
  for (j in seq_len(k)) {
    is_alt <- (j > 1L)
    mu_vec <- if (is_alt && delta != 0) rep(delta, d) else rep(0, d)
    sig_sd <- if (is_alt && scale_mult != 1) scale_mult else 1

    X_j <- switch(dgm,
      gaussian_null  = rmvnorm(n, mean = rep(0, d), sigma = diag(d)),
      t3_null        = rmvt(n, sigma = diag(d), df = 3),
      cauchy_null    = rmvt(n, sigma = diag(d), df = 1),
      lognormal_null = exp(rmvnorm(n, mean = rep(0, d), sigma = diag(d))),
      gaussian_shift = rmvnorm(n, mean = mu_vec, sigma = diag(d)),
      t3_shift       = rmvt(n, sigma = diag(d), df = 3) + matrix(mu_vec, n, d, byrow = TRUE),
      cauchy_shift   = rmvt(n, sigma = diag(d), df = 1) + matrix(mu_vec, n, d, byrow = TRUE),
      scale_diff     = rmvnorm(n, mean = rep(0, d), sigma = (sig_sd^2) * diag(d)),
      subpop_shift   = {
        mat <- rmvnorm(n, mean = rep(0, d), sigma = diag(d))
        if (is_alt && jump != 0) {
          idx <- which(rbinom(n, 1, mix_prob) == 1L)
          if (length(idx) > 0L) mat[idx, seq_len(n_sig)] <- mat[idx, seq_len(n_sig)] + jump
        }
        mat
      },
      stop("Unknown DGM: ", dgm)
    )
    data_list[[j]] <- X_j
  }
  list(X = do.call(rbind, data_list), group_int = rep(seq_len(k), each = n))
}

# ==============================================================================
# 4. SINGLE REPLICATE EVALUATION
# ==============================================================================
evaluate_single_replicate <- function(k, n, d, dgm, delta, scale_mult, mix_prob, jump,
                                      alpha_grid, R_perm, B_splits) {
  dat <- generate_multivariate_data(k, n, d, dgm, delta, scale_mult, mix_prob, jump)
  g_int <- dat$group_int
  N <- length(g_int)
  M <- length(alpha_grid)

  D <- as.matrix(dist(dat$X))
  D_list <- lapply(alpha_grid, function(a) D^a)
  total_full <- vapply(D_list, sum, numeric(1))

  get_idx <- function(val) {
    ii <- which(abs(alpha_grid - val) < 1e-8)
    if (length(ii) == 1L) ii else NA_integer_
  }
  idx_a02 <- get_idx(0.2)
  idx_a05 <- get_idx(0.5)
  idx_a10 <- get_idx(1.0)
  idx_a20 <- get_idx(2.0)

  # --- Full-sample strategies ---
  t0_full <- proc.time()[["elapsed"]]
  G_full <- make_perm_indicator(g_int, k, R_perm)
  F_obs_full <- numeric(M)
  F_perm_full <- matrix(0, nrow = R_perm, ncol = M)

  for (m in seq_len(M)) {
    D_a <- D_list[[m]]
    F_obs_full[m] <- disco_stat_from_dist(D_a, g_int, k, total_full[m])
    F_perm_full[, m] <- disco_perm_stats_fast(D_a, G_full, N, k, R_perm, total_full[m])
  }
  best_full <- which.max(F_obs_full)
  p_fixed <- function(ii) if (is.na(ii)) NA_real_ else perm_pval(F_obs_full[ii], F_perm_full[, ii])
  p_naive <- perm_pval(F_obs_full[best_full], F_perm_full[, best_full])
  p_tmax  <- perm_pval(max(F_obs_full), do.call(pmax, as.data.frame(F_perm_full)))
  time_tmax <- proc.time()[["elapsed"]] - t0_full

  # --- Partitioned honest strategies ---
  grp_indices <- split(seq_len(N), g_int)
  n_A_vec <- floor(lengths(grp_indices) * 0.5)

  p_vec <- numeric(B_splits)
  alpha_sel <- numeric(B_splits)
  t0_multi <- proc.time()[["elapsed"]]
  time_split <- NA_real_

  for (b in seq_len(B_splits)) {
    idx_A <- unlist(lapply(seq_len(k), function(j) sample(grp_indices[[j]], n_A_vec[j])),
                    use.names = FALSE)
    idx_B <- setdiff(seq_len(N), idx_A)
    g_A <- g_int[idx_A]
    g_B <- g_int[idx_B]
    N_B <- length(idx_B)

    stats_A <- vapply(D_list, function(D_a) disco_stat_from_dist(D_a[idx_A, idx_A], g_A, k),
                      numeric(1))
    best_m <- which.max(stats_A)
    alpha_sel[b] <- alpha_grid[best_m]

    D_B <- D_list[[best_m]][idx_B, idx_B]
    tot_B <- sum(D_B)
    f_obs_B <- disco_stat_from_dist(D_B, g_B, k, tot_B)
    G_B <- make_perm_indicator(g_B, k, R_perm)
    f_perm_B <- disco_perm_stats_fast(D_B, G_B, N_B, k, R_perm, tot_B)
    p_vec[b] <- perm_pval(f_obs_B, f_perm_B)

    if (b == 1L) time_split <- proc.time()[["elapsed"]] - t0_multi
  }
  time_multi <- proc.time()[["elapsed"]] - t0_multi

  c(
    Fixed_2.0       = p_fixed(idx_a20),
    Fixed_1.0       = p_fixed(idx_a10),
    Fixed_0.5       = p_fixed(idx_a05),
    Fixed_0.2       = p_fixed(idx_a02),
    Naive_Full      = p_naive,
    Exact_Tmax      = p_tmax,
    FE_Split        = p_vec[1],
    FE_Multi_Cauchy = cauchy_combine(p_vec, R_perm),
    FE_Multi_Median = median_combine(p_vec),
    mean_alpha      = mean(alpha_sel),
    prop_sub_euclid = mean(alpha_sel < 1.0),
    time_tmax       = time_tmax,
    time_split      = time_split,
    time_multi      = time_multi
  )
}

# ==============================================================================
# 5. RUNNER
# ==============================================================================
run_suite <- function(scenarios, alpha_grid, out_csv, label) {
  p_cols <- c("Fixed_2.0", "Fixed_1.0", "Fixed_0.5", "Fixed_0.2",
              "Naive_Full", "Exact_Tmax", "FE_Split",
              "FE_Multi_Cauchy", "FE_Multi_Median")
  all_res <- vector("list", nrow(scenarios))
  cat(sprintf("\n================ %s (%d scenarios) ================\n", label, nrow(scenarios)))

  for (s in seq_len(nrow(scenarios))) {
    sc <- scenarios[s, ]
    cat(sprintf("\n[%d/%d] d=%d, n=%d, %s ...\n", s, nrow(scenarios), sc$d, sc$n, sc$dgm))
    t0 <- Sys.time()

    sim_out <- future_map_dfr(seq_len(SIM_REPS), function(i) {
      res <- evaluate_single_replicate(
        k = 4L, n = sc$n, d = sc$d, dgm = sc$dgm,
        delta = sc$delta, scale_mult = sc$scale_mult,
        mix_prob = sc$mix_prob, jump = sc$jump,
        alpha_grid = alpha_grid, R_perm = N_PERM, B_splits = B_SPLITS
      )
      as.data.frame(t(res))
    }, .options = furrr_options(seed = TRUE, packages = c("mvtnorm")))

    rej_05 <- sim_out %>%
      summarise(across(all_of(p_cols), ~ mean(. <= 0.05, na.rm = TRUE))) %>%
      rename_with(~ paste0(.x, "_05"))
    rej_01 <- sim_out %>%
      summarise(across(all_of(p_cols), ~ mean(. <= 0.01, na.rm = TRUE))) %>%
      rename_with(~ paste0(.x, "_01"))

    meta <- tibble(
      grid = label, d = sc$d, n = sc$n, dgm = sc$dgm,
      delta = sc$delta, scale_mult = sc$scale_mult,
      mix_prob = sc$mix_prob, jump = sc$jump,
      type = if_else(grepl("null", sc$dgm), "Type1_Error", "Power"),
      sim_reps = SIM_REPS, R_perm = N_PERM, B_splits = B_SPLITS,
      mean_alpha = mean(sim_out$mean_alpha),
      prop_sub_euclid = mean(sim_out$prop_sub_euclid),
      sec_tmax  = mean(sim_out$time_tmax),
      sec_split = mean(sim_out$time_split),
      sec_multi = mean(sim_out$time_multi)
    )

    row_res <- bind_cols(meta, rej_05, rej_01)
    all_res[[s]] <- row_res
    cat(sprintf("Done in %.1f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    print(as.data.frame(row_res %>% select(d, n, dgm, ends_with("_05"), mean_alpha, sec_tmax, sec_multi)),
          digits = 3, row.names = FALSE)
  }

  df <- bind_rows(all_res)
  write_csv(df, out_csv)
  cat(sprintf(">>> Saved %s\n", out_csv))
  df
}

# ==============================================================================
# 6. EXECUTION
# ==============================================================================
verify_disco_equivalence()
num_cores <- max(1L, parallel::detectCores() - 1L)
plan(multisession, workers = num_cores)
cat(sprintf(">>> Parallel engine on %d cores | TEST_MODE=%s | Reps=%d, R=%d, B=%d\n",
            num_cores, TEST_MODE, SIM_REPS, N_PERM, B_SPLITS))

build_scenarios <- function(dims, ns) {
  expand_grid(
    d = dims, n = ns,
    dgm = c("gaussian_null", "t3_null", "cauchy_null", "lognormal_null",
            "gaussian_shift", "t3_shift", "cauchy_shift", "scale_diff", "subpop_shift")
  ) %>%
    mutate(
      delta = case_when(
        dgm == "gaussian_shift" ~ 0.30,
        dgm == "t3_shift"       ~ 0.40,
        dgm == "cauchy_shift"   ~ 0.60,
        TRUE                    ~ 0.0
      ),
      scale_mult = case_when(
        dgm == "scale_diff" & d == 10 ~ 1.35,
        dgm == "scale_diff" & d == 50 ~ 1.20,
        TRUE                          ~ 1.0
      ),
      mix_prob = if_else(dgm == "subpop_shift", 0.15, 0.0),
      jump = case_when(
        dgm == "subpop_shift" & d == 10 ~ 3.8,
        dgm == "subpop_shift" & d == 50 ~ 4.5,
        TRUE                            ~ 0.0
      )
    )
}

full_start <- Sys.time()

# ۱) اجرای اصلی روی شبکه کامل 0.1..2.0
scenarios_full <- build_scenarios(DIM_LIST, SAMPLE_SIZES)
res_full <- run_suite(scenarios_full, ALPHA_FULL, "definitive_simulation_results_v3.csv", "Full_0.1_2.0")

# ۲) جدول حساسیت شبکه زیر-اقلیدسی 0.1..0.9 روی d=10, n=60 (بدون nullهای اضافی یا با nullها)
scenarios_sub <- build_scenarios(10L, 60L)
res_sub <- run_suite(scenarios_sub, ALPHA_SUB, "subgrid_sensitivity_results_v3.csv", "Sub_0.1_0.9")

tot_min <- as.numeric(difftime(Sys.time(), full_start, units = "mins"))
cat(sprintf("\n>>> ALL FINISHED in %.2f minutes.\n", tot_min))

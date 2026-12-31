# ==============================================================================
# Script: run_figure1_split_ratio.R
# Title : Honest Split-Ratio Sensitivity Analysis for F_E,split (Figure 1)
# ==============================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(mvtnorm)
  library(furrr)
  library(future)
  library(parallel)
})

RNGkind(kind = "L'Ecuyer-CMRG")
set.seed(110)

TEST_MODE <- FALSE # برای نسخه نهایی FALSE کن
if (TEST_MODE) {
  SIM_REPS <- 100
  N_PERM   <- 99
} else {
  SIM_REPS <- 1000
  N_PERM   <- 499
}

ALPHA_GRID   <- seq(0.1, 2.0, by = 0.1)
SPLIT_RATIOS <- seq(0.1, 0.9, by = 0.1)

disco_stat_from_dist <- function(D_a, group_int, k, total_sum = sum(D_a)) {
  N <- nrow(D_a)
  n_vec <- tabulate(group_int, nbins = k)
  W2 <- 0
  for (j in seq_len(k)) {
    idx <- which(group_int == j)
    W2 <- W2 + sum(D_a[idx, idx]) / n_vec[j]
  }
  if (W2 <= 0) return(0)
  ((N - k) / (k - 1)) * ((total_sum / N - W2) / W2)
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

gen_data <- function(k = 4L, n = 100L, d = 10L, dgm = "gaussian_shift", delta = 0.30) {
  out <- vector("list", k)
  for (j in seq_len(k)) {
    mu <- if (j == 1L) rep(0, d) else rep(delta, d)
    out[[j]] <- if (dgm == "gaussian_shift") {
      rmvnorm(n, mean = mu, sigma = diag(d))
    } else {
      rmvt(n, sigma = diag(d), df = 1) + matrix(mu, n, d, byrow = TRUE)
    }
  }
  list(X = do.call(rbind, out), group_int = rep(seq_len(k), each = n))
}

run_one_rep_all_ratios <- function(dgm, delta, k = 4L, n = 100L, d = 10L) {
  dat <- gen_data(k, n, d, dgm, delta)
  D <- as.matrix(dist(dat$X))
  D_list <- lapply(ALPHA_GRID, function(a) D^a)
  g_int <- dat$group_int
  N <- length(g_int)
  grp_indices <- split(seq_len(N), g_int)

  p_out <- numeric(length(SPLIT_RATIOS))
  names(p_out) <- sprintf("gamma_%.1f", SPLIT_RATIOS)

  for (idx_g in seq_along(SPLIT_RATIOS)) {
    gamma_val <- SPLIT_RATIOS[idx_g]
    n_A_vec <- floor(lengths(grp_indices) * gamma_val)
    idx_A <- unlist(lapply(seq_len(k), function(j) sample(grp_indices[[j]], n_A_vec[j])),
                    use.names = FALSE)
    idx_B <- setdiff(seq_len(N), idx_A)
    g_A <- g_int[idx_A]
    g_B <- g_int[idx_B]
    N_B <- length(idx_B)

    # انتخاب روی A
    stats_A <- vapply(D_list, function(D_a) disco_stat_from_dist(D_a[idx_A, idx_A], g_A, k),
                      numeric(1))
    best_m <- which.max(stats_A)

    # آزمون صادقانه روی B (هر دو T_obs و T_perm روی B!)
    D_B <- D_list[[best_m]][idx_B, idx_B]
    tot_B <- sum(D_B)
    f_obs_B <- disco_stat_from_dist(D_B, g_B, k, tot_B)
    G_B <- make_perm_indicator(g_B, k, N_PERM)
    f_perm_B <- disco_perm_stats_fast(D_B, G_B, N_B, k, N_PERM, tot_B)
    tol <- 1e-12 * max(1, abs(f_obs_B))
    p_out[idx_g] <- (1 + sum(f_perm_B >= f_obs_B - tol)) / (N_PERM + 1)
  }
  p_out
}

Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
plan(sequential) # پاک‌سازی احتمالی workerهای قبلی
plan(multisession, workers = max(1L, parallel::detectCores() - 1L))
plan(multisession, workers = max(1L, parallel::detectCores() - 1L))

configs <- tibble::tribble(
  ~dgm,             ~delta, ~label,
  "gaussian_shift", 0.30,   "Gaussian shift (delta = 0.30)",
  "cauchy_shift",   0.60,   "Cauchy shift (delta = 0.60)"
)

res_list <- vector("list", nrow(configs))
for (r in seq_len(nrow(configs))) {
  cfg <- configs[r, ]
  cat(sprintf("Running %s ...\n", cfg$label))
  p_mat <- future_map_dfr(seq_len(SIM_REPS),.progress = TRUE, function(i) {
    as.data.frame(t(run_one_rep_all_ratios(cfg$dgm, cfg$delta)))
  }, .options = furrr_options(seed = TRUE, packages = c("mvtnorm")))

  res_list[[r]] <- tibble(
    scenario = cfg$label,
    gamma = SPLIT_RATIOS,
    power = colMeans(p_mat <= 0.05)
  )
}

plot_df <- bind_rows(res_list)
print(plot_df)
write.csv(plot_df, "figure1_split_ratio_results.csv", row.names = FALSE)

p_fig1 <- ggplot(plot_df, aes(x = gamma, y = power, color = scenario, shape = scenario)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.8) +
  scale_x_continuous(breaks = SPLIT_RATIOS, labels = scales::percent_format(accuracy = 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    x = "Split ratio (proportion of data in Set A)",
    y = "Empirical power (at 0.05 level)",
    color = NULL, shape = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave("figure1_split_ratio_power.png", p_fig1, width = 7.5, height = 4.8, dpi = 300)
cat(">>> Saved figure1_split_ratio_results.csv and figure1_split_ratio_power.png\n")
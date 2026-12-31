suppressPackageStartupMessages({
  library(survival)
  library(MASS)
  library(energy)
})

run_real_probe <- function(X, g, name, R = 999L, B = 50L, alpha_grid = seq(0.1, 2.0, by = 0.1)) {
  X <- scale(as.matrix(X))
  g <- droplevels(factor(g))
  g_int <- as.integer(g); k <- nlevels(g); N <- nrow(X)
  D <- as.matrix(dist(X))
  D_list <- lapply(alpha_grid, function(a) D^a)

  disco_stat <- function(D_a, gi, kk) {
    nn <- nrow(D_a); nv <- tabulate(gi, nbins = kk); tot <- sum(D_a)
    W2 <- sum(vapply(seq_len(kk), function(j) { idx <- which(gi == j); sum(D_a[idx, idx]) / nv[j] }, 0))
    ((nn - kk) / (kk - 1)) * ((tot / nn - W2) / W2)
  }
  perm_p <- function(D_a, gi, kk, R) {
    nn <- nrow(D_a); nv <- tabulate(gi, nbins = kk); isqrt <- 1 / sqrt(nv); tot <- sum(D_a)
    f0 <- disco_stat(D_a, gi, kk)
    G <- matrix(0, nn, kk * R); rows <- seq_len(nn)
    for (r in seq_len(R)) { gr <- gi[sample.int(nn)]; G[cbind(rows, (r - 1L) * kk + gr)] <- isqrt[gr] }
    W2 <- colSums(matrix(colSums(G * (D_a %*% G)), nrow = kk, ncol = R))
    fp <- ((nn - kk) / (kk - 1)) * ((tot / nn - W2) / W2)
    (1 + sum(fp >= f0 - 1e-12 * max(1, abs(f0)))) / (R + 1)
  }

  # Fixed alphas + Exact Tmax
  G_full <- matrix(0, N, k * R); rows <- seq_len(N); isqrt <- 1 / sqrt(tabulate(g_int, nbins = k))
  for (r in seq_len(R)) { gr <- g_int[sample.int(N)]; G_full[cbind(rows, (r - 1L) * k + gr)] <- isqrt[gr] }
  f0s <- numeric(length(alpha_grid)); fp_mat <- matrix(0, R, length(alpha_grid))
  for (m in seq_along(alpha_grid)) {
    D_a <- D_list[[m]]; tot <- sum(D_a)
    f0s[m] <- disco_stat(D_a, g_int, k)
    W2 <- colSums(matrix(colSums(G_full * (D_a %*% G_full)), nrow = k, ncol = R))
    fp_mat[, m] <- ((N - k) / (k - 1)) * ((tot / N - W2) / W2)
  }
  get_p <- function(a) { m <- which.min(abs(alpha_grid - a)); (1 + sum(fp_mat[, m] >= f0s[m] - 1e-12)) / (R + 1) }
  p_tmax <- (1 + sum(do.call(pmax, as.data.frame(fp_mat)) >= max(f0s) - 1e-12)) / (R + 1)

  # Multi-split
  grp_idx <- split(seq_len(N), g_int); nA <- floor(lengths(grp_idx) * 0.5)
  p_vec <- numeric(B); a_vec <- numeric(B)
  for (b in seq_len(B)) {
    iA <- unlist(lapply(seq_len(k), function(j) sample(grp_idx[[j]], nA[j])), use.names = FALSE)
    iB <- setdiff(seq_len(N), iA)
    sA <- vapply(D_list, function(D_a) disco_stat(D_a[iA, iA], g_int[iA], k), 0)
    bm <- which.max(sA); a_vec[b] <- alpha_grid[bm]
    p_vec[b] <- perm_p(D_list[[bm]][iB, iB], g_int[iB], k, R)
  }
  pt <- pmin(p_vec, 1 - 1 / (R + 1))
  p_multi <- min(1, max(0, 0.5 - atan(mean(tan((0.5 - pt) * pi))) / pi))
  cat(sprintf("\n=== %s (k=%d, N=%d, p=%d) ===\n", name, k, N, ncol(X)))
  cat(sprintf("Fix2.0=%.4f | Fix1.0=%.4f | Fix0.5=%.4f | Fix0.2=%.4f | Tmax=%.4f | Multi=%.4f | Med=%.4f\n",
              get_p(2.0), get_p(1.0), get_p(0.5), get_p(0.2), p_tmax, p_multi, min(1, 2 * median(p_vec))))
  cat("Selected alpha freq:\n"); print(table(a_vec))
}

set.seed(110)

# 1) survival::pbc (biomarkers, trt 1 vs 2)
data(pbc, package = "survival")
pbc_sub <- subset(pbc, !is.na(trt), select = c(trt, age, bili, chol, albumin, copper, alk.phos, ast, trig, platelet, protime))
pbc_sub <- na.omit(pbc_sub)
run_real_probe(pbc_sub[, -1], pbc_sub$trt, "PBC biomarkers (trt 1 vs 2)")

# 2) MASS::fgl (WinF vs WinNF — two hard-to-separate glass types)
data(fgl, package = "MASS")
fgl_sub <- subset(fgl, type %in% c("WinF", "WinNF"))
run_real_probe(fgl_sub[, 1:9], fgl_sub$type, "Forensic Glass (WinF vs WinNF)")

# 3) PBC stage 1-2 vs 3 vs 4 (skewed heavy-tailed clinical biomarkers)
pbc_stg <- subset(pbc, !is.na(stage), select = c(stage, bili, chol, albumin, copper, alk.phos, ast, trig, platelet, protime))
pbc_stg <- na.omit(pbc_stg)
pbc_stg$sgrp <- ifelse(pbc_stg$stage <= 2, "Early", ifelse(pbc_stg$stage == 3, "Stage3", "Stage4"))
run_real_probe(pbc_stg[, 2:10], pbc_stg$sgrp, "PBC biomarkers (Early vs 3 vs 4)")

# 4) EuStockMarkets log-returns (1992 vs 1993 vs 1994 — heavy-tailed, scale differences)
data(EuStockMarkets, package = "datasets")
lr <- diff(log(as.matrix(EuStockMarkets)))
yr <- floor(time(EuStockMarkets))[-1]
idx_yr <- yr %in% c(1992, 1993, 1994)
run_real_probe(lr[idx_yr, ], yr[idx_yr], "EuStockMarkets log-returns (1992-1994)")
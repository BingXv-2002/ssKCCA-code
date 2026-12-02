# =============================================================================
#  12.R —— 路线A（树结构生成权重）+ 箱线图 + ROC曲线 + 其他图
#  【英文版修改】 图中所有文字统一为英文
#  【高分辨率修改】所有 ggsave 输出分辨率统一为 600 dpi
#  【路径修改】输出路径设为 D:/code/2026.11/R-20261126-simul-图片分辨率3
# =============================================================================

suppressWarnings(suppressMessages({ library(stats); library(parallel) }))

args <- commandArgs(trailingOnly = TRUE)
TEST_MODE <- "--test"   %in% args
NO_CR     <- "--nocr"   %in% args
LINEAR_ONLY <- "--linear" %in% args

nc_arg <- grep("^--nc=", args, value = TRUE)
if (length(nc_arg) > 0) {
  N_WORKERS <- as.integer(sub("^--nc=", "", nc_arg[1]))
} else {
  N_WORKERS <- min(4L, max(2L, parallel::detectCores(logical = FALSE)))
}
if (!is.finite(N_WORKERS) || N_WORKERS < 1L) N_WORKERS <- 2L

set.seed(999)

# ============================================================================
# 【路径修改】统一设置输出路径
# ============================================================================
OUT_DIR <- if (TEST_MODE) {
  "D:/code/2026.11/R-20261126-simul-图片分辨率3/test"
} else {
  "D:/code/2026.11/R-20261126-simul-图片分辨率3"
}
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setwd(OUT_DIR)
cat(sprintf("Current working directory: %s\n", getwd()))

# ============================================================================
#  0. 进度与格式化工具
# ============================================================================
fmt_dur <- function(sec) {
  if (!is.finite(sec) || is.na(sec) || sec < 0) return("--:--")
  sec <- max(0, round(as.numeric(sec)))
  h <- sec %/% 3600; m <- (sec %% 3600) %/% 60; s <- sec %% 60
  if (h > 0) sprintf("%d:%02d:%02d", h, m, s) else sprintf("%02d:%02d", m, s)
}

.prog <- new.env(parent = emptyenv())
prog_init <- function(total_weight, total_sims) {
  .prog$W <- total_weight; .prog$S <- total_sims
  .prog$w <- 0; .prog$s <- 0; .prog$t0 <- Sys.time()
}
prog_tick <- function(weight, label) {
  .prog$w <- .prog$w + weight; .prog$s <- .prog$s + 1
  el  <- as.numeric(difftime(Sys.time(), .prog$t0, units = "secs"))
  pct <- if (.prog$W > 0) 100 * .prog$w / .prog$W else 0
  rate   <- if (el > 0) .prog$w / el else 0
  remain <- if (rate > 0) (.prog$W - .prog$w) / rate else NA_real_
  eta <- if (is.na(remain)) "--:--" else format(Sys.time() + remain, "%H:%M:%S")
  wn <- 20L
  fl <- max(0L, min(wn, as.integer(round(wn * pct / 100))))
  bar <- paste0(paste(rep("#", fl), collapse = ""),
                paste(rep(".", wn - fl), collapse = ""))
  msg <- sprintf("[%s] %3.0f%% | %-22s | global %d/%d | elapsed %s | remain %s | ETA %s",
                 bar, pct, substr(label, 1, 22),
                 .prog$s, .prog$S, fmt_dur(el), fmt_dur(remain), eta)
  if (NO_CR) cat(msg, "\n") else {
    cat(paste0("\r", msg, "   "))
    if (.prog$s >= .prog$S) cat("\n")
  }
  flush.console()
}
grid_prog <- function(i, n, tag, step = 1L, current_param = "") {
  if (i == 1L || i %% step == 0L || i == n) {
    wn <- 14L
    fl <- max(0L, min(wn, as.integer(round(wn * i / n))))
    bar <- paste0(paste(rep("#", fl), collapse = ""),
                  paste(rep(".", wn - fl), collapse = ""))
    line <- sprintf("    %s CV [%s] %3.0f%% (%d/%d) %s", tag, bar, 100 * i / n, i, n, current_param)
    if (NO_CR) cat(line, "\n") else cat(paste0("\r", line))
    flush.console()
    if (i == n && !NO_CR) cat("\r", paste(rep(" ", nchar(line) + 2), collapse = ""), "\r", sep = "")
  }
}
prog_break <- function() { if (!NO_CR) cat("\n"); flush.console() }
scen_weight <- function(p) (p / 100)^1.3

# ============================================================================
#  1. 基础工具函数
# ============================================================================
rdirichlet <- function(n, alpha) {
  if (length(alpha) == 1) alpha <- rep(alpha, 2)
  l <- length(alpha)
  x <- matrix(rgamma(n * l, shape = alpha), nrow = n, byrow = TRUE)
  x / rowSums(x)
}
soft <- function(a, b) sign(a) * pmax(abs(a) - b, 0)

col_std <- function(M) {
  M <- scale(M, center = TRUE, scale = FALSE)
  s <- apply(M, 2, sd)
  s[!is.finite(s) | s < 1e-12] <- 1
  sweep(M, 2, s, "/")
}

calc_metrics <- function(true_w, est_w, eps = 1e-8) {
  true_idx <- which(abs(true_w) > eps)
  est_idx  <- which(abs(est_w)  > eps)
  TP <- length(intersect(true_idx, est_idx))
  FP <- length(setdiff(est_idx,  true_idx))
  FN <- length(setdiff(true_idx, est_idx))
  TN <- length(true_w) - TP - FP - FN
  TPR <- ifelse((TP + FN) == 0, 0, TP / (TP + FN))
  FPR <- ifelse((FP + TN) == 0, 0, FP / (FP + TN))
  den <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  MCC <- ifelse(den == 0, 0, (TP * TN - FP * FN) / den)
  c(TPR = TPR, FPR = FPR, MCC = MCC)
}

roc_from_loadings <- function(u, w_true, n_thr = 50L) {
  au <- abs(as.vector(u))
  p  <- length(au)
  if (p == 0 || max(au) <= 0) return(NULL)
  thr_grid <- sort(unique(c(0, au)), decreasing = TRUE)
  if (length(thr_grid) > n_thr) {
    thr_grid <- sort(unique(c(0, as.numeric(quantile(au, probs = seq(0, 1, length.out = n_thr))), max(au))),
                     decreasing = TRUE)
  }
  out <- vector("list", length(thr_grid))
  for (i in seq_along(thr_grid)) {
    t <- thr_grid[i]
    w_thr <- ifelse(au > t, as.vector(u), 0)
    k <- sum(w_thr != 0)
    mx <- calc_metrics(w_true, w_thr)
    out[[i]] <- data.frame(thr = t, thr_rank = k / p,
                           FPR_x = mx["FPR"], TPR_x = mx["TPR"], MCC_x = mx["MCC"],
                           stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

make_folds <- function(n, M = 5) {
  idx <- sample(n)
  split(idx, ceiling(seq_along(idx) / (n / M)))
}

cv_two_stage <- function(X, Y, u, v, folds) {
  cors <- numeric(length(folds))
  for (m in seq_along(folds)) {
    te <- folds[[m]]
    tr <- setdiff(seq_len(nrow(X)), te)
    sx <- which(abs(u) > 1e-8); sy <- which(abs(v) > 1e-8)
    if (length(sx) < 1 || length(sy) < 1) { cors[m] <- NA; next }
    Xtr <- X[tr, sx, drop = FALSE]; Ytr <- Y[tr, sy, drop = FALSE]
    Xte <- X[te, sx, drop = FALSE]; Yte <- Y[te, sy, drop = FALSE]
    C <- crossprod(Xtr, Ytr)
    s <- tryCatch(svd(C, nu = 1, nv = 1), error = function(e) NULL)
    if (is.null(s)) { cors[m] <- NA; next }
    uu <- s$u[, 1]; vv <- s$v[, 1]
    if (sum(uu * u[sx]) < 0) uu <- -uu
    if (sum(vv * v[sy]) < 0) vv <- -vv
    a <- Xte %*% uu; b <- Yte %*% vv
    if (stats::sd(a) < 1e-12 || stats::sd(b) < 1e-12) { cors[m] <- NA; next }
    cors[m] <- cor(a, b)
  }
  if (all(is.na(cors))) return(NA_real_)
  mean(cors, na.rm = TRUE)
}

# ============================================================================
#  2. 系统发育树与拉普拉斯矩阵
# ============================================================================
build_tree_and_laplacian <- function(p, cluster_sizes, seed = 123) {
  set.seed(seed)
  n_clusters <- length(cluster_sizes)
  cluster_assign <- rep(seq_len(n_clusters), times = cluster_sizes)
  remaining <- p - sum(cluster_sizes)
  if (remaining > 0) {
    cluster_assign <- c(cluster_assign, (n_clusters + 1):(n_clusters + remaining))
  }
  D <- matrix(0, p, p)
  for (i in 1:(p - 1)) {
    for (j in (i + 1):p) {
      if (cluster_assign[i] == cluster_assign[j]) {
        D[i, j] <- D[j, i] <- runif(1, 0.1, 0.2)
      } else {
        D[i, j] <- D[j, i] <- runif(1, 0.2, 1)
      }
    }
  }
  A <- matrix(0, p, p)
  for (i in 1:p) {
    for (j in 1:p) {
      if (i != j) A[i, j] <- 1 / (D[i, j]^2 + 1e-10)
    }
  }
  L <- diag(rowSums(A)) - A
  list(L = L, D = D, A = A, cluster_assign = cluster_assign)
}

make_cluster_assign <- function(cluster_sizes, p_signal) {
  base <- rep(seq_along(cluster_sizes), times = cluster_sizes)
  if (p_signal <= length(base)) return(base[seq_len(p_signal)])
  rep(base, length.out = p_signal)
}

# ============================================================================
#  3. 数据生成函数
# ============================================================================
f_transform_elementwise <- function(M, type, sigma_zeta = NULL, sigma_rbf = 0.5) {
  switch(type,
         sin      = sin(pi * M),
         cos      = cos(pi * M),
         linear   = M,
         exp      = exp(0.6 * M),
         tanh_sat = tanh(0.8 * M),
         rbf      = exp(-M^2 / (2 * sigma_rbf^2)),
         sin(pi * M))
}

simulate_sin_data <- function(n = 500, p = 100, q = 100,
                              p_signal = 10, q_signal = 10,
                              sigma_zeta = 5, sigma_x = 0.3, sigma_y = 0.3,
                              w_x_type = "equal", w_y_type = "increasing",
                              association_type = "sin", seed = 2026,
                              cluster_sizes = NULL) {
  set.seed(seed)
  z <- rnorm(n, 0, sigma_zeta)
  w_x_true <- rep(0, p); w_y_true <- rep(0, q)
  sig_idx_x <- seq_len(p_signal); sig_idx_y <- seq_len(q_signal)
  
  use_tree_weights <- !is.null(cluster_sizes) && length(cluster_sizes) > 1
  
  if (use_tree_weights) {
    n_clusters <- length(cluster_sizes)
    cluster_assign <- make_cluster_assign(cluster_sizes, p_signal)
    cluster_means_x <- runif(n_clusters, 1.0, 1.8)
    cluster_means_y <- runif(n_clusters, 1.0, 1.8)
    for (j in seq_len(p_signal)) w_x_true[j] <- cluster_means_x[cluster_assign[j]] + rnorm(1, 0, 0.1)
    for (j in seq_len(q_signal)) w_y_true[j] <- cluster_means_y[cluster_assign[j]] + rnorm(1, 0, 0.1)
  } else {
    if (w_x_type == "equal") {
      w_x_true[sig_idx_x] <- 1.5
    } else if (w_x_type == "increasing") {
      w_x_true[sig_idx_x] <- seq(1.0, 2.0, length.out = p_signal)
    } else if (w_x_type == "opposite") {
      half <- floor(p_signal / 2)
      w_x_true[sig_idx_x[1:half]] <- 1.5
      w_x_true[sig_idx_x[(half + 1):p_signal]] <- -1.5
    }
    if (w_y_type == "increasing") {
      w_y_true[sig_idx_y] <- seq(1.0, 2.0, length.out = q_signal)
    } else if (w_y_type == "equal") {
      w_y_true[sig_idx_y] <- 1.5
    }
  }
  
  ZX <- z %*% t(w_x_true)
  ZY <- z %*% t(w_y_true)
  f_ZX <- f_transform_elementwise(ZX, association_type, sigma_zeta)
  f_ZY <- f_transform_elementwise(ZY, association_type, sigma_zeta)
  
  X_raw <- f_ZX + matrix(rnorm(n * p, 0, sigma_x), n, p)
  Y_final <- f_ZY + matrix(rnorm(n * q, 0, sigma_y), n, q)
  
  list(X = col_std(X_raw), Y = col_std(Y_final),
       w_x_true = w_x_true, w_y_true = w_y_true, z = z, f_z = f_ZY)
}

simulate_sin_count_data <- function(n = 500, p = 100, q = 100,
                                    p_signal = 10, q_signal = 10,
                                    sigma_zeta = 5, sigma_x = 0.4, sigma_y = 0.3,
                                    total_counts = 1000, overdisp = 0.01,
                                    association_type = "sin", seed = 2026,
                                    cluster_sizes = NULL) {
  set.seed(seed)
  z <- rnorm(n, 0, sigma_zeta)
  w_x_true <- rep(0, p); w_y_true <- rep(0, q)
  
  use_tree_weights <- !is.null(cluster_sizes) && length(cluster_sizes) > 1
  if (use_tree_weights) {
    n_clusters <- length(cluster_sizes)
    cluster_assign <- make_cluster_assign(cluster_sizes, p_signal)
    cluster_means_x <- runif(n_clusters, 1.0, 1.8)
    cluster_means_y <- runif(n_clusters, 1.0, 1.8)
    for (j in seq_len(p_signal)) w_x_true[j] <- cluster_means_x[cluster_assign[j]] + rnorm(1, 0, 0.1)
    for (j in seq_len(q_signal)) w_y_true[j] <- cluster_means_y[cluster_assign[j]] + rnorm(1, 0, 0.1)
  } else {
    w_x_true[seq_len(p_signal)] <- 1.5
    w_y_true[seq_len(q_signal)] <- seq(1.0, 2.0, length.out = q_signal)
  }
  
  ZX <- z %*% t(w_x_true)
  ZY <- z %*% t(w_y_true)
  f_ZX <- f_transform_elementwise(ZX, association_type, sigma_zeta)
  f_ZY <- f_transform_elementwise(ZY, association_type, sigma_zeta)
  
  X_cont <- f_ZX + matrix(rnorm(n * p, 0, sigma_x), n, p)
  max_p <- runif(p, 0.01, 0.1)
  P <- matrix(0, n, p)
  for (j in seq_len(p)) {
    xj <- X_cont[, j]; mn <- min(xj); mx <- max(xj)
    if (mx - mn < 1e-10) P[, j] <- runif(n, 0, max_p[j]) else
      P[, j] <- ((xj - mn) / (mx - mn)) * max_p[j]
  }
  P <- P / rowSums(P)
  counts <- matrix(0, n, p)
  for (i in seq_len(n)) {
    alpha <- P[i, ] * (1 / overdisp - 1)
    alpha[alpha < 1e-6] <- 1e-6
    probs <- as.vector(rdirichlet(1, alpha))
    counts[i, ] <- rmultinom(1, total_counts, probs)
  }
  prop <- counts / rowSums(counts)
  Y_raw <- f_ZY + matrix(rnorm(n * q, 0, sigma_y), n, q)
  
  list(X = col_std(prop), Y = col_std(Y_raw),
       w_x_true = w_x_true, w_y_true = w_y_true, z = z, f_z = f_ZY,
       zero_prop = mean(counts == 0))
}

simulate_sin_correlated_noise <- function(n = 500, p = 100, q = 100,
                                          p_signal = 10, q_signal = 10,
                                          sigma_zeta = 5, sigma_x = 0.3,
                                          sigma_y = 0.3, rho = 0.4,
                                          association_type = "sin", seed = 2026,
                                          cluster_sizes = NULL) {
  set.seed(seed)
  z <- rnorm(n, 0, sigma_zeta)
  w_x_true <- rep(0, p); w_y_true <- rep(0, q)
  
  use_tree_weights <- !is.null(cluster_sizes) && length(cluster_sizes) > 1
  if (use_tree_weights) {
    n_clusters <- length(cluster_sizes)
    cluster_assign <- make_cluster_assign(cluster_sizes, p_signal)
    cluster_means_x <- runif(n_clusters, 1.0, 1.8)
    cluster_means_y <- runif(n_clusters, 1.0, 1.8)
    for (j in seq_len(p_signal)) w_x_true[j] <- cluster_means_x[cluster_assign[j]] + rnorm(1, 0, 0.1)
    for (j in seq_len(q_signal)) w_y_true[j] <- cluster_means_y[cluster_assign[j]] + rnorm(1, 0, 0.1)
  } else {
    w_x_true[seq_len(p_signal)] <- 1.5
    w_y_true[seq_len(q_signal)] <- seq(1.0, 2.0, length.out = q_signal)
  }
  
  ZX <- z %*% t(w_x_true)
  ZY <- z %*% t(w_y_true)
  f_ZX <- f_transform_elementwise(ZX, association_type, sigma_zeta)
  f_ZY <- f_transform_elementwise(ZY, association_type, sigma_zeta)
  
  X_mean <- f_ZX; Y_mean <- f_ZY
  Sx <- rho^abs(outer(seq_len(p), seq_len(p), "-"))
  Sy <- rho^abs(outer(seq_len(q), seq_len(q), "-"))
  noise_x <- matrix(rnorm(n * p, 0, sigma_x), n, p) %*% chol(Sx)
  noise_y <- matrix(rnorm(n * q, 0, sigma_y), n, q) %*% chol(Sy)
  list(X = col_std(X_mean + noise_x), Y = col_std(Y_mean + noise_y),
       w_x_true = w_x_true, w_y_true = w_y_true, z = z, f_z = f_ZY)
}

simulate_sin_multidir <- function(n = 500, p = 100, q = 100,
                                  p_signal = 10, q_signal = 10,
                                  sigma_zeta = 5, sigma_x = 0.3, sigma_y = 0.3,
                                  w1_type = "equal", w2_type = "opposite",
                                  seed = 2026, cluster_sizes = NULL) {
  set.seed(seed)
  z1 <- rnorm(n, 0, sigma_zeta); z2 <- rnorm(n, 0, sigma_zeta)
  w_x1 <- rep(0, p); w_y1 <- rep(0, q); w_x2 <- rep(0, p); w_y2 <- rep(0, q)
  idx <- seq_len(p_signal)
  
  use_tree_weights <- !is.null(cluster_sizes) && length(cluster_sizes) > 1
  if (use_tree_weights) {
    n_clusters <- length(cluster_sizes)
    cluster_assign <- make_cluster_assign(cluster_sizes, p_signal)
    cluster_means_x <- runif(n_clusters, 0.05, 0.15)
    cluster_means_y <- runif(n_clusters, 0.05, 0.15)
    for (j in idx) w_x1[j] <- cluster_means_x[cluster_assign[j]] + rnorm(1, 0, 0.01)
    for (j in seq_len(q_signal)) w_y1[j] <- cluster_means_y[cluster_assign[j]] + rnorm(1, 0, 0.01)
  } else {
    if (w1_type == "equal") { w_x1[idx] <- 0.1 } else if (w1_type == "misspec") {
      w_x1[idx] <- c(0.1, 0.1, -0.1, -0.1, 0.1, 0.1, 0.1, -0.1, -0.1, -0.1)[idx]
    }
    w_y1[seq_len(q_signal)] <- w_x1[seq_len(q_signal)]
  }
  
  if (w2_type == "opposite") {
    half <- floor(p_signal / 2)
    w_x2[idx[1:half]] <- 0.1; w_x2[idx[(half + 1):p_signal]] <- -0.1
  } else { w_x2[idx] <- 0.1 }
  w_x2 <- w_x2 * 0.5
  w_y2[seq_len(q_signal)] <- w_x2[seq_len(q_signal)]
  
  X_raw <- z1 %*% t(w_x1) + z2 %*% t(w_x2) + matrix(rnorm(n * p, 0, sigma_x), n, p)
  Y_raw <- z1 %*% t(w_y1) + z2 %*% t(w_y2) + matrix(rnorm(n * q, 0, sigma_y), n, q)
  list(X = col_std(X_raw), Y = col_std(Y_raw),
       w_x_true = w_x1, w_y_true = w_y1, z = z1, f_z = z1)
}

simulate_multicluster_data <- function(n = 500, p = 100, q = 100,
                                       sigma_zeta = 2.0, sigma_x = 0.3, sigma_y = 0.3,
                                       seed = 2026) {
  set.seed(seed)
  z <- rnorm(n, 0, sigma_zeta)
  w_x_true <- rep(0, p); w_y_true <- rep(0, q)
  
  cluster1_idx <- 1:10
  cluster2_idx <- 11:20
  y_signal_idx <- 1:10
  
  w_x_true[cluster1_idx] <- runif(10, 1.0, 1.5)
  w_x_true[cluster2_idx] <- runif(10, 1.0, 1.5)
  w_y_true[y_signal_idx] <- runif(10, 1.0, 1.5)
  
  X_signal <- matrix(0, n, p)
  X_signal[, cluster1_idx] <- as.matrix(sin(pi * (z %*% t(w_x_true[cluster1_idx]))))
  X_signal[, cluster2_idx] <- pmin(as.matrix(exp(0.6 * (z %*% t(w_x_true[cluster2_idx])))), 1e6)
  
  Y_signal <- matrix(0, n, q)
  Y_signal[, y_signal_idx] <- as.matrix(tanh(0.8 * (z %*% t(w_y_true[y_signal_idx]))))
  
  X_raw <- X_signal + matrix(rnorm(n * p, 0, sigma_x), n, p)
  Y_raw <- Y_signal + matrix(rnorm(n * q, 0, sigma_y), n, q)
  
  f_z <- Y_signal
  
  list(X = col_std(X_raw), Y = col_std(Y_raw),
       w_x_true = w_x_true, w_y_true = w_y_true, z = z, f_z = f_z)
}

simulate_interaction_data <- function(n = 500, p = 100, q = 100,
                                      p_signal = 10, q_signal = 10,
                                      sigma_zeta = 1.0, sigma_x = 0.3, sigma_y = 0.3,
                                      seed = 2026,
                                      cluster_sizes = NULL) {
  set.seed(seed)
  z1 <- rnorm(n, 0, sigma_zeta); z2 <- rnorm(n, 0, sigma_zeta)
  w_x_true <- rep(0, p); w_y_true <- rep(0, q)
  
  use_tree_weights <- !is.null(cluster_sizes) && length(cluster_sizes) > 1
  if (use_tree_weights) {
    n_clusters <- length(cluster_sizes)
    cluster_assign <- make_cluster_assign(cluster_sizes, p_signal)
    cluster_means_x <- runif(n_clusters, 1.0, 1.5)
    cluster_means_y <- runif(n_clusters, 1.0, 1.5)
    for (j in seq_len(p_signal)) w_x_true[j] <- cluster_means_x[cluster_assign[j]] + rnorm(1, 0, 0.1)
    for (j in seq_len(q_signal)) w_y_true[j] <- cluster_means_y[cluster_assign[j]] + rnorm(1, 0, 0.1)
  } else {
    w_x_true[1:p_signal] <- 1.0
    w_y_true[1:q_signal] <- 1.0
  }
  
  X_signal <- as.matrix((z1 * z2) %*% t(w_x_true))
  Y_signal <- as.matrix((sin(pi * z1) * cos(pi * z2)) %*% t(w_y_true))
  
  X_raw <- X_signal + matrix(rnorm(n * p, 0, sigma_x), n, p)
  Y_raw <- Y_signal + matrix(rnorm(n * q, 0, sigma_y), n, q)
  
  list(X = col_std(X_raw), Y = col_std(Y_raw),
       w_x_true = w_x_true, w_y_true = w_y_true, z = z1, f_z = Y_signal)
}

# ============================================================================
#  4. 算法实现
# ============================================================================
grad_kcca_gaussian <- function(X, Y, L = NULL, lambda1 = 0.02, lambda2 = 0, sigma = 1,
                               eta = 0.1, max_iter = 300, tol = 1e-6, n_restarts = 3,
                               seed = NULL) {
  n <- nrow(X); p <- ncol(X); q <- ncol(Y)
  if (is.null(L)) L <- diag(p)
  if (!is.null(seed) && is.finite(seed)) set.seed(seed)
  X2 <- rowSums(X^2); Y2 <- rowSums(Y^2)
  sv <- svd(crossprod(X, Y), nu = 1, nv = 1)
  u0 <- sv$u[, 1]; v0 <- sv$v[, 1]
  s2 <- 2 * sigma^2
  best_rho <- -Inf; best_u <- NULL; best_v <- NULL; best_it <- 0L
  for (r in seq_len(n_restarts)) {
    if (r == 1) { u <- u0; v <- v0 } else { u <- u0 + rnorm(p, 0, 0.05); v <- v0 + rnorm(q, 0, 0.05) }
    nu0 <- sqrt(sum(u^2)); nv0 <- sqrt(sum(v^2))
    if (!is.finite(nu0) || nu0 < 1e-12 || !is.finite(nv0) || nv0 < 1e-12) next
    u <- u / nu0; v <- v / nv0
    uf <- u; vf <- v; rho_prev <- -Inf; nit <- 0L
    for (it in seq_len(max_iter)) {
      du2 <- pmax(X2 - 2 * as.vector(X %*% u) + sum(u^2), 0)
      dv2 <- pmax(Y2 - 2 * as.vector(Y %*% v) + sum(v^2), 0)
      kx <- exp(-du2 / s2); ky <- exp(-dv2 / s2)
      skx <- sum(kx^2); sky <- sum(ky^2)
      if (!is.finite(skx) || !is.finite(sky) || skx < 1e-300 || sky < 1e-300) break
      nkx <- sqrt(skx); nky <- sqrt(sky)
      rho <- sum(kx * ky) / (nkx * nky)
      if (!is.finite(rho)) break
      nit <- it
      if (is.finite(rho_prev) && abs(rho - rho_prev) < tol) break
      rho_prev <- rho
      wx <- kx * (ky / (nkx * nky) - rho * kx / skx)
      wz <- ky * (kx / (nkx * nky) - rho * ky / sky)
      g_u <- as.vector(crossprod(X, wx) - sum(wx) * u) / sigma^2
      g_v <- as.vector(crossprod(Y, wz) - sum(wz) * v) / sigma^2
      if (lambda2 > 0) {
        gL <- as.vector(L %*% u)
        ngu <- sqrt(sum(g_u^2)); ngl <- sqrt(sum(gL^2))
        if (ngu > 1e-12 && ngl > 1e-12) g_u <- g_u - lambda2 * gL * (ngu / ngl)
      }
      ngu <- sqrt(sum(g_u^2)); ngv <- sqrt(sum(g_v^2))
      if (ngu > 1e-12) u <- soft(u + eta * g_u / ngu, lambda1)
      if (ngv > 1e-12) v <- soft(v + eta * g_v / ngv, lambda1)
      nu <- sqrt(sum(u^2)); nv <- sqrt(sum(v^2))
      if (!is.finite(nu) || !is.finite(nv) || nu < 1e-12 || nv < 1e-12) break
      u <- u / nu; v <- v / nv
      uf <- u; vf <- v
    }
    du2 <- pmax(X2 - 2 * as.vector(X %*% uf) + sum(uf^2), 0)
    dv2 <- pmax(Y2 - 2 * as.vector(Y %*% vf) + sum(vf^2), 0)
    kx <- exp(-du2 / s2); ky <- exp(-dv2 / s2)
    skx <- sum(kx^2); sky <- sum(ky^2)
    if (!is.finite(skx) || !is.finite(sky) || skx < 1e-300 || sky < 1e-300) next
    rho_f <- sum(kx * ky) / (sqrt(skx) * sqrt(sky))
    if (is.finite(rho_f) && rho_f > best_rho) {
      best_rho <- rho_f; best_u <- uf; best_v <- vf; best_it <- nit
    }
  }
  if (is.null(best_u)) return(list(u = NULL, v = NULL, rho = NA_real_))
  list(u = best_u, v = best_v, rho = best_rho, iter = best_it)
}

grad_lin_cca <- function(X, Y, L = NULL, lambda1 = 0.02, lambda2 = 0, eta = 0.1,
                         max_iter = 300, tol = 1e-6, n_restarts = 3, seed = NULL) {
  n <- nrow(X); p <- ncol(X); q <- ncol(Y)
  if (is.null(L)) L <- diag(p)
  if (!is.null(seed) && is.finite(seed)) set.seed(seed)
  Xc <- X; Yc <- Y
  sv <- svd(crossprod(Xc, Yc), nu = 1, nv = 1)
  u0 <- sv$u[, 1]; v0 <- sv$v[, 1]
  best_rho <- -Inf; best_u <- NULL; best_v <- NULL; best_it <- 0L
  for (r in seq_len(n_restarts)) {
    if (r == 1) { u <- u0; v <- v0 } else { u <- u0 + rnorm(p, 0, 0.05); v <- v0 + rnorm(q, 0, 0.05) }
    nu0 <- sqrt(sum(u^2)); nv0 <- sqrt(sum(v^2))
    if (!is.finite(nu0) || nu0 < 1e-12 || !is.finite(nv0) || nv0 < 1e-12) next
    u <- u / nu0; v <- v / nv0
    uf <- u; vf <- v; rho_prev <- -Inf; nit <- 0L
    for (it in seq_len(max_iter)) {
      a <- as.vector(Xc %*% u); b <- as.vector(Yc %*% v)
      sa <- sqrt(sum(a^2)); sb <- sqrt(sum(b^2))
      if (!is.finite(sa) || !is.finite(sb) || sa < 1e-12 || sb < 1e-12) break
      rho <- sum(a * b) / (sa * sb)
      if (!is.finite(rho)) break
      nit <- it
      if (is.finite(rho_prev) && abs(rho - rho_prev) < tol) break
      rho_prev <- rho
      da <- b / (sa * sb) - rho * a / (sa^2)
      db <- a / (sa * sb) - rho * b / (sb^2)
      g_u <- as.vector(crossprod(Xc, da))
      g_v <- as.vector(crossprod(Yc, db))
      if (lambda2 > 0) {
        gL <- as.vector(L %*% u)
        ngu <- sqrt(sum(g_u^2)); ngl <- sqrt(sum(gL^2))
        if (ngu > 1e-12 && ngl > 1e-12) g_u <- g_u - lambda2 * gL * (ngu / ngl)
      }
      ngu <- sqrt(sum(g_u^2)); ngv <- sqrt(sum(g_v^2))
      if (ngu > 1e-12) u <- soft(u + eta * g_u / ngu, lambda1)
      if (ngv > 1e-12) v <- soft(v + eta * g_v / ngv, lambda1)
      nu <- sqrt(sum(u^2)); nv <- sqrt(sum(v^2))
      if (!is.finite(nu) || !is.finite(nv) || nu < 1e-12 || nv < 1e-12) break
      u <- u / nu; v <- v / nv
      uf <- u; vf <- v
    }
    a <- as.vector(Xc %*% uf); b <- as.vector(Yc %*% vf)
    sa <- sqrt(sum(a^2)); sb <- sqrt(sum(b^2))
    if (!is.finite(sa) || sa < 1e-12 || !is.finite(sb) || sb < 1e-12) next
    rho_f <- sum(a * b) / (sa * sb)
    if (is.finite(rho_f) && rho_f > best_rho) {
      best_rho <- rho_f; best_u <- uf; best_v <- vf; best_it <- nit
    }
  }
  if (is.null(best_u)) return(list(u = NULL, v = NULL, rho = NA_real_))
  list(u = best_u, v = best_v, rho = best_rho, iter = best_it)
}

grad_kcca_standard <- function(X, Y, sigma = 1, ...) {
  grad_kcca_gaussian(X, Y, L = NULL, lambda1 = 0, lambda2 = 0, sigma = sigma, ...)
}

run_standard_CCA <- function(X, Y, ridge = 0.1) {
  n <- nrow(X); p <- ncol(X); q <- ncol(Y)
  if (p + q < n) {
    res <- tryCatch(cancor(X, Y), error = function(e) NULL)
    if (!is.null(res) && length(res$cor) > 0 && length(res$xcoef[, 1]) == p && length(res$ycoef[, 1]) == q) {
      return(list(u = res$xcoef[, 1], v = res$ycoef[, 1], rho = res$cor[1], method = "cancor"))
    }
  }
  Cxx <- crossprod(X) / n + ridge * diag(p)
  Cyy <- crossprod(Y) / n + ridge * diag(q)
  Cxy <- crossprod(X, Y) / n
  isq <- function(S) {
    e <- eigen(S, symmetric = TRUE)
    vals <- pmax(e$values, 1e-8)
    e$vectors %*% diag(1 / sqrt(vals)) %*% t(e$vectors)
  }
  M <- isq(Cxx) %*% Cxy %*% isq(Cyy)
  s <- svd(M, nu = 1, nv = 1)
  u <- as.vector(isq(Cxx) %*% s$u[, 1])
  v <- as.vector(isq(Cyy) %*% s$v[, 1])
  a <- X %*% u; b <- Y %*% v
  rho <- if (stats::sd(a) < 1e-12 || stats::sd(b) < 1e-12) NA_real_ else cor(a, b)
  list(u = u, v = v, rho = rho, method = "ridge-CCA")
}

# ============================================================================
#  5. 诊断函数
# ============================================================================
diag_signal_strength <- function(sigma_zeta, type, w_scale = 1.5) {
  if (type == "linear") return(1.0)
  if (type == "sin") {
    s <- sigma_zeta * w_scale
    num <- s * exp(-s^2 / 2)
    den <- sqrt((1 - exp(-2 * s^2)) / 2)
    return(ifelse(is.finite(den) && den > 0, num / den, NA_real_))
  }
  if (type %in% c("exp", "tanh_sat", "rbf", "multicluster", "interaction", "cos")) {
    return(0.0)
  }
  NA_real_
}

diag_oracle <- function(X, Y, w_x, w_y) {
  a <- as.vector(X %*% w_x); b <- as.vector(Y %*% w_y)
  if (stats::sd(a) < 1e-12 || stats::sd(b) < 1e-12) return(NA_real_)
  cor(a, b)
}

rho_te_kernel <- function(X_te, Y_te, u, v, sigma) {
  kx <- exp(-pmax(rowSums(X_te^2) - 2 * as.vector(X_te %*% u) + sum(u^2), 0) / (2 * sigma^2))
  ky <- exp(-pmax(rowSums(Y_te^2) - 2 * as.vector(Y_te %*% v) + sum(v^2), 0) / (2 * sigma^2))
  if (stats::sd(kx) < 1e-12 || stats::sd(ky) < 1e-12) return(NA_real_)
  cor(kx, ky)
}

cv_two_stage_kernel <- function(X, Y, u, v, folds, sigma) {
  cors <- numeric(length(folds))
  for (m in seq_along(folds)) {
    te <- folds[[m]]
    tr <- setdiff(seq_len(nrow(X)), te)
    sx <- which(abs(u) > 1e-8); sy <- which(abs(v) > 1e-8)
    if (length(sx) < 1 || length(sy) < 1) { cors[m] <- NA; next }
    Xtr <- X[tr, sx, drop = FALSE]; Ytr <- Y[tr, sy, drop = FALSE]
    Xte <- X[te, sx, drop = FALSE]; Yte <- Y[te, sy, drop = FALSE]
    C <- crossprod(Xtr, Ytr)
    s <- tryCatch(svd(C, nu = 1, nv = 1), error = function(e) NULL)
    if (is.null(s)) { cors[m] <- NA; next }
    uu <- s$u[, 1]; vv <- s$v[, 1]
    if (sum(uu * u[sx]) < 0) uu <- -uu
    if (sum(vv * v[sy]) < 0) vv <- -vv
    cors[m] <- rho_te_kernel(Xte, Yte, uu, vv, sigma)
  }
  if (all(is.na(cors))) return(NA_real_)
  mean(cors, na.rm = TRUE)
}

diag_kernel <- function(X, u, sigma) {
  d2 <- pmax(rowSums(X^2) - 2 * as.vector(X %*% u) + sum(u^2), 0)
  k  <- exp(-d2 / (2 * sigma^2))
  proj <- as.vector(X %*% u)
  cc <- if (stats::sd(k) < 1e-12 || stats::sd(proj) < 1e-12) NA_real_ else cor(k, proj)
  c(kernel_min = min(k), kernel_max = max(k),
    kernel_cv = if (mean(k) > 0) stats::sd(k) / mean(k) else NA_real_,
    corr_k_Xu = cc)
}

# ============================================================================
#  6. 主设置
# ============================================================================
n_sim     <- if (TEST_MODE) 2 else 50
n         <- if (TEST_MODE) 120 else 500
sigma_eps <- 1.0

L1_T_GRID <- c(0.06, 0.09, 0.13, 0.18, 0.25, 0.35)
make_lambda1_grid <- function(p) L1_T_GRID / sqrt(p)
SCALE_L1_BY_P <- TRUE

lambda1_grid <- c(0.005, 0.008, 0.01, 0.015, 0.02, 0.03)
lambda2_grid <- c(0, 0.05, 0.1, 0.2, 0.4, 0.8)
N_SIGMA      <- 3L
if (TEST_MODE) {
  lambda1_grid <- c(0.01, 0.02)
  lambda2_grid <- c(0, 0.2)
}

SIGNAL_SCALE <- 1L

SIGMA_ZETA_SIN          <- 2.0
SIGMA_ZETA_EXP          <- 0.8
SIGMA_ZETA_TANH         <- 3.0
SIGMA_ZETA_RBF          <- 1.5
SIGMA_ZETA_MULTICLUSTER <- 1.5
SIGMA_ZETA_INT          <- 1.0

ALGS    <- c("CCA", "sCCA", "ssCCA", "KCCA", "ssKCCA")
METRICS <- c("Test_rho", "TPR_x", "FPR_x", "MCC_x", "TPR_y", "FPR_y", "MCC_y", "NSEL_x", "NSEL_y")
MAXIT    <- if (TEST_MODE) 40L else 300L
NRESTART <- if (TEST_MODE) 1L else 3L

scenarios <- list(
  S1_Nonlinear = list(name = "S1: A1, A2",
                      params = list(
                        A1 = list(sigma_zeta = 4, w_x_type = "equal", cluster_sizes = c(10), p = 100, q = 100),
                        A2 = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(10), p = 100, q = 100))),
  S2_HighDim = list(name = "S2: B1, B2",
                    params = list(
                      B1 = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(10), p = 200, q = 200),
                      B2 = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(10), p = 400, q = 400))),
  S3_Tree = list(name = "S3: C1, C2",
                 params = list(
                   C1 = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(5, 5),    p = 100, q = 100),
                   C2 = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(3, 4, 4), p = 100, q = 100))),
  S4_Coeff = list(name = "S4: D1, D2",
                  params = list(
                    D1 = list(sigma_zeta = 5, w_x_type = "increasing", cluster_sizes = c(10), p = 100, q = 100),
                    D2 = list(sigma_zeta = 5, w_x_type = "opposite",   cluster_sizes = c(10), p = 100, q = 100))),
  S5_Noise = list(name = "S5: E, F",
                  params = list(
                    E = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(10), p = 100, q = 100, noise = "correlated"),
                    F = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(10), p = 100, q = 100, count = TRUE))),
  S6_Multidir = list(name = "S6: G, H",
                     params = list(
                       G = list(sigma_zeta = 5, w_x_type = "equal",   cluster_sizes = c(5, 5), p = 100, q = 100, multidir = TRUE, w2 = "opposite"),
                       H = list(sigma_zeta = 5, w_x_type = "misspec", cluster_sizes = c(5, 5), p = 100, q = 100, multidir = TRUE, w2 = "equal")))
)

if (TEST_MODE) {
  scenarios <- list(
    S1_Nonlinear = list(name = "S1 (test)",
                        params = list(
                          A1 = list(sigma_zeta = 4, w_x_type = "equal", cluster_sizes = c(10), p = 30, q = 30))),
    S3_Tree = list(name = "S3 (test)",
                   params = list(
                     C1 = list(sigma_zeta = 5, w_x_type = "equal", cluster_sizes = c(5, 5), p = 30, q = 30))))
}

# ============================================================================
#  7. 展平场景
# ============================================================================
sub_list <- list()
for (sc_name in names(scenarios)) {
  for (sub_name in names(scenarios[[sc_name]]$params)) {
    pr <- scenarios[[sc_name]]$params[[sub_name]]
    assoc_set <- if (!is.null(pr$multidir) && pr$multidir) { "native"
    } else if (LINEAR_ONLY) { "linear" } else {
      c("sin", "multicluster", "linear")
    }
    for (a in assoc_set) {
      sub_list[[length(sub_list) + 1]] <- list(
        sc = sc_name, sub = sub_name, pr = pr, assoc = a, w = scen_weight(pr$p),
        idx = length(sub_list) + 1L)
    }
  }
}
n_sub      <- length(sub_list)
total_sims <- n_sub * n_sim
total_w    <- sum(vapply(sub_list, function(x) x$w, numeric(1))) * n_sim
n_comb_sskcca <- length(lambda1_grid) * length(lambda2_grid) * N_SIGMA
n_comb_sscca  <- length(lambda1_grid) * length(lambda2_grid)
n_comb_scca   <- length(lambda1_grid)

cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(" 12.R version: Route A + boxplot + ROC + other plots (English labels)\n")
cat("   Modification: output dir -> R-20261126-simul-图片分辨率3\n")
cat(paste(rep("=", 78), collapse = ""), "\n")
cat(sprintf("  Mode              : %s\n", if (TEST_MODE) "TEST" else if (LINEAR_ONLY) "LINEAR ONLY" else "sin + multicluster + linear + native"))
cat(sprintf("  Sample size n     : %d\n", n))
cat(sprintf("  Replications      : %d\n", n_sim))
cat(sprintf("  Sub-scenarios     : %d  (total sim = %d)\n", n_sub, total_sims))
cat(sprintf("  Methods           : %s\n", paste(ALGS, collapse = ", ")))
cat(sprintf("  lambda1 grid      : %s\n", paste(lambda1_grid, collapse = ", ")))
cat(sprintf("  Signal scale      : %d\n", SIGNAL_SCALE))
cat(sprintf("  Grid combinations : ssKCCA = %d, ssCCA = %d, sCCA = %d\n", n_comb_sskcca, n_comb_sscca, n_comb_scca))
cat(sprintf("  Start time        : %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
cat(paste(rep("=", 78), collapse = ""), "\n\n")

prog_init(total_w, total_sims)
T_GLOBAL <- Sys.time()

# ============================================================================
#  8. 并行主循环
# ============================================================================
run_subscenario <- function(item, prog_file) {
  all_rows <- list(); diag_rows <- list(); final_results <- list()
  raw_rows <- list(); hyperparam_rows <- list(); roc_rows <- list(); health_rows <- list()
  console  <- character(0)
  say <- function(...) console[[length(console) + 1]] <<- paste0(...)
  
  sc_name  <- item$sc; sub_name <- item$sub; pr <- item$pr; assoc <- item$assoc
  p <- pr$p; q <- pr$q; cluster_sizes <- pr$cluster_sizes
  
  if (assoc == "multicluster") {
    p_signal <- 20
    q_signal <- 10
    cluster_sizes_eff <- c(10, 10)
  } else {
    p_signal <- SIGNAL_SCALE * sum(cluster_sizes)
    q_signal <- p_signal
    cluster_sizes_eff <- cluster_sizes
  }
  if (p_signal > p) stop(sprintf("p_signal(%d) > p(%d)，请调小 SIGNAL_SCALE", p_signal, p))
  
  roc_add <- function(sc, md, assoc, sim, meth, l1, l2, sg, ratio, thr_rank, mx) {
    roc_rows[[length(roc_rows) + 1]] <<- data.frame(
      Scenario = sc, Model = md, Assoc = assoc, Sim = sim,
      Method = meth, lambda1 = l1, lambda2 = l2, sigma = sg,
      sigma_ratio = ratio, thr_rank = thr_rank,
      FPR_x = mx["FPR"], TPR_x = mx["TPR"], MCC_x = mx["MCC"],
      stringsAsFactors = FALSE)
  }
  
  roc_mark <- length(roc_rows) + 1L
  
  a_type  <- if (assoc == "native") "linear" else assoc
  sz_eff <- switch(a_type,
                   sin          = SIGMA_ZETA_SIN,
                   multicluster = SIGMA_ZETA_MULTICLUSTER,
                   pr$sigma_zeta)
  orc     <- rep(NA_real_, n_sim)
  
  l1g <- if (SCALE_L1_BY_P) make_lambda1_grid(p) else lambda1_grid
  
  invisible(NULL)
  say(sprintf("[%d/%d] ==== %s / %s  [%s]  (p=q=%d, cluster=%s, p_signal=%d) ====\n",
              item$idx, N_SUB_TOTAL, sc_name, sub_name, assoc, p,
              paste(cluster_sizes_eff, collapse = "+"), p_signal))
  
  if (assoc != "native") {
    th <- diag_signal_strength(sz_eff, assoc)
    say(sprintf("   diag Corr(zeta, f(zeta)): theoretical marginal = %.3e  (sigma_zeta = %g, f = %s)\n",
                th, sz_eff, assoc))
  }
  T_SUB <- Sys.time()
  
  tree_info <- build_tree_and_laplacian(p, cluster_sizes_eff, seed = 123)
  L <- tree_info$L
  
  res_arr <- array(NA_real_, dim = c(n_sim, length(ALGS), length(METRICS)), dimnames = list(NULL, ALGS, METRICS))
  lam2_pick <- matrix(NA_real_, n_sim, 2, dimnames = list(NULL, c("ssCCA", "ssKCCA")))
  lam1_pick <- matrix(NA_real_, n_sim, 3, dimnames = list(NULL, c("sCCA", "ssCCA", "ssKCCA")))
  sig_emp <- rep(NA_real_, n_sim)
  kdiag   <- matrix(NA_real_, n_sim, 4, dimnames = list(NULL, c("kmin", "kmax", "kcv", "corr_k_Xu")))
  
  for (sim in seq_len(n_sim)) {
    seed_now <- 456 + item$idx * 100 + sim
    
    tryCatch({
      
      if (a_type == "multicluster") {
        dat <- simulate_multicluster_data(n, p, q, sz_eff, sigma_eps, sigma_eps, seed = seed_now)
      } else if (!is.null(pr$noise) && pr$noise == "correlated") {
        dat <- simulate_sin_correlated_noise(n, p, q, p_signal, q_signal, sz_eff, sigma_eps, sigma_eps, rho = 0.4, association_type = a_type, seed = seed_now, cluster_sizes = cluster_sizes_eff)
      } else if (!is.null(pr$count) && pr$count) {
        dat <- simulate_sin_count_data(n, p, q, p_signal, q_signal, sz_eff, sigma_x = 0.4, sigma_y = sigma_eps, association_type = a_type, seed = seed_now, cluster_sizes = cluster_sizes_eff)
      } else if (!is.null(pr$multidir) && pr$multidir) {
        dat <- simulate_sin_multidir(n, p, q, p_signal, q_signal, sz_eff, sigma_eps, sigma_eps, w1_type = pr$w_x_type, w2_type = pr$w2, seed = seed_now, cluster_sizes = cluster_sizes_eff)
      } else {
        dat <- simulate_sin_data(n, p, q, p_signal, q_signal, sz_eff, sigma_eps, sigma_eps, w_x_type = pr$w_x_type, w_y_type = "increasing", association_type = a_type, seed = seed_now, cluster_sizes = cluster_sizes_eff)
      }
      
      X <- dat$X; Y <- dat$Y; w_x_true <- dat$w_x_true; w_y_true <- dat$w_y_true
      
      if (!is.null(dat$f_z) && is.matrix(dat$f_z)) {
        sig_emp[sim] <- mean(sapply(seq_len(ncol(dat$f_z)), function(j) {
          if (abs(w_y_true[j]) > 1e-8) cor(dat$z, dat$f_z[, j]) else NA_real_
        }), na.rm = TRUE)
      } else if (!is.null(dat$f_z)) { sig_emp[sim] <- cor(dat$z, dat$f_z) } else { sig_emp[sim] <- NA_real_ }
      
      set.seed(123 + sim)
      n_tot  <- nrow(X); tr_idx <- sample(n_tot, size = floor(0.8 * n_tot)); te_idx <- setdiff(seq_len(n_tot), tr_idx)
      X_tr <- X[tr_idx, , drop = FALSE]; Y_tr <- Y[tr_idx, , drop = FALSE]
      X_te <- X[te_idx, , drop = FALSE]; Y_te <- Y[te_idx, , drop = FALSE]
      folds <- make_folds(nrow(X_tr), M = 5)
      
      sig_med <- function(M) {
        ix <- sample(min(nrow(M), 200)); dd <- as.numeric(dist(M[ix, , drop = FALSE]))
        sqrt(max(median(dd^2), 1e-8) / 2)
      }
      sg_base    <- mean(c(sig_med(X_tr), sig_med(Y_tr)))
      sigma_grid <- sg_base * c(0.5, 1, 2)
      sigma_ratio_grid <- c(0.5, 1, 2)
      
      fill <- function(alg, u, v, l1 = NA, l2_sscca = NA, l2_sskcca = NA, sigma_eval = NA) {
        if (is.null(u) || is.null(v)) return(invisible(NULL))
        mx <- calc_metrics(w_x_true, u); my <- calc_metrics(w_y_true, v)
        rho_te <- if (!is.na(sigma_eval)) {
          rho_te_kernel(X_te, Y_te, u, v, sigma_eval)
        } else {
          tryCatch(cor(X_te %*% u, Y_te %*% v), error = function(e) NA_real_)
        }
        res_arr[sim, alg, ] <<- c(rho_te, mx["TPR"], mx["FPR"], mx["MCC"], my["TPR"], my["FPR"], my["MCC"], sum(abs(u) > 1e-8), sum(abs(v) > 1e-8))
        if (!is.na(l1) && alg == "sCCA") lam1_pick[sim, "sCCA"] <<- l1
        if (!is.na(l1) && alg == "ssCCA") lam1_pick[sim, "ssCCA"] <<- l1
        if (!is.na(l1) && alg == "ssKCCA") lam1_pick[sim, "ssKCCA"] <<- l1
        if (!is.na(l2_sscca)) lam2_pick[sim, "ssCCA"] <<- l2_sscca
        if (!is.na(l2_sskcca)) lam2_pick[sim, "ssKCCA"] <<- l2_sskcca
        invisible(NULL)
      }
      
      # ---- 方法1: CCA ----
      r_cca <- run_standard_CCA(X_tr, Y_tr); fill("CCA", r_cca$u, r_cca$v)
      if (!is.null(r_cca$u)) {
        rp <- roc_from_loadings(r_cca$u, w_x_true)
        if (!is.null(rp)) for (i in seq_len(nrow(rp))) {
          roc_add(sc_name, sub_name, assoc, sim, "CCA", -1, -1, NA_real_, -1, rp$thr_rank[i],
                  c(TPR = rp$TPR_x[i], FPR = rp$FPR_x[i], MCC = rp$MCC_x[i]))
        }
      }
      
      # ---- 方法2: sCCA ----
      best_sc <- -Inf; best_u <- NULL; best_v <- NULL; best_l1 <- NA
      gi <- 0L
      for (l1 in l1g) {
        gi <- gi + 1L
        fit <- grad_lin_cca(X_tr, Y_tr, L = NULL, lambda1 = l1, lambda2 = 0, max_iter = MAXIT, n_restarts = NRESTART,
                            seed = seed_now * 1e5 + gi)
        if (is.null(fit$u)) next
        mx_roc <- calc_metrics(w_x_true, fit$u)
        roc_add(sc_name, sub_name, assoc, sim, "sCCA", l1, 0, NA_real_, -1, -1, mx_roc)
        sc <- cv_two_stage(X_tr, Y_tr, fit$u, fit$v, folds); if (is.na(sc)) next
        if (sc > best_sc) { best_sc <- sc; best_u <- fit$u; best_v <- fit$v; best_l1 <- l1 }
      }
      fill("sCCA", best_u, best_v, l1 = best_l1)
      
      # ---- 方法3: ssCCA ----
      best_sc <- -Inf; best_u <- NULL; best_v <- NULL; best_l1 <- NA; best_l2 <- NA
      gi <- 0L
      for (l1 in l1g) {
        for (l2 in lambda2_grid) {
          gi <- gi + 1L
          fit <- grad_lin_cca(X_tr, Y_tr, L = L, lambda1 = l1, lambda2 = l2, max_iter = MAXIT, n_restarts = NRESTART,
                              seed = seed_now * 1e5 + 1000L + gi)
          if (is.null(fit$u)) next
          mx_roc <- calc_metrics(w_x_true, fit$u)
          roc_add(sc_name, sub_name, assoc, sim, "ssCCA", l1, l2, NA_real_, -1, -1, mx_roc)
          sc <- cv_two_stage(X_tr, Y_tr, fit$u, fit$v, folds); if (is.na(sc)) next
          if (sc > best_sc) { best_sc <- sc; best_u <- fit$u; best_v <- fit$v; best_l1 <- l1; best_l2 <- l2 }
        }
      }
      fill("ssCCA", best_u, best_v, l1 = best_l1, l2_sscca = best_l2)
      
      # ---- 方法4: KCCA ----
      fit_kcca <- grad_kcca_standard(X_tr, Y_tr, sigma = sg_base, max_iter = MAXIT, n_restarts = NRESTART,
                                     seed = seed_now * 1e5 + 2000L)
      if (!is.null(fit_kcca$u)) {
        orc[sim] <- diag_oracle(X_tr, Y_tr, w_x_true, w_y_true)
      }
      fill_kcca_sigma <- sg_base
      fill("KCCA", fit_kcca$u, fit_kcca$v, sigma_eval = fill_kcca_sigma)
      if (!is.null(fit_kcca$u)) {
        rp <- roc_from_loadings(fit_kcca$u, w_x_true)
        if (!is.null(rp)) for (i in seq_len(nrow(rp))) {
          roc_add(sc_name, sub_name, assoc, sim, "KCCA", -1, -1, sg_base, 1, rp$thr_rank[i],
                  c(TPR = rp$TPR_x[i], FPR = rp$FPR_x[i], MCC = rp$MCC_x[i]))
        }
      }
      
      # ---- 方法5: ssKCCA ----
      best_sc <- -Inf; best_u <- NULL; best_v <- NULL; best_l1 <- NA; best_l2 <- NA; best_sg <- NA
      gi <- 0L
      for (l1 in l1g) {
        for (l2 in lambda2_grid) {
          for (j in seq_along(sigma_grid)) {
            sg <- sigma_grid[j]
            gi <- gi + 1L
            fit <- grad_kcca_gaussian(X_tr, Y_tr, L, lambda1 = l1, lambda2 = l2, sigma = sg, max_iter = MAXIT, n_restarts = NRESTART,
                                      seed = seed_now * 1e5 + 3000L + gi)
            if (is.null(fit$u)) next
            mx_roc <- calc_metrics(w_x_true, fit$u)
            roc_add(sc_name, sub_name, assoc, sim, "ssKCCA", l1, l2, sg, sigma_ratio_grid[j], -1, mx_roc)
            sc <- cv_two_stage_kernel(X_tr, Y_tr, fit$u, fit$v, folds, sg); if (is.na(sc)) next
            if (sc > best_sc) { best_sc <- sc; best_u <- fit$u; best_v <- fit$v; best_l1 <- l1; best_l2 <- l2; best_sg <- sg }
          }
        }
      }
      fill("ssKCCA", best_u, best_v, l1 = best_l1, l2_sskcca = best_l2, sigma_eval = best_sg)
      if (!is.null(best_u) && !is.na(best_sg)) { kdiag[sim, ] <- diag_kernel(X_tr, best_u, best_sg) }
      
      for (alg in ALGS) {
        for (m in METRICS) {
          raw_rows[[length(raw_rows) + 1]] <- data.frame(
            Scenario = sc_name, Model = sub_name, Assoc = assoc, Sim = sim, Method = alg, Metric = m, Value = res_arr[sim, alg, m])
        }
      }
      
      lab_l2 <- if (is.na(best_l2)) "NA" else sprintf("%.2f", best_l2)
      cat(sprintf("%s | %s/%s/%s | sim %d/%d | L2=%s\n", format(Sys.time(), "%H:%M:%S"),
                  sc_name, sub_name, assoc, sim, n_sim, lab_l2),
          file = prog_file, append = TRUE)
      
    }, error = function(e) {
      cat(sprintf("ERROR %s/%s/%s sim %d: %s\n", sc_name, sub_name, assoc, sim, e$message),
          file = prog_file, append = TRUE)
    })  # end tryCatch
  } # end sim
  
  mu  <- apply(res_arr, c(2, 3), mean, na.rm = TRUE); sdd <- apply(res_arr, c(2, 3), sd, na.rm = TRUE)
  
  for (sim in seq_len(n_sim)) {
    hyperparam_rows[[length(hyperparam_rows) + 1]] <- data.frame(
      Scenario = sc_name, Model = sub_name, Assoc = assoc, Sim = sim,
      sCCA_lambda1 = lam1_pick[sim, "sCCA"], ssCCA_lambda1 = lam1_pick[sim, "ssCCA"], ssCCA_lambda2 = lam2_pick[sim, "ssCCA"],
      ssKCCA_lambda1 = lam1_pick[sim, "ssKCCA"], ssKCCA_lambda2 = lam2_pick[sim, "ssKCCA"], stringsAsFactors = FALSE)
  }
  
  invisible(NULL)
  say(sprintf("\n  >>> %s / %s [%s]  (%d sims, elapsed %s)  mean(SD)\n", sc_name, sub_name, assoc, n_sim, fmt_dur(as.numeric(difftime(Sys.time(), T_SUB, units = "secs")))))
  say(sprintf("  %-10s %-16s %-16s %-16s %-16s %-10s\n", "Method", "Test_rho", "TPR_x", "FPR_x", "MCC_x", "NSEL_x"))
  say(paste0("  ", paste(rep("-", 88), collapse = "")))
  for (alg in ALGS) {
    say(sprintf("  %-10s %-16s %-16s %-16s %-16s %-10s\n", alg,
                sprintf("%.3f (%.3f)", mu[alg, "Test_rho"], sdd[alg, "Test_rho"]),
                sprintf("%.3f (%.3f)", mu[alg, "TPR_x"],    sdd[alg, "TPR_x"]),
                sprintf("%.3f (%.3f)", mu[alg, "FPR_x"],    sdd[alg, "FPR_x"]),
                sprintf("%.3f (%.3f)", mu[alg, "MCC_x"],    sdd[alg, "MCC_x"]),
                sprintf("%.1f", mu[alg, "NSEL_x"])))
  }
  say(sprintf("  diag: Corr(zeta, f(w^T z)) marginal = %.3e | oracle projection corr = %.3f | corr(k, Xu) = %.3f | kernel CV = %.3e\n",
              mean(sig_emp, na.rm = TRUE), mean(orc, na.rm = TRUE),
              mean(kdiag[, "corr_k_Xu"], na.rm = TRUE), mean(kdiag[, "kcv"], na.rm = TRUE)))
  if (mean(orc, na.rm = TRUE) < 0.7) {
    say(sprintf("   [WARN] oracle projection corr %.3f < 0.7: signal is weak, MCC of all methods will be low\n",
                mean(orc, na.rm = TRUE)))
  }
  if (!is.null(dat$zero_prop)) { say(sprintf("  Model F zero proportion = %.1f%%  (paper ~20%%)\n", 100 * dat$zero_prop)) }
  say(sprintf("   [CV-selected lambda2] ssCCA: mean=%.3f, zero-ratio=%.0f%% | ssKCCA: mean=%.3f, zero-ratio=%.0f%%\n",
              mean(lam2_pick[, "ssCCA"], na.rm = TRUE), 100 * mean(lam2_pick[, "ssCCA"] == 0, na.rm = TRUE),
              mean(lam2_pick[, "ssKCCA"], na.rm = TRUE), 100 * mean(lam2_pick[, "ssKCCA"] == 0, na.rm = TRUE)))
  
  if (length(roc_rows) >= roc_mark) {
    rs <- do.call(rbind, roc_rows[roc_mark:length(roc_rows)])
    rs <- rs[rs$Method %in% c("sCCA", "ssCCA", "ssKCCA"), , drop = FALSE]
    if (nrow(rs) > 0) {
      cat("   [health] valid intermediate ratio (0<FPR<1) -- below 0.5 means collapse:\n")
      for (mth in c("sCCA", "ssCCA", "ssKCCA")) {
        rsm <- rs[rs$Method == mth, , drop = FALSE]
        if (nrow(rsm) == 0) next
        tt <- tapply(rsm$FPR_x, rsm$lambda1, function(z) mean(z > 0 & z < 1))
        say(sprintf("     %-7s: %s\n", mth,
                    paste(sprintf("l1=%.3f:%.2f", as.numeric(names(tt)), as.numeric(tt)), collapse = "  ")))
        for (nm in names(tt)) {
          health_rows[[length(health_rows) + 1]] <- data.frame(
            Scenario = sc_name, Model = sub_name, Assoc = assoc, Method = mth,
            lambda1 = as.numeric(nm), middle_ratio = as.numeric(tt[[nm]]),
            mean_FPR = mean(rsm$FPR_x[as.numeric(rsm$lambda1) == as.numeric(nm)]),
            mean_TPR = mean(rsm$TPR_x[as.numeric(rsm$lambda1) == as.numeric(nm)]),
            stringsAsFactors = FALSE)
        }
      }
    }
  }
  
  final_results[[paste(sc_name, sub_name, assoc, sep = "|")]] <- list(mean = mu, sd = sdd, raw = res_arr, lambda2 = lam2_pick)
  
  for (alg in ALGS) {
    all_rows[[length(all_rows) + 1]] <- data.frame(
      Assoc = assoc, Scenario = sc_name, Model = sub_name, Method = alg,
      Test_rho = mu[alg, "Test_rho"], Test_rho_sd = sdd[alg, "Test_rho"],
      TPR_x = mu[alg, "TPR_x"], TPR_x_sd = sdd[alg, "TPR_x"],
      FPR_x = mu[alg, "FPR_x"], FPR_x_sd = sdd[alg, "FPR_x"],
      MCC_x = mu[alg, "MCC_x"], MCC_x_sd = sdd[alg, "MCC_x"],
      TPR_y = mu[alg, "TPR_y"], TPR_y_sd = sdd[alg, "TPR_y"],
      FPR_y = mu[alg, "FPR_y"], FPR_y_sd = sdd[alg, "FPR_y"],
      MCC_y = mu[alg, "MCC_y"], MCC_y_sd = sdd[alg, "MCC_y"],
      NSEL_x = mu[alg, "NSEL_x"], NSEL_y = mu[alg, "NSEL_y"],
      SigCorr_emp = mean(sig_emp, na.rm = TRUE), Corr_k_Xu = mean(kdiag[, "corr_k_Xu"], na.rm = TRUE), stringsAsFactors = FALSE)
  }
  diag_rows[[length(diag_rows) + 1]] <- data.frame(
    Assoc = assoc, Scenario = sc_name, Model = sub_name, Sigma_zeta = pr$sigma_zeta,
    SigCorr_theory = if (assoc == "native") 1.0 else diag_signal_strength(pr$sigma_zeta, assoc),
    SigCorr_emp = mean(sig_emp, na.rm = TRUE), Corr_k_Xu = mean(kdiag[, "corr_k_Xu"], na.rm = TRUE),
    Kernel_cv = mean(kdiag[, "kcv"], na.rm = TRUE),
    Oracle_corr = mean(orc, na.rm = TRUE),
    Sigma_zeta_used = sz_eff, stringsAsFactors = FALSE)
  
  roc_file <- sprintf("12_rocpart_%s_%s_%s.csv", sc_name, sub_name, assoc)
  if (length(roc_rows) > 0) {
    write.csv(do.call(rbind, roc_rows), roc_file, row.names = FALSE)
  }
  
  list(key = paste(sc_name, sub_name, assoc, sep = "|"),
       all_rows = if (length(all_rows)) do.call(rbind, all_rows) else NULL,
       diag_rows = if (length(diag_rows)) do.call(rbind, diag_rows) else NULL,
       raw_rows = if (length(raw_rows)) do.call(rbind, raw_rows) else NULL,
       hyperparam_rows = if (length(hyperparam_rows)) do.call(rbind, hyperparam_rows) else NULL,
       health_rows = if (length(health_rows)) do.call(rbind, health_rows) else NULL,
       roc_file = roc_file,
       final = list(mean = mu, sd = sdd, raw = res_arr, lambda2 = lam2_pick),
       console = console)
}


# ============================================================================
#  8. 并行主循环（Windows 版：makeCluster + parLapplyLB）
# ============================================================================
ord_idx <- order(vapply(sub_list, function(x) -x$pr$p, numeric(1)))
sub_list <- sub_list[ord_idx]
chunks   <- split(seq_len(n_sub), ceiling(seq_len(n_sub) / N_WORKERS))

cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(sprintf(" Parallel mode: Windows makeCluster, %d workers (physical cores %d)\n",
            N_WORKERS, detectCores(logical = FALSE)))
cat(sprintf(" %d tasks, %d rounds\n", n_sub, length(chunks)))
cat(" Real-time log: 12_progress.log\n")
cat(paste(rep("=", 78), collapse = ""), "\n\n")

PROG_FILE <- "12_progress.log"
cat("", file = PROG_FILE)

cat("\n Starting worker cluster and exporting functions/variables...\n")
cl <- makeCluster(N_WORKERS)
clusterSetRNGStream(cl, 999)

N_SUB_TOTAL <- n_sub
EXP_VARS <- c("n_sim", "n", "sigma_eps", "lambda1_grid", "lambda2_grid", "N_SIGMA",
              "SIGNAL_SCALE", "ALGS", "METRICS", "MAXIT", "NRESTART", "TEST_MODE", "NO_CR",
              "SIGMA_ZETA_SIN", "SIGMA_ZETA_MULTICLUSTER",
              "L1_T_GRID", "SCALE_L1_BY_P", "lambda1_grid",
              "sub_list", "N_SUB_TOTAL")
EXP_FUNS <- c("fmt_dur", "rdirichlet", "soft", "col_std", "calc_metrics",
              "roc_from_loadings", "make_folds", "cv_two_stage",
              "build_tree_and_laplacian", "make_cluster_assign",
              "f_transform_elementwise", "simulate_sin_data",
              "simulate_sin_count_data", "simulate_sin_correlated_noise",
              "simulate_sin_multidir",
              "simulate_multicluster_data",
              "simulate_interaction_data",
              "grad_kcca_gaussian", "grad_lin_cca",
              "grad_kcca_standard", "run_standard_CCA",
              "diag_signal_strength", "diag_kernel", "diag_oracle",
              "rho_te_kernel", "cv_two_stage_kernel", "make_lambda1_grid",
              "run_subscenario")
clusterExport(cl, c(EXP_VARS, EXP_FUNS))
cat(sprintf(" Exported %d variables + %d functions\n\n", length(EXP_VARS), length(EXP_FUNS)))

T_GLOBAL  <- Sys.time()
res_chunks <- list()
n_done <- 0L
for (ci in seq_along(chunks)) {
  idx <- chunks[[ci]]
  t0 <- Sys.time()
  res_chunks[[ci]] <- parLapplyLB(cl, sub_list[idx], run_subscenario,
                                  prog_file = PROG_FILE)
  n_done <- n_done + length(idx)
  el  <- as.numeric(difftime(Sys.time(), T_GLOBAL, units = "secs"))
  rate <- n_done / el
  remain <- if (rate > 0) (n_sub - n_done) / rate else NA_real_
  cat(sprintf("  [round %d/%d] done %d/%d sub-scenarios | elapsed %s | remain %s | ETA %s\n",
              ci, length(chunks), n_done, n_sub, fmt_dur(el), fmt_dur(remain),
              if (is.na(remain)) "--:--" else format(Sys.time() + remain, "%H:%M:%S")))
  flush.console()
}
stopCluster(cl)
cat("\n Worker cluster closed\n")

# ---------- 合并各 worker 结果 ----------
cat("\n Merging worker results...\n")
res_all <- do.call(c, res_chunks)

merge_df <- function(fld) {
  parts <- Filter(Negate(is.null), lapply(res_all, function(z) z[[fld]]))
  if (length(parts) == 0) NULL else do.call(rbind, parts)
}
all_rows        <- merge_df("all_rows")
diag_rows       <- merge_df("diag_rows")
raw_rows        <- merge_df("raw_rows")
hyperparam_rows <- merge_df("hyperparam_rows")
health_rows     <- merge_df("health_rows")

final_results <- list()
for (z in res_all) final_results[[z$key]] <- z$final

roc_files <- vapply(res_all, function(z) z$roc_file, character(1))
roc_files <- roc_files[file.exists(roc_files)]
roc_out <- NULL
if (length(roc_files) > 0) {
  roc_out <- do.call(rbind, lapply(roc_files, function(f)
    read.csv(f, stringsAsFactors = FALSE)))
  unlink(roc_files)
  cat(sprintf(" Merged %d ROC shards -> %d rows\n", length(roc_files), nrow(roc_out)))
}

writeLines(unlist(lapply(res_all, function(z) z$console)), "12_worker_logs.txt")
cat(" Worker diagnostic log written: 12_worker_logs.txt\n")
cat("   (per-subscenario method comparison tables and health check)\n")

# ============================================================================
#  9. 输出
# ============================================================================
cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(" Summarizing and saving results...\n")
cat(paste(rep("=", 78), collapse = ""), "\n\n")

out  <- as.data.frame(all_rows); dg   <- as.data.frame(diag_rows)
write.csv(out, "12_summary.csv", row.names = FALSE)
write.csv(dg,  "12_diag.csv",   row.names = FALSE)

if (!is.null(raw_rows) && nrow(raw_rows) > 0) {
  raw_out <- raw_rows; write.csv(raw_out, "12_raw.csv", row.names = FALSE)
  cat(" Raw simulation data saved (12_raw.csv)\n")
}
if (!is.null(hyperparam_rows) && nrow(hyperparam_rows) > 0) {
  hyper_out <- hyperparam_rows; write.csv(hyper_out, "12_hyperparams.csv", row.names = FALSE)
  cat(" Hyperparameter selection saved (12_hyperparams.csv)\n")
}
if (!is.null(roc_out) && nrow(roc_out) > 0) {
  write.csv(roc_out, "12_roc_data.csv", row.names = FALSE)
  cat(" ROC data saved (12_roc_data.csv)\n")
}
if (!is.null(health_rows) && nrow(health_rows) > 0) {
  health_out <- health_rows; write.csv(health_out, "12_health.csv", row.names = FALSE)
  cat(" Algorithm health metrics saved (12_health.csv)\n")
}

# ============================================================================
#  10. 绘图（英文标签，600 dpi）
# ============================================================================
cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(" Plotting...\n")
cat(paste(rep("=", 78), collapse = ""), "\n\n")

HAS_GGPLOT2 <- requireNamespace("ggplot2", quietly = TRUE)
if (!HAS_GGPLOT2) {
  cat(" Warning: ggplot2 not installed, plotting skipped. Run install.packages('ggplot2').\n")
} else {
  suppressWarnings(suppressMessages(library(ggplot2)))
  
  raw_df <- as.data.frame(raw_rows)
  
  # ---- 图1：箱线图（MCC_x）—— 已拆分为两张图 ----
  mcc_df <- raw_df[raw_df$Metric == "MCC_x", ]
  mcc_df$Method <- factor(mcc_df$Method, levels = ALGS)
  
  # 1. sin 场景
  mcc_sin <- subset(mcc_df, Assoc == "sin")
  p1_sin <- ggplot(mcc_sin, aes(x = Method, y = Value, fill = Method)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
    facet_wrap(~ Scenario + Model, scales = "free_y", ncol = 4) +
    theme_bw(base_size = 11) +
    labs(title = paste0("MCC_x Distribution - Sin Scenarios (", n_sim, " sims)"),
         y = "MCC_x", x = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
  ggsave("12_boxplot_MCC_sin.png", p1_sin, width = 14, height = 9, dpi = 600)
  cat(" Saved 12_boxplot_MCC_sin.png\n")
  
  # 2. multicluster 场景
  mcc_multi <- subset(mcc_df, Assoc == "multicluster")
  p1_multi <- ggplot(mcc_multi, aes(x = Method, y = Value, fill = Method)) +
    geom_boxplot(outlier.size = 0.5, alpha = 0.8) +
    facet_wrap(~ Scenario + Model, scales = "free_y", ncol = 4) +
    theme_bw(base_size = 11) +
    labs(title = paste0("MCC_x Distribution - Multicluster Scenarios (", n_sim, " sims)"),
         y = "MCC_x", x = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
  ggsave("12_boxplot_MCC_multicluster.png", p1_multi, width = 14, height = 9, dpi = 600)
  cat(" Saved 12_boxplot_MCC_multicluster.png\n")
  
  # ---- 图2：箱线图（FPR_x） ----
  fpr_df <- raw_df[raw_df$Metric == "FPR_x", ]
  fpr_df$Method <- factor(fpr_df$Method, levels = ALGS)
  
  p2 <- ggplot(fpr_df, aes(x = Method, y = Value, fill = Method)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.8) +
    facet_wrap(~ Scenario + Model + Assoc, scales = "free_y", ncol = 4) +
    theme_bw(base_size = 10) +
    labs(title = paste0("FPR_x Distribution (", n_sim, " simulations)"),
         y = "FPR_x", x = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
  ggsave("12_boxplot_FPR_x.png", p2, width = 22, height = 16, dpi = 600)
  cat(" Saved 12_boxplot_FPR_x.png\n")
  
  # ---- 图3：NSEL_x 柱状图 ----
  nsel_df <- raw_df[raw_df$Metric == "NSEL_x", ]
  nsel_agg <- aggregate(Value ~ Scenario + Model + Assoc + Method, data = nsel_df, FUN = mean)
  nsel_agg$Method <- factor(nsel_agg$Method, levels = ALGS)
  
  p3 <- ggplot(nsel_agg, aes(x = Method, y = Value, fill = Method)) +
    geom_bar(stat = "identity", alpha = 0.8) +
    facet_wrap(~ Scenario + Model + Assoc, scales = "free_y", ncol = 4) +
    theme_bw(base_size = 10) +
    labs(title = "Number of Selected X Variables (NSEL_x)", y = "NSEL_x", x = "") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom")
  ggsave("12_nsel_bar.png", p3, width = 22, height = 16, dpi = 600)
  cat(" Saved 12_nsel_bar.png\n")
  
  # ---- 图4：lambda2 选择比例 ----
  if (!is.null(hyperparam_rows) && nrow(hyperparam_rows) > 0) {
    hp_df <- hyperparam_rows
    hp_df$SSCCA_L2_Zero <- as.numeric(hp_df$ssCCA_lambda2 == 0)
    hp_df$SSKCCA_L2_Zero <- as.numeric(hp_df$ssKCCA_lambda2 == 0)
    
    l2_agg <- aggregate(cbind(SSCCA_L2_Zero, SSKCCA_L2_Zero) ~ Scenario + Model + Assoc,
                        data = hp_df, FUN = mean)
    l2_long <- rbind(
      data.frame(l2_agg[, c("Scenario","Model","Assoc")], Method = "ssCCA",
                 ZeroRatio = l2_agg$SSCCA_L2_Zero),
      data.frame(l2_agg[, c("Scenario","Model","Assoc")], Method = "ssKCCA",
                 ZeroRatio = l2_agg$SSKCCA_L2_Zero)
    )
    
    p4 <- ggplot(l2_long, aes(x = Method, y = ZeroRatio, fill = Method)) +
      geom_bar(stat = "identity", alpha = 0.8) +
      facet_wrap(~ Scenario + Model + Assoc, ncol = 4) +
      theme_bw(base_size = 10) +
      labs(title = "Proportion of lambda2 = 0 selected by CV",
           y = "Proportion of lambda2 = 0", x = "") +
      ylim(0, 1) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "bottom")
    ggsave("12_lambda2_selection.png", p4, width = 22, height = 16, dpi = 600)
    cat(" Saved 12_lambda2_selection.png\n")
  }
  
  # ---- 图5：ROC 曲线（代表性场景，全部英文标签） ----
  if (!is.null(roc_out) && nrow(roc_out) > 0) {
    roc_df  <- roc_out
    roc_avg <- aggregate(cbind(FPR_x, TPR_x) ~ Scenario + Model + Assoc + Method +
                           lambda1 + lambda2 + sigma_ratio + thr_rank,
                         data = roc_df, FUN = mean)
    
    plot_scenarios <- list(
      list(sc = "S1_Nonlinear", md = "A1", ac = "sin",         title = "S1_A1 sin"),
      list(sc = "S1_Nonlinear", md = "A1", ac = "multicluster",title = "S1_A1 multicluster"),
      list(sc = "S6_Multidir",  md = "G",  ac = "native",      title = "S6_G native")
    )
    
    for (ps in plot_scenarios) {
      sub <- roc_avg[roc_avg$Scenario == ps$sc & roc_avg$Model == ps$md &
                       roc_avg$Assoc == ps$ac, , drop = FALSE]
      if (nrow(sub) == 0) next
      
      sparse_lin <- sub[sub$Method %in% c("sCCA", "ssCCA"), , drop = FALSE]
      sparse_ker <- sub[sub$Method == "ssKCCA" & sub$sigma_ratio == 1, , drop = FALSE]
      thresh <- sub[sub$Method %in% c("CCA", "KCCA"), , drop = FALSE]
      
      comb <- rbind(sparse_lin, sparse_ker, thresh)
      if (nrow(comb) == 0) next
      comb <- comb[order(comb$Method, comb$FPR_x, comb$TPR_x), , drop = FALSE]
      comb$Method <- factor(comb$Method, levels = ALGS)
      
      p5 <- ggplot(comb, aes(x = FPR_x, y = TPR_x, color = Method)) +
        geom_line(size = 0.8, alpha = 0.85) +
        geom_point(size = 1.2) +
        geom_abline(intercept = 0, slope = 1, linetype = "dotted", colour = "grey40") +
        theme_bw(base_size = 11) +
        labs(title = paste0("ROC curve - ", ps$title),
             subtitle = paste0(n_sim,
                               " repeated simulations | sparse methods = tuning path, CCA/KCCA = |loading| threshold path",
                               " | ssKCCA uses sigma = 1x median"),
             x = "FPR_x", y = "TPR_x") +
        coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
        theme(legend.position = "bottom")
      
      fname <- paste0("12_roc_", ps$md, "_", ps$ac, ".png")
      ggsave(fname, p5, width = 7, height = 6.5, dpi = 600)
      cat(paste0(" Saved ", fname, "\n"))
    }
  }
}

# ============================================================================
#  计算配对 t 检验的 p 值
# ============================================================================
cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(" Computing paired t-test p-values (ssKCCA vs others)...\n")
cat(paste(rep("=", 78), collapse = ""), "\n\n")

if (!is.null(raw_rows) && nrow(raw_rows) > 0) {
  raw_df <- raw_rows
  target_method <- "ssKCCA"
  compare_methods <- c("sCCA", "ssCCA", "CCA", "KCCA")
  unique_combos <- unique(raw_df[, c("Scenario", "Model", "Assoc", "Metric")])
  pval_list <- list()
  
  for (i in seq_len(nrow(unique_combos))) {
    sc <- unique_combos$Scenario[i]; md <- unique_combos$Model[i]
    ac <- unique_combos$Assoc[i]; mt <- unique_combos$Metric[i]
    val_target <- raw_df$Value[raw_df$Scenario == sc & raw_df$Model == md &
                                 raw_df$Assoc == ac & raw_df$Metric == mt &
                                 raw_df$Method == target_method]
    if (length(val_target) < 2) next
    for (comp in compare_methods) {
      val_comp <- raw_df$Value[raw_df$Scenario == sc & raw_df$Model == md &
                                 raw_df$Assoc == ac & raw_df$Metric == mt &
                                 raw_df$Method == comp]
      if (length(val_target) == length(val_comp) && length(val_target) >= 2) {
        t_res <- tryCatch(t.test(val_target, val_comp, paired = TRUE), error = function(e) NULL)
        p_val <- if (!is.null(t_res)) t_res$p.value else NA_real_
        pval_list[[length(pval_list) + 1]] <- data.frame(
          Scenario = sc, Model = md, Assoc = ac, Metric = mt,
          Comparison = paste0(target_method, " vs ", comp),
          Mean_ssKCCA = mean(val_target, na.rm = TRUE),
          Mean_Comp = mean(val_comp, na.rm = TRUE),
          p_value = p_val, stringsAsFactors = FALSE)
      }
    }
  }
  if (length(pval_list) > 0) {
    pval_out <- do.call(rbind, pval_list)
    write.csv(pval_out, "12_pvalues.csv", row.names = FALSE)
    cat(" p-values saved (12_pvalues.csv)\n")
  }
}

# ============================================================================
#  11. 最终保存
# ============================================================================
save(final_results, out, dg, file = "12.RData")

cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(sprintf(" All done! Total elapsed %s\n", fmt_dur(as.numeric(difftime(Sys.time(), T_GLOBAL, units = "secs")))))
cat(" Results written:\n")
cat("   - 12_summary.csv\n   - 12_diag.csv\n   - 12_raw.csv\n   - 12_hyperparams.csv\n")
cat("   - 12_roc_data.csv\n")
cat("   - 12_health.csv\n")
cat("   - 12_pvalues.csv\n   - 12.RData\n")
cat(" Figures written:\n")
cat("   - 12_boxplot_MCC_sin.png\n   - 12_boxplot_MCC_multicluster.png\n   - 12_boxplot_FPR_x.png\n   - 12_nsel_bar.png\n")
cat("   - 12_lambda2_selection.png\n   - 12_roc_*.png\n")
cat(paste(rep("=", 78), collapse = ""), "\n\n")

cat("===== Diagnostic summary =====\n"); print(dg, digits = 4)
cat("\n===== Main results =====\n"); print(out, digits = 3)
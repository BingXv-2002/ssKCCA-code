#install.packages(c("ggplot2","reshape2","igraph","tibble"))
# ============================================================================
#  20261019.R —— 真实数据应用：CCA / sCCA / ssCCA / KCCA / ssKCCA
#  数据：微生物组丰度 (X) + 饮食/表型 (Y) + 测序深度 (count) + 特征字典 (labels)
#  方法：复用 11.R 中的全部算法与超参数调参逻辑（网格搜索 + 5 折 CV）
#  图拉普拉斯：使用“微生物丰度向量的欧氏距离”构造（CLR 后即 Aitchison 距离）
#  核方法：使用多项式核（Polynomial Kernel），寻找最优阶数 degree
#  【英文图版】所有图片中的文字统一为英文
#  【高分辨率版】所有图片 dpi 统一为 600
#  【热图升级版】使用 pheatmap 绘制带聚类树、缩写名称+载荷值的热图
# ============================================================================

suppressWarnings(suppressMessages({ library(stats) }))

# 检查并安装 pheatmap 包（专门用于画带聚类树的热图）
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap")
}

options(encoding = "UTF-8")
Sys.setlocale("LC_CTYPE", "zh_CN.UTF-8")
# options(warn = -1) # 如果不想看红色警告可以取消注释

set.seed(999)

# 命令行参数：--test 走快速测试，不加就是正式版
ARGS      <- commandArgs(trailingOnly = TRUE)
TEST_MODE <- "--test" %in% ARGS
cat(sprintf("Run mode: %s\n", if (TEST_MODE) "TEST (fast)" else "FORMAL"))

# ============================================================================
# 输出路径：所有结果保存到新目录
# ============================================================================
DATA_DIR <- "D:/code/2026.10/R-20261017-realdata-多项式核-k=5"
OUT_DIR  <- "D:/code/2026.11/R-20261126-realdata-热图修改2"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 0. 工具函数（与 11.R 保持一致）
# ============================================================================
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
    out[[i]] <- data.frame(thr = t, thr_rank = k / p,
                           FPR_x = sum(abs(w_thr) > 0 & abs(w_true) < 1e-8) / max(sum(abs(w_true) < 1e-8), 1),
                           TPR_x = sum(abs(w_thr) > 0 & abs(w_true) > 1e-8) / max(sum(abs(w_true) > 1e-8), 1),
                           stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

soft <- function(a, b) sign(a) * pmax(abs(a) - b, 0)

col_std <- function(M) {
  M <- scale(M, center = TRUE, scale = FALSE)
  s <- apply(M, 2, sd)
  s[!is.finite(s) | s < 1e-12] <- 1
  sweep(M, 2, s, "/")
}

# CLR 变换（微生物组组成数据）
clr_transform <- function(X, pseudo = 0.5) {
  X <- as.matrix(X)
  Xp <- X + pseudo
  log(Xp) - rowMeans(log(Xp))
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

# 多项式核：测试集上的相关系数计算
rho_te_poly <- function(X_te, Y_te, u, v, degree) {
  # K(x, u) = (x^T u + 1)^degree
  kx <- pmax(as.vector(X_te %*% u) + 1, 0)^degree
  ky <- pmax(as.vector(Y_te %*% v) + 1, 0)^degree
  if (stats::sd(kx) < 1e-12 || stats::sd(ky) < 1e-12) return(NA_real_)
  cor(kx, ky)
}

# 多项式核：两阶段交叉验证
cv_two_stage_poly <- function(X, Y, u, v, folds, degree) {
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
    cors[m] <- rho_te_poly(Xte, Yte, uu, vv, degree)
  }
  if (all(is.na(cors))) return(NA_real_)
  mean(cors, na.rm = TRUE)
}

make_lambda1_grid <- function(p) c(0.06, 0.09, 0.13, 0.18, 0.25, 0.35) / sqrt(p)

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

# 多项式核 KCCA 梯度下降
grad_kcca_poly <- function(X, Y, L = NULL, lambda1 = 0.02, lambda2 = 0, degree = 2,
                           eta = 0.1, max_iter = 300, tol = 1e-6, n_restarts = 3,
                           seed = NULL) {
  n <- nrow(X); p <- ncol(X); q <- ncol(Y)
  if (is.null(L)) L <- diag(p)
  if (!is.null(seed) && is.finite(seed)) set.seed(seed)
  
  sv <- svd(crossprod(X, Y), nu = 1, nv = 1)
  u0 <- sv$u[, 1]; v0 <- sv$v[, 1]
  best_rho <- -Inf; best_u <- NULL; best_v <- NULL; best_it <- 0L
  
  for (r in seq_len(n_restarts)) {
    if (r == 1) { u <- u0; v <- v0 } else { u <- u0 + rnorm(p, 0, 0.05); v <- v0 + rnorm(q, 0, 0.05) }
    nu0 <- sqrt(sum(u^2)); nv0 <- sqrt(sum(v^2))
    if (!is.finite(nu0) || nu0 < 1e-12 || !is.finite(nv0) || nv0 < 1e-12) next
    u <- u / nu0; v <- v / nv0
    uf <- u; vf <- v; rho_prev <- -Inf; nit <- 0L
    
    for (it in seq_len(max_iter)) {
      xu <- as.vector(X %*% u)
      yv <- as.vector(Y %*% v)
      
      # 多项式核计算 K(x,u) = (x^T u + 1)^degree
      kx <- pmax(xu + 1, 0)^degree
      ky <- pmax(yv + 1, 0)^degree
      
      skx <- sum(kx^2); sky <- sum(ky^2)
      if (!is.finite(skx) || !is.finite(sky) || skx < 1e-300 || sky < 1e-300) break
      nkx <- sqrt(skx); nky <- sqrt(sky)
      rho <- sum(kx * ky) / (nkx * nky)
      if (!is.finite(rho)) break
      nit <- it
      if (is.finite(rho_prev) && abs(rho - rho_prev) < tol) break
      rho_prev <- rho
      
      wx <- kx * (ky / (nkx * nky) - rho * kx / skx)
      wy <- ky * (kx / (nkx * nky) - rho * ky / sky)
      
      # 多项式核梯度（偏置 c=1，求导产生系数 degree）
      dkx <- degree * pmax(xu + 1, 0)^(degree - 1)
      dky <- degree * pmax(yv + 1, 0)^(degree - 1)
      
      g_u <- as.vector(crossprod(X, wx * dkx))
      g_v <- as.vector(crossprod(Y, wy * dky))
      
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
    
    kx <- pmax(as.vector(X %*% uf) + 1, 0)^degree
    ky <- pmax(as.vector(Y %*% vf) + 1, 0)^degree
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

run_standard_CCA <- function(X, Y, ridge = 0.1) {
  n <- nrow(X); p <- ncol(X); q <- ncol(Y)
  if (p + q < n) {
    res <- tryCatch(cancor(X, Y), error = function(e) NULL)
    if (!is.null(res) && length(res$cor) > 0 &&
        length(res$xcoef[, 1]) == p && length(res$ycoef[, 1]) == q) {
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
# 用微生物丰度向量的欧氏距离构造图拉普拉斯
# ============================================================================
build_graph_from_euclidean <- function(X, threshold = NULL, kNN = NULL,
                                       sigma = NULL, weighted = TRUE) {
  X <- as.matrix(X)
  p <- ncol(X)
  D <- as.matrix(dist(t(X), method = "euclidean"))
  
  if (!is.null(kNN)) {
    A <- matrix(0, p, p)
    for (i in seq_len(p)) {
      di <- D[i, ]
      di[i] <- Inf
      nb <- order(di)[seq_len(min(kNN, p - 1))]
      A[i, nb] <- 1
    }
    A <- pmax(A, t(A))
  } else {
    if (is.null(threshold)) threshold <- quantile(D[upper.tri(D)], 0.10)
    A <- (D <= threshold) * 1
    diag(A) <- 0
    A <- pmax(A, t(A))
  }
  
  if (weighted) {
    if (is.null(sigma)) sigma <- median(D[upper.tri(D)])
    W <- exp(-(D^2) / (2 * sigma^2))
    W[A == 0] <- 0
    diag(W) <- 0
    A <- W
  }
  
  L <- diag(rowSums(A)) - A
  list(L = L, A = A, D = D)
}

# ============================================================================
# 1. 读取数据
# ============================================================================
cat("=================================================================\n")
cat(" Real data application: CCA / sCCA / ssCCA / KCCA / ssKCCA (Polynomial Kernel)\n")
cat("=================================================================\n\n")

read_mat <- function(fname) {
  df <- read.table(file.path(DATA_DIR, fname), 
                   sep = "",               
                   header = TRUE,          
                   row.names = 1,          
                   check.names = FALSE, 
                   stringsAsFactors = FALSE,
                   comment.char = "", 
                   quote = "\"",
                   fill = TRUE)
  as.matrix(df)
}

X_df      <- read_mat("combo_prop_tab.csv")
Y_df      <- read_mat("udiet.adj.scale.csv")
count_df  <- read_mat("count.csv")
labels_df <- read.csv(file.path(DATA_DIR, "ffq.labels2.csv"), stringsAsFactors = FALSE)

cat(sprintf("X (microbiome)   : %d x %d\n", nrow(X_df), ncol(X_df)))
cat(sprintf("Y (diet/phenotype): %d x %d\n", nrow(Y_df), ncol(Y_df)))
cat(sprintf("count            : %d x %d\n", nrow(count_df), ncol(count_df)))
cat(sprintf("labels           : %d x %d\n\n", nrow(labels_df), ncol(labels_df)))

# ============================================================================
# 2. 样本对齐 + 缺失值处理
# ============================================================================
common_samples <- intersect(rownames(X_df), rownames(Y_df))
cat(sprintf("Common samples: %d (X %d, Y %d)\n",
            length(common_samples), nrow(X_df), nrow(Y_df)))

if (length(common_samples) < 30) {
  stop("Too few common samples (< 30); reliable cross-validation is not possible.")
}

X_raw <- X_df[common_samples, , drop = FALSE]
Y_raw <- Y_df[common_samples, , drop = FALSE]

if (any(is.na(X_raw))) {
  cat(sprintf("X missing values: %d -> filled with 0\n", sum(is.na(X_raw))))
  X_raw[is.na(X_raw)] <- 0
}
if (any(is.na(Y_raw))) {
  cat(sprintf("Y missing values: %d -> filled with column median\n", sum(is.na(Y_raw))))
  for (j in seq_len(ncol(Y_raw))) {
    na_j <- is.na(Y_raw[, j])
    if (any(na_j)) Y_raw[na_j, j] <- median(Y_raw[, j], na.rm = TRUE)
  }
}

keep_x <- apply(X_raw, 2, function(z) sd(z) > 1e-10)
keep_y <- apply(Y_raw, 2, function(z) sd(z) > 1e-10)
cat(sprintf("Remove zero-variance columns: X %d -> %d, Y %d -> %d\n",
            ncol(X_raw), sum(keep_x), ncol(Y_raw), sum(keep_y)))
X_raw <- X_raw[, keep_x, drop = FALSE]
Y_raw <- Y_raw[, keep_y, drop = FALSE]

rs_x <- rowSums(X_raw)
keep_s <- rs_x > 0
if (!all(keep_s)) cat(sprintf("Remove all-zero samples: %d\n", sum(!keep_s)))
X_raw <- X_raw[keep_s, , drop = FALSE]
Y_raw <- Y_raw[keep_s, , drop = FALSE]

# ============================================================================
# 3. 预处理
# ============================================================================
cat("\n--- Preprocessing ---\n")
is_prop <- all(X_raw >= 0) && (median(rowSums(X_raw)) > 0.9) && (max(X_raw) <= 1.01)
cat(sprintf("X is proportional data: %s\n", is_prop))

if (is_prop) {
  prev <- colMeans(X_raw > 0)
  keep_prev <- prev >= 0.10
  cat(sprintf("Filter low-prevalence OTUs (>=10%%): keep %d / %d\n", sum(keep_prev), ncol(X_raw)))
  X_raw <- X_raw[, keep_prev, drop = FALSE]
  X_proc <- clr_transform(X_raw, pseudo = 0.5)
} else {
  X_norm <- X_raw / pmax(rowSums(X_raw), 1e-10)
  X_proc <- clr_transform(X_norm, pseudo = 0.5)
}

X <- col_std(X_proc)
Y <- col_std(Y_raw)

p <- ncol(X); q <- ncol(Y); n <- nrow(X)
cat(sprintf("Final input: n = %d, p = %d (X), q = %d (Y)\n", n, p, q))

# ============================================================================
# 4. 构建图拉普拉斯矩阵（欧氏距离版）
# ============================================================================
cat("\n--- Building graph Laplacian (Euclidean distance on abundance vectors) ---\n")
graph_info <- build_graph_from_euclidean(X, kNN = 5, weighted = TRUE)
L <- graph_info$L

cat(sprintf("Distance matrix D: %d x %d\n", nrow(graph_info$D), ncol(graph_info$D)))
cat(sprintf("Adjacency A: nonzero edges = %d, mean degree = %.2f\n",
            sum(graph_info$A > 0) / 2, mean(rowSums(graph_info$A > 0))))

# ============================================================================
# 5. 超参数网格（随 TEST_MODE 变化）
# ============================================================================
if (TEST_MODE) {
  l1g          <- make_lambda1_grid(p)[c(2, 4)]   
  lambda2_grid <- c(0, 0.2)                        
  degree_grid  <- c(2)                             # 测试版：多项式阶数只试 2
  M_FOLDS      <- 3                                
} else {
  l1g          <- make_lambda1_grid(p)             
  lambda2_grid <- c(0, 0.1, 0.3, 0.6, 1.2, 2.0, 3.0)   
  degree_grid  <- c(2, 3, 4)                       # 正式版：多项式阶数试 2, 3, 4
  M_FOLDS      <- 5                                
}

cat(sprintf("\nPolynomial degree grid = {%s}\n", paste(degree_grid, collapse = ", ")))
cat(sprintf("lambda1 grid = {%s}\n", paste(sprintf("%.5f", l1g), collapse = ", ")))
cat(sprintf("lambda2 grid = {%s}\n", paste(lambda2_grid, collapse = ", ")))

# ============================================================================
# 6. CV 划分（随 TEST_MODE 变化）
# ============================================================================
folds <- make_folds(n, M = M_FOLDS)
cat(sprintf("\nCV folds = %d, samples per fold ~ %d\n", M_FOLDS, round(n / M_FOLDS)))

# ============================================================================
# 7. 运行五个方法
# ============================================================================
results <- list()

# ---------- 方法 1: CCA ----------
cat("\n[1/5] CCA ...\n")
r_cca <- run_standard_CCA(X, Y)
cv_cca <- cv_two_stage(X, Y, r_cca$u, r_cca$v, folds)
results$CCA <- list(
  u = r_cca$u, v = r_cca$v, rho_in = r_cca$rho,
  cv_rho = cv_cca, lambda1 = NA, lambda2 = NA, param = NA,
  nsel_x = sum(abs(r_cca$u) > 1e-8),
  nsel_y = sum(abs(r_cca$v) > 1e-8),
  method_used = r_cca$method
)
cat(sprintf("   CV rho = %.4f, in-sample rho = %.4f, selected |X|=%d, |Y|=%d\n",
            cv_cca, r_cca$rho, results$CCA$nsel_x, results$CCA$nsel_y))

# ---------- 方法 2: sCCA ----------
cat("[2/5] sCCA ...\n")
best_sc <- -Inf; best <- NULL
for (i in seq_along(l1g)) {
  l1 <- l1g[i]
  fit <- grad_lin_cca(X, Y, L = NULL, lambda1 = l1, lambda2 = 0,
                      max_iter = 300, n_restarts = 3, seed = 1000 + i)
  if (is.null(fit$u)) next
  sc <- cv_two_stage(X, Y, fit$u, fit$v, folds)
  cat(sprintf("   l1=%.5f  in-rho=%.4f  cv-rho=%.4f\n", l1, fit$rho, sc))
  if (is.na(sc)) next
  if (sc > best_sc) { best_sc <- sc; best <- list(fit = fit, l1 = l1) }
}
if (!is.null(best)) {
  results$sCCA <- list(
    u = best$fit$u, v = best$fit$v, rho_in = best$fit$rho,
    cv_rho = best_sc, lambda1 = best$l1, lambda2 = 0, param = NA,
    nsel_x = sum(abs(best$fit$u) > 1e-8),
    nsel_y = sum(abs(best$fit$v) > 1e-8),
    method_used = "grad_lin_cca"
  )
  cat(sprintf("   best l1 = %.5f, cv rho = %.4f, selected |X|=%d, |Y|=%d\n",
              best$l1, best_sc, results$sCCA$nsel_x, results$sCCA$nsel_y))
}

# ---------- 方法 3: ssCCA ----------
cat("[3/5] ssCCA ...\n")
best_sc <- -Inf; best <- NULL
gi <- 0
for (i in seq_along(l1g)) {
  for (j in seq_along(lambda2_grid)) {
    gi <- gi + 1
    l1 <- l1g[i]; l2 <- lambda2_grid[j]
    fit <- grad_lin_cca(X, Y, L = L, lambda1 = l1, lambda2 = l2,
                        max_iter = 300, n_restarts = 3, seed = 2000 + gi)
    if (is.null(fit$u)) next
    sc <- cv_two_stage(X, Y, fit$u, fit$v, folds)
    if (gi %% 6 == 0) cat(sprintf("   [%d/%d] l1=%.5f l2=%.2f cv-rho=%.4f\n",
                                  gi, length(l1g) * length(lambda2_grid), l1, l2, sc))
    if (is.na(sc)) next
    if (sc > best_sc) { best_sc <- sc; best <- list(fit = fit, l1 = l1, l2 = l2) }
  }
}
if (!is.null(best)) {
  results$ssCCA <- list(
    u = best$fit$u, v = best$fit$v, rho_in = best$fit$rho,
    cv_rho = best_sc, lambda1 = best$l1, lambda2 = best$l2, param = NA,
    nsel_x = sum(abs(best$fit$u) > 1e-8),
    nsel_y = sum(abs(best$fit$v) > 1e-8),
    method_used = "grad_lin_cca (L)"
  )
  cat(sprintf("   best l1=%.5f l2=%.2f, cv rho=%.4f, selected |X|=%d, |Y|=%d\n",
              best$l1, best$l2, best_sc, results$ssCCA$nsel_x, results$ssCCA$nsel_y))
}

# ---------- 方法 4: KCCA (多项式核) ----------
cat("[4/5] KCCA (Poly) ...\n")
deg_default <- 2
fit_kcca <- grad_kcca_poly(X, Y, L = NULL, lambda1 = 0, lambda2 = 0,
                           degree = deg_default, max_iter = 300, n_restarts = 3,
                           seed = 5000)
cv_kcca <- cv_two_stage_poly(X, Y, fit_kcca$u, fit_kcca$v, folds, deg_default)
results$KCCA <- list(
  u = fit_kcca$u, v = fit_kcca$v, rho_in = fit_kcca$rho,
  cv_rho = cv_kcca, lambda1 = NA, lambda2 = NA, param = deg_default,
  nsel_x = sum(abs(fit_kcca$u) > 1e-8),
  nsel_y = sum(abs(fit_kcca$v) > 1e-8),
  method_used = "grad_kcca_poly"
)
cat(sprintf("   CV rho = %.4f, in-sample rho = %.4f\n", cv_kcca, fit_kcca$rho))

# ---------- 方法 5: ssKCCA (多项式核) ----------
cat("[5/5] ssKCCA (Poly) ...\n")
best_sc <- -Inf; best <- NULL
gi <- 0
n_comb <- length(l1g) * length(lambda2_grid) * length(degree_grid)
for (i in seq_along(l1g)) {
  for (j in seq_along(lambda2_grid)) {
    for (k in seq_along(degree_grid)) {
      gi <- gi + 1
      l1 <- l1g[i]; l2 <- lambda2_grid[j]; deg <- degree_grid[k]
      fit <- grad_kcca_poly(X, Y, L = L, lambda1 = l1, lambda2 = l2,
                            degree = deg, max_iter = 300, n_restarts = 3,
                            seed = 3000 + gi)
      if (is.null(fit$u)) next
      sc <- cv_two_stage_poly(X, Y, fit$u, fit$v, folds, deg)
      if (gi %% 12 == 0) cat(sprintf("   [%d/%d] l1=%.5f l2=%.2f deg=%d cv-rho=%.4f\n",
                                     gi, n_comb, l1, l2, deg, sc))
      if (is.na(sc)) next
      if (sc > best_sc) { best_sc <- sc; best <- list(fit = fit, l1 = l1, l2 = l2, deg = deg) }
    }
  }
}
if (!is.null(best)) {
  results$ssKCCA <- list(
    u = best$fit$u, v = best$fit$v, rho_in = best$fit$rho,
    cv_rho = best_sc, lambda1 = best$l1, lambda2 = best$l2, param = best$deg,
    nsel_x = sum(abs(best$fit$u) > 1e-8),
    nsel_y = sum(abs(best$fit$v) > 1e-8),
    method_used = "grad_kcca_poly (L)"
  )
  cat(sprintf("   best l1=%.5f l2=%.2f degree=%d, cv rho=%.4f, selected |X|=%d, |Y|=%d\n",
              best$l1, best$l2, best$deg, best_sc,
              results$ssKCCA$nsel_x, results$ssKCCA$nsel_y))
}

# ============================================================================
# 8. 汇总输出
# ============================================================================
ALGS <- c("CCA", "sCCA", "ssCCA", "KCCA", "ssKCCA")

summary_df <- do.call(rbind, lapply(ALGS, function(nm) {
  r <- results[[nm]]
  if (is.null(r)) return(NULL)
  data.frame(
    Method       = nm,
    CV_rho       = r$cv_rho,
    InSample_rho = r$rho_in,
    lambda1      = r$lambda1,
    lambda2      = r$lambda2,
    PolyDegree   = r$param,     # 将原 sigma 列改为 PolyDegree
    NSEL_X       = r$nsel_x,
    NSEL_Y       = r$nsel_y,
    stringsAsFactors = FALSE
  )
}))

cat("\n=================================================================\n")
cat(" Summary of results\n")
cat("=================================================================\n")
print(summary_df, digits = 4, row.names = FALSE)
write.csv(summary_df, file.path(OUT_DIR, "realdata_summary.csv"), row.names = FALSE)

# ============================================================================
# 9. 保存载荷（每个方法的 u / v，按 |载荷| 排序）
# ============================================================================
X_names <- colnames(X)
Y_names <- colnames(Y)

save_loadings <- function(res, method) {
  if (is.null(res) || is.null(res$u)) return(invisible(NULL))
  df_x <- data.frame(
    Feature    = X_names,
    Loading    = res$u,
    AbsLoading = abs(res$u),
    Selected   = abs(res$u) > 1e-8,
    stringsAsFactors = FALSE
  )
  df_x <- df_x[order(-df_x$AbsLoading), ]
  df_y <- data.frame(
    Feature    = Y_names,
    Loading    = res$v,
    AbsLoading = abs(res$v),
    Selected   = abs(res$v) > 1e-8,
    stringsAsFactors = FALSE
  )
  df_y <- df_y[order(-df_y$AbsLoading), ]
  write.csv(df_x, file.path(OUT_DIR, paste0("realdata_loadings_X_", method, ".csv")),
            row.names = FALSE)
  write.csv(df_y, file.path(OUT_DIR, paste0("realdata_loadings_Y_", method, ".csv")),
            row.names = FALSE)
}

for (nm in ALGS) save_loadings(results[[nm]], nm)

# ============================================================================
# 10. 保存样本得分
# ============================================================================
scores <- data.frame(Sample = rownames(X), stringsAsFactors = FALSE)
for (nm in ALGS) {
  r <- results[[nm]]
  if (is.null(r) || is.null(r$u)) next
  scores[[paste0("U_", nm)]] <- as.vector(X %*% r$u)
  scores[[paste0("V_", nm)]] <- as.vector(Y %*% r$v)
}
write.csv(scores, file.path(OUT_DIR, "realdata_scores.csv"), row.names = FALSE)

# ============================================================================
# 11. 保存完整结果
# ============================================================================
saveRDS(results, file.path(OUT_DIR, "realdata_results.rds"))
saveRDS(list(X = X, Y = Y, L = L, graph_info = graph_info,
             summary = summary_df, folds = folds),
        file.path(OUT_DIR, "realdata_inputs.rds"))

cat("\n=================================================================\n")
cat(" All done! Output directory: ", OUT_DIR, "\n", sep = "")
cat("=================================================================\n")
cat("  - realdata_summary.csv             method summary (CV rho / hyperparameters / NSEL)\n")
cat("  - realdata_loadings_X_*.csv        X-side loadings per method (sorted by |loading|)\n")
cat("  - realdata_loadings_Y_*.csv        Y-side loadings per method (sorted by |loading|)\n")
cat("  - realdata_scores.csv              sample scores (U, V) per method\n")
cat("  - realdata_results.rds             full results object (u, v, hyperparameters)\n")
cat("  - realdata_inputs.rds              preprocessed X, Y, L and graph information\n")
cat("=================================================================\n")


# ============================================================================
# 12. 自动生成并保存结果表格与图片
# ============================================================================
cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(" Generating result tables and figures...\n")
cat(paste(rep("=", 78), collapse = ""), "\n\n")

# ----------------------------------------------------------------------------
# 12.1 只保留被选中变量的载荷表（ssCCA / sCCA）
# ----------------------------------------------------------------------------
write_selected <- function(res, method, side = c("X", "Y")) {
  side <- match.arg(side)
  if (is.null(res)) return(invisible(NULL))
  u <- if (side == "X") res$u else res$v
  nm <- if (side == "X") X_names else Y_names
  if (is.null(u)) return(invisible(NULL))
  df <- data.frame(Feature = nm, Loading = u,
                   AbsLoading = abs(u), Selected = abs(u) > 1e-8,
                   stringsAsFactors = FALSE)
  df <- df[df$Selected, , drop = FALSE]
  df <- df[order(-df$AbsLoading), , drop = FALSE]
  write.csv(df, file.path(OUT_DIR,
                          sprintf("realdata_selected_%s_%s.csv", side, method)),
            row.names = FALSE)
  invisible(df)
}

for (nm in ALGS) {
  write_selected(results[[nm]], nm, "X")
  write_selected(results[[nm]], nm, "Y")
}
cat(" Saved selected-variable tables: realdata_selected_X_*.csv, realdata_selected_Y_*.csv\n")

# ----------------------------------------------------------------------------
# 12.2 宽表：行=特征，列=方法，值=载荷
# ----------------------------------------------------------------------------
build_wide <- function(side = c("X", "Y")) {
  side <- match.arg(side)
  nm <- if (side == "X") X_names else Y_names
  mat <- matrix(NA_real_, nrow = length(nm), ncol = length(ALGS),
                dimnames = list(nm, ALGS))
  for (m in ALGS) {
    r <- results[[m]]
    if (is.null(r)) next
    u <- if (side == "X") r$u else r$v
    if (!is.null(u)) mat[, m] <- u
  }
  as.data.frame(mat, check.names = FALSE) |>
    tibble::rownames_to_column("Feature")
}

if (requireNamespace("tibble", quietly = TRUE)) {
  write.csv(build_wide("X"), file.path(OUT_DIR, "realdata_loading_matrix_X.csv"), row.names = FALSE)
  write.csv(build_wide("Y"), file.path(OUT_DIR, "realdata_loading_matrix_Y.csv"), row.names = FALSE)
  cat(" Saved wide loading matrices: realdata_loading_matrix_X.csv / _Y.csv\n")
} else {
  wide_X <- do.call(cbind, lapply(ALGS, function(m) {
    r <- results[[m]]; if (is.null(r) || is.null(r$u)) rep(NA_real_, length(X_names)) else r$u
  }))
  wide_X <- data.frame(Feature = X_names, wide_X, check.names = FALSE)
  names(wide_X)[-1] <- ALGS
  write.csv(wide_X, file.path(OUT_DIR, "realdata_loading_matrix_X.csv"), row.names = FALSE)
  
  wide_Y <- do.call(cbind, lapply(ALGS, function(m) {
    r <- results[[m]]; if (is.null(r) || is.null(r$v)) rep(NA_real_, length(Y_names)) else r$v
  }))
  wide_Y <- data.frame(Feature = Y_names, wide_Y, check.names = FALSE)
  names(wide_Y)[-1] <- ALGS
  write.csv(wide_Y, file.path(OUT_DIR, "realdata_loading_matrix_Y.csv"), row.names = FALSE)
  cat(" Saved wide loading matrices: realdata_loading_matrix_X.csv / _Y.csv\n")
}

# ----------------------------------------------------------------------------
# 12.3 选中变量的 X-Y 相关系数矩阵（针对 ssKCCA）
# ----------------------------------------------------------------------------
sel_x <- which(abs(results$ssKCCA$u) > 1e-8)
sel_y <- which(abs(results$ssKCCA$v) > 1e-8)

if (length(sel_x) >= 2 && length(sel_y) >= 2) {
  C_xy <- cor(X[, sel_x, drop = FALSE], Y[, sel_y, drop = FALSE])
  C_xy_df <- data.frame(Microbe = rownames(C_xy), C_xy, check.names = FALSE)
  write.csv(C_xy_df, file.path(OUT_DIR, "realdata_corr_matrix_ssKCCA.csv"), row.names = FALSE)
  cat(sprintf(" Saved correlation matrix: realdata_corr_matrix_ssKCCA.csv (%d x %d)\n",
              nrow(C_xy), ncol(C_xy)))
} else {
  C_xy <- NULL
  cat(" [WARN] ssKCCA selected fewer than 2 X or Y variables; skipping correlation matrix.\n")
}

# ----------------------------------------------------------------------------
# 12.4 绘图（图中文字统一为英文，600 dpi）
# ----------------------------------------------------------------------------
HAS_GGPLOT2 <- requireNamespace("ggplot2", quietly = TRUE)

if (!HAS_GGPLOT2) {
  cat(" [WARN] ggplot2 not installed; all figures skipped.\n")
} else {
  suppressWarnings(suppressMessages({
    library(ggplot2)
    library(reshape2)
    library(pheatmap)
  }))
  
  # ---- 图 A: ssKCCA 热图（pheatmap 聚类树升级版，高分辨率防重叠） ----
  if (!is.null(C_xy) && nrow(C_xy) > 0 && ncol(C_xy) > 0) {
    # 1. 处理行名（微生物）：提取最后一级名称 + X侧载荷
    raw_rownames <- rownames(C_xy)
    short_rownames <- sapply(strsplit(raw_rownames, "\\."), function(p) tail(p, 1))
    
    # 【可选】如果名字还是太长，可以截断（去掉下面这行的注释即可保留前10个字符）
    # short_rownames <- substr(short_rownames, 1, 10) 
    
    x_loadings <- results$ssKCCA$u[sel_x]
    new_rownames <- sprintf("%s (%.3f)", short_rownames, x_loadings)
    
    # 2. 处理列名（营养物质）：保留原名 + Y侧载荷
    raw_colnames <- colnames(C_xy)
    y_loadings <- results$ssKCCA$v[sel_y]
    new_colnames <- sprintf("%s (%.3f)", raw_colnames, y_loadings)
    
    rownames(C_xy) <- new_rownames
    colnames(C_xy) <- new_colnames
    
    # 3. 绘制 pheatmap
    # 【关键修改】：把 width 和 height 放大。在 res=600 下，width=6000 意味着 10 英寸宽。
    png(file.path(OUT_DIR, "realdata_heatmap_ssKCCA.png"), 
        width = 6000, height = 4800, res = 600) 
    
    pheatmap(C_xy,
             cluster_rows = TRUE,   
             cluster_cols = TRUE,   
             # 换上了鲜艳的“蓝-浅黄-亮红”顶刊配色
             color = colorRampPalette(c("#313695", "#74add1", "#e0f3f8", "#fee090", "#f46d43", "#a50026"))(100),
             border_color = "white",
             display_numbers = FALSE, 
             # 【关键修改】：字号调小一点，适应大画布
             fontsize = 12, 
             fontsize_row = 10,
             fontsize_col = 10,
             angle_col = 45, # 列名倾斜 45 度，绝对防重叠
             main = "Correlation heatmap of selected microbes\nand nutrients by ssKCCA")
    
    dev.off()
    cat(" Saved realdata_heatmap_ssKCCA.png (600 dpi, with dendrogram)\n")
  }
  
  # ---- 图 B: 各方法 Top-N 载荷条形图 ----
  plot_top_loadings <- function(side = c("X", "Y"), topN = 20) {
    side <- match.arg(side)
    nm <- if (side == "X") X_names else Y_names
    lst <- lapply(ALGS, function(m) {
      r <- results[[m]]
      if (is.null(r)) return(NULL)
      u <- if (side == "X") r$u else r$v
      if (is.null(u)) return(NULL)
      df <- data.frame(Feature = nm, Loading = u,
                       AbsLoading = abs(u), Method = m,
                       stringsAsFactors = FALSE)
      df <- df[order(-df$AbsLoading), , drop = FALSE]
      head(df, topN)
    })
    lst <- Filter(Negate(is.null), lst)
    if (length(lst) == 0) return(invisible(NULL))
    d <- do.call(rbind, lst)
    d$Feature <- factor(d$Feature, levels = unique(d$Feature[order(-d$AbsLoading)]))
    p <- ggplot(d, aes(x = Feature, y = Loading, fill = Loading > 0)) +
      geom_bar(stat = "identity", alpha = 0.85) +
      facet_wrap(~ Method, scales = "free_x", ncol = 3) +
      scale_fill_manual(values = c("TRUE" = "#B2182B", "FALSE" = "#2166AC"),
                        labels = c("TRUE" = "+", "FALSE" = "-"), name = "Sign") +
      theme_bw(base_size = 10) +
      labs(title = sprintf("Top-%d %s loadings per method", topN, side),
           x = "", y = "Loading") +
      theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
    fn <- sprintf("realdata_loadings_bar_%s.png", side)
    ggsave(file.path(OUT_DIR, fn), p, width = 14, height = 8, dpi = 600)
    cat(sprintf(" Saved %s\n", fn))
  }
  plot_top_loadings("X", 20)
  plot_top_loadings("Y", 20)
  
  # ---- 图 C: 方法对比柱状图 ----
  cmp <- summary_df
  cmp_long <- rbind(
    data.frame(Method = cmp$Method, Metric = "CV_rho",  Value = cmp$CV_rho),
    data.frame(Method = cmp$Method, Metric = "NSEL_X", Value = cmp$NSEL_X),
    data.frame(Method = cmp$Method, Metric = "NSEL_Y", Value = cmp$NSEL_Y)
  )
  cmp_long$Method <- factor(cmp_long$Method, levels = ALGS)
  
  p_cmp <- ggplot(cmp_long, aes(x = Method, y = Value, fill = Method)) +
    geom_bar(stat = "identity", alpha = 0.85) +
    geom_text(aes(label = sprintf("%.3f", Value)), vjust = -0.3, size = 3) +
    facet_wrap(~ Metric, scales = "free_y", ncol = 3) +
    theme_bw(base_size = 11) +
    labs(title = "Method comparison: CV correlation and number of selected variables",
         x = "", y = "") +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(file.path(OUT_DIR, "realdata_method_comparison.png"),
         p_cmp, width = 12, height = 5, dpi = 600)
  cat(" Saved realdata_method_comparison.png\n")
  
  # ---- 图 D: 样本得分散点图 U vs V ----
  sc_long <- do.call(rbind, lapply(ALGS, function(m) {
    if (!paste0("U_", m) %in% names(scores)) return(NULL)
    data.frame(Sample = scores$Sample,
               U = scores[[paste0("U_", m)]],
               V = scores[[paste0("V_", m)]],
               Method = m, stringsAsFactors = FALSE)
  }))
  if (!is.null(sc_long) && nrow(sc_long) > 0) {
    sc_long$Method <- factor(sc_long$Method, levels = ALGS)
    rho_lab <- sapply(ALGS, function(m) {
      r <- results[[m]]
      if (is.null(r)) NA_real_ else r$cv_rho
    })
    sc_long$Label <- sprintf("CV rho = %.3f", rho_lab[as.character(sc_long$Method)])
    
    p_sc <- ggplot(sc_long, aes(x = U, y = V, color = Method)) +
      geom_point(alpha = 0.7, size = 1.2) +
      geom_smooth(method = "lm", se = FALSE, linewidth = 0.6) +
      facet_wrap(~ Method + Label, ncol = 3, scales = "free") +
      theme_bw(base_size = 10) +
      labs(title = "Sample scores U vs V (all methods)",
           x = "U = X\u00b7u", y = "V = Y\u00b7v") +
      theme(legend.position = "none")
    ggsave(file.path(OUT_DIR, "realdata_scores_scatter.png"),
           p_sc, width = 14, height = 8, dpi = 600)
    cat(" Saved realdata_scores_scatter.png\n")
  }
  
  # ---- 图 E（可选）: ssCCA vs sCCA 的 ROC 曲线 ----
  roc_list <- list()
  for (m in c("sCCA", "ssCCA")) {
    r <- results[[m]]
    if (is.null(r) || is.null(r$u)) next
    rp <- tryCatch(roc_from_loadings(r$u, abs(r$u) > 1e-8),
                   error = function(e) NULL)
    if (!is.null(rp) && nrow(rp) > 0) {
      rp$Method <- m
      roc_list[[m]] <- rp
    }
  }
  if (length(roc_list) > 0) {
    roc_d <- do.call(rbind, roc_list)
    p_roc <- ggplot(roc_d, aes(x = FPR_x, y = TPR_x, color = Method)) +
      geom_line(linewidth = 0.9) + geom_point(size = 1) +
      geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "grey50") +
      theme_bw(base_size = 11) +
      labs(title = "ROC: ssCCA vs sCCA (threshold = |loading| rank)",
           x = "FPR", y = "TPR") +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1))
    ggsave(file.path(OUT_DIR, "realdata_roc_ssCCA_vs_sCCA.png"),
           p_roc, width = 7, height = 6, dpi = 600)
    cat(" Saved realdata_roc_ssCCA_vs_sCCA.png\n")
  }
  
  # ---- 图 F（可选）: 被选中微生物的网络图 ----
  if (requireNamespace("igraph", quietly = TRUE) && length(sel_x) >= 2) {
    sub_A <- graph_info$A[sel_x, sel_x, drop = FALSE]
    g <- igraph::graph_from_adjacency_matrix(sub_A > 0, mode = "undirected", diag = FALSE)
    
    # 提取名字最后一级（通常是属名或科名），去掉冗长的前缀
    raw_names <- X_names[sel_x]
    short_names <- sapply(strsplit(raw_names, "\\."), function(parts) tail(parts, 1))
    igraph::V(g)$name <- short_names
    
    png(file.path(OUT_DIR, "realdata_network_ssKCCA.png"),
        width = 1600, height = 1600, res = 600) # 已修改为 600 dpi
    set.seed(1)
    
    # 使用力导向布局，让节点自动散开，避免重叠
    l <- igraph::layout_with_fr(g)
    
    plot(g, 
         layout = l,
         vertex.size = 18,
         vertex.color = "#FDB863", 
         vertex.frame.color = "gray30",
         edge.color = "gray70",
         edge.width = 1.5,
         vertex.label = igraph::V(g)$name,
         vertex.label.cex = 1.0,
         vertex.label.dist = 1.5,
         vertex.label.color = "black",
         main = "Microbial network selected by ssKCCA (kNN graph)")
    dev.off()
    cat(" Saved realdata_network_ssKCCA.png\n")
  }
}

# ----------------------------------------------------------------------------
# 12.5 会话信息（便于复现）
# ----------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()),
           file.path(OUT_DIR, "realdata_sessionInfo.txt"))
cat(" Saved realdata_sessionInfo.txt\n")

cat("\n", paste(rep("=", 78), collapse = ""), "\n", sep = "")
cat(" All tables and figures saved to: ", OUT_DIR, "\n", sep = "")
cat(paste(rep("=", 78), collapse = ""), "\n\n")
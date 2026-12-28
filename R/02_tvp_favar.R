# 两步法 TVP-FAVAR：Gibbs 抽样。用法 Rscript R/02_tvp_favar.R 链编号
source("R/01_data.R", encoding = "UTF-8")
Rcpp::sourceCpp("src/dk.cpp")
chain <- as.integer(commandArgs(TRUE)[1]); if (is.na(chain)) chain <- 1L
set.seed(20260000 + chain)
NBURN <- 2000; NKEEP <- 6000; THIN <- 5

FY <- cbind(Fac, Y); p <- ncol(FY); Tn <- nrow(FY) - 1
y <- t(FY[-1, ]); lagF <- FY[-nrow(FY), ]
m <- p + p * p
Z <- array(0, c(p, m, Tn))
for (t in 1:Tn) Z[, , t] <- cbind(diag(p), kronecker(diag(p), t(lagF[t, ])))
obs <- t(cbind(X, Y)); N <- ncol(X)

kQ <- .007; kS <- .1; kK <- .01
Q <- diag(1e-4, m); W <- diag(1e-4, p); S <- lapply(2:p, function(i) diag(1e-4, i - 1))
h <- matrix(-2, p, Tn); Aa <- lapply(2:p, function(i) matrix(0, i - 1, Tn))
mix <- matrix(5L, p, Tn)
q_s <- c(.00730,.10556,.00002,.04395,.34001,.24566,.25750)
m_s <- c(-10.12999,-3.97281,-8.56686,2.77786,.61942,1.79518,-1.08819) - 1.2704
v_s <- c(5.79596,2.61369,5.17950,.16735,.64009,.34023,1.26261)
rR <- rep(.5, N); L <- matrix(0, N, p)
FtF <- crossprod(FY)
rwish_inv <- function(scale, df) solve(rWishart(1, df, solve(scale))[, , 1])
H <- array(diag(p) * .1, c(p, p, Tn))

nsave <- NKEEP / THIN
idx <- matrix(0, nsave, nrow(FY)); trace <- matrix(0, nsave, 5)
Bsum <- matrix(0, m, Tn); Lsum <- L; Hdiag <- matrix(0, p, Tn)
start <- Sys.time()
for (it in 1:(NBURN + NKEEP)) {
  # 观测方程载荷与误差方差
  for (i in 1:N) {
    V <- chol2inv(chol(diag(p) / 4 + FtF / rR[i]))
    L[i, ] <- V %*% crossprod(FY, X[, i]) / rR[i] + t(chol(V)) %*% rnorm(p)
    e <- X[, i] - FY %*% L[i, ]
    rR[i] <- 1 / rgamma(1, .01 + nrow(FY) / 2, .01 + sum(e^2) / 2)
  }
  # 时变系数
  B <- draw_rw(y, Z, H, Q, numeric(m), diag(4, m))
  d <- t(B[, -1] - B[, -Tn])
  Q <- rwish_inv(diag(kQ^2 * (1 + m), m) + crossprod(d), 1 + m + Tn - 1)
  u <- y; for (t in 1:Tn) u[, t] <- y[, t] - Z[, , t] %*% B[, t]
  # 当期结构系数
  for (i in 2:p) {
    k <- i - 1
    za <- array(-u[1:k, ], c(1, k, Tn))
    ha <- array(exp(h[i, ]), c(1, 1, Tn))
    Aa[[k]] <- draw_rw(u[i, , drop = FALSE], za, ha, S[[k]], numeric(k), diag(4, k))
    da <- t(Aa[[k]][, -1, drop = FALSE] - Aa[[k]][, -Tn, drop = FALSE])
    S[[k]] <- rwish_inv(diag(kS^2 * (1 + k), k) + crossprod(da), 1 + k + Tn - 1)
  }
  Amat <- array(diag(p), c(p, p, Tn))
  for (i in 2:p) Amat[i, 1:(i - 1), ] <- Aa[[i - 1]]
  # 随机波动：先抽混合成分，再抽对数方差
  e <- u; for (t in 1:Tn) e[, t] <- Amat[, , t] %*% u[, t]
  ys <- log(e^2 + .001)
  r <- as.vector(ys - h)
  pr <- sapply(1:7, function(j) q_s[j] * dnorm(r, m_s[j], sqrt(v_s[j])))
  cp <- t(apply(pr, 1, cumsum))
  mix[] <- 1L + rowSums(cp < runif(length(r)) * cp[, 7])
  Zh <- array(diag(p), c(p, p, Tn)); Hh <- array(0, c(p, p, Tn))
  for (t in 1:Tn) Hh[, , t] <- diag(v_s[mix[, t]])
  h <- draw_rw(ys - matrix(m_s[mix], p), Zh, Hh, W, numeric(p), diag(4, p))
  dh <- t(h[, -1] - h[, -Tn])
  W <- rwish_inv(diag(kK^2 * (1 + p), p) + crossprod(dh), 1 + p + Tn - 1)
  for (t in 1:Tn) { Ai <- forwardsolve(Amat[, , t], diag(p))
    H[, , t] <- tcrossprod(Ai %*% diag(exp(h[, t] / 2))) + diag(1e-10, p) }
  # 保存
  if (it > NBURN && (it - NBURN) %% THIN == 0) {
    s <- (it - NBURN) / THIN
    Lf <- rbind(L, cbind(matrix(0, 3, p - 3), diag(3)))
    sm <- smooth_factor(obs[, -1], Lf, diag(c(rR, rep(1e-6, 3))), B, H)
    idx[s, ] <- c(Fac[1, 1], sm[1, ])
    Bsum <- Bsum + B; Lsum <- Lsum + L; Hdiag <- Hdiag + apply(H, 3, diag)
    trace[s, ] <- c(sum(diag(Q)), sum(diag(W)), sum(sapply(S, function(a) sum(diag(a)))), mean(h), mean(B))
  }
  if (it %% 500 == 0) cat(it, round(as.numeric(Sys.time() - start, units = "secs")), "s\n")
}
colnames(trace) <- c("trQ","trW","trS","mean_h","mean_B")
saveRDS(list(index = idx, trace = trace, B = Bsum / nsave, L = Lsum / nsave, hdiag = Hdiag / nsave,
             dates = dates), sprintf("results/chain%d.rds", chain))

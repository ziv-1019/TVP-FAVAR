# 马尔可夫区制转换 VAR(1)，EM 估计。MSI 只换截距，MSIH 再换协方差，MSIAH 全部切换
source("R/01_data.R", encoding = "UTF-8")
set.seed(2026)
r <- lapply(1:3, function(i) readRDS(sprintf("results/chain%d.rds", i)))
risk <- as.numeric(scale(rowMeans(sapply(r, function(a) colMeans(a$index)))))
mv <- as.data.frame(read_excel("data/msvar_inputs.xlsx"))
stopifnot(all(as.Date(mv$DATE) == dates))
gepu <- as.numeric(scale(mv[[2]])); flow_raw <- as.numeric(scale(mv[[3]]))
flow <- flow_raw; repeat { f <- fill_outlier(flow); if (!f$n) break; flow <- f$z }
flow_fix <- as.numeric(scale(flow))
write.csv(data.frame(date = dates, GEPU = gepu, flow_raw, flow_fix, risk), "results/series.csv", row.names = FALSE)

fit_ms <- function(Y, M, type, starts = 20, maxit = 500, init = NULL) {
  y <- Y[-1, ]; x <- cbind(1, Y[-nrow(Y), ]); n <- nrow(y); k <- ncol(y); best <- NULL
  for (s in 1:starts) {
    w <- matrix(rgamma(n * M, .3), n); w <- w / rowSums(w)
    if (s == 1 && !is.null(init)) w <- init
    P <- matrix(.1 / (M - 1), M, M); diag(P) <- .9; old <- -Inf; ok <- TRUE
    for (it in 1:maxit) {
      # M 步
      if (type == "MSIAH") {
        B <- lapply(1:M, function(j) solve(crossprod(x * w[, j], x), crossprod(x * w[, j], y)))
      } else {
        # 共同斜率、区制截距：按区制协方差做 GLS
        if (it == 1) Si <- rep(list(diag(k)), M) else Si <- lapply(Sig, solve)
        D <- lapply(1:M, function(j) { d <- matrix(0, n, M); d[, j] <- 1; cbind(d, x[, -1]) })
        XtX <- Reduce(`+`, lapply(1:M, function(j) kronecker(Si[[j]], crossprod(D[[j]] * w[, j], D[[j]]))))
        Xty <- Reduce(`+`, lapply(1:M, function(j) as.vector(crossprod(D[[j]] * w[, j], y) %*% Si[[j]])))
        cf <- matrix(solve(XtX, Xty), M + k)
        B <- lapply(1:M, function(j) rbind(cf[j, ], cf[-(1:M), ]))
      }
      res <- lapply(B, function(b) y - x %*% b)
      Sig <- lapply(1:M, function(j) crossprod(res[[j]] * w[, j], res[[j]]) / sum(w[, j]))
      if (type == "MSI") { S <- Reduce(`+`, Map(`*`, Sig, colSums(w))) / n; Sig <- rep(list(S), M) }
      # 设方差下限，避免区制退化到个别点上
      Sig <- lapply(Sig, function(S) { e <- eigen(S, symmetric = TRUE)
        e$vectors %*% diag(pmax(e$values, .02), k) %*% t(e$vectors) })
      # E 步：Hamilton 滤波与 Kim 平滑
      dens <- sapply(1:M, function(j) { U <- chol(Sig[[j]]); z <- backsolve(U, t(res[[j]]), transpose = TRUE)
        exp(-colSums(z^2) / 2 - sum(log(diag(U))) - k / 2 * log(2 * pi)) })
      pf <- pp <- matrix(0, n, M); cur <- rep(1 / M, M); ll <- 0
      for (t in 1:n) { pr <- if (t == 1) cur else as.vector(cur %*% P); pp[t, ] <- pr
        j <- pr * dens[t, ]; tot <- sum(j); ll <- ll + log(tot); cur <- j / tot; pf[t, ] <- cur }
      if (!is.finite(ll)) { ok <- FALSE; break }
      w <- pf; num <- matrix(0, M, M)
      for (t in (n - 1):1) { joint <- P * outer(pf[t, ], w[t + 1, ] / pp[t + 1, ])
        w[t, ] <- rowSums(joint); num <- num + joint }
      P <- num / rowSums(num)
      if (min(colSums(w)) < 2 * (k + 1)) { ok <- FALSE; break }
      if (ll - old < 1e-7 && it > 5) break
      old <- ll
    }
    if (ok && (is.null(best) || ll > best$ll)) best <- list(ll = ll, B = B, Sig = Sig, P = P, w = w)
  }
  if (is.null(best)) return(NULL)
  o <- order(sapply(best$Sig, function(S) sum(diag(S))), decreasing = TRUE)   # 区制 1 波动最大
  best$B <- best$B[o]; best$Sig <- best$Sig[o]; best$P <- best$P[o, o]; best$w <- best$w[, o]
  npar <- M * (M - 1) + switch(type, MSI = M * k + k * k + k * (k + 1) / 2,
     MSIH = M * k + k * k + M * k * (k + 1) / 2, MSIAH = M * (k + k * k + k * (k + 1) / 2))
  best$aic <- (-2 * best$ll + 2 * npar) / n; best$bic <- (-2 * best$ll + log(n) * npar) / n
  best
}
irf <- function(m, j, shock, resp, h = 12) {
  A <- t(m$B[[j]][-1, ]); v <- t(chol(m$Sig[[j]]))[, shock]; out <- numeric(h + 1)
  for (i in 0:h) { out[i + 1] <- v[resp]; v <- A %*% v }
  cumsum(out)
}
simulate <- function(m, Y) {
  M <- nrow(m$P); n <- nrow(Y); out <- Y; s <- sample.int(M, 1); state <- integer(n - 1)
  for (t in 2:n) { if (t > 2) s <- sample.int(M, 1, prob = m$P[s, ])
    state[t - 1] <- s
    out[t, ] <- drop(c(1, out[t - 1, ]) %*% m$B[[s]]) + drop(t(chol(m$Sig[[s]])) %*% rnorm(ncol(Y))) }
  list(y = out, w = diag(M)[state, ])
}

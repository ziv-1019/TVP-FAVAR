# 稳健性检查、汇总表与图
source("R/03_msvar.R", encoding = "UTF-8")
dg <- as.numeric(scale(diff(gepu))); rk <- risk[-1]; Yg <- cbind(dg, rk); d <- dates[-1]
rob <- NULL
add <- function(label, Y, type, M, sh = 1, rs = 2) {
  f <- fit_ms(Y, M, type, starts = 100); if (is.null(f)) return(invisible())
  for (j in 1:M) rob <<- rbind(rob, data.frame(spec = label, regime = j,
    months = round(sum(f$w[, j])), cum12 = irf(f, j, sh, rs)[13]))
}
add("MSIH(2) 基准", Yg, "MSIH", 2)
add("MSIH(2) 变量顺序对调", Yg[, 2:1], "MSIH", 2, 2, 1)
add("MSIAH(2)", Yg, "MSIAH", 2)
add("MSIH(3)", Yg, "MSIH", 3)
keep20 <- !(format(d, "%Y") == "2020")
add("MSIH(2) 剔除2020年（近似）", Yg[keep20, ], "MSIH", 2)
write.csv(rob, "results/irf_robustness.csv", row.names = FALSE); print(rob)

r <- lapply(1:3, function(i) readRDS(sprintf("results/chain%d.rds", i)))
draws <- do.call(rbind, lapply(r, `[[`, "index"))
mu <- colMeans(draws); q <- apply(draws, 2, quantile, c(.025, .975))
write.csv(data.frame(date = dates, risk = mu, lower = q[1, ], upper = q[2, ], pca = Fac[, 1]),
          "results/risk_index.csv", row.names = FALSE)
cors <- cor(mu, X)[1, ]
write.csv(data.frame(variable = names(cors), corr = round(cors, 3))[order(-abs(cors)), ],
          "results/index_correlations.csv", row.names = FALSE)
ess <- function(z) { a <- acf(z, lag.max = 200, plot = FALSE)$acf[-1]; k <- which(a < .05)[1]
  length(z) / (1 + 2 * sum(a[seq_len(if (is.na(k)) 200 else k)])) }
diag_tab <- do.call(rbind, lapply(colnames(r[[1]]$trace), function(v) {
  z <- lapply(r, function(a) a$trace[, v]); all <- unlist(z)
  n <- length(z[[1]]); W <- mean(sapply(z, var)); B <- n * var(sapply(z, mean))
  data.frame(quantity = v, mean = mean(all), lower = quantile(all, .025), upper = quantile(all, .975),
             Rhat = sqrt((n - 1) / n + B / n / W), ESS = sum(sapply(z, ess))) }))
write.csv(diag_tab, "results/mcmc_diagnostics.csv", row.names = FALSE); print(diag_tab)
cat("链间指数相关", min(cor(sapply(r, function(a) colMeans(a$index)))), " 与PCA相关", cor(mu, Fac[, 1]), "\n")
cat("前6主成分解释比例", sum(pc_share[1:6]), "\n")

op <- function(f, h = 1400) png(f, 2000, h, res = 220)
op("figures/risk_index.png", 1000); par(mar = c(3, 4, 1, 1))
plot(dates, mu, type = "n", ylim = range(q), xlab = "", ylab = "Risk index")
polygon(c(dates, rev(dates)), c(q[1, ], rev(q[2, ])), col = "grey80", border = NA)
lines(dates, mu); lines(dates, Fac[, 1], lty = 3); abline(h = 0, col = "grey50")
legend("topright", c("TVP-FAVAR (posterior mean, 95% band)", "PCA factor"), lty = c(1, 3), bty = "n", cex = .8); dev.off()
ir <- read.csv("results/irf_gepu_risk.csv")
op("figures/irf_gepu_risk.png", 900); par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
for (j in 1:2) { a <- ir[ir$regime == j, ]
  plot(a$h, a$irf, type = "l", ylim = range(ir$lower, ir$upper), xlab = "Months", ylab = "Cumulative response",
       main = c("High-volatility regime", "Low-volatility regime")[j])
  lines(a$h, a$lower, lty = 2); lines(a$h, a$upper, lty = 2); abline(h = 0, col = "grey50") }
dev.off()
p <- read.csv("results/regime_prob.csv"); op("figures/regime_prob.png", 700); par(mar = c(3, 4, 1, 1))
plot(as.Date(p$date), p$p_high, type = "h", xlab = "", ylab = "P(high-volatility regime)"); dev.off()
tr <- sapply(r, function(a) a$trace[, "trQ"]); op("figures/trace.png", 1600); par(mfrow = c(3, 1), mar = c(4, 4, 1, 1))
for (v in c("trQ", "trW", "trS")) matplot(sapply(r, function(a) a$trace[, v]), type = "l", lty = 1,
  col = c("black", "grey50", "grey75"), xlab = "Saved draw", ylab = v); dev.off()
op("figures/capital_flow.png", 1000); par(mfrow = c(2, 1), mar = c(3, 4, 2, 1))
plot(dates, flow_raw, type = "l", main = "Input series", xlab = "", ylab = "")
plot(dates, flow_fix, type = "l", main = "After removing outliers", xlab = "", ylab = ""); dev.off()

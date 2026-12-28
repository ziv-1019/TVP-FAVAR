# GEPU（一阶差分）与风险指数：模型比较、脉冲响应与参数 bootstrap 区间
source("R/03_msvar.R", encoding = "UTF-8")
dg <- as.numeric(scale(c(0, diff(gepu))[-1])); Yg <- cbind(dGEPU = dg, risk = risk[-1])
tab <- NULL; fits <- list()
for (ty in c("MSI","MSIH","MSIAH")) for (M in 2:3) {
  f <- fit_ms(Yg, M, ty, starts = 100); key <- sprintf("%s(%d)-VAR(1)", ty, M)
  if (!is.null(f)) { fits[[key]] <- f
    tab <- rbind(tab, data.frame(model = key, logL = f$ll, AIC = f$aic, BIC = f$bic,
                                 min_regime_months = min(round(colSums(f$w))))) }
}
# 线性 VAR(1) 作对照
x <- cbind(1, Yg[-nrow(Yg), ]); y <- Yg[-1, ]; E <- y - x %*% qr.solve(x, y); n <- nrow(y)
ll <- -n / 2 * (2 * log(2 * pi) + log(det(crossprod(E) / n)) + 2)
tab <- rbind(tab, data.frame(model = "VAR(1)", logL = ll, AIC = (-2 * ll + 18) / n,
                             BIC = (-2 * ll + 9 * log(n)) / n, min_regime_months = n))
write.csv(tab, "results/msvar_compare.csv", row.names = FALSE); print(tab)
# 主模型取两区制中 BIC 最小者
two <- grep("\\(2\\)", names(fits), value = TRUE); main <- two[which.min(sapply(fits[two], `[[`, "bic"))]
m <- fits[[main]]; cat("主模型", main, "\n"); print(m$B); print(m$Sig); print(m$P); print(colSums(m$w))
type <- sub("\\(.*", "", main)
pt <- lapply(1:2, function(j) irf(m, j, 1, 2))
boot <- list()
for (b in 1:200) {
  sim <- simulate(m, Yg)   # 第一个起点用模拟时的真实区制
  f <- fit_ms(sim$y, 2, type, starts = 3, maxit = 200, init = sim$w)
  if (!is.null(f)) boot[[length(boot) + 1]] <- sapply(1:2, function(j) irf(f, j, 1, 2))
}
arr <- simplify2array(boot); cat("bootstrap 有效次数", length(boot), "\n")
res <- do.call(rbind, lapply(1:2, function(j) data.frame(regime = j, h = 0:12, irf = pt[[j]],
  lower = apply(arr[, j, ], 1, quantile, .025), upper = apply(arr[, j, ], 1, quantile, .975))))
write.csv(res, "results/irf_gepu_risk.csv", row.names = FALSE); print(res[res$h %in% c(0,1,3,12), ])
prob <- data.frame(date = dates[-(1:2)], p_high = m$w[, 1]); write.csv(prob, "results/regime_prob.csv", row.names = FALSE)
yr <- tapply(prob$p_high > .5, format(prob$date, "%Y"), sum); print(yr)
mo <- tapply(prob$p_high > .5, format(prob$date, "%m"), sum); print(mo)

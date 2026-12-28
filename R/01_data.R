# 数据整理：先变换，再插补异常值，最后标准化
dir.create("results", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)
suppressPackageStartupMessages({library(readxl); library(tseries)})
raw <- as.data.frame(read_excel("data/indicators.xlsx"))
raw$date <- as.Date(raw$date)
# 影子银行原值为当年累计增量，还原为当月增量
mon <- as.integer(format(raw$date, "%m"))
raw$shadow_bank <- ifelse(mon == 1, raw$shadow_bank, raw$shadow_bank - c(NA, head(raw$shadow_bank, -1)))

yvars <- c("ind_growth", "cpi", "cn_3m_10y_spread")
slow  <- c("gdp_growth","fixed_inv_growth","pur_manager_index","export_gdp","property_price_growth",
           "non_perf_ratio","capital_adeq_ratio","loan_deposit","leve_ratio_non_fina",
           "leve_ratio_resid","shadow_bank","deficit_gdp","debt_ratio","fintech_index")
fast  <- c("sh_pe","ficticious_property_gdp","m2_gdp","rmb_volatility",
           "foreign_excha_reser_growth","cn_am_1y_spread")
xvars <- c(slow, fast)
keep <- raw$date >= as.Date("2008-03-01") & raw$date <= as.Date("2024-11-01")

stationary <- function(z) suppressWarnings(
  adf.test(z)$p.value < .05 && kpss.test(z)$p.value > .05)
transform_one <- function(v) {
  x <- raw[[v]]
  lv <- if (all(x > 0)) log(x) else x
  cand <- list(level = x, diff = c(NA, diff(lv)), diff2 = c(NA, NA, diff(lv, differences = 2)))
  ok <- sapply(cand[1:2], function(z) stationary(z[keep]))
  pick <- if (any(ok)) names(cand)[which(ok)[1]] else "diff"
  z <- cand[[pick]][keep]
  list(z = z, how = if (pick == "level") "原值" else if (all(x > 0)) "对数一阶差分" else "一阶差分",
       adf = suppressWarnings(adf.test(z)$p.value), kpss = suppressWarnings(kpss.test(z)$p.value))
}
fill_outlier <- function(z) {
  bad <- abs(z - mean(z)) > 5 * sd(z)
  if (any(bad)) z[bad] <- approx(which(!bad), z[!bad], which(bad), rule = 2)$y
  list(z = z, n = sum(bad))
}
# 季节调整：逐序列扣除各月份均值，消除季度 GDP 分母等造成的机械跳动
deseason <- function(z) z - ave(z, format(raw$date[keep], "%m")) + mean(z)
tr <- lapply(setNames(xvars, xvars), transform_one)
fl <- lapply(tr, function(a) fill_outlier(deseason(a$z)))
X <- scale(sapply(fl, `[[`, "z"))
Y <- scale(apply(as.matrix(raw[keep, yvars]), 2, deseason))   # 三个观测变量保持原值
dates <- raw$date[keep]
info <- data.frame(variable = xvars, transform = sapply(tr, `[[`, "how"),
                   adf_p = round(sapply(tr, `[[`, "adf"), 3), kpss_p = round(sapply(tr, `[[`, "kpss"), 3),
                   outliers = sapply(fl, `[[`, "n"), group = rep(c("slow","fast"), c(length(slow), length(fast))))
write.csv(info, "results/transforms.csv", row.names = FALSE)

pca <- function(M, k) { e <- eigen(crossprod(M), symmetric = TRUE)
  lam <- sqrt(ncol(M)) * e$vectors[, 1:k]; list(f = M %*% lam / ncol(M), share = e$values / sum(e$values)) }
K <- 6
all_pc <- pca(X, K); slow_pc <- pca(X[, slow], K)
b <- qr.solve(cbind(1, Y[, 3], slow_pc$f), all_pc$f)
Fac <- all_pc$f - Y[, 3, drop = FALSE] %*% b[2, , drop = FALSE]
# 第一因子的符号：使其与货币供应和杠杆指标正相关
if (sum(cor(Fac[, 1], X[, c("m2_gdp","leve_ratio_non_fina","leve_ratio_resid")])) < 0) Fac[, 1] <- -Fac[, 1]
pc_share <- all_pc$share

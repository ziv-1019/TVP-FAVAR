# 金融科技指数：最小最大归一化、熵权法、按银行总资产加权
library(readxl)
cnt <- as.data.frame(read_excel("data/fintech_counts.xlsx"))
ast <- as.data.frame(read_excel("data/bank_assets.xlsx")); ast <- ast[!is.na(ast[[2]]), ]
x <- as.matrix(cnt[, -(1:2)])
z <- apply(x, 2, function(v) (v - min(v)) / (max(v) - min(v)))
pr <- sweep(z, 2, colSums(z), "/"); pr[pr == 0] <- 1e-10
e <- -colSums(pr * log(pr)) / log(nrow(z)); w <- (1 - e) / sum(1 - e)
share <- setNames(ast[[3]] / sum(ast[[3]]), ast[[2]])
idx <- tapply(drop(z %*% w) * share[cnt[[2]]], cnt[[1]], sum)
dir.create("results", showWarnings = FALSE)
write.csv(data.frame(year = names(idx), fintech_index = as.numeric(idx)), "results/fintech_annual.csv", row.names = FALSE)
print(round(idx, 4))

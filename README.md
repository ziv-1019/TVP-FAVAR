# TVP-FAVAR for systemic financial risk in China

A time-varying parameter factor-augmented VAR estimates a monthly risk index from March 2008 to November 2024. A Markov-switching VAR then traces how risk responds to changes in global economic policy uncertainty (GEPU) in high- and low-volatility months.

![Monthly risk index with its 95% posterior band and first principal component](figures/risk_index.png)

## From indicators to responses

1. **Extract factors.** [Prepare 20 monthly indicators](R/01_data.R), adjust for seasonality and extract six principal components. Use the slow-moving indicators to isolate the contemporaneous contribution of the yield spread.
2. **Estimate the index.** [Fit a VAR(1)](R/02_tvp_favar.R) to the six factors and three observed series. A [C++ simulation smoother](src/dk.cpp) samples time-varying states. Three chains contribute 1,200 saved draws each after warm-up and thinning.
3. **Compare regimes.** [Fit switching models](R/04_gepu_risk.R) to the standardized first difference of GEPU and the standardized risk index. Among the two-regime models, MSIH has the lowest [BIC](results/msvar_compare.csv). Its intercepts and innovation covariances vary by regime.
4. **Trace a shock.** Order the GEPU change first and accumulate the response of risk over months 0–12 with the regime held fixed. The dashed lines show pointwise 95% intervals from a parametric bootstrap.

![Cumulative risk responses by volatility regime](figures/irf_gepu_risk.png)

[Risk estimates](results/risk_index.csv) · [Regime probabilities](figures/regime_prob.png) · [Chain diagnostics](results/mcmc_diagnostics.csv) · [Sensitivity to ordering and sample](results/irf_robustness.csv)

## Run the analysis

Place the [four input workbooks](data/README.md) in `data/`. The C++ routines require an R-compatible compiler toolchain, such as Rtools on Windows. Run from the repository root.

```r
install.packages(c("readxl", "tseries", "Rcpp", "RcppArmadillo"))
source("run_all.R", encoding = "UTF-8")
```

The runner builds the annual fintech index, fits three chains, compares regime specifications and writes tables to `results/` and plots to `figures/`.

## Methods

Bernanke, Boivin and Eliasz (2005) on factor-augmented VARs, Primiceri (2005) on time-varying parameters, Durbin and Koopman (2002) on simulation smoothing, and the TVP-FAVAR implementation by Koop and Korobilis.

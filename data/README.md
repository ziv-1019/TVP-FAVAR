# Input workbooks

Save each workbook in `data/` and put its headers in the first row of the first worksheet. The [analysis](../README.md) uses monthly observations from March 2008 through November 2024.

## Monthly indicators

Use `indicators.xlsx` with a `date` column set to the first of each month. Sort the rows chronologically and include January and February 2008 for the initial differences. The shadow banking series is a year-to-date flow that the script converts to monthly changes.

| Group | Column names |
| --- | --- |
| Observed | `ind_growth`, `cpi`, `cn_3m_10y_spread` |
| Slow | `gdp_growth`, `fixed_inv_growth`, `pur_manager_index`, `export_gdp`, `property_price_growth`, `non_perf_ratio`, `capital_adeq_ratio`, `loan_deposit`, `leve_ratio_non_fina`, `leve_ratio_resid`, `shadow_bank`, `deficit_gdp`, `debt_ratio`, `fintech_index` |
| Fast | `sh_pe`, `ficticious_property_gdp`, `m2_gdp`, `rmb_volatility`, `foreign_excha_reser_growth`, `cn_am_1y_spread` |

The [transformation table](../results/transforms.csv) records the selected transformation, stationarity tests and outlier count for each factor input.

## Regime model

Use `msvar_inputs.xlsx` with one row for each of the 201 months in the estimation window. The first three columns are `DATE`, GEPU and short-term cross-border capital flows, in that order. The model pairs GEPU changes with the estimated risk index. The capital flow series feeds a [separate diagnostic plot](../figures/capital_flow.png).

## Annual fintech index

- `fintech_counts.xlsx` has a year in column 1, a bank identifier in column 2 and one news count per keyword in the remaining columns.
- `bank_assets.xlsx` has the matching bank identifier in column 2 and total assets in column 3.

[The index script](../R/00_fintech_index.R) combines keyword counts using entropy weights and aggregates banks by asset share. It writes [annual values](../results/fintech_annual.csv). Supply the monthly `fintech_index` column separately in `indicators.xlsx`.

# Volatility dynamics of US ETFs: GARCH, BEKK and VAR

**How does volatility behave and spread between the broad market, tech stocks and a defensive sector?**

Financial econometrics project in R on three US ETFs, daily data from January 2019:

| Ticker | Asset | Role |
|---|---|---|
| SPY | S&P 500 | Market |
| QQQ | Nasdaq-100 | Tech / growth |
| XLU | Utilities Select Sector | Defensive sector |

## Method

1. **Prices**: download from Yahoo Finance (`quantmod`), base-100 comparison
2. **Returns**: daily log returns, descriptive statistics, correlation matrix, autocorrelation of returns and squared returns (volatility clustering)
3. **GARCH(1,1)** (`rugarch`): one model per ETF, conditional volatility over time
4. **BEKK(1,1)** (`mgarchBEKK`): joint volatility and conditional covariance for Market–Nasdaq and Market–Utilities
5. **VAR and impulse responses** (`vars`): how a shock on one ETF spreads to the others over 10 days

## Key results: GARCH(1,1)

| ETF | α (reaction to shocks) | β (memory) | Persistence α + β |
|---|---|---|---|
| SPY | 0.161 | 0.802 | 0.963 |
| QQQ | 0.135 | 0.842 | 0.977 |
| XLU | 0.087 | 0.869 | 0.957 |

- Volatility is **highly persistent** for all three ETFs (α + β close to 1): a volatility shock fades slowly.
- **The market reacts most strongly to new shocks** (highest α), while utilities react the least, consistent with their defensive profile.
- **The Nasdaq has the most persistent volatility**: once turbulence starts, it lasts longer.

Full model output (coefficients, robust standard errors, Ljung-Box and sign bias tests): [`garch_results.txt`](garch_results.txt).

## Limits and next steps

- The Ljung-Box tests on standardised and squared residuals show no remaining autocorrelation: GARCH(1,1) captures volatility clustering well.
- The goodness-of-fit test **rejects the normal distribution** for all three ETFs: a Student-t distribution would better capture fat tails.
- The sign bias test is **significant for SPY**: negative and positive shocks do not affect volatility the same way. An asymmetric model (GJR-GARCH or EGARCH) would be the natural extension.

## How to run

Open `volatility_analysis.R` in RStudio and run it from top to bottom. It downloads the data itself, so no data file is needed.

```r
install.packages(c("quantmod", "ggplot2", "rugarch", "mgarchBEKK", "vars"))
```

## Authors

**Fatima Zahra Rebbag** and **Rhania Yahi** · MSc in Finance, Financial Modelling track (AMSE / Centrale Méditerranée), 2026

# =============================================================================
# Volatility dynamics of US ETFs: market, Nasdaq and utilities
# Authors: Fatima Zahra Rebbag & Rhania Yahi
# MSc Finance, Financial Econometrics (AMSE / Centrale Méditerranée), 2026
#
# Assets (Yahoo Finance, adjusted close, daily, from 2019-01-01):
#   SPY (S&P 500, "MARKET"), QQQ (Nasdaq-100, "NASDAQ"), XLU (Utilities)
#
# 1. Prices and base-100 comparison
# 2. Log returns: descriptive statistics, correlations, ACF of returns
#    and squared returns (volatility clustering)
# 3. Univariate GARCH(1,1) for each ETF + conditional volatility
# 4. Bivariate BEKK(1,1): Market-Nasdaq and Market-Utilities
#    (conditional volatilities and covariance)
# 5. VAR model and impulse response functions
# =============================================================================

# Packages
library(quantmod)
library(ggplot2)
library(rugarch)
library(mgarchBEKK)
library(vars)

# Nettoyer l'environnement
rm(list = ls())
gc()


# -----------------------------------------------------------------------------
# 1. DATA: prices and base-100 comparison
# -----------------------------------------------------------------------------

# Download daily data since 2019
getSymbols(c("SPY", "QQQ", "XLU"),
           src = "yahoo",
           from = "2019-01-01")

# EXTRAIRE LES PRIX
MARKET <- Ad(SPY)
NASDAQ <- Ad(QQQ)
UTILITIES <- Ad(XLU)

# FUSIONNER LES DONNEES
data <- merge(MARKET, NASDAQ, UTILITIES)
colnames(data) <- c("MARKET", "NASDAQ", "UTILITIES")

#  SAUVEGARDER EN CSV
write.csv(data, "data.csv")

# PREPARATION DES DONNEES
data_df <- data.frame(
  Date = as.Date(time(data)),   
  MARKET = as.numeric(data[,1]),
  NASDAQ = as.numeric(data[,2]),
  UTILITIES = as.numeric(data[,3])
)

# normalisation à 100 
data_df$MARKET <- data_df$MARKET / data_df$MARKET[1] * 100
data_df$NASDAQ <- data_df$NASDAQ / data_df$NASDAQ[1] * 100
data_df$UTILITIES <- data_df$UTILITIES / data_df$UTILITIES[1] * 100

# graphique
ggplot(data_df, aes(x = Date)) +
  geom_line(aes(y = MARKET, color = "Market")) +
  geom_line(aes(y = NASDAQ, color = "Nasdaq")) +
  geom_line(aes(y = UTILITIES, color = "Utilities")) +
  labs(title = "Evolution comparée des ETF (base 100)",
       y = "Base 100",
       x = "Date",
       color = "ETF") +
  theme_minimal()


# -----------------------------------------------------------------------------
# 2. RETURNS: descriptive statistics, correlations, autocorrelations
# -----------------------------------------------------------------------------

# 2.1 Log returns and descriptive statistics

# calcul des rendements en log
returns <- diff(log(data))
colnames(returns) <- c("MARKET", "NASDAQ", "UTILITIES")
returns <- na.omit(returns)

# statistique descriptive
summary(returns)

# Moyennes journalières
mean_returns <- colMeans(returns)

# Ecart-type
sd_returns <- apply(returns, 2, sd)

# Min / Max
min_returns <- apply(returns, 2, min)
max_returns <- apply(returns, 2, max)

mean_returns
sd_returns
min_returns
max_returns

# Rdmt annualisé (%)
annual_returns <- mean_returns * 252 * 100
annual_returns


# 2.2 Correlation matrix

# Nettoyer les NA
returns <- na.omit(returns)

# Matrice de corrélation
cor_matrix <- cor(returns)

# Affichage
cor_matrix

# 2.3 ACF of returns and squared returns

# Nettoyer les NA
returns <- na.omit(returns)

# ACF des rendements
acf(returns[, "MARKET"], main = "ACF - MARKET")
acf(returns[, "NASDAQ"], main = "ACF - NASDAQ")
acf(returns[, "UTILITIES"], main = "ACF - UTILITIES")

# ACF DES RENDEMENTS AU CARRE

acf((returns[, "MARKET"])^2, main = "ACF² - MARKET")
acf((returns[, "NASDAQ"])^2, main = "ACF² - NASDAQ")
acf((returns[, "UTILITIES"])^2, main = "ACF² - UTILITIES")

# -----------------------------------------------------------------------------
# 3. UNIVARIATE GARCH(1,1)
# -----------------------------------------------------------------------------

# 3.1 Estimation


# Spécification GARCH(1,1)
spec <- ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1,1)),
  mean.model = list(armaOrder = c(0,0), include.mean = TRUE),
  distribution.model = "norm"
)

# Estimation pour les 3 ETF
garch_market <- ugarchfit(spec = spec, data = as.numeric(returns[, "MARKET"]))
garch_nasdaq <- ugarchfit(spec = spec, data = as.numeric(returns[, "NASDAQ"]))
garch_util   <- ugarchfit(spec = spec, data = as.numeric(returns[, "UTILITIES"]))

# Résultats
garch_market
garch_nasdaq
garch_util


# 3.2 Conditional volatility and variance


# EXTRACTION SIGMA

sigma_market <- sigma(garch_market)
sigma_nasdaq <- sigma(garch_nasdaq)
sigma_util   <- sigma(garch_util)

# VARIANCE

var_market <- sigma_market^2
var_nasdaq <- sigma_nasdaq^2
var_util   <- sigma_util^2

# DATES 

dates <- as.Date(time(returns))


# DATA FRAME SIGMA

df_sigma <- data.frame(
  Date = dates,
  MARKET = as.numeric(sigma_market),
  NASDAQ = as.numeric(sigma_nasdaq),
  UTILITIES = as.numeric(sigma_util)
)

# DATA FRAME VARIANCE

df_var <- data.frame(
  Date = dates,
  MARKET = as.numeric(var_market),
  NASDAQ = as.numeric(var_nasdaq),
  UTILITIES = as.numeric(var_util)
)

# GRAPHIQUE ECART-TYPE

ggplot(df_sigma, aes(x = Date)) +
  geom_line(aes(y = MARKET, color = "Market")) +
  geom_line(aes(y = NASDAQ, color = "Nasdaq")) +
  geom_line(aes(y = UTILITIES, color = "Utilities")) +
  labs(title = "Ecart-type conditionnel",
       x = "Date",
       y = "Sigma",
       color = "ETF") +
  theme_minimal()

# GRAPHIQUE VARIANCE

ggplot(df_var, aes(x = Date)) +
  geom_line(aes(y = MARKET, color = "Market")) +
  geom_line(aes(y = NASDAQ, color = "Nasdaq")) +
  geom_line(aes(y = UTILITIES, color = "Utilities")) +
  labs(title = "Variance conditionnelle",
       x = "Date",
       y = "Variance",
       color = "ETF") +
  theme_minimal()


# -----------------------------------------------------------------------------
# 4. BIVARIATE BEKK(1,1)
# -----------------------------------------------------------------------------

# 4.1 Market - Nasdaq


# Données propres
returns_clean <- na.omit(returns)

# Matrice
bekk_data <- cbind(
  MARKET = as.numeric(returns_clean[, "MARKET"]) * 100,
  NASDAQ = as.numeric(returns_clean[, "NASDAQ"]) * 100
)

# Estimation BEKK(1,1)
bekk_model <- BEKK(bekk_data, order = c(1,1))

# Extraction Σt
H_t <- bekk_model$H.estimated

# Variances et covariance
var_market <- sapply(H_t, function(x) x[1,1])
var_nasdaq <- sapply(H_t, function(x) x[2,2])
cov_m_n    <- sapply(H_t, function(x) x[1,2])

# Volatilité
vol_market <- sqrt(var_market)
vol_nasdaq <- sqrt(var_nasdaq)


# GRAPHIQUES

par(mfrow=c(3,1), mar=c(3,4,2,1))

# Volatilité Market
plot(vol_market, type="l", col="blue",
     main="Volatilité Actif 1 (Market)",
     xlab="Temps",
     ylab="σ_t")

# Volatilité Nasdaq
plot(vol_nasdaq, type="l", col="red",
     main="Volatilité Actif 2 (Nasdaq)",
     xlab="Temps",
     ylab="σ_t")

# Covariance
plot(cov_m_n, type="l", col="black",
     main="Covariance conditionnelle (Market - Nasdaq)",
     xlab="Temps",
     ylab="Cov_t")


# 4.2 Market - Utilities


# Données propres
returns_clean <- na.omit(returns)

#  Matrice (MARKET + UTILITIES)
bekk_data_2 <- cbind(
  MARKET = as.numeric(returns_clean[, "MARKET"]) * 100,
  UTILITIES = as.numeric(returns_clean[, "UTILITIES"]) * 100
)

#  Estimation BEKK(1,1)
bekk_model_2 <- BEKK(bekk_data_2, order = c(1,1))

# Extraction Σt
H_t_2 <- bekk_model_2$H.estimated

# Variances et covariance
var_market_2 <- sapply(H_t_2, function(x) x[1,1])
var_util_2   <- sapply(H_t_2, function(x) x[2,2])
cov_m_u      <- sapply(H_t_2, function(x) x[1,2])

# Volatilité (IMPORTANT)
vol_market_2 <- sqrt(var_market_2)
vol_util_2   <- sqrt(var_util_2)


# GRAPHIQUES

par(mfrow=c(3,1), mar=c(3,4,2,1))

# Volatilité Market
plot(vol_market_2, type="l", col="blue",
     main="Volatilité Actif 1 (Market)",
     xlab="Temps",
     ylab="σ_t")

# Volatilité Utilities
plot(vol_util_2, type="l", col="green",
     main="Volatilité Actif 2 (Utilities)",
     xlab="Temps",
     ylab="σ_t")

# Covariance
plot(cov_m_u, type="l", col="black",
     main="Covariance conditionnelle (Market - Utilities)",
     xlab="Temps",
     ylab="Cov_t")

# -----------------------------------------------------------------------------
# 5. VAR MODEL AND IMPULSE RESPONSES
# -----------------------------------------------------------------------------


# Données propres
returns_clean <- na.omit(returns)

# Transformer en data frame
var_data <- data.frame(
  MARKET = as.numeric(returns_clean[, "MARKET"]),
  NASDAQ = as.numeric(returns_clean[, "NASDAQ"]),
  UTILITIES = as.numeric(returns_clean[, "UTILITIES"])
)

# Choix du nombre de retards
lag_select <- VARselect(var_data, lag.max = 10, type = "const")
lag_select

# Estimation VAR (ex: p = 2)
var_model <- VAR(var_data, p = 2, type = "const")

summary(var_model)


# IRF

irf_market <- irf(var_model,
                  impulse = "MARKET",
                  response = c("MARKET","NASDAQ","UTILITIES"),
                  n.ahead = 10,
                  boot = TRUE)

irf_nasdaq <- irf(var_model,
                  impulse = "NASDAQ",
                  response = c("MARKET","NASDAQ","UTILITIES"),
                  n.ahead = 10,
                  boot = TRUE)

irf_util <- irf(var_model,
                impulse = "UTILITIES",
                response = c("MARKET","NASDAQ","UTILITIES"),
                n.ahead = 10,
                boot = TRUE)

# Graphiques
plot(irf_market)
plot(irf_nasdaq)
plot(irf_util)

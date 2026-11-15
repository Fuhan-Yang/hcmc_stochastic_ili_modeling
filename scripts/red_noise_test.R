rm(list = ls())
library(dplyr)
load("Rdata/smoothed_daily_inc_df.Rdata")
source("functions/get_spect.R")

### Test 1: fit AR(1) and test if data has significantly different spectrum 
x   <- new_inc_df$ili
ar1 <- lm(ili ~ ili_7d_lag, data = new_inc_df)
rho <- coef(ar1)[["ili_7d_lag"]]
s2  <- sigma(ar1)^2
df <- 2

sp <- spectrum(x, method = "pgram", fast = FALSE, plot = FALSE)

summary <- data.frame(cycle = 1 / sp$freq,
                      spec  = sp$spec,
                      null  = s2 / (1 - 2 * rho * cos(2 * pi * sp$freq) + rho^2)) %>%
  filter(cycle > 100, cycle < 450) %>%
  mutate(r       = spec / null,
         p_upper = 1- pchisq(r*df, df),                   
         p_lower = pchisq(r*df,df),
         p_max   = 1 - (1 - p_upper)^n())     




library(multitaper)

dt <- 1; nw <- 3; k <- 5; nu <- 2 * k       # nu = 2K degrees of freedom


x = inc_df$ili
## 1. Multitaper spectrum (adaptive weighting off, so dof is exactly 2K)
s    <- spec.mtm(ts(x, deltat = dt), nw = nw, k = k,
                 adaptiveWeighting = FALSE, returnZeroFreq = FALSE, plot = FALSE)
freq <- s$freq
spec <- s$spec

## 2. AR(1) null spectrum, scaled to the observed spectrum's mean level
rho   <- ar(x, order.max = 1, aic = FALSE, method = "yule-walker")$ar
shape <- (1 - rho^2) / (1 - 2 * rho * cos(2 * pi * freq * dt) + rho^2)
S0    <- shape * mean(spec) / mean(shape)

## 3. Pointwise test: R(f) = spec / S0 ~ chi2_nu / nu under the null
R       <- spec / S0
p_upper <- 1 - pchisq(R * nu, nu)           # more power than AR(1)
p_lower <- pchisq(R * nu, nu)               # less power than AR(1)
q_upper <- p.adjust(p_upper, method = "BH") # FDR across frequencies

res <- data.frame(freq, period = 1 / freq, power = spec, null = S0,
                  ratio = R, p_upper, q_upper, p_lower)
print(subset(res, q_upper < 0.05), digits = 3)   # frequencies significant after FDR

## 4. Plot with pointwise 95% band
band <- S0 %o% qchisq(c(0.025, 0.975), nu) / nu
plot(freq, spec, type = "l", log = "y", xlab = "Frequency", ylab = "Power")
lines(freq, S0, col = "blue", lwd = 2)
lines(freq, band[, 2], col = "red", lty = 2)
lines(freq, band[, 1], col = "red", lty = 2)
legend("topright", bty = "n", lty = c(1, 1, 2), col = c("black", "blue", "red"),
       legend = c("MTM spectrum", "AR(1) null", "95% pointwise band"))







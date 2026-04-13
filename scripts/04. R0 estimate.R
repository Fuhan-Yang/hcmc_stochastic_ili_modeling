rm(list = ls())
setwd(rstudioapi::getActiveProject())

source('functions/Detrend and Smooth.R')
load('Rdata/smoothed_daily_inc_df.Rdata')
load('Rdata/smth_weather.Rdata')

setwd("models/")

### Euler-approximated time ###
time = (1/(2 - exp(-16/365000) - exp(-0.2)))


## SIRS ##
# R0 = beta * time
load('sirs_sto_bd/sirs_sto_bd_par_ests.Rdata')

par_mle = est['mle','beta']
par_low = est['lower','beta']
par_up = est['upper','beta']

# R0 mle
par_mle * time

# R0 lower
par_low * time

# R0 upper
par_up * time

## For time-varying R0, get R0min and R0max at the extreme value of the time-varying covariate ###

## SIRS with AH ##
# R0 = beta + a* exp(w*AH)
load('sirs_sto_ah/sirs_sto_ah_par_ests.Rdata')

par_mle = est['mle',which(colnames(est) %in% c('beta','a','w'))]
par_lower = est['lower',which(colnames(est) %in% c('beta','a','w'))]
par_upper = est['upper',which(colnames(est) %in% c('beta','a','w'))]

# time-varying R0 #
(par_mle['beta'] + par_mle['a']*exp(par_mle['w']*smth_weather$AH))*time -> mle_R0_t
range(mle_R0_t) # the range of time-varying R0 given MLE 

(par_lower['beta'] + par_lower['a']*exp(par_lower['w']*smth_weather$AH))*time -> lower_R0_t
range(lower_R0_t) # the range of time-varying R0 given 2.5% est

(par_upper['beta'] + par_upper['a']*exp(par_upper['w']*smth_weather$AH))*time -> upper_R0_t
range(upper_R0_t) # the range of time-varying R0 given 97.5% est

# R0_mean: 
mean(mle_R0_t)
# R0 mean 95% CI: range(R0_mean): 
c(mean(lower_R0_t),mean(upper_R0_t))

# R0_min:
min(mle_R0_t)
# R0_min 95% CI: 
c(min(lower_R0_t),min(upper_R0_t))

# R0_max: 
max(mle_R0_t)
# R0_max 95% CI: 
c(max(lower_R0_t),max(upper_R0_t))




### SIRS with school ###
# R0 = beta - a_school*exp(-((d-190)/sigma)^2)
load('sirs_sto_school_bd/sirs_sto_bd_school_par_ests.Rdata')
load('sirs_sto_school_bd/sirs_sto_bd_school_mles.Rdata')
d = as.numeric(format(seq(as.Date('2010-01-01'), as.Date('2019-12-31'), '1 day'),'%j')) 

par_lower = est['lower',which(colnames(est) %in% c('beta','pi','rho','a','sigma'))]
par_upper = est['upper',which(colnames(est) %in% c('beta','pi','rho','a','sigma'))]
par_mle = est['mle',which(colnames(est) %in% c('beta','pi','rho','a','sigma'))]

# time-varying R0 #
(par_mle['beta'] - par_mle['a']*exp(-((d-190)/par_mle['sigma'])^2))*time -> mle_R0_t
range(mle_R0_t) # the range of time-varying R0 given MLE 

(par_lower['beta'] - par_lower['a']*exp(-((d-190)/par_lower['sigma'])^2))*time -> lower_R0_t
range(lower_R0_t) # the range of time-varying R0 given 2.5% est

(par_upper['beta'] - par_upper['a']*exp(-((d-190)/par_upper['sigma'])^2))*time -> upper_R0_t
range(upper_R0_t) # the range of time-varying R0 given 97.5% est

# R0_mean: 
mean(mle_R0_t)
# R0 mean 95% CI: range(R0_mean): 
c(mean(lower_R0_t),mean(upper_R0_t))

# R0_min:
min(mle_R0_t)
# R0_min 95% CI: 
c(min(lower_R0_t),min(upper_R0_t))

# R0_max: 
max(mle_R0_t)
# R0_max 95% CI: 
c(max(lower_R0_t),max(upper_R0_t))



### SIRS with AH school ###
# R0 = beta - a_school*exp(-((d-190)/sigma)^2) + a_ah* exp(w*AH)
load('sirs_sto_ah_school_bd/sirs_sto_ah_school_bd_par_ests.Rdata')

d = as.numeric(format(seq(as.Date('2010-01-01'), as.Date('2019-12-31'), '1 day'),'%j')) 
# ah

par_mle = est['mle',which(colnames(est) %in% c('beta','pi','rho','a_school','sigma','a_ah','w'))]
par_lower = est['lower',which(colnames(est) %in% c('beta','pi','rho','a_school','sigma','a_ah','w'))]
par_upper = est['upper',which(colnames(est) %in% c('beta','pi','rho','a_school','sigma','a_ah','w'))]

# time-varying R0 #
(par_mle['beta'] - par_mle['a_school']*exp(-((d-190)/par_mle['sigma'])^2) + par_mle['a_ah']*exp(par_mle['w']*smth_weather$AH))*time -> mle_R0_t
range(mle_R0_t) # the range of time-varying R0 given MLE 

(par_lower['beta'] - par_lower['a_school']*exp(-((d-190)/par_lower['sigma'])^2) + par_lower['a_ah']*exp(par_lower['w']*smth_weather$AH))*time -> lower_R0_t
range(lower_R0_t) # the range of time-varying R0 given 2.5% est

(par_upper['beta'] - par_upper['a_school']*exp(-((d-190)/par_upper['sigma'])^2) + par_upper['a_ah']*exp(par_upper['w']*smth_weather$AH))*time -> upper_R0_t
range(upper_R0_t) # the range of time-varying R0 given 97.5% est

# R0_mean: 
mean(mle_R0_t)
# R0 mean 95% CI: range(R0_mean): 
c(mean(lower_R0_t),mean(upper_R0_t))

# R0_min:
min(mle_R0_t)
# R0_min 95% CI: 
c(min(lower_R0_t),min(upper_R0_t))

# R0_max: 
max(mle_R0_t)
# R0_max 95% CI: 
c(max(lower_R0_t),max(upper_R0_t))


#SIRS with SH temp U-shaped #
#R0 = ((a*AH^2 + b*AH + c)*(tc/temp)^texp)
load('sirs_sto_sh_temp_u/sirs_sto_sh_temp_u_par_ests.Rdata')

par_mle = est['mle',which(colnames(est) %in% c('beta','a','b','c','tc','texp','pi','rho'))]
par_lower = est['lower',which(colnames(est) %in% c('beta','a','b','c','tc','texp','pi','rho'))]
par_upper = est['upper',which(colnames(est) %in% c('beta','a','b','c','tc','texp','pi','rho'))]

# R0 mle #
(par_mle['beta'] + (par_mle['a']*smth_weather$SH^2 + par_mle['b'] * smth_weather$SH + par_mle['c'])*(par_mle['tc']/smth_weather$temperature_2m)^par_mle['texp']/time)*time -> mle_R0_t
# R0 lower #
(par_mle['beta'] + (par_lower['a']*smth_weather$SH^2 + par_lower['b'] * smth_weather$SH + par_lower['c'])*(par_lower['tc']/smth_weather$temperature_2m)^par_lower['texp']/time)*time -> lower_R0_t
# R0 lower #
(par_mle['beta'] + (par_upper['a']*smth_weather$SH^2 + par_upper['b'] * smth_weather$SH + par_upper['c'])*(par_upper['tc']/smth_weather$temperature_2m)^par_upper['texp']/time)*time -> upper_R0_t

# R0_mean:
mean(mle_R0_t)
# R0 mean 95% CI: range(R0_mean):
c(mean(lower_R0_t),mean(upper_R0_t))

# R0_min:
min(mle_R0_t)
# R0_min 95% CI:
c(min(lower_R0_t),min(upper_R0_t))

# R0_max:
max(mle_R0_t)
# R0_max 95% CI:
c(max(lower_R0_t),max(upper_R0_t))


## SIRS with SH temp school ##
# R0 = ((a*AH^2 + b*AH + c)*(tc/temp)^texp) - a_school*exp(-((d-190)/sigma)^2)
load("sirs_sto_sh_temp_school_u/sirs_sto_sh_temp_school_u_par_ests.Rdata")

d = as.numeric(format(smth_weather$date,'%j'))

par_mle = est['mle',which(colnames(est) %in% c('beta','a','b','c','tc','texp','pi','rho','a_school','sigma'))]
par_lower = est['lower',which(colnames(est) %in% c('beta','a','b','c','tc','texp','pi','rho','a_school','sigma'))]
par_upper = est['upper',which(colnames(est) %in% c('beta','a','b','c','tc','texp','pi','rho','a_school','sigma'))]


# R0 mle #
(par_mle['beta'] + (par_mle['a']*smth_weather$SH^2 + par_mle['b'] * smth_weather$SH + par_mle['c'])*(par_mle['tc']/smth_weather$temperature_2m)^par_mle['texp']/time -
  par_mle['a_school']*exp(-((d-190)/par_mle['sigma'])^2))*time -> mle_R0_t
# R0 lower #
(par_mle['beta'] + (par_lower['a']*smth_weather$SH^2 + par_lower['b'] * smth_weather$SH + par_lower['c'])*(par_lower['tc']/smth_weather$temperature_2m)^par_lower['texp']/time -
  par_upper['a_school']*exp(-((d-190)/par_upper['sigma'])^2))*time -> lower_R0_t
# R0 lower #
(par_mle['beta'] + (par_upper['a']*smth_weather$SH^2 + par_upper['b'] * smth_weather$SH + par_upper['c'])*(par_upper['tc']/smth_weather$temperature_2m)^par_upper['texp']/time -
  par_lower['a_school']*exp(-((d-190)/par_lower['sigma'])^2))*time -> upper_R0_t

# R0_mean:
mean(mle_R0_t)
# R0 mean 95% CI: range(R0_mean):
c(mean(lower_R0_t),mean(upper_R0_t))

# R0_min:
min(mle_R0_t)
# R0_min 95% CI:
c(min(lower_R0_t),min(upper_R0_t))

# R0_max:
max(mle_R0_t)
# R0_max 95% CI:
c(max(lower_R0_t),max(upper_R0_t))


#### SIRS SH temp linear #####
load('sirs_sto_sh_temp_linear/sirs_sto_sh_temp_linear_par_ests.Rdata')

par_mle = est['mle',which(colnames(est) %in% c('beta','b','c','tc','texp','pi','rho'))]
par_lower = est['lower',which(colnames(est) %in% c('beta','b','c','tc','texp','pi','rho'))]
par_upper = est['upper',which(colnames(est) %in% c('beta','b','c','tc','texp','pi','rho'))]

# R0 mean #
(par_mle['beta'] + (par_mle['b'] * smth_weather$SH + par_mle['c'])*(par_mle['tc']/smth_weather$temperature_2m)^par_mle['texp']/time)*time -> mle_R0_t
summary(mle_R0_t)

# R0 min #
(par_lower['beta'] + (par_lower['b'] * smth_weather$SH + par_lower['c'])*(par_lower['tc']/smth_weather$temperature_2m)^par_lower['texp']/time)*time -> min_R0_t
summary(min_R0_t)

# R0 max #
(par_upper['beta'] + (par_upper['b'] * smth_weather$SH + par_upper['c'])*(par_upper['tc']/smth_weather$temperature_2m)^par_upper['texp']/time)*time -> max_R0_t
summary(max_R0_t)












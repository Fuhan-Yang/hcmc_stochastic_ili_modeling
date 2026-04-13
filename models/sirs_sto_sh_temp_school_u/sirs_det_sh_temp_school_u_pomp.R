### SIRS SH temp ###
rm(list = ls())
library(dplyr)
library(pomp)

setwd("~/github/core-tropical-flu-modeling/RoarCollab/20260117_sirs_sto_sh_temp_school_u_base")
load('smth_weather.Rdata')
load('smoothed_daily_inc_df.Rdata')

########### pomp component #########
sh = smth_weather$SH
sh = rep(sh, 3)
sh = c(sh, sh[1])

temp = smth_weather$temperature_2m
temp = rep(temp, 3)
temp = c(temp, temp[1])

## start point is 1990-01-01 ##
days_in_year <- data.frame(date = seq(as.Date('1990-01-01'),as.Date('2019-12-31'), '1 day'))

days_in_year %>%
  mutate(d = as.numeric(format(date,'%j')),
         daynum = as.numeric(difftime(date, as.Date('1989-12-31')))) %>%
  select(daynum,d) -> days_in_year

weather_school_df = data.frame(daynum = c(1: max(inc_df$daynum)),
                               sh = sh[c(1: max(inc_df$daynum))],
                               temp = temp[c(1: max(inc_df$daynum))],
                               d = days_in_year$d[c(1: max(inc_df$daynum))])

### initial condition ###
sirs_init = Csnippet("
  S = N-300;
  I1 = 300;
  I2 = 0; 
  R1 = R2 = R3 = 0;
  J = 0;
")

### process model ###

## stochastic version ##
sirs_sh_temp_school_u_step <- Csnippet(r"{
  double pR = 1-exp(-3/pi*dt);
  double pI = 1-exp(-2*mu_IR*dt);
  double pI_tot = 1-exp(-mu_IR*dt);
  double pB = 1-exp(-B*dt);
  double pM = 1-exp(-m*dt);
  double beta_tot = beta + (a*pow(sh,2) + b*sh + c)*pow((tc/temp),texp)*(pI_tot+pM)-a_school*exp(-(d-190) * (d-190)/(sigma * sigma));
  
  double dN_SI = S*(1-exp(-beta_tot*(I1+I2)/N*dt));
  double dN_I1 = I1*pI;
  double dN_I2 = I2*pI;
  double dN_R1 = R1*pR;
  double dN_R2 = R2*pR;
  double dN_R3 = R3*pR;
 
  S  += dN_R3 - dN_SI + N*pB - S*pM;
  I1 += dN_SI - dN_I1 - I1*pM;
  I2 += dN_I1 - dN_I2 - I2*pM;
  R1 += dN_I2 - dN_R1 - R1*pM;
  R2 += dN_R1 - dN_R2 - R2*pM;
  R3 += dN_R2 - dN_R3 - R3*pM;
  J  = dN_SI;
}")

### measure model ###
inc_dmeas <- Csnippet(r"{
  if (J < 0) {
    lik = R_NegInf;
  } else if (!R_FINITE(S) || !R_FINITE(I1) || !R_FINITE(I2) ||
             !R_FINITE(J) || !R_FINITE(R1) || !R_FINITE(R2) ||
             !R_FINITE(R3)) {
    lik = R_NegInf;
   lik = -1E32;
  } else if (ISNA(ili)) {
    lik = (give_log) ? 0 : 1;
  } else {
    lik = dpois(ili,rho*J,give_log);
  }
  // Rprintf("%lg %lg\n",S,beta);
}")

inc_rmeas <- Csnippet(r"{
  ili = rpois(J*rho);
}")

sirs_det_sh_temp_school_u = 
  pomp(data = inc_df,
       times = 'daynum',
       t0 = 1,
       rinit = sirs_init,
       rprocess = euler(sirs_sh_temp_school_u_step, delta.t = 1),
       rmeasure = inc_rmeas,
       dmeasure = inc_dmeas,
       covar = covariate_table(weather_school_df, times = 'daynum'),
       obsnames = 'ili',
       statenames = c('S','I1','I2','R1','R2','R3','J'),
       paramnames = c('beta','a','b','c','tc','texp','B','m','mu_IR','pi','N','rho','a_school','sigma'),
       accumvars = 'J')

save(sirs_det_sh_temp_school_u,file = 'sirs_det_sh_temp_school_u_pomp.Rdata')

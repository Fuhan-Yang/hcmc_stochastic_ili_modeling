### pfilter fine grid search ###
rm(list = ls())
library(dplyr)
library(pomp)
library(doParallel)
library(doRNG)

setwd(rstudioapi::getActiveProject())

### scale the ILI zeta score into ILI incident cases ###
source('functions/mif2_pipeline.R')
load('Rdata/smoothed_daily_inc_df.Rdata')
load("Rdata/smoothed_weather.Rdata")

setwd("models/sirs_sto_ah/")

########### pomp component #########
ah = smth_weather$AH
ah = rep(ah, 3)
ah = c(ah, ah[1])

ah_df = data.frame(daynum = c(1: max(inc_df$daynum)),
                   ah = ah[c(1: max(inc_df$daynum))])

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
sirs_ah_step <- Csnippet(r"{
  double pR = 1-exp(-3/pi*dt);
  double pI = 1-exp(-2*mu_IR*dt);
  double pB = 1-exp(-B*dt);
  double pM = 1-exp(-m*dt);
  double beta_tot = beta + a*exp(w*ah);
  double dN_SI = rbinom(S,1-exp(-beta_tot*(I1+I2)/N*dt));
  double dN_I1 = rbinom(I1,pI);
  double dN_I2 = rbinom(I2,pI);
  double dN_R1 = rbinom(R1,pR);
  double dN_R2 = rbinom(R2,pR);
  double dN_R3 = rbinom(R3,pR);
  S  += dN_R3 - dN_SI + rbinom(N,pB) - rbinom(S,pM);
  I1 += dN_SI - dN_I1 - rbinom(I1,pM);
  I2 += dN_I1 - dN_I2 - rbinom(I2,pM);
  R1 += dN_I2 - dN_R1 - rbinom(R1,pM);
  R2 += dN_R1 - dN_R2 - rbinom(R2,pM);
  R3 += dN_R2 - dN_R3 - rbinom(R3,pM);
  J  = dN_SI;
}")

### measure model ###
inc_dmeas <- Csnippet(r"{
  if ( beta + a*exp(w*ah) < 0 || J < 0) {
       lik = -1E32;
  } else if (!R_FINITE(S) || !R_FINITE(I1) || !R_FINITE(I2) ||
             !R_FINITE(J) || !R_FINITE(R1) || !R_FINITE(R2) ||
             !R_FINITE(R3)) {
    lik = -1E32;
  } else if (ISNA(ili)) {
    lik = (give_log) ? 0 : 1;
  } else {
    lik = dpois(ili,rho*J,give_log);
  }
}")

inc_rmeas <- Csnippet(r"{
  ili = rpois(J*rho);
}")

sirs_sto_ah = 
  pomp(data = inc_df,
       times = 'daynum',
       t0 = 1,
       rinit = sirs_init,
       rprocess = euler(sirs_ah_step,delta.t = 1),
       rmeasure = inc_rmeas,
       dmeasure = inc_dmeas,
       covar = covariate_table(ah_df, times = 'daynum'),
       obsnames = 'ili',
       statenames = c('S','I1','I2','R1','R2','R3','J'),
       paramnames = c('beta','mu_IR','pi','N','rho','a','w','B','m'),
       accumvars = 'J')

save(sirs_sto_ah,file = 'sirs_sto_ah_pomp.Rdata')

fixed_params = c(mu_IR = 0.2, N = 1e7, B = 16/365000,m = 16/365000)

paramnames = sirs_sto_ah@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

partrans_C = parameter_trans(
  toEst=Csnippet("T_beta = logit((beta - 0.16)/0.24);
                        T_pi = logit((pi - 50)/450);
                        T_rho = logit(rho/0.015);
                        T_a = logit((a + 1)/2);
                        T_w = logit((w + 100)/200);"),
  fromEst=Csnippet("beta = 0.24 * expit(T_beta) + 0.16;
                          pi = 450 * expit(T_pi) + 50;
                          rho = 0.015 * expit(T_rho);
                          a = 2*expit(T_a) - 1;
                          w = 200*expit(T_w) - 100;"))

#### level 1: quick run exploring param space ####
run_mif(po = sirs_sto_ah,
        params_lower = c(beta=0.16,rho=1e-4,pi= 50, a = -1, w = -50),
        params_upper = c(beta=0.4,rho=1e-2,pi = 500, a = 1, w = 1),
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a = 0.01, w = 0.01),
        partrans_C = partrans_C,
        nseq = 200, np = 1000, nmif = 20, pf_np = 2000,
        mod_name = 'sirs_sto_ah',level = 1)

### param range for next run ###
load('sirs_sto_ah_ll_global1.Rdata')

paramnames = sirs_sto_ah@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range,na.rm = T)

#### level 2: long mif2 run on 95% param range ####
run_mif(po = sirs_sto_ah,
        params_lower = new_range[1,],
        params_upper = new_range[2,],
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a = 0.01, w = 0.01),
        partrans_C = partrans_C,
        nseq = 200, np = 1000, nmif = 100, pf_np = 2000,
        mod_name = 'sirs_sto_ah',level = 2)

### param range for next run ###
load('sirs_sto_ah_ll_global2.Rdata')

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range)

#### level 3: long and accurate mif2 run on 95% param range ####
run_mif(po = sirs_sto_ah,
        params_lower = new_range[1,],
        params_upper = new_range[2,],
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a = 0.01, w = 0.01),
        partrans_C = partrans_C,
        nseq = 200, np = 1000, nmif = 100, pf_np = 5000,
        np_cont = 2000, nmif_cont = 100,
        par_rw_cont = rw_sd(beta=0.02,rho=0.005,pi=0.01,a = 0.01, w = 0.01),
        mod_name = 'sirs_sto_ah',level = 3)

### param range for next run ###
load('sirs_sto_ah_ll_global3.Rdata')

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range)

##### level 4: long mif2 run on 95% param range, decrease rw for convergence ###
run_mif(po = sirs_sto_ah,
        params_lower = new_range[1,],
        params_upper = new_range[2,],
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a = 0.01, w = 0.01),
        partrans_C = partrans_C,
        nseq = 200, np = 2000, nmif = 100, pf_np = 5000,
        np_cont = 2000, nmif_cont = 100,
        par_rw_cont = rw_sd(beta=0.01,rho=0.0025,pi=0.005,a = 0.005, w = 0.005),
        mod_name = 'sirs_sto_ah',level = 4)



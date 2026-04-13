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

setwd("models/sirs_sto_bd_ah_school/")

########### pomp component #########
ah = smth_weather$AH
ah = rep(ah, 3)
ah = c(ah, ah[1])

## start point is 1990-01-01 ##
days_in_year <- data.frame(date = seq(as.Date('1990-01-01'),as.Date('2019-12-31'), '1 day'))

days_in_year %>%
  mutate(d = as.numeric(format(date,'%j')),
         daynum = as.numeric(difftime(date, as.Date('1989-12-31')))) %>%
  select(daynum,d) -> days_in_year

ah_school_df = data.frame(daynum = c(1: max(inc_df$daynum)),
                          ah = ah,
                          d = days_in_year$d)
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
sirs_ah_school_bd_step <- Csnippet(r"{
                                   
  double pR = 1-exp(-3/pi*dt);
  double pI = 1-exp(-2*mu_IR*dt);
  double pB = 1-exp(-b*dt);
  double pM = 1-exp(-m*dt);
  
  double beta_ah = beta + a_ah*exp(w*ah);
  double beta_tot = beta_ah - a_school*exp(-(d-190) * (d-190)/(sigma * sigma));
  double dN_SI = rbinom(S,1-exp(-beta_tot*(I1+I2)/N*dt));
  // if (!R_FINITE(dN_SI)) {
    // Rprintf("S,I1,I2,N,beta,dN_SI=%lg,%lg,%lg,%lg,%lg,%lg\n",
      //      S,I1,I2,N,beta_tot,dN_SI);
    // err("bad rate");
 // }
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
  if ( beta + a_ah*exp(w*ah) < 0 || beta + a_ah*exp(w*ah) - a_school*exp(-(d-190) * (d-190)/(sigma * sigma)) < 0 || J < 0) {
    lik = R_NegInf;
    // Rprintf("beta\n");
  } else if (!R_FINITE(S) || !R_FINITE(I1) || !R_FINITE(I2) ||
             !R_FINITE(J) || !R_FINITE(R1) || !R_FINITE(R2) ||
             !R_FINITE(R3)) {
    lik = R_NegInf;
    // Rprintf("NA\n");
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

sirs_sto_ah_school_bd = 
  pomp(data = inc_df,
       times = 'daynum',
       t0 = 1,
       rinit = sirs_init,
       rprocess = euler(sirs_ah_school_bd_step,delta.t = 1),
       rmeasure = inc_rmeas,
       dmeasure = inc_dmeas,
       covar = covariate_table(ah_school_df, times = 'daynum'),
       obsnames = 'ili',
       statenames = c('S','I1','I2','R1','R2','R3','J'),
       paramnames = c('beta','mu_IR','pi','N','rho','a_ah','w','a_school','sigma','b','m'),
       accumvars = 'J')

save(sirs_sto_ah_school_bd,file = 'sirs_sto_ah_school_bd_pomp.Rdata')

fixed_params = c(mu_IR = 0.2, N = 1e7, b = 16/365000, m = 16/365000)

paramnames = sirs_sto_ah_school_bd@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

partrans_C = parameter_trans(
  toEst=Csnippet("T_beta = logit((beta - 0.16)/0.24);
                  T_pi = logit((pi - 50)/450);
                  T_rho = logit(rho/0.015);
                  T_a_ah = logit((a_ah + 1)/2);
                  T_w = logit((w + 100)/200);
                  T_a_school = logit((a_school-1e-6)/(0.1-1e-6));
                  T_sigma = logit((sigma - 2)/18);"),
  fromEst=Csnippet("beta = 0.24 * expit(T_beta) + 0.16;
                    pi = 450 * expit(T_pi) + 50;
                    rho = 0.015 * expit(T_rho);
                    a_ah = 2*expit(T_a_ah) - 1;
                    w = 200*expit(T_w) - 100;
                    a_school = expit(T_a_school) * (0.1-1e-6) + 1e-6;
                    sigma = expit(T_sigma)*18 + 2;"))

#### level 1: quick run exploring param space ####
run_mif(po = sirs_sto_ah_school_bd,
        fixed_params = fixed_params,
        params_lower = c(beta=0.16,rho=1e-4,pi= 50, a_ah = -1, w = -50, a_school = 1e-3,sigma = 2),
        params_upper = c(beta=0.4,rho=1e-2,pi = 500, a_ah = 1, w = 1, a_school = 0.09, sigma = 20),
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a_ah = 0.01, w = 0.01, a_school=0.005, sigma=0.01),
        partrans_C = partrans_C,
        nseq = 160, np = 1000, nmif = 20, pf_np = 2000,
        mod_name = 'sirs_sto_ah_school_bd',level = 1)

### param range for next run ###
load('sirs_sto_ah_school_bd_ll_global1.Rdata')

paramnames = sirs_sto_ah_school_bd@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range,na.rm = T)

#### level 2: long mif2 run on 95% param range ####
run_mif(po = sirs_sto_ah_school_bd,
        fixed_params = fixed_params, 
        params_lower = new_range[1,],
        params_upper = new_range[2,],
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a_ah = 0.01, w = 0.01, a_school=0.005, sigma=0.01),
        partrans_C = partrans_C,
        nseq = 160, np = 1000, nmif = 100, pf_np = 2000,
        mod_name = 'sirs_sto_ah_school_bd',level = 2)

### param range for next run ###
load('sirs_sto_ah_school_bd_ll_global2.Rdata')

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range)

#### level 3: long and accurate mif2 run on 95% param range ####
run_mif(po = sirs_sto_ah_school_bd,
        params_lower = new_range[1,],
        fixed_params = fixed_params,
        params_upper = new_range[2,],
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a_ah = 0.01, w = 0.01, a_school=0.005, sigma=0.01),
        partrans_C = partrans_C,
        nseq = 160, np = 1000, nmif = 100, pf_np = 5000,
        np_cont = 2000, nmif_cont = 100,
        par_rw_cont = rw_sd(beta=0.02,rho=0.005,pi=0.01,a_ah = 0.01, w = 0.01, a_school=0.005, sigma=0.01),
        mod_name = 'sirs_sto_ah_school_bd',level = 3)

### param range for next run ###
load('sirs_sto_ah_school_bd_ll_global3.Rdata')

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range)

##### level 4: long mif2 run on 95% param range, decrease rw for convergence ###
run_mif(po = sirs_sto_ah_school_bd,
        fixed_params = fixed_params,
        params_lower = new_range[1,],
        params_upper = new_range[2,],
        par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a_ah = 0.01, w = 0.01, a_school=0.005, sigma=0.01),
        partrans_C = partrans_C,
        nseq = 160, np = 2000, nmif = 100, pf_np = 5000,
        np_cont = 2000, nmif_cont = 100,
        par_rw_cont = rw_sd(beta=0.01,rho=0.0025,pi=0.005,a_ah = 0.005, w = 0.005, a_school=0.0025, sigma=0.005),
        mod_name = 'sirs_sto_ah_school_bd',level = 4)



### SIRS SH temp ###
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
setwd("models/sirs_sto_sh_temp_school_u/")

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

sirs_sto_sh_temp_school_u = 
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

save(sirs_sto_sh_temp_school_u,file = 'sirs_sto_sh_temp_school_u_pomp.Rdata')

fixed_params = c(mu_IR = 0.2, N = 1e7,B = 16/365000,m = 16/365000)

paramnames = sirs_sto_sh_temp_school_u@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]


partrans_C = parameter_trans(
  toEst=Csnippet("T_beta = logit((beta - 0.16)/0.24);
                  T_a = logit(a/0.5);
                  T_b = logit(-b/2.5);
                  T_c = logit((c-0.5)/1.5); 
                  T_tc = logit((tc-24)/6);
                  T_texp = logit(texp/2);
                  T_pi = logit((pi - 50)/450);
                  T_rho = logit(rho/0.015);
                  T_a_school = logit((a_school-1e-6)/(0.1-1e-6));
                  T_sigma = logit((sigma - 2)/18);"),
  fromEst=Csnippet("beta = 0.24 * expit(T_beta) + 0.16;
                    a = expit(T_a)*0.5;
                    b = -expit(T_b)*2.5;
                    c = expit(T_c)*1.5+0.5;
                    tc = expit(T_tc)*6 + 24;
                    texp = expit(T_texp)*2;
                    pi = 450 * expit(T_pi) + 50;
                    rho = 0.015 * expit(T_rho);
                    a_school = expit(T_a_school) * (0.1-1e-6) + 1e-6;
                    sigma = expit(T_sigma)*18 + 2;"))

#### level 1: quick run exploring param space ####
run_mif(po = sirs_sto_sh_temp_school_u,
       fixed_params = fixed_params,
       params_lower = c(beta = 0.2, a = 1e-3,b = -2,c= 0.6,tc = 26,texp = 0.5,rho=1e-4,pi= 50,a_school = 1e-3,sigma = 2),
       params_upper = c(beta = 0.21, a = 0.1,b = -1e-3,c = 1.2,tc = 27,texp = 2,rho=1e-2,pi = 500,a_school = 0.09, sigma = 20),
       par_rw = rw_sd(a = 0.01, b = 0.01, c = 0.02, tc = 0.01, texp = 0.005, rho = 0.005, pi = 0.01,a_school=0.005, sigma=0.01),
       partrans_C = partrans_C,
       nseq = 200, np = 1000, nmif = 20, pf_np = 2000,
       mod_name = 'sirs_sto_sh_temp_school_u',level = 1)

### param range for next run ###
load('sirs_sto_sh_temp_school_u_ll_global1.Rdata')

paramnames = sirs_sto_sh_temp_school_u@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

sel_params = global %>%
 filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range,na.rm = T)

#### level 2: long mif2 run on 95% param range ####
run_mif(po = sirs_sto_sh_temp_school_u,
       fixed_params = fixed_params,
       params_lower = new_range[1,],
       params_upper = new_range[2,],
       par_rw = rw_sd(beta = 0.02,a = 0.01, b = 0.01, c = 0.02, tc = 0.01, texp = 0.005, rho = 0.005, pi = 0.01,a_school=0.005, sigma=0.01),
       partrans_C = partrans_C,
       nseq = 200, np = 1000, nmif = 100, pf_np = 2000,
       mod_name = 'sirs_sto_sh_temp_school_u',level = 2)

### param range for next run ###
load('sirs_sto_sh_temp_school_u_ll_global2.Rdata')

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range)

#### level 3: long and accurate mif2 run on 95% param range ####
run_mif(po = sirs_sto_sh_temp_school_u,
        fixed_params = fixed_params,
        params_lower = new_range[1,],
        params_upper = new_range[2,],
        par_rw = rw_sd(beta = 0.02, a = 0.01, b = 0.01, c = 0.02, tc = 0.01, texp = 0.005, rho = 0.005, pi = 0.01,a_school=0.005, sigma=0.01),
        partrans_C = partrans_C,
        nseq = 200, np = 1000, nmif = 100, pf_np = 5000,
        np_cont = 2000, nmif_cont = 100,
        par_rw_cont = rw_sd(beta = 0.02, a = 0.01, b = 0.01, c = 0.02, tc = 0.01, texp = 0.005, rho = 0.005, pi = 0.01,a_school=0.005, sigma=0.01),
        mod_name = 'sirs_sto_sh_temp_school_u',level = 3)

### param range for next run ###
load('sirs_sto_sh_temp_school_u_ll_global3.Rdata')

sel_params = global %>%
  filter(loglik > quantile(global$loglik,0.95,na.rm = T))

sel_params = sel_params[,paramnames]
new_range = apply(sel_params,2,range)

##### level 4: long mif2 run on 95% param range, decrease rw for convergence ###
run_mif(po = sirs_sto_sh_temp_school_u,
        fixed_params = fixed_params,
        params_lower = new_range[1,],
        params_upper = new_range[2,],
        par_rw = rw_sd(beta = 0.02,a = 0.01, b = 0.01, c = 0.02, tc = 0.01, texp = 0.005, rho = 0.005, pi = 0.01,a_school=0.005, sigma=0.01),
        partrans_C = partrans_C,
        nseq = 200, np = 2000, nmif = 100, pf_np = 5000,
        np_cont = 2000, nmif_cont = 100,
        par_rw_cont = rw_sd(beta = 0.01, a = 0.005, b = 0.005, c = 0.01, tc = 0.005, texp = 0.0025, rho = 0.0025, pi = 0.005,a_school = 0.0025, sigma = 0.05),
        mod_name = 'sirs_sto_sh_temp_school_u',level = 4)



rm(list = ls())
setwd(rstudioapi::getActiveProject())

library(tidyverse)
library(doParallel)
library(doRNG)
library(pomp)

load("Rdata/smoothed_daily_inc_df.Rdata")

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
sirs_binom_step <- Csnippet("
  double pR = 1-exp(-3/pi*dt);
  double pI = 1-exp(-2*mu_IR*dt);
  double pB = 1-exp(-b*dt);
  double pM = 1-exp(-m*dt);

  double dN_SI = rbinom(S,1-exp(-beta*(I1+I2)/N*dt));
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
")

### measure model ###
inc_dmeas <- Csnippet(r"{
 if (J < 0) {
  
     lik = R_NegInf;
    // Rprintf("beta\n");
  
  } else if (!R_FINITE(S) || !R_FINITE(I1) || !R_FINITE(I2) ||
             !R_FINITE(J) || !R_FINITE(R1) || !R_FINITE(R2) ||
             !R_FINITE(R3)) {
  
    lik = R_NegInf;
    // Rprintf("NA\n");
  
  } else if (ISNA(ili)) {
    lik = R_NegInf;
  } else if(ili == 0) {
    lik = R_NegInf;
  } else {
    lik = dpois(ili,rho*J,give_log);
  }
  // Rprintf("%lg %lg\n",S,beta);
}")

inc_rmeas <- Csnippet(r"{
  ili = rpois(rho*J);
}")


### pomp ###
sirs_sto = 
  pomp(data = inc_df,
       times = 'daynum',
       t0 = 1,
       rinit = sirs_init,
       rprocess = euler(sirs_binom_step,delta.t = 1),
       rmeasure = inc_rmeas,
       dmeasure = inc_dmeas,
       obsnames = 'ili',
       statenames = c('S','I1','I2','R1','R2','R3','J'),
       paramnames = c('beta','mu_IR','pi','N','rho','b','m'),
       accumvars = 'J')
save(sirs_sto, file = 'sirs_sto_2I_3R.Rdata')

### simulate ###
sirs_sto %>%
  simulate(params = c(beta = 0.24, rho = 0.00575, pi = 282,
                      mu_IR = 0.2, N = 1e7,
                      b = 6/365000,m = 6/365000),
           nsim = 10,
           format = 'data.frame',
           include.data = T) %>%
  ggplot() +
  geom_line(aes(x = daynum, y = ili, color = .id))

sirs_sto %>%
  simulate(params = c(beta = 0.24, rho = 0.00575, pi = 282,
                      mu_IR = 0.2, N = 1e7,
                      b = 6/365000,m = 6/365000),
           nsim = 1000,
           format = 'data.frame',
           include.data = F) -> sims

sims %>%
  group_by(.id) %>%
  summarise(zero = all(ili == 0)) -> t

sum(t$zero)

# save(sirs_sto,file = 'sirs_sto_pomp.Rdata')

fixed_params = c(mu_IR = 0.2, N = 1e7,b = 16/365000,m = 16/365000)

betas = seq(0.16,0.24,length.out = 5)
pis = seq(200,365,length.out = 5)
rhos = seq(0.005,0.006,length.out = 5)

param_combs = expand.grid(beta = betas, 
                          rho = rhos, 
                          pi = pis)

Sys.time() -> tic
foreach (params =iter(param_combs,'row')) %dopar% {
  
  params = c(params, fixed_params)
  sirs_sto %>%
    pfilter(Np = 2000,
            params = params) -> pf
  
  logLik(pf)
} -> llk
Sys.time() -> toc
toc - tic

param_combs$llk = unlist(llk)

save(param_combs, file = 'Rdata/pf_llk_2I_3R.Rdata')

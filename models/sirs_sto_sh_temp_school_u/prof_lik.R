###### profile likelhood ########
rm(list = ls())
library(dplyr)
library(ggplot2)
library(pomp)
library(doParallel)
library(doRNG)

##-------- 1. load needed parameters: MLE and pomp model ---------------------##
setwd(rstudioapi::getActiveProject())

### scale the ILI zeta score into ILI incident cases ###
source('functions/mif2_pipeline.R')
load('Rdata/smoothed_daily_inc_df.Rdata')
load("Rdata/smoothed_weather.Rdata")
setwd("models/sirs_sto_sh_temp_school_u/")

#### MLE ###
mle = mles[which.max(mles$loglik),]
### POMP ###
po = sirs_sto_sh_temp_school_u

## get the regions with high likelihood ##
globals = data.frame()

for(i in 1:4) {
  
  load(paste0('sirs_sto_sh_temp_school_u_ll_global',i,'.Rdata'))
  globals = rbind(globals, global)
  
}

globals = globals[order(globals$loglik,decreasing = T),]


# select the parameter range for profile likelihood, select the range empirially#
globals %>%
  slice(c(1,2)) %>%
  select(-loglik, -loglik.se) %>%
  sapply(range) -> box

# fixed parameters #
fixed_params = c(N = 1e7, mu_IR = 0.2, B = 16/365000, m = 16/365000)

box = box[,-which(colnames(box) %in% names(fixed_params))]


##------------------- 2. profile likelihood ----------------------------------##

## parameters needed for mif2: param transform ##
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

## start profiling ##

beta #
freeze(seed = 2354309,
       profile_design(
         beta = seq(0.163,0.173,length.out = 20),
         lower = box[1,-which(colnames(box) == 'beta')],
         upper = box[2,-which(colnames(box) == 'beta')],
         nprof = 15, type = 'runif'
       )) -> guesses

tic = Sys.time()

prof_lik(paramname = 'beta',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(a = 0.001, b = 0.001, c = 0.002, tc = 0.001, texp = 0.005, rho = 0.001, pi = 0.01, a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

# a ##
freeze(seed = 2354309,
profile_design(
  a = seq(8.8e-5,9.8e-5,length.out = 20),
  lower = box[1,-which(colnames(box) == 'a')],
  upper = box[2,-which(colnames(box) == 'a')],
  nprof = 15, type = 'runif'
)) -> guesses

# be aware not to perturb the profiling parameter #
tic = Sys.time()

prof_lik(paramname = 'a',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001, b = 0.001, c = 0.002, tc = 0.001, texp = 0.005, rho = 0.001, pi = 0.01,a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic
# 3.8 hours #

# b ##
freeze(seed = 2354309,
profile_design(
  b = seq(-5e-3, -4e-3,  length.out =20),
  lower = box[1,-which(colnames(box) == 'b')],
  upper = box[2,-which(colnames(box) == 'b')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'b',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001, a = 0.001, c = 0.002, tc = 0.001, texp = 0.005, rho = 0.001, pi = 0.01,a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

# c ##
freeze(seed = 2354309,
profile_design(
  c = seq(0.65,0.73,length.out = 20),
  lower = box[1,-which(colnames(box) == 'c')],
  upper = box[2,-which(colnames(box) == 'c')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'c',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001,a = 0.001, b = 0.001, tc = 0.001, texp = 0.005, rho = 0.001, pi = 0.01,a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## tc ##
freeze(seed = 2354309,
profile_design(
  tc = seq(29,30,length.out = 20),
  lower = box[1,-which(colnames(box) == 'tc')],
  upper = box[2,-which(colnames(box) == 'tc')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'tc',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001,a = 0.001, b = 0.001, c = 0.002, texp = 0.005, rho = 0.001, pi = 0.01,a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


# texp ##
freeze(seed = 2354309,
profile_design(
  texp = seq(0.133,0.143,length.out = 20),
  lower = box[1,-which(colnames(box) == 'texp')],
  upper = box[2,-which(colnames(box) == 'texp')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'texp',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001,a = 0.001, b = 0.001, c = 0.002, tc = 0.001,rho = 0.001, pi = 0.01,a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## rho ##
freeze(seed = 2354309,
profile_design(
  rho = seq(0.0031, 0.0034, length.out = 20),
  lower = box[1,-which(colnames(box) == 'rho')],
  upper = box[2,-which(colnames(box) == 'rho')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'rho',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001, a = 0.001, b = 0.001, c = 0.002, tc = 0.001, texp = 0.005, pi = 0.01,a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


# pi ##
freeze(seed = 2354309,
profile_design(
  pi = seq(212, 218, length.out = 20),
  lower = box[1,-which(colnames(box) == 'pi')],
  upper = box[2,-which(colnames(box) == 'pi')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'pi',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001, a = 0.001, b = 0.001, c = 0.002, tc = 0.001, texp = 0.005, rho = 0.001,a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

# a_school ##
freeze(seed = 2354309,
profile_design(
  a_school = seq(0.004, 0.005, length.out = 20),
  lower = box[1,-which(colnames(box) == 'a_school')],
  upper = box[2,-which(colnames(box) == 'a_school')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'a_school',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001, a = 0.001, b = 0.001, c = 0.002, tc = 0.001, texp = 0.005, rho = 0.001, pi=0.01, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

# sigma ##
freeze(seed = 2354309,
profile_design(
  sigma = seq(19, 20, length.out = 20),
  lower = box[1,-which(colnames(box) == 'sigma')],
  upper = box[2,-which(colnames(box) == 'sigma')],
  nprof = 15, type = 'runif'
)) -> guesses

tic = Sys.time()
prof_lik(paramname = 'sigma',guesses = guesses,
         po = sirs_sto_sh_temp_school_u,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.001, a = 0.001, b = 0.001, c = 0.002, tc = 0.001, texp = 0.005, rho = 0.001,pi = 0.01, a_school=0.005),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


###### read results ######
library(dplyr)
library(ggplot2)
library(pomp)

load('sirs_sto_sh_temp_school_u_pomp.Rdata')
load('sirs_sto_sh_temp_school_u_mles.Rdata')
mle = mles[which.max(mles$loglik),]

fixed_params = c(N = 1e7, mu_IR = 0.2, B = 16/365000, m = 16/365000)
paramnames = sirs_sto_sh_temp_school_u@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

param_profs = list()

for(i in 1:length(paramnames)) {

  load(paste0(paramnames[i],'_lik_prof.Rdata'))

  param_profs[[i]] = prof
}
names(param_profs) = paramnames


######### get the profiled parameters ####

### beta ###
param_profs[['beta']] %>%
  filter(loglik > -1e6,beta>0.166,beta<0.169) -> prof

mle['beta'] 
range(prof$beta)

beta_mcap = mcap(prof$loglik,prof$beta,span = 0.75)
plot(beta_mcap$fit$parameter,beta_mcap$fit$smoothed,type = 'l')
beta_mcap$ci 
beta_mcap$mle

### a ###
param_profs[['a']] %>%
  filter(loglik > -1e6,a>9.1e-5, a<9.5e-5) -> prof

mle['a'] 
range(prof$a)

a_mcap = mcap(prof$loglik,prof$a,span = 0.75)
plot(a_mcap$fit$parameter,a_mcap$fit$smoothed,type = 'l')
a_mcap$ci 
a_mcap$mle


### b ###
param_profs[['b']] %>%
  filter(loglik > -1e6,b< -0.0043,b>-0.0046) -> prof

mle['b'] 
range(prof$b) 

b_mcap = mcap(prof$loglik,prof$b,span = 0.75)
plot(b_mcap$fit$parameter,b_mcap$fit$smoothed,type = 'l')
b_mcap$ci 
b_mcap$mle


### c ###
param_profs[['c']] %>%
  filter(loglik > -1e6,c> 0.68) -> prof

mle['c'] 
range(prof$c) 

c_mcap = mcap(prof$loglik,prof$c,span = 0.75)
plot(c_mcap$fit$parameter,c_mcap$fit$smoothed,type = 'l')
c_mcap$ci 
c_mcap$mle


### tc ### # issue
param_profs[['tc']] %>%
  filter(loglik > -1e6, tc>29.3,tc<29.9) -> prof

mle['tc'] 
range(prof$tc)

tc_mcap = mcap(prof$loglik,prof$tc,span = 0.75)
plot(tc_mcap$fit$parameter,tc_mcap$fit$smoothed,type = 'l')
tc_mcap$ci 
tc_mcap$mle 


### texp ###
param_profs[['texp']] %>%
  filter(loglik > -1e6,texp>0.136, texp< 0.14)-> prof

mle['texp'] 
range(prof$texp)

texp_mcap = mcap(prof$loglik,prof$texp,span = 0.75)
plot(texp_mcap$fit$parameter,texp_mcap$fit$smoothed,type = 'l')
texp_mcap$ci 
texp_mcap$mle


### rho ###
param_profs[['rho']] %>%
  filter(loglik > -1e6, rho < 0.0033, rho > 0.00315)-> prof

mle['rho'] 
range(prof$rho) 

rho_mcap = mcap(prof$loglik, prof$rho, span = 0.75)
plot(rho_mcap$fit$parameter,rho_mcap$fit$smoothed,type = 'l')
rho_mcap$ci 
rho_mcap$mle


### pi ###
param_profs[['pi']] %>%
 filter(loglik > -1e6, pi> 214.6,pi < 216.5) -> prof

mle['pi'] 
range(prof$pi)

pi_mcap = mcap(prof$loglik,prof$pi,span = 1)
plot(pi_mcap$fit$parameter,pi_mcap$fit$smoothed,type = 'l')
pi_mcap$ci 
pi_mcap$mle


### a_school ###
param_profs[['a_school']] %>%
  filter(loglik > -1e6, a_school > 0.00445, a_school < 0.0047) -> prof

mle['a_school'] 
range(prof$a_school)

a_school_mcap = mcap(prof$loglik,prof$a_school,span = 1)
plot(a_school_mcap$fit$parameter,a_school_mcap$fit$smoothed,type = 'l')
a_school_mcap$ci 
a_school_mcap$mle


### sigma ###
param_profs[['sigma']] %>%
  filter(loglik > -1e6, sigma>19.45) -> prof

mle['sigma'] 
range(prof$sigma)

sigma_mcap = mcap(prof$loglik,prof$sigma,span = 0.5)
plot(sigma_mcap$fit$parameter,sigma_mcap$fit$smoothed,type = 'l')
sigma_mcap$ci 
sigma_mcap$mle



# follow the order of paramnames #
all_mcap = list(beta_mcap, a_mcap, b_mcap, c_mcap, tc_mcap, texp_mcap,
                pi_mcap,rho_mcap, a_school_mcap, sigma_mcap)

est = matrix(NA,ncol = length(all_mcap),nrow = 3)

for(i in 1:length(all_mcap)) {

  par_mle = as.numeric(mle[which(names(mle) == paramnames[i])])
  est[,i] = c(mle = par_mle,
              lower = all_mcap[[i]]$ci[1],
              upper = all_mcap[[i]]$ci[2])
  print(i)

}
colnames(est) = paramnames
rownames(est) = c('mle','lower','upper')

est
save(est,file = 'sirs_sto_sh_temp_school_u_par_ests.Rdata')


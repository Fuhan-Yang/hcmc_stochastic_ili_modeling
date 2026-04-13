###### profile likelhood ########
rm(list = ls())
library(dplyr)
library(ggplot2)
library(pomp)
library(doParallel)
library(doRNG)

##-------- 1. load needed parameters: parameter estimates and pomp model ---------------------##
proj_loc = rstudioapi::getActiveProject()
setwd(proj_loc)
source('functions/prof_lik_function.R')

setwd(paste(proj_loc,"models/sirs_sto_ah"))
load('sirs_sto_ah_mles.Rdata')
load('sirs_sto_ah_pomp.Rdata')


### POMP ###
po = sirs_sto_ah

## get the regions with high likelihood ##
globals = data.frame()

for(i in 1:4) {
  
  load(paste0('sirs_sto_ah_ll_global',i,'.Rdata'))
  globals = rbind(globals, global)
  
}

globals = globals[order(globals$loglik,decreasing = T),]
# hist(globals$loglik.se)


# select the parameter range for profile likelihood, select the range empirially#
# put loglik se threshold to 3 to ensure the range # 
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
                        T_pi = logit((pi - 50)/450);
                        T_rho = logit(rho/0.015);
                        T_a = logit((a + 1)/2);
                        T_w = logit((w + 100)/200);"),
  fromEst=Csnippet("beta = 0.24 * expit(T_beta) + 0.16;
                          pi = 450 * expit(T_pi) + 50;
                          rho = 0.015 * expit(T_rho);
                          a = 2*expit(T_a) - 1;
                          w = 200*expit(T_w) - 100;"))

### parameters needed for mif2: random walk SD ###
# mle_pars = mle[,which(colnames(mle) %in% colnames(box))]

## start profiling ##

## beta ##
freeze(seed = 2354309,
       profile_design(
         beta = seq(0.2,0.22,length.out = 20),
         lower = box[1,-which(colnames(box) == 'beta')],
         upper = box[2,-which(colnames(box) == 'beta')],
         nprof = 15, type = 'runif'
       )) -> guesses

# be aware not to perturb the profiling parameter #
tic = Sys.time()

prof_lik(paramname = 'beta',guesses = guesses,
         po = sirs_sto_ah,partrans_C = partrans_C,
         par_rw = rw_sd(rho=0.005,pi=0.01,a = 0.01, w = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic
# 3.8 hours #

# a ##
freeze(seed = 2354309,
       profile_design(
         a = seq(-0.7, -0.5,length.out =20),
         lower = box[1,-which(colnames(box) == 'a')],
         upper = box[2,-which(colnames(box) == 'a')],
         nprof = 15, type = 'runif'
       )) -> guesses

tic = Sys.time()
prof_lik(paramname = 'a',guesses = guesses,
         po = sirs_sto_ah,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.02, rho=0.005,pi=0.01, w = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## w ##
freeze(seed = 2354309,
       profile_design(
         w = seq(-100,-99,length.out = 20),
         lower = box[1,-which(colnames(box) == 'w')],
         upper = box[2,-which(colnames(box) == 'w')],
         nprof = 15, type = 'runif'
       )) -> guesses

tic = Sys.time()
prof_lik(paramname = 'w',guesses = guesses,
         po = sirs_sto_ah,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## rho ##
profile_design(
  rho = seq(0.006, 0.007, length.out = 20),
  lower = box[1,-which(colnames(box) == 'rho')],
  upper = box[2,-which(colnames(box) == 'rho')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'rho',guesses = guesses,
         po = sirs_sto_ah,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,pi=0.01,a = 0.01, w = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

## pi ##
profile_design(
  pi = seq(227, 232, length.out = 20),
  lower = box[1,-which(colnames(box) == 'pi')],
  upper = box[2,-which(colnames(box) == 'pi')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'pi',guesses = guesses,
         po = sirs_sto_ah,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,rho=0.005,a = 0.01, w = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


###### read results ######
library(dplyr)
library(ggplot2)
library(pomp)

load('sirs_sto_ah_pomp.Rdata')
load('sirs_sto_ah_mles.Rdata')
mle = mles %>%
  filter(loglik.se < 2) %>%
  slice(which.max(loglik))


fixed_params = c(N = 1e7, mu_IR = 0.2, B = 16/365000, m = 16/365000)
paramnames = sirs_sto_ah@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

param_profs = list()

for(i in 1:length(paramnames)) {

  load(paste0(paramnames[i],'_lik_prof.Rdata'))

  param_profs[[i]] = prof
}
names(param_profs) = paramnames


######### get the profiled parameters ####

### a ###
param_profs[['a']] %>%
  filter(a > -0.58, a < -0.525) -> prof

mle['a'] # -0.5511048
range(prof$a)

a_mcap = mcap(prof$loglik,prof$a,span = 1)
plot(a_mcap$fit$parameter,a_mcap$fit$smoothed,type = 'l')
a_mcap$ci # -0.3694737 -0.3646478
a_mcap$mle # -0.3656857


### w ###
param_profs[['w']] %>%
  filter(loglik > -1e5, w < -99.4) -> prof

mle['w'] # -86.83446
range(prof$w)

w_mcap = mcap(prof$loglik,prof$w,span = 1)
plot(w_mcap$fit$parameter,w_mcap$fit$smoothed,type = 'l')
w_mcap$ci # -87.26316 -86.38228
w_mcap$mle # -86.53875



### beta ###
param_profs[['beta']] -> prof

mle['beta'] #  0.2920456
range(prof$beta)

beta_mcap = mcap(prof$loglik,prof$beta, span = 0.75)
plot(beta_mcap$fit$parameter,beta_mcap$fit$smoothed,type = 'l')
beta_mcap$ci 
beta_mcap$mle 


### rho ###
param_profs[['rho']] -> prof

mle['rho'] 
range(prof$rho)

rho_mcap = mcap(prof$loglik,prof$rho, span = 1)
plot(rho_mcap$fit$parameter,rho_mcap$fit$smoothed,type = 'l')

rho_mcap$ci 
rho_mcap$mle 



### pi ###
param_profs[['pi']] %>%
  filter(pi > 226, pi < 233) -> prof

mle['pi'] 
range(prof$pi)

pi_mcap = mcap(prof$loglik,prof$pi,span = 0.85)
plot(pi_mcap$fit$parameter,pi_mcap$fit$smoothed,type = 'l')
pi_mcap$ci 
pi_mcap$mle 


# follow the order of paramnames #
all_mcap = list(beta_mcap,pi_mcap, rho_mcap,
                a_mcap,w_mcap)

est = matrix(NA,ncol = length(all_mcap),nrow = 3)

for(i in 1:length(all_mcap)) {

  est[,i] = c(mle = all_mcap[[i]]$mle,
              lower = all_mcap[[i]]$ci[1],
              upper = all_mcap[[i]]$ci[2])

}
colnames(est) = paramnames
rownames(est) = c('mle','lower','upper')

est
save(est,file = 'sirs_sto_ah_par_ests.Rdata')


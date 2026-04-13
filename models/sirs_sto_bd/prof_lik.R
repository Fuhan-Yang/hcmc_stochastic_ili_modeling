###### profile likelhood ########
rm(list = ls())
library(dplyr)
library(ggplot2)
library(pomp)
library(doParallel)
library(doRNG)

##-------- 1. load needed parameters: MLE and pomp model ---------------------##
proj_loc=rstudioapi::getActiveProject()
source('functions/prof_lik_function.R')

setwd(paste(proj_loc,"models/sirs_sto_bd"))
load('sirs_sto_bd_mles.Rdata')
load('sirs_sto_bd_pomp.Rdata')

#### MLE ###
mle = mles[which.max(mles$loglik),]
### POMP ###
po = sirs_sto_bd

## get the regions with high likelihood ##
globals = data.frame()

for(i in 1:4) {
  
  load(paste0('sirs_sto_bd_ll_global',i,'.Rdata'))
  globals = rbind(globals, global)
  
}

globals = globals[order(globals$loglik,decreasing = T),]


# select the parameter range for profile likelihood, select the range empirially#
globals %>%
  filter(loglik > max(loglik,na.rm = T) - 25,
         loglik.se < 10) %>%
  select(-loglik, -loglik.se) %>%
  sapply(range) -> box

# fixed parameters #
fixed_params = c(N = 1e7, mu_IR = 0.2, b = 16/365000, m = 16/365000)

box = box[,-which(colnames(box) %in% names(fixed_params))]


##------------------- 2. profile likelihood ----------------------------------##

## parameters needed for mif2: param transform ##
partrans_C = parameter_trans(
  toEst=Csnippet("T_beta = logit((beta - 0.16)/0.24);
                        T_pi = logit((pi - 50)/450);
                        T_rho = logit(rho/0.015);"),
  fromEst=Csnippet("beta = 0.24 * expit(T_beta) + 0.16;
                          pi = 450 * expit(T_pi) + 50;
                          rho = expit(T_rho)*0.015;"))


## start profiling ##

## beta ##
freeze(seed = 2354309,
profile_design(
  beta = seq(0.22,0.235,length.out = 20),
  lower = box[1,-which(colnames(box) == 'beta')],
  upper = box[2,-which(colnames(box) == 'beta')],
  nprof = 15, type = 'runif'
)) -> guesses


tic = Sys.time()

prof_lik(paramname = 'beta',guesses = guesses,
         po = sirs_sto_bd,partrans_C = partrans_C,
         par_rw = rw_sd(rho=0.005,pi=0.01),
         fixed_params = fixed_params,
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

## rho ##
profile_design(
  rho = seq(0.005, 0.006, length.out = 20),
  lower = box[1,-which(colnames(box) == 'rho')],
  upper = box[2,-which(colnames(box) == 'rho')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'rho',guesses = guesses,
         po = sirs_sto_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.02,pi=0.01),
         fixed_params = fixed_params,
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## pi ##
profile_design(
  pi = seq(225, 240, length.out = 20),
  lower = box[1,-which(colnames(box) == 'pi')],
  upper = box[2,-which(colnames(box) == 'pi')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'pi',guesses = guesses,
         po = sirs_sto_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.02,rho=0.005),
         fixed_params = fixed_params,
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


###### read results ######
library(dplyr)
library(ggplot2)
library(pomp)

load('sirs_sto_bd_pomp.Rdata')
load('sirs_sto_bd_mles.Rdata')
mle = mles[which.max(mles$loglik),]

fixed_params = c(N = 1e7, mu_IR = 0.2, b = 16/365000, m = 16/365000)
paramnames = sirs_sto_bd@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

param_profs = list()

for(i in 1:length(paramnames)) {

  load(paste0('prof_lik/',paramnames[i],'_lik_prof.Rdata'))

  param_profs[[i]] = prof
}
names(param_profs) = paramnames


######### get the profiled parameters ####

### beta ### 
param_profs[['beta']] %>%
  filter(beta > 0.222, beta < 0.23) -> prof

mle['beta'] 
range(prof$beta) 

beta_mcap = mcap(prof$loglik,prof$beta,span = 0.75)
plot(beta_mcap$fit$parameter,beta_mcap$fit$smoothed,type = 'l')

beta_mcap$ci 
beta_mcap$mle 


### rho ###
param_profs[['rho']] -> prof

mle['rho'] 
range(prof$rho) 

rho_mcap = mcap(prof$loglik,prof$rho, span = 0.65)
plot(rho_mcap$fit$parameter,rho_mcap$fit$smoothed,type = 'l')

rho_mcap$ci 

rho_mcap$mle 


### pi ###
param_profs[['pi']] %>%
  filter(pi < 235, pi > 229)-> prof

mle['pi'] 
range(prof$pi) 

pi_mcap = mcap(prof$loglik,prof$pi,span = 0.75)
plot(pi_mcap$fit$parameter,pi_mcap$fit$smoothed,type = 'l')
pi_mcap$ci 
pi_mcap$mle 


all_mcap = list(beta_mcap, pi_mcap, rho_mcap)

est = matrix(NA,ncol = length(all_mcap),nrow = 3)

for(i in 1:length(all_mcap)) {

  est[,i] = c(mle = all_mcap[[i]]$mle,
              lower = all_mcap[[i]]$ci[1],
              upper = all_mcap[[i]]$ci[2])

}
colnames(est) = paramnames
rownames(est) = c('mle','lower','upper')

est
save(est,file = 'sirs_sto_bd_par_ests.Rdata')


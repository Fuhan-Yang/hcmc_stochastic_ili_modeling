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

setwd(paste(proj_loc,"models/sirs_sto_bd_school"))
load('sirs_sto_bd_school_mles.Rdata')
load('sirs_sto_bd_school_pomp.Rdata')

### POMP ###
po = sirs_sto_bd_school

## get the regions with high likelihood ##
globals = data.frame()

for(i in 1:4) {
  
  load(paste0('sirs_sto_bd_school_ll_global',i,'.Rdata'))
  globals = rbind(globals, global)
  
}

globals = globals[order(globals$loglik,decreasing = T),]


globals %>%
  filter(loglik > max(loglik,na.rm = T) - 20,
         loglik.se < 5) %>%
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
                  T_a = logit((a-1e-6)/(0.1-1e-6));
                  T_sigma = logit((sigma - 2)/18);"),
  fromEst=Csnippet("beta = 0.24 * expit(T_beta) + 0.16;
                    pi = 450 * expit(T_pi) + 50;
                    rho = 0.015 * expit(T_rho);
                    a = expit(T_a) * (0.1-1e-6) + 1e-6;
                    sigma = 18*expit(T_sigma) + 2;"))

### parameters needed for mif2: random walk SD ###
mle = mles[which.max(mles$loglik),]

## start profiling ##

## beta ##
freeze(seed = 2354309,
       profile_design(
         beta = seq(0.19,0.21,length.out = 20),
         lower = box[1,-which(colnames(box) == 'beta')],
         upper = box[2,-which(colnames(box) == 'beta')],
         nprof = 15, type = 'runif'
       )) -> guesses

# be aware not to perturb the profiling parameter #
tic = Sys.time()

prof_lik(paramname = 'beta',guesses = guesses,
         po = sirs_sto_bd_school,partrans_C = partrans_C,
         par_rw = rw_sd(rho=0.005,pi=0.01,a = 0.01, sigma = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


# a ##
freeze(seed = 2354309,
       profile_design(
         a = seq(8.5e-5, 9.5e-5,length.out =20),
         lower = box[1,-which(colnames(box) == 'a')],
         upper = box[2,-which(colnames(box) == 'a')],
         nprof = 15, type = 'runif'
       )) -> guesses

tic = Sys.time()
prof_lik(paramname = 'a',guesses = guesses,
         po = sirs_sto_bd_school,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.02, rho=0.005,pi=0.01, sigma = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## sigma ##
freeze(seed = 2354309,
       profile_design(
         sigma = seq(9,10,length.out = 20),
         lower = box[1,-which(colnames(box) == 'sigma')],
         upper = box[2,-which(colnames(box) == 'sigma')],
         nprof = 15, type = 'runif'
       )) -> guesses

tic = Sys.time()
prof_lik(paramname = 'sigma',guesses = guesses,
         po = sirs_sto_bd_school,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## rho ##
profile_design(
  rho = seq(0.0055, 0.007, length.out = 20),
  lower = box[1,-which(colnames(box) == 'rho')],
  upper = box[2,-which(colnames(box) == 'rho')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'rho',guesses = guesses,
         po = sirs_sto_bd_school,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,pi=0.01,a = 0.01, sigma = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## pi ##
profile_design(
  pi = seq(182, 186, length.out = 20),
  lower = box[1,-which(colnames(box) == 'pi')],
  upper = box[2,-which(colnames(box) == 'pi')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'pi',guesses = guesses,
         po = sirs_sto_bd_school,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,rho=0.005,a = 0.01, sigma = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


###### read results ######
library(dplyr)
library(ggplot2)
library(pomp)

load('sirs_sto_bd_school_pomp.Rdata')
load('sirs_sto_bd_school_mles.Rdata')

mle = mles %>%
  filter(loglik.se < 3) %>%
  slice(which.max(loglik))


fixed_params = c(N = 1e7, mu_IR = 0.2, B = 16/365000, m = 16/365000)
paramnames = sirs_sto_bd_school@rinit@paramnames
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
  filter(beta < 0.205) -> prof

mle['beta'] 
range(prof$beta)

beta_mcap = mcap(prof$loglik,prof$beta, span = 1)
plot(beta_mcap$fit$parameter,beta_mcap$fit$smoothed,type = 'l')
beta_mcap$ci 
beta_mcap$mle

### a ###
param_profs[['a']] %>%
  filter(a > 8.7e-05, a < 9.3e-5) -> prof

mle['a'] 
range(prof$a)

a_mcap = mcap(prof$loglik,prof$a,span = 1)
plot(a_mcap$fit$parameter,a_mcap$fit$smoothed,type = 'l')
a_mcap$ci 
a_mcap$mle 


### sigma ###
param_profs[['sigma']] %>%
  filter(sigma > 9.4, sigma < 9.9) -> prof

mle['sigma'] 
range(prof$sigma)

sigma_mcap = mcap(prof$loglik,prof$sigma,span = 0.5)
plot(sigma_mcap$fit$parameter,sigma_mcap$fit$smoothed,type = 'l')
sigma_mcap$ci 
sigma_mcap$mle 

# fitted curve is too flat, manually select the range #
sigma_mcap$ci = range(prof$sigma)


### rho ###
param_profs[['rho']] %>%
  filter(rho > 0.0058, rho < 0.0068) -> prof

mle['rho'] 
range(prof$rho)

rho_mcap = mcap(prof$loglik,prof$rho, span = 1)
plot(rho_mcap$fit$parameter,rho_mcap$fit$smoothed,type = 'l')

rho_mcap$ci 
rho_mcap$mle 
### not quadratic, more points on the right ###


### pi ###
param_profs[['pi']] %>%
  filter(pi < 186, pi > 183) -> prof

mle['pi'] 
range(prof$pi)

pi_mcap = mcap(prof$loglik,prof$pi,span = 0.5)
plot(pi_mcap$fit$parameter,pi_mcap$fit$smoothed,type = 'l')
pi_mcap$ci 
pi_mcap$mle 



# follow the order of paramnames #
all_mcap = list(beta_mcap,pi_mcap, rho_mcap,
                a_mcap,sigma_mcap)

est = matrix(NA,ncol = length(all_mcap),nrow = 3)

for(i in 1:length(all_mcap)) {

  est[,i] = c(mle = all_mcap[[i]]$mle,
              lower = all_mcap[[i]]$ci[1],
              upper = all_mcap[[i]]$ci[2])

}
colnames(est) = paramnames
rownames(est) = c('mle','lower','upper')

est
save(est,file = 'sirs_sto_bd_school_par_ests.Rdata')


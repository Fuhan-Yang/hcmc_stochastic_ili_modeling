###### profile likelhood ########
rm(list = ls())
library(dplyr)
library(pomp)
library(doParallel)
library(doRNG)

##-------- 1. load needed parameters: parameter estimates and pomp model ---------------------##
proj_loc = rstudioapi::getActiveProject()
setwd(proj_loc)
source('functions/prof_lik_function.R')

setwd(paste(proj_loc,"models/sirs_sto_bd_ah_school"))
load('sirs_sto_bd_ah_school_mles.Rdata')
load('sirs_sto_bd_ah_school_pomp.Rdata')

### POMP ###
po = sirs_sto_ah_school_bd

## get the regions with high likelihood ##
globals = data.frame()
par_names = c('beta','pi','rho','a_ah','w','a_school',
              'sigma','mu_IR','N','b','m',
              'loglik','loglik.se')

for(i in 1:4) {
  
  load(paste0('sirs_sto_ah_school_bd_ll_global',i,'.Rdata'))
  
  print(head(global,1))
  t = data.frame(beta = global[which(colnames(global) == 'beta')], 
                 pi = global[which(colnames(global) == 'pi')],
                 rho = global[which(colnames(global) == 'rho')])

  t2 = t %>%
    bind_cols(global %>%
                select(-colnames(t)))
 
  
  globals = rbind(globals, t2)
  
}

globals = globals[order(globals$loglik,decreasing = T),]


# select the parameter range for profile likelihood, select the range empirially #
globals %>%
  slice(c(1,2)) %>%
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

### parameters needed for mif2: random walk SD ###
mle = mles[which.max(mles$loglik),]

## start profiling ##

## beta ##
freeze(seed = 2354309,
       profile_design(
         beta = seq(0.25,0.26,length.out = 20),
         lower = box[1,-which(colnames(box) == 'beta')],
         upper = box[2,-which(colnames(box) == 'beta')],
         nprof = 15, type = 'runif'
       )) -> guesses

# be aware not to perturb the profiling parameter #
tic = Sys.time()

prof_lik(paramname = 'beta',guesses = guesses,
         fixed_params = fixed_params,
         po = sirs_sto_ah_school_bd,partrans_C = partrans_C,
         par_rw = rw_sd(rho=0.005,pi=0.01,a_ah = 0.01, w = 0.01, a_school = 0.005, sigma = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

## a_ah ##
freeze(seed = 2354309,
       profile_design(
         a_ah = seq(0.92,0.96,length.out = 20),
         lower = box[1,-which(colnames(box) == 'a_ah')],
         upper = box[2,-which(colnames(box) == 'a_ah')],
         nprof = 15, type = 'runif'
       )) -> guesses

# be aware not to perturb the profiling parameter #
tic = Sys.time()

prof_lik(paramname = 'a_ah',guesses = guesses,
         fixed_params = fixed_params,
         po = sirs_sto_ah_school_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.02,rho=0.005,pi=0.01,w = 0.01, a_school = 0.005, sigma = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

## w ##
freeze(seed = 2354309,
       profile_design(
         w = seq(-22.5,-24.5,length.out = 20),
         lower = box[1,-which(colnames(box) == 'w')],
         upper = box[2,-which(colnames(box) == 'w')],
         nprof = 15, type = 'runif'
       )) -> guesses

tic = Sys.time()
prof_lik(paramname = 'w',guesses = guesses,
         fixed_params = fixed_params,
         po = sirs_sto_ah_school_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta = 0.02,rho=0.005,pi=0.01,a_ah = 0.01, a_school = 0.005, sigma = 0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

## a_school ##
freeze(seed = 2354309,
       profile_design(
         a_school = seq(0.001,0.002,length.out = 20),
         lower = box[1,-which(colnames(box) == 'a_school')],
         upper = box[2,-which(colnames(box) == 'a_school')],
         nprof = 15, type = 'runif'
       )) -> guesses

# be aware not to perturb the profiling parameter #
tic = Sys.time()

prof_lik(paramname = 'a_school',guesses = guesses,
         fixed_params = fixed_params,
         po = sirs_sto_ah_school_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,rho=0.005,pi=0.01,a_ah = 0.01, w = 0.01, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


## rho ##
profile_design(
  rho = seq(0.0055, 0.0065,length.out = 20),
  lower = box[1,-which(colnames(box) == 'rho')],
  upper = box[2,-which(colnames(box) == 'rho')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'rho',guesses = guesses,
         fixed_params = fixed_params,
         po = sirs_sto_ah_school_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,pi=0.01,a_ah = 0.01, w = 0.01, a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

## pi ##
profile_design(
  pi = seq(320, 330, length.out = 20),
  lower = box[1,-which(colnames(box) == 'pi')],
  upper = box[2,-which(colnames(box) == 'pi')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'pi',guesses = guesses,
         fixed_params = fixed_params,
         po = sirs_sto_ah_school_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,rho=0.005,a_ah = 0.01, w = 0.01, a_school=0.005, sigma=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic

# sigma ##
profile_design(
  sigma = seq(3, 5, length.out = 20),
  lower = box[1,-which(colnames(box) == 'sigma')],
  upper = box[2,-which(colnames(box) == 'sigma')],
  nprof = 15, type = 'runif'
) -> guesses

tic = Sys.time()
prof_lik(paramname = 'sigma',guesses = guesses,
         fixed_params = fixed_params,
         po = sirs_sto_ah_school_bd,partrans_C = partrans_C,
         par_rw = rw_sd(beta=0.02,rho=0.005,a_ah = 0.01, w = 0.01, a_school=0.005, pi=0.01),
         nmif = 50, np = 2000, np_pf = 5000)
toc = Sys.time()
toc - tic


###### read results ######
library(ggplot2)
library(pomp)

load('sirs_sto_ah_school_bd_pomp.Rdata')
load('sirs_sto_ah_school_bd_mles.Rdata')

mle = mles %>%
  filter(loglik.se < 4) %>%
  slice(which.max(loglik))


fixed_params = c(N = 1e7, mu_IR = 0.2, b = 16/365000, m = 16/365000)
paramnames = sirs_sto_ah_school_bd@rinit@paramnames
paramnames = paramnames[-which(paramnames %in% names(fixed_params))]

param_profs = list()

for(i in 1:length(paramnames)) {

  load(paste0(paramnames[i],'_lik_prof.Rdata'))

  param_profs[[i]] = prof
}
names(param_profs) = paramnames

######### get the profiled parameters ####

### a_ah ###
param_profs[['a_ah']] %>%
  filter(a_ah > 0.92) -> prof

mle['a_ah']
range(prof$a_ah)

a_ah_mcap = mcap(prof$loglik,prof$a_ah, span =1)
plot(a_ah_mcap$fit$parameter,a_ah_mcap$fit$smoothed,type = 'l')
a_ah_mcap$ci 
a_ah_mcap$mle 

# loglik at 95% ci #
a_ah_mcap$fit$smoothed[which(abs(a_ah_mcap$fit$parameter - a_ah_mcap$ci[2]) < 1e-5)] -> thre

plot(prof$a_ah,prof$loglik)
abline(h = thre)

### w ###
param_profs[['w']] %>%
  filter(w > -24.3,w < -22.7) -> prof

mle['w'] 
range(prof$w)

w_mcap = mcap(prof$loglik,prof$w,span = 1)
plot(w_mcap$fit$parameter,w_mcap$fit$smoothed,type = 'l')
w_mcap$ci 
w_mcap$mle 


### a_school ###
param_profs[['a_school']] %>%
  filter(a_school > 0.0011, a_school < 0.0018) -> prof

mle['a_school'] 
range(prof$a_school)

a_school_mcap = mcap(prof$loglik,prof$a_school, span = 0.8)
plot(a_school_mcap$fit$parameter,a_school_mcap$fit$smoothed,type = 'l')
a_school_mcap$ci 
a_school_mcap$mle 



### sigma ###
param_profs[['sigma']] %>%
  filter(sigma > 3) -> prof

mle['sigma'] #  2.104978
range(prof$sigma)

sigma_mcap = mcap(prof$loglik,prof$sigma, span = 1)
plot(sigma_mcap$fit$parameter,sigma_mcap$fit$smoothed,type = 'l')
sigma_mcap$ci 
sigma_mcap$mle 


### beta ###
param_profs[['beta']] %>%
  filter(beta < 0.257, beta > 0.25) -> prof

mle['beta'] 
range(prof$beta)

beta_mcap = mcap(prof$loglik,prof$beta, span = 0.75)
plot(beta_mcap$fit$parameter,beta_mcap$fit$smoothed,type = 'l')
beta_mcap$ci 
beta_mcap$mle 


### rho ###
param_profs[['rho']] %>%
  filter(rho >0.00568, rho < 0.006) -> prof

mle['rho'] 
range(prof$rho)

rho_mcap = mcap(prof$loglik,prof$rho, span = 1)
plot(rho_mcap$fit$parameter,rho_mcap$fit$smoothed,type = 'l')

rho_mcap$ci 
rho_mcap$mle 
### not quadratic, more points on the right ###


### pi ###
param_profs[['pi']] %>%
  filter(pi > 322, pi < 330) -> prof

mle['pi'] 
range(prof$pi)

pi_mcap = mcap(prof$loglik,prof$pi,span = 0.9)
plot(pi_mcap$fit$parameter,pi_mcap$fit$smoothed,type = 'l')
pi_mcap$ci 
pi_mcap$mle 



# follow the order of paramnames #
all_mcap = list(beta_mcap,pi_mcap, rho_mcap,
                a_ah_mcap,w_mcap,a_school_mcap,sigma_mcap)

est = matrix(NA,ncol = length(all_mcap),nrow = 3)

for(i in 1:length(all_mcap)) {

  est[,i] = c(mle = all_mcap[[i]]$mle,
              lower = all_mcap[[i]]$ci[1],
              upper = all_mcap[[i]]$ci[2])

}
colnames(est) = paramnames
rownames(est) = c('mle','lower','upper')

est
save(est,file = 'sirs_sto_ah_school_bd_par_ests.Rdata')


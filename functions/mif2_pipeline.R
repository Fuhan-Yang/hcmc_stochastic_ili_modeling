library(tidyverse)
library(doParallel)
library(doRNG)
library(pomp)

run_mif <- function(po,params_lower, params_upper, 
                    fixed_params = c(mu_IR = 1/5, N = 1e7),
                    par_rw, partrans_C,
                    mod_name,level,
                    nseq = 160, np = 1000, nmif = 20, pf_np = 2000,
                    np_cont,nmif_cont, par_rw_cont) {
  
  if(level ==1 || level == 2) {
    
    ### specify param range ####
    freeze(
      runif_design(
        lower=params_lower,
        upper=params_upper,
        nseq=nseq
      ),
      seed=as.numeric(Sys.time())
    )-> guesses
    
    fixed_params = fixed_params
    paramnames = po@rinit@paramnames
    
    registerDoParallel()
    registerDoRNG(as.numeric(Sys.time()))
    
    ### mif2 ###
    Sys.time() -> tic
    foreach (guess =iter(guesses,'row')) %dopar% {
      po %>%
        mif2(
          Np=np,
          Nmif=nmif,
          params=c(unlist(guess),fixed_params),
          paramnames = paramnames,
          cooling.fraction =0.5,
          rw.sd=par_rw,
          partrans= partrans_C)
    } -> mifs
    Sys.time() -> toc
    print(toc - tic)
    
    save(mifs,file = paste0(mod_name,'_mifs_global',level,'.Rdata'))
    
    ### pfilter ###
    Sys.time() -> tic
    foreach(mf = mifs,.combine = rbind) %dopar% {
      
      replicate(10, mf %>% pfilter(Np=pf_np) %>% logLik()) %>%
        logmeanexp(se=TRUE) -> ll
      mf %>% coef() %>% bind_rows() %>%
        bind_cols(loglik=ll[1],loglik.se=ll[2])
      
    } -> global
    Sys.time() -> toc
    print(toc - tic)
    
    save(global, file = paste0(mod_name,'_ll_global',level,'.Rdata'))
    save(guesses, file = paste0(mod_name,'_init_params_global',level,'.Rdata'))
    
  } else if (level == 3 || level == 4) {
    
    ### specify param range ####
    freeze(
      runif_design(
        lower=params_lower,
        upper=params_upper,
        nseq=nseq
      ),
      seed=as.numeric(Sys.time())
    )-> guesses
    
    fixed_params = fixed_params
    paramnames = po@rinit@paramnames
    
    registerDoParallel()
    registerDoRNG(as.numeric(Sys.time()))
    
    ### mif2 ###
    Sys.time() -> tic
    foreach (guess =iter(guesses,'row')) %dopar% {
      po %>%
        mif2(
          Np=np,
          Nmif=nmif,
          params=c(unlist(guess),fixed_params),
          paramnames = paramnames,
          cooling.fraction =0.5,
          rw.sd=par_rw,
          partrans= partrans_C) %>%
        continue(Nmif = nmif_cont, Np = np_cont,
                 rw.sd = par_rw_cont)
    } -> mifs
    Sys.time() -> toc
    print(toc - tic)
    
    save(mifs,file = paste0(mod_name,'_mifs_global',level,'.Rdata'))
    
    ### pfilter ###
    Sys.time() -> tic
    foreach(mf = mifs,.combine = rbind) %dopar% {
      
      replicate(10, mf %>% pfilter(Np=pf_np) %>% logLik()) %>%
        logmeanexp(se=TRUE) -> ll
      mf %>% coef() %>% bind_rows() %>%
        bind_cols(loglik=ll[1],loglik.se=ll[2])
      
    } -> global
    Sys.time() -> toc
    print(toc - tic)
    
    save(global, file = paste0(mod_name,'_ll_global',level,'.Rdata'))
    save(guesses, file = paste0(mod_name,'_init_params_global',level,'.Rdata'))
  }
 
}

## profile likelihood function ##
library(pomp)
library(doParallel)
library(doRNG)

registerDoParallel()
registerDoRNG(2354309)

prof_lik = function(paramname,guesses,
                    fixed_params = c(N = 1e7, mu_IR = 0.2, B = 16/365000, m = 16/365000),
                    po,partrans_C, par_rw, nmif, np, np_pf) {
  
  Sys.time() -> tic
  foreach (guess =iter(guesses,'row')) %dopar% {
    
    po %>%
      mif2(params = c(unlist(guess), fixed_params),
           paramnames = c(colnames(guesses),names(fixed_params)),
           rw.sd = par_rw,
           Nmif = nmif, Np = np, 
           partrans = partrans_C,
           cooling.fraction.50 = 0.5) 
    
  } -> mifs
  
  Sys.time() -> toc
  toc - tic
  
  save(mifs, file = paste0(paramname,'_lik_prof_mifs.Rdata'))
  
  Sys.time() -> tic
  foreach(mf = mifs,.combine = rbind) %dopar% {
    
    replicate(5, mf %>% pfilter(Np=np_pf) %>% logLik()) %>%
      logmeanexp(se=TRUE) -> ll
    mf %>% coef() %>% bind_rows() %>%
      bind_cols(loglik=ll[1],loglik.se=ll[2])
    
  } -> prof
  Sys.time() -> toc
  toc - tic
  
  save(prof, file = paste0(paramname,'_lik_prof.Rdata'))
  
}

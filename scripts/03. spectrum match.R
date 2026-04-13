rm(list = ls())
library(pomp)
library(dplyr)
library(ggplot2)

### spec between 100 and 450 ###
setwd(rstudioapi::getActiveProject())
source('functions/Detrend and Smooth.R')
load('Rdata/smoothed_daily_inc_df.Rdata')

get_spect = function(y) {
  
  spec = spectrum(y, method = 'pgram',fast = F, plot = F)
  
  cycle_spec = data.frame(cycle = 1/spec$freq,
                          spec = log(spec$spec))
  
  cycle_spec[which(cycle_spec$cycle > 100 & cycle_spec$cycle < 450),]
}

setwd("models/")

### input the dir with mle ###
all_dirs = list(
  
  sirs_sto_bd = 'sirs_sto_bd/',
  sirs_sto_bd_school = 'sirs_sto_school_bd/',
  sirs_sto_ah = 'sirs_sto_ah/',
  sirs_sto_ah_school_bd = 'sirs_sto_ah_school_bd/',
  sirs_sto_sh_temp_linear = 'sirs_sto_sh_temp_linear/',
  sirs_sto_sh_temp_u = 'sirs_sto_sh_temp_u/',
  sirs_sto_sh_temp_school_u = 'sirs_sto_sh_temp_school_u/'
)

all_mle = list()

for(i in 1:length(all_dirs)) {
  
  load(paste0(all_dirs[[i]],names(all_dirs)[i],'_mles.Rdata'))
  all_mle[[i]] = mles[which.max(mles$loglik),]
}


# pb sims need pomp #
all_pos = list()

for(i in 1:length(all_dirs)) {
  
    load(paste0(all_dirs[[i]],names(all_dirs)[i],'_pomp.Rdata'))

}

all_pos = list(
  
  sirs_sto_bd,
  sirs_sto_bd_school,
  sirs_sto_ah,
  sirs_sto_ah_school_bd,
  sirs_sto_sh_temp_linear,
  sirs_sto_sh_temp_u,
  sirs_sto_sh_temp_school_u
  
)


names(all_mle) = names(all_dirs)
all_mle

### spec from data ###
dat = all_pos[[1]]@data[1,]
dat_spec = get_spect(dat)
dat_spec = dat_spec[order(dat_spec$spec,decreasing = T),]

setwd("..")

## all the simulated specs ##
all_sims = list()
all_summary = data.frame()
all_po_sim_spec = data.frame()

for(i in 1:length(all_pos)) {

  po = all_pos[[i]]
  mle = all_mle[[i]]

  if(i < 5) {

    if('B' %in% po@rinit@paramnames & 'b' %in% names(mle)) {

      names(mle)[names(mle) == 'b'] = 'B'
    }

    if('b' %in% po@rinit@paramnames & 'B' %in% names(mle)) {

      names(mle)[names(mle) == 'B'] = 'b'
    }
  }

  ### spec from simulations ###
  po %>%
    simulate(nsim = 5000,
             seed = 890789,
             params = mle,
             format = 'data.frame',
             include.data = F) %>%
    select(.id,daynum,ili) -> sims

  sims_list = split(sims, sims$.id)

  # remove the extincted simulations #
  sims_list = lapply(1:length(sims_list),function(x) {

    if(all(sims_list[[x]]$ili == 0) || all(is.na(sims_list[[x]]$ili))) {

      NULL
    } else {

      sims_list[[x]]
    }
  })

  if(any(sapply(sims_list,is.null))) {
    sims_list = sims_list[-which(sapply(sims_list, is.null))]
  }

  lapply(1:length(sims_list),function(x) {

    sims_list[[x]] %>%
      mutate(smth_ili = moving_average(ili,7))
  }) -> sims_list

  sims = plyr::ldply(sims_list)

  all_sims[[i]] = sims

  # get the spectrum for the valid simulations #
  cycle_spec_list = lapply(1:length(sims_list),function(x) {

    get_spect(sims_list[[x]]$smth_ili)
  })

  names(cycle_spec_list) = c(1:length(cycle_spec_list))

  all_sims_spec = plyr::ldply(cycle_spec_list)

  all_sims_spec %>%
    group_by(cycle) %>%
    reframe(spec_min = min(spec),
            spec_max = max(spec),
            spec_mean = mean(spec),
            spec_med = median(spec),
            spec_lower = quantile(spec,0.025),
            spec_upper = quantile(spec,0.975)) %>%
    mutate(mod = names(all_dirs)[i]) -> sim_spec_summary

  all_summary = rbind(all_summary,
                      sim_spec_summary)


  all_sims_spec %>%
    mutate(spec = spec,
           mod = names(all_dirs)[i]) -> all_sims_spec

  all_po_sim_spec = rbind(all_po_sim_spec,all_sims_spec)
}

names(all_sims) = names(all_dirs)

save(all_sims, file="Rdata/sims5000_for_spect_match_all_pos_log.Rdata")

### spec from data ###
dat = inc_df$ili
dat_spec = get_spect(dat)
dat_spec = dat_spec[order(dat_spec$spec,decreasing = T),]


#### discrepancies between sim spec and dat spec is measured as weighted MSE across cycles ####
get_wts_mse = function(dat,sim,w) {
  
  weighted.mean((dat - sim)^2,w = w)
}


cycle_wts = data.frame(cycle = dat_spec$cycle,
                       wts = c(rep(10,2),rep(1,(length(dat_spec$cycle) - 2))))

## mse btw mean and dat ##
all_summary_list = split(all_summary,all_summary$mod)

sapply(1:length(all_summary_list),function(x) {
  
  mod_summary = all_summary_list[[x]]
  
  mod_summary %>%
    select(cycle, spec_mean, spec_med) %>%
    merge(dat_spec,'cycle') %>%
    merge(cycle_wts,'cycle') -> mod_summary
  
  ### weights for each cycle, weight towards nonannual and annual cycle ###
  get_wts_mse(dat = mod_summary$spec,
              sim = mod_summary$spec_mean,
              w = mod_summary$wts)
    
}) -> all_wts_mean_mse

names(all_wts_mean_mse) = names(all_summary_list)
sort(all_wts_mean_mse)

## weight = 1
# sirs_sto_sh_temp_school_u        sirs_sto_sh_temp_u 
# 6.135531                  7.485173 
# sirs_sto_ah_school_bd               sirs_sto_bd 
# 7.779953                  8.473227 
# sirs_sto_ah        sirs_sto_bd_school 
# 8.569808                  8.788665 
# sirs_sto_sh_temp_linear 
# 9.327008 

## weight = 10
# sirs_sto_sh_temp_school_u        sirs_sto_sh_temp_u 
# 3.938614                  5.500694 
# sirs_sto_ah_school_bd               sirs_sto_ah 
# 7.928251                  9.104700 
# sirs_sto_sh_temp_linear        sirs_sto_bd_school 
# 9.767853                 10.036662 
# sirs_sto_bd 
# 10.129929 


### avg mse btw mean and sims ###
all_po_sim_spec_list = split(all_po_sim_spec,all_po_sim_spec$mod)

library(parallel)
lapply(1:length(all_po_sim_spec_list),function(x) {
  
  sims = all_po_sim_spec_list[[x]]
  sims = merge(sims, dat_spec,'cycle')
  sims = merge(sims, cycle_wts,'cycle')
  
  this_sims = split(sims, sims$.id)
  mclapply(1:length(this_sims),function(y) {
  
    get_wts_mse(dat = this_sims[[y]]$spec.y,
                sim = this_sims[[y]]$spec.x,
                w = this_sims[[y]]$wts)
  },mc.cores = 5) -> mse_list
  
  do.call(rbind, mse_list)
}) -> mse_spec_per_sim_list

names(mse_spec_per_sim_list) = names(all_po_sim_spec_list)
sapply(mse_spec_per_sim_list,mean) -> avg_mse_spec_per_mod
names(avg_mse_spec_per_mod) = names(all_po_sim_spec_list)
sort(avg_mse_spec_per_mod)

save(mse_spec_per_sim_list, file="Rdata/mse_spec_per_sim_list_5000sims.Rdata")

## weights = 1
# sirs_sto_sh_temp_school_u        sirs_sto_sh_temp_u 
# 7.652049                  9.135388 
# sirs_sto_ah_school_bd               sirs_sto_ah 
# 9.170548                 10.033157 
# sirs_sto_bd        sirs_sto_bd_school 
# 10.041144                 10.304331 
# sirs_sto_sh_temp_linear 
# 11.030878 


## weights = 10
# sirs_sto_sh_temp_school_u        sirs_sto_sh_temp_u 
# 4.993415                  6.717662 
# sirs_sto_ah_school_bd               sirs_sto_ah 
# 9.351869                 10.733900 
# sirs_sto_sh_temp_linear        sirs_sto_bd_school 
# 11.285205                 11.696994 
# sirs_sto_bd 
# 11.745180 

### summary plot ###
all_summary %>% 
  # filter(spec_min >0) %>%
  mutate(mod = factor(mod, levels = names(all_dirs),
                      labels = c('SIRS',
                                 'SIRS school term',
                                 'SIRS AH',
                                 'SIRS AH and school term',
                                 'SIRS linear SH and temperature',
                                 'SIRS U-shaped SH and temperature',
                                 "SIRS U-shaped SH temperature\nand school term"))) %>%
ggplot() +
  geom_ribbon(aes(x = cycle, 
                  ymin = spec_lower, ymax = spec_upper),
              fill = '#ccf2f3') + 
  geom_line(aes(x = cycle, y = spec_mean)) + 
  geom_vline(xintercept = c(215,365),linetype = 'dashed',color = 'red') + 
  geom_col(aes(x = cycle, y = spec),
           fill = 'grey50',
           data = dat_spec) +
  facet_wrap(mod~.,ncol = 2) + 
  xlab('Cycle (days)') +
  ylab('Log(spectral density)') + 
  theme_bw() + 
  theme(legend.position = 'none') 
ggsave('plot/Fig3.jpeg',width = 8,height = 6,
       units = 'in')







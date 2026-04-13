rm(list = ls())
library(pomp)
library(dplyr)
library(parallel)
library(ggplot2)

proj_loc = rstudioapi::getActiveProject()
setwd(proj_loc)

source('functions/Detrend and Smooth.R')
load('Rdata/smoothed_daily_inc_df.Rdata')

### sto version ###
load('models/sirs_sto_sh_temp_school_u/sirs_sto_sh_temp_school_u_pomp.Rdata')

### det version ###
load('models/sirs_sto_sh_temp_school_u/sirs_det_sh_temp_school_u_pomp.Rdata')

### MLE ###
load('models/sirs_sto_sh_temp_school_u/sirs_sto_sh_temp_school_u_mles.Rdata')

### spec between 100 and 500 ###
get_spect = function(y) {
  
  spec = spectrum(y, method = 'pgram',fast = F, plot = F)
  
  cycle_spec = data.frame(cycle = 1/spec$freq,
                          spec = log(spec$spec))
  
  cycle_spec[which(cycle_spec$cycle > 100 & cycle_spec$cycle < 450),]
}


mle = mles[which.max(mles$loglik),]
fixed_params = c(mu_IR = 0.2, N = 1e7, B = 16/365000, m = 16/365000)


all_pos = list(
  sirs_sto_sh_temp_school_u = sirs_sto_sh_temp_school_u,
  sirs_det_sh_temp_school_u = sirs_det_sh_temp_school_u
)


### spec from data ###
dat = all_pos[[1]]@data[1,]
dat_spec = get_spect(dat)
dat_spec = dat_spec[order(dat_spec$spec,decreasing = T),]


### spec from model sims ###
all_sims = list()
all_summary = data.frame()
all_po_sim_spec = data.frame()

for(i in 1:length(all_pos)) {

  po = all_pos[[i]]

  ### spec from simulations ###
  po %>%
    simulate(nsim = 5000,
             seed = 890789,
             params = c(mle,fixed_params),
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
    mutate(spec = spec) %>%
    group_by(cycle) %>%
    reframe(spec_min = min(spec),
            spec_max = max(spec),
            spec_mean = mean(spec),
            spec_med = median(spec),
            spec_lower = quantile(spec,0.025),
            spec_upper = quantile(spec,0.975)) %>%
    mutate(mod = names(all_pos)[i]) -> sim_spec_summary

  all_summary = rbind(all_summary,
                      sim_spec_summary)

  all_sims_spec %>%
    mutate(spec = spec,
           mod = names(all_pos)[i]) -> all_sims_spec

  all_po_sim_spec = rbind(all_po_sim_spec,all_sims_spec)
}

names(all_sims) = names(all_pos)

#### discrepancies between sim spec and dat spec ####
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
all_wts_mean_mse

## weight = 10
# sirs_det_sh_temp_u sirs_sto_sh_temp_u 
# 6.808054           5.632412 

# sirs_det_sh_temp_school_u sirs_sto_sh_temp_school_u 
# 4.951896                  4.070633 

## weight = 1
# sirs_det_sh_temp_u sirs_sto_sh_temp_u 
# 9.490502           7.630216 

# sirs_det_sh_temp_school_u sirs_sto_sh_temp_school_u 
# 7.605939                  6.273737 

all_po_sim_spec_list = split(all_po_sim_spec,all_po_sim_spec$mod)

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

names(mse_spec_per_sim_list) = names(all_pos)
sapply(mse_spec_per_sim_list,mean) -> avg_mse_spec_per_mod
names(avg_mse_spec_per_mod) = names(all_po_sim_spec_list)
avg_mse_spec_per_mod

# weight = 10
# sirs_det_sh_temp_u sirs_sto_sh_temp_u 
# 7.698040           6.857824 

# sirs_det_sh_temp_school_u sirs_sto_sh_temp_school_u 
# 5.730652                  5.141418 

# weight = 1
# sirs_det_sh_temp_u sirs_sto_sh_temp_u 
# 10.864634           9.135388 

# sirs_det_sh_temp_school_u sirs_sto_sh_temp_school_u 
# 8.840381                  7.652049 

### summary plot ###
all_summary %>% 
  # filter(spec_min >0) %>%
  mutate(mod = factor(mod, levels = names(all_pos),
                      labels = c('Stochastic SIRS with U-shaped SH temperature and school term',
                                 'Deterministic SIRS with U-shaped SH temperature and school term'))) %>%
  ggplot() +
  geom_ribbon(aes(x = cycle, 
                  ymin = spec_lower, ymax = spec_upper, fill = mod),
             alpha = 0.2) + 
  geom_line(aes(x = cycle, y = spec_mean, color = mod)) + 
  geom_vline(xintercept = c(215,365),linetype = 'dashed',color = 'red') + 
  geom_col(aes(x = cycle, y = spec),
           fill = 'grey50',
           width = 1,
           data = dat_spec) +
  # facet_wrap(mod~.,nrow = 3) + 
  xlab('Cycle (days)') +
  ylab('Log(spectral density)') + 
  theme_bw() + 
  theme(legend.position = 'bottom',
        legend.title = element_blank(),
        legend.margin = margin(-1,-1,-2,-2),
        legend.box.margin = margin(-10,-10,-0,0)) + 
  guides(fill=guide_legend(nrow=2,byrow=TRUE))
ggsave('plot/Fig5.jpeg',width = 8,height = 4,
       units = 'in')


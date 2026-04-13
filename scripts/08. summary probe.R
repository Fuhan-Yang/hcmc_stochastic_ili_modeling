rm(list = ls())
setwd(rstudioapi::getActiveProject())

library(tidyverse)
library(ggplot2)
library(doParallel)
library(doRNG)
library(pomp)

source('functions/ili_summary.R')
source('functions/Detrend and Smooth.R')
load('Rdata/smoothed_daily_inc_df.Rdata')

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
  all_mle[[i]] = mles
}

# pb sims need pomp #
all_pos = list()
fixed_params = c(mu_IR = 0.2, N = 1e7, b = 16/365000, m = 16/365000)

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

lapply(1:length(all_mle),function(x) {all_mle[[x]][which.max(all_mle[[x]]$loglik),]}) -> mle_comp

names(mle_comp) = names(all_mle)

### plot simulation ###

### summary statistics: acf, dft ###
lapply(1:length(all_pos),function(x) {
  all_pos[[x]] %>%
    probe(params = mle_comp[[x]],
          probes = list(annual_acf,nonannual_acf, 
                        cycle_dft,cycle_acf, spec_log_dft,
                        annual_log_spec, nonannual_log_spec,
                        probe_mean('ili'),probe_sd('ili')),
          nsim = 10000)
}) -> pb_list

names(pb_list) = names(all_dirs)

lapply(1:length(pb_list), function(x) {
  
  pb_list[[x]]@simvals -> sim_pb
  colnames(sim_pb) = c('annual_acf',"nonannual_acf",
                       'p1_dft','p2_dft',"peak_acf",
                       "p1_acf","p2_acf",
                       'annual_log_dft','nonannual_log_dft','mean','sd')
  return(sim_pb)

}) -> sim_pb_list
names(sim_pb_list) = names(pb_list)

sim_pb_list %>%
  plyr::ldply() %>%
  rename(mod = .id) %>%
  reshape2::melt(id.var = 'mod') %>%
  bind_rows(data.frame(mod = rep('data',11),
                       variable = c('annual_acf',"nonannual_acf",
                                    'p1_dft','p2_dft',"peak_acf",
                                    "p1_acf","p2_acf",
                                    'annual_log_dft','nonannual_log_dft','mean','sd'),
                       value = pb_list[[1]]@datvals)) %>%
  mutate(variable = factor(variable,
                           levels = c('annual_acf',"nonannual_acf",
                                      'p1_dft','p2_dft',"peak_acf",
                                      "p1_acf","p2_acf",
                                      'annual_log_dft','nonannual_log_dft','mean','sd'),
                           labels = c('Annual cycle ACF','Nonannual cycle ACF',
                                      '1st Peak DFT','2nd Peak DFT','Peak Day ACF',
                                      'Peak 1 ACF','Peak 2 ACF','Annual cycle DFT',
                                      'Nonannual cycle DFT','Mean','SD'),)) -> sim_pb_df
  
sim_pb_df %>%
  filter(mod != 'data',value < 1e4) %>%
  mutate(mod=factor(mod,levels=names(all_dirs),
         labels = c('SIRS',
                    'SIRS school term',
                    'SIRS AH',
                    'SIRS AH and school term',
                    'SIRS linear SH and\ntemperature',
                    'SIRS U-shaped SH and\ntemperature',
                    "SIRS U-shaped SH\ntemperature and school term"))) %>%
  filter(variable %in% c("Peak Day ACF", "1st Peak DFT",
                         "2nd Peak DFT", "Annual cycle DFT","Nonannual cycle DFT")) %>%
  ggplot(aes(value,fill = mod, color = mod)) +
  geom_density(alpha = 0.1) +
  facet_wrap(.~variable,scales = 'free') +
  geom_vline(aes(xintercept = value),
             data = sim_pb_df %>% filter(mod == 'data',
                                         variable %in% c("Peak Day ACF", "1st Peak DFT",
                                                         "2nd Peak DFT", "Annual cycle DFT","Nonannual cycle DFT")),
             linetype = 'dashed',
             color = 'black') + 
  xlab("Value") + 
  ylab("Density") +
  theme_bw() + 
  theme(legend.position = c(0.85,0.20),
        text = element_text(size = 15)) + 
  guides(fill=guide_legend(title="Models"),color=guide_legend(title="Models"))
ggsave(filename = '../plot/FigS2.jpg',width = 12, height = 6,
       units = 'in')

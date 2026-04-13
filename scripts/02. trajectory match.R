### plot data with the median of the simulations ###
rm(list = ls())
setwd(rstudioapi::getActiveProject())

library(dplyr)
library(ggplot2)
library(pomp)
library(pbmcapply)
library(doParallel)
library(doRNG)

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

### remove the mle whose se is larger than 5 ###
# lapply(1:length(all_mle),function(x) {
# 
#   all_mle[[x]] %>%
#     filter(loglik.se < 5)
# }) -> all_mle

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


lapply(1:length(all_mle),function(x) {all_mle[[x]][which.max(all_mle[[x]]$loglik),]}) -> mle_comp

names(mle_comp) = names(all_mle)

sim_list = list()
k = 1


for(i in 1:length(all_pos)) {

  all_pos[[i]] %>%
    simulate(nsim = 5000,
             seed = 7538999,
             params = c(mle_comp[[i]],fixed_params),
             format = 'data.frame',
             include.data = F) -> sims


  rm_id = c()

  for(j in unique(sims$.id)) {

    if(all(sims$ili[which(sims$.id == j)] == 0) || all(is.na(sims$ili[which(sims$.id == j)]))) {
      rm_id = c(rm_id,j)
    }
  }

  if(length(rm_id) != 0) {
    sel_id = as.character(unique(sims$.id)[-which(unique(sims$.id) %in% rm_id)])
  } else {
    sel_id = as.character(unique(sims$.id))
  }

  sims %>%
    select(daynum,ili,.id) %>%
    filter(.id %in% sel_id) -> sims

  sims %>%
    group_by(.id) %>%
    mutate(smth_ili = moving_average(ili,7),
           mod = names(mle_comp)[i]) -> sim_list[[k]]

  k = k + 1

  print(k)

}


lapply(1:length(sim_list),function(i) {

  sim_list[[i]] %>%
    mutate(date = as.Date('1989-12-31') + daynum) %>%
    # filter(ili != 0) %>%
    group_by(date) %>%
    reframe(ili_min = quantile(ili,0.025),
            ili_max = quantile(ili,0.975),
            med = median(ili)) %>%
    mutate(obs = inc_df$ili) %>%
    mutate(smth_ili = moving_average(med,7),
           mod = names(all_dirs)[i])


}) -> all_summary

all_summary <- do.call(rbind, all_summary)

### set to proj_loc ###
setwd("../")

save(sim_list,file = 'Rdata/5000sims_all_pos.Rdata')

#### read the results ####
all_summary = all_summary[all_summary$mod %in% names(all_dirs),]

all_summary %>%
  filter(mod %in% names(all_dirs)) %>%
  mutate(mod = factor(mod,levels = names(all_dirs),
                      labels = c('SIRS',
                                 'SIRS with school term',
                                 'SIRS with AH',
                                 'SIRS with AH and school term',
                                 'SIRS with linear SH and temperature',
                                 'SIRS with U-shaped SH and temperature',
                                 'SIRS with U-shaped SH temperature\nand school term'))) %>%
  ggplot() +
  geom_ribbon(aes(x = date, ymin = ili_min, ymax = ili_max),
              fill = 'grey') +
  geom_line(aes(x = date, y = ili),data = inc_df %>% mutate(date = as.Date('1989-12-31') + daynum)) +
  geom_line(aes(x = date, y = med),color = 'red') +
  scale_x_date(date_breaks = '1 year',date_labels = '%Y') +
  facet_wrap(mod ~.,ncol = 2,scales = 'free') +
  xlab('Date') +
  ylab('Standardized ILI cases') +
  theme_bw()
ggsave(filename = paste0('plot/Fig2.jpeg'),
       height = 6, width = 8,units = 'in')


get_mspe = function(pred,data) {
  
  mean((data-pred)^2)
}

#### mse of median and data ####

all_summary_list = split(all_summary,all_summary$mod)

lapply(1:length(all_summary_list),function(x) {

  get_mspe(all_summary_list[[x]]$smth_ili,inc_df$ili)
}) -> mspe_list

names(mspe_list) = names(all_dirs)
mspe_list

# $sirs_sto_bd
# [1] 63.48509
# 
# $sirs_sto_bd_school
# [1] 67.99584
# 
# $sirs_sto_ah
# [1] 63.37784
# 
# $sirs_sto_ah_school_bd
# [1] 63.11225
# 
# $sirs_sto_sh_temp_linear
# [1] 64.20023
# 
# $sirs_sto_sh_temp_u
# [1] 61.81095
# 
# $sirs_sto_sh_temp_school_u
# [1] 60.94805


##### MSE from all sims ######
library(parallel)
load('Rdata/5000sims_all_pos.Rdata')
lapply(1:length(sim_list),function(x) {

  sims = sim_list[[x]]
  this_sim = split(sims, sims$.id)
  mclapply(1:length(this_sim),function(y) {

    get_mspe(this_sim[[y]]$smth_ili, inc_df$ili)
  },mc.cores = 5) -> mse_list

  do.call(rbind, mse_list)
}) -> mse_list_per_sim

names(mse_list_per_sim) = all_dirs
avg_mse_per_sim = sapply(1:length(mse_list_per_sim),function(x) {
  mean(mse_list_per_sim[[x]],na.rm = T)
})
names(avg_mse_per_sim) = all_dirs
sort(avg_mse_per_sim)
sort(sapply(mse_list_per_sim,mean,na.rm = T))

# sirs_sto_sh_temp_u/ sirs_sto_sh_temp_school_u/ 
#   73.31553                   73.60549 
# sirs_sto_sh_temp_linear/        sirs_sto_school_bd/ 
#   74.46826                   75.80623 
# sirs_sto_ah/               sirs_sto_bd/ 
#   79.04489                   79.18254 
# sirs_sto_ah_school_bd/ 
#   111.40284 

save(mse_list_per_sim, file="Rdata/mse_traj_per_sim_list_5000sims.Rdata")

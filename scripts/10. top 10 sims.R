#### choose the top 10 simulations from sirs sh temp ####
rm(list = ls())
library(dplyr)
library(ggplot2)
setwd(rstudioapi::getActiveProject())

load('Rdata/smoothed_daily_inc_df.Rdata')
load("Rdata/5000sims_all_pos.Rdata")
load("Rdata/mse_traj_per_sim_list_5000sims.Rdata")

load("models/sirs_sto_sh_temp_school_u/sirs_sto_sh_temp_school_u_mles.Rdata")

##### TOP 10 sims from trajectory matching ####
all_top10_sims = data.frame()

mse_df = data.frame(i = c(1:5000),
                    mse = mse_list_per_sim$`sirs_sto_sh_temp_school_u/`)

j = which(names(mse_list_per_sim) == "sirs_sto_sh_temp_school_u/")

mse_df = mse_df[order(mse_df$mse),]
top10 = mse_df[1:10,]

po_sims = sim_list[[j]]

po_sims %>%
  filter(.id %in% top10$i) -> temp

all_sims = sim_list[[j]]
all_sims %>%
  filter(.id %in% top10$i) %>%
  mutate(date = as.Date('1989-12-31') + daynum,
         name = mod) -> sel_sims


sel_sims %>%
  mutate(id = factor(.id, levels = unique(sel_sims$.id), 
                     labels = paste("Top",c(1:10), "simulation"))) %>%
  ggplot() + 
  geom_line(aes(x = date, y = ili),color = 'grey',
            data = inc_df %>%
              mutate(date = as.Date('1989-12-31') + daynum)) + 
  geom_line(aes(x = date, y = smth_ili), color = "red", alpha = 0.7) + 
  facet_wrap(id~.,nrow = 5) + 
  xlab('Date') + 
  ylab('ILI cases') + 
  theme_bw()
ggsave('plot/FigS3.jpeg',width = 6,height = 6,
       units = 'in')


###### top 10 sims from power spectrum mse #####
# load('Rdata/sims5000_for_spect_match_all_pos_log.Rdata')
# load('Rdata/mse_spec_per_sim_list_5000sims.Rdata')
# 
# po_sims = all_sims$sirs_sto_sh_temp_school_u
# mse_per_sim = mse_spec_per_sim_list$sirs_sto_sh_temp_school_u
# 
# nrow(po_sims)/3652 == length(mse_per_sim)
# 
# all_top10_sims = data.frame()
# 
# mse_df = data.frame(i = unique(po_sims$.id),
#                     mse = mse_spec_per_sim_list$sirs_sto_sh_temp_school_u)
# 
# mse_df = mse_df[order(mse_df$mse),]
# top10 = mse_df[1:10,]
# 
# po_sims %>%
#   filter(.id %in% top10$i) %>%
#   mutate(date = as.Date('1989-12-31') + daynum) -> sel_sims
# 
# sel_sims %>%
#   mutate(id = factor(.id, levels = unique(sel_sims$.id), 
#                      labels = paste("Top",c(1:10), "simulation"))) %>%
#   ggplot() + 
#   geom_line(aes(x = date, y = ili),color = 'grey',
#             data = inc_df %>%
#               mutate(date = as.Date('1989-12-31') + daynum)) + 
#   geom_line(aes(x = date, y = smth_ili), color = "red", alpha = 0.7) + 
#   facet_wrap(id~.,nrow = 5) + 
#   xlab('Date') + 
#   ylab('ILI cases') + 
#   theme_bw()
# ggsave('plot/top10_spec_mse_sirs_sto_sh_temp_school_u.jpeg',width = 6,height = 6,
#        units = 'in')

### plot data with the median of the simulations ###
rm(list = ls())
setwd(rstudioapi::getActiveProject())
library(dplyr)
library(ggplot2)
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

names(all_mle) = names(all_dirs)

all_mle_df = plyr::ldply(all_mle)

all_mle_df %>%
  mutate(.id = factor(.id,levels = names(all_dirs),
                      labels = c('SIRS',
                                 'SIRS with school term',
                                 'SIRS with AH',
                                 'SIRS with AH and school term',
                                 'SIRS with linear SH and temperature',
                                 'SIRS with U-shaped SH and temperature',
                                 'SIRS with U-shaped\nSH temperature and\nschool term'))) %>%
  mutate(loglik_lower = loglik - loglik.se, loglik_upper=loglik+loglik.se) %>%
  ggplot() + 
  geom_point(aes(x=level, y=loglik, color=.id)) + 
  geom_line(aes(x=level, y=loglik, color = .id)) + 
  geom_linerange(aes(x=level,ymin=loglik_lower,ymax=loglik_upper,color=.id)) + 
  xlab("Level") + 
  ylab("Loglikelihood") + 
  theme_bw() + 
  theme(legend.position = "bottom",legend.title=element_blank()) + 
  guides(color=guide_legend(nrow = 3))
ggsave("../plot/FigS4.jpg",width = 7, height = 5, units = "in")

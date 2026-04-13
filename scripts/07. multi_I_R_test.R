#### read results ####
rm(list = ls())
library(dplyr)
library(ggplot2)

setwd(rstudioapi::getActiveProject())

model_names = c('1I_2R','1I_3R','1I_4R','1I_5R','1I_6R',
                '2I_2R','2I_3R','2I_4R','2I_5R')

param_llks = list()

for(i in 1:length(model_names)) {
  
  load(paste0('Rdata/pf_llk_',model_names[i],'.Rdata'))
  param_llks[[i]] = param_combs 
}

names(param_llks) = model_names

param_llk_df = plyr::ldply(param_llks)

param_llk_df %>%
  filter(!is.infinite(llk), llk > -3e4) %>%
  ggplot() + 
  geom_boxplot(aes(x = .id, y = llk,fill = .id)) + 
  xlab('Model name') +
  ylab('Loglikelihood') + 
  theme(legend.title = 'None') + 
  theme_bw() + 
  guides(fill=guide_legend(title='Model'))
ggsave(filename = 'plot/FigS1.jpeg',width = 5,height = 3,
       units = 'in')
  




rm(list = ls())
library(ggplot2)
library(tidyverse)
library(pomp)
library(cowplot)

proj_loc = rstudioapi::getActiveProject()
setwd(proj_loc)

source('functions/Detrend and Smooth.R')
load('Rdata/smoothed_daily_inc_df.Rdata')
load('Rdata/smth_weather.Rdata')

setwd(paste0(proj_loc,"/models/sirs_sto_sh_temp_school_u/"))
load('sirs_sto_sh_temp_school_u_pomp.Rdata')
load("sirs_sto_sh_temp_school_u_mles.Rdata")

fixed_params = c(mu_IR = 0.2, N = 1e7, B = 16/365000,m = 16/365000)

### R0 ###
selected_params = mles[which.max(mles$loglik),]

## start point is 2010-01-01 ##
days_in_year <- data.frame(date = seq(as.Date('2010-01-01'),as.Date('2019-12-31'), '1 day'))

days_in_year %>%
  mutate(d = as.numeric(format(date,'%j')),
         daynum = as.numeric(difftime(date, as.Date('2009-12-31')))) %>%
  select(daynum,d) -> days_in_year

weather_school_df = data.frame(daynum = c(1:3652), 
                               sh= smth_weather$SH,
                               temp = smth_weather$temperature_2m,
                               d = days_in_year$d)

rI = 1-exp(-fixed_params["mu_IR"])
rM = 1-exp(-fixed_params["m"])
rate = rI + rM
beta_t = (selected_params$a*smth_weather$SH^2 + selected_params$b*smth_weather$SH + selected_params$c)*(selected_params$tc/smth_weather$temperature_2m)^selected_params$texp*rate

with(selected_params, 
     (a*weather_school_df$sh^2 + b*weather_school_df$sh + c)*(tc/weather_school_df$temp)^texp*rate-a_school*exp(-(weather_school_df$d-190)^2)/sigma^2) -> beta_t

beta_all = selected_params$beta + beta_t
summary(beta_all)

R0_t = beta_all/rate

R0_df = data.frame(temp=weather_school_df$temp,
                   sh=weather_school_df$sh,
                   d=weather_school_df$d,
                   r0=R0_t)
summary(R0_df$r0)

# day 152 is June 1, the start of vacation, day 227 is Aug 15, the end of vacation #
R0_df %>%
  mutate(school=ifelse(d %in% c(152:227), 0, 1)) -> R0_df

sel_df = R0_df[1:3652,]

p_temp <- sel_df %>%
  mutate(school=factor(school, levels = c(0,1), labels = c("Holiday", "School in session"))) %>%
  ggplot() + 
  geom_point(aes(x=temp,y=r0,color=sh,shape=school),alpha = 0.5,size = 1) + 
  scale_color_viridis_c(option="A",name = "Specific\nhumidity (g/kg)") + 
  scale_shape_manual(values=c("Holiday" = 16, "School in session" = 2), name = "School term")+
  theme_bw() + 
  xlab("Temperature (°C)") + 
  ylab("R0") +
  theme(legend.position=c(1.15,0.6),plot.margin=margin(5,117,5,5))

p_sh <- sel_df %>%
  mutate(school=factor(school, levels = c(0,1), labels = c("Holiday", "School in session"))) %>%
  ggplot() + 
  geom_point(aes(x=sh,y=r0,color=temp,shape=school),alpha = 0.5,size = 1) + 
  scale_color_viridis_c(option="A",name = "Temperature (°C)") + 
  scale_shape_manual(values=c("Holiday" = 16, "School in session" = 2), name = "School term")+
  theme_bw() + 
  xlab("Specific humidity (g/kg)") + 
  ylab("R0") + 
  theme(legend.position=c(1.15,0.6),plot.margin=margin(5,117,5,5)) + 
  guides(shape="none")

# p_sh

plot_grid(p_sh,p_temp, 
          labels = c("A","B"), 
          nrow=2)

setwd(proj_loc)
ggsave("plot/Fig4.jpeg",width = 8,height = 5,units = 'in')

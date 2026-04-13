rm(list = ls())
setwd(rstudioapi::getActiveProject())
library(dplyr)
source('functions/Detrend and Smooth.R')
weather = read.csv("data/POWER_Point_Daily_20100101_20191231_010d7714N_106d6895E_LST_VN.csv",
                   header = T,skip = 23)

weather$date = as.Date(paste(weather$YEAR,weather$DOY,sep = "-"),format = "%Y-%j")

############ Sanity Check ##########################
complete_ts = seq(as.Date("2010-01-01"),as.Date("2019-12-31"),"1 day")
nrow(weather) == length(complete_ts)

#### Calculate AH #####
weather %>%
  rename(temperature_2m=T2M,SH=QV2M) %>%
  mutate(AH=0.611*exp(17.502*weather$T2M/(240.97+weather$T2M))*18.02*weather$RH2M/(8.31*(273.15+weather$T2M))) %>%
  select(YEAR, DOY, date, AH, temperature_2m, SH) -> weather

### get 7-day moving average of weather variables
smth_weather = weather

for (pred in c("temperature_2m",'AH','SH')) {
  
  smth_weather[,pred] = moving_average(smth_weather[,pred],7)
  
}

par(mfrow = c(3,1),mar = c(4,3,2,2))
for (pred in c("temperature_2m",'AH','SH')) {
  
  plot(smth_weather$date, smth_weather[,pred],type = 'l')
  
}

save(smth_weather, file = "Rdata/smth_weather.Rdata")


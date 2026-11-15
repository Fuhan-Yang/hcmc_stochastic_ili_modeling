rm(list = ls())
setwd(rstudioapi::getActiveProject())
library(dplyr)
source('functions/Detrend and Smooth.R')

### loc can only be HCMC or FN ###
weather_process = function(data_path, skip) {
  
  weather = read.csv(data_path,header=T, skip=skip)
  weather$date = as.Date(paste(weather$YEAR,weather$DOY,sep = "-"),format = "%Y-%j")
  
  ############ Sanity Check ##########################
  complete_ts = seq(as.Date("2010-01-01"),as.Date("2019-12-31"),"1 day")
  nrow(weather) == length(complete_ts)
  
  if (!is.null(weather$RH)){
    #### Rename and calculate AH #####
    weather %>%
      rename(temperature_2m=T2M,SH=QV2M) %>%
      mutate(AH=0.611*exp(17.502*weather$T2M/(240.97+weather$T2M))*18.02*weather$RH2M/(8.31*(273.15+weather$T2M))) %>%
      select(YEAR, DOY, date, AH, temperature_2m, SH) -> weather
  } else {
    
    weather %>% 
      rename(temperature_2m=T2M,SH=QV2M) %>%
      select(YEAR,DOY,date,temperature_2m,SH) -> weather
    
  }
    ### get 7-day moving average of weather variables for HCMC
    smth_weather = weather
    
    for (pred in setdiff(colnames(smth_weather), c("YEAR", "DOY", "date"))) {
      
      smth_weather[,pred] = moving_average(smth_weather[,pred],7)
      
    }
    
    return (smth_weather)
  }

#### HCMC weather ####
smth_weather = weather_process(data_path = "data/POWER_Point_Daily_20100101_20191231_010d7714N_106d6895E_LST_VN.csv",
                               skip=23)

par(mfrow = c(3,1),mar = c(4,3,2,2))
for (pred in c("temperature_2m",'AH','SH')) {
  
  plot(smth_weather$date, smth_weather[,pred],type = 'l')
  
}

save(smth_weather, file = "Rdata/smth_weather.Rdata")

####### Weather data for France ####
fra_weather = weather_process(data_path="data/POWER_Point_Daily_20100101_20191231_046d91N_002d55E_UTC.csv",skip =10)

fra_weather %>%
  filter(date %in% seq(min(fra_weather$date), max(fra_weather$date),"7 days")) -> fra_weather

plot(fra_weather$date,fra_weather$temperature_2m,type="l")
plot(fra_weather$date,fra_weather$SH,type="l")

save(fra_weather, file="Rdata/france_weather.Rdata")

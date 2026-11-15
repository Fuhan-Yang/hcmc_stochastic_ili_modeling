rm(list = ls())
setwd(rstudioapi::getActiveProject())

source("functions/Detrend and Smooth.R")
fra_ili = read.csv("data/France_Weekly ILI cases per 100k_1984_2021.csv",header = T)

#### Check if there is any missing weeks
# Start: 1984-W44: End: 2021-W07
complete_weeks = seq(as.Date("1984-44-6","%Y-%U-%u"),as.Date("2021-7-6","%Y-%U-%u"),"7 days")
length(complete_weeks) == nrow(fra_ili)

fra_ili$date = as.Date(fra_ili$date)
fra_ili$inc100weekly = as.numeric(fra_ili$inc100weekly)

# convert ILI per 100,000 to actual number based on France population
pop = 65e6
fra_ili$inc = fra_ili$inc100weekly * pop/100000

#### Get zeta score of cases per 100k ####
## Only consider the same period as HCMC: 2010-2019
fra_ili = fra_ili[fra_ili$date > as.Date("2009-12-31") & fra_ili$date < as.Date("2020-01-01"),]
fra_ili$zeta = zeta_score(fra_ili$inc,window_width = 52,min_available_days = 3)

## Convert zeta to daily ILI number ##
# zeta * daily average ILI number 
fra_ili$inc = fra_ili$zeta * mean(fra_ili$inc)

par(mfrow = c(3,1),mar = c(2,2,2,2))
plot(fra_ili$inc100weekly,type = "l",ylim = c(0,max(fra_ili$inc100weekly)))
plot(fra_ili$inc,type = "l")
plot(fra_ili$zeta,type = "l")

### set up burn-in period to be 20 years, which is 522 *2 weeks
# set up the first weeknum is 522*2 + 1, as the start of observation #
fra_ili$weeknum = seq(522*2+1, 522*2 + nrow(fra_ili), 1)

### Given the population in France is 65M, convert the zeta inc per 100,000 to be
# actual average standardized inc 
fra_ili$zeta = NULL
fra_ili$inc100weekly = NULL

save(fra_ili,file = 'Rdata/France_weekly_ilipercent_zeta_2010_2019.Rdata')

fra_ili$year = format(fra_ili$date,"%Y")

par(mfrow = c(5,2),mar = c(2,2,2,2))
for(year in unique(fra_ili$year)) {
  
  this_year = fra_ili[fra_ili$year == year,]
  plot(this_year$date, this_year$inc,type= "l")
}

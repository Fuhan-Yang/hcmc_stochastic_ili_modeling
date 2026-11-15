#### daily integrated pomp model ####
rm(list = ls())
library(pomp)
library(dplyr)

setwd(rstudioapi::getActiveProject())

source("functions/daynum.R")
source('functions/Detrend and Smooth.R')
source('functions/series-util.r')
source('functions/matrix-util.r')

A = read.csv("data/ILI reports through 191231.csv")

A$date = as.POSIXct(A$date,tz = "UTC",format = "%m/%d/%Y")

A$iliPerc = A$iliNum/A$totalPatients

if(length(which(is.na(A$iliPerc))) > 1){
  
  A = A[-which(is.na(A$iliPerc)),]
  
}

## Specify the timeseries for analysis ###
startdate = as.POSIXct("2010-01-01",tz = "UTC", format = "%Y-%m-%d")

enddate = as.POSIXct("2019-12-31",tz = "UTC")

A = A[which(A$date >= startdate & A$date<= enddate),]

unique_gp_ids = unique( A$gpId )

timeseries = seq(from = startdate,to = enddate,by = "day")

# Build the matrix to contain the ilinum for each clinic on each day
ILINUM = matrix(NA,nrow = length(timeseries),0)

# Calculate ilipercent for each record
PATIENT = matrix(NA,nrow = length(timeseries),0)

clinic_id = c()

for( i in 1:length(unique_gp_ids) ) {
  
  # Extract only this GPs records
  B = A[A$gpId == unique_gp_ids[i],]
  
  # How many dates are there?
  date_index = c(1:dim(B)[1])
  
  # Exclude the clinic with no reports after 2010
  if (dim(B)[1] > 0) {
    
    # Assign the ID the each column
    clinic_id = c(clinic_id, unique_gp_ids[i])
    
    # temporary matrix to be combined to ILINUM
    TEMP = matrix(NA,nrow = length(timeseries),1)
    
    # temporary matrix of PERCENT
    PATIENTTEMP = matrix(NA,nrow = length(timeseries),1)
    
    for( j in date_index ) {
      # Calculate the daynum for each date
      daynumber = daynum(B$date[j], startdate) + 1
      
      # For this clinic, put the ilinum in corresponding daynum in the ILINUM matrix
      TEMP[daynumber,1] = B$iliNum[j]
      
      # Calculate the ilipercent
      PATIENTTEMP[daynumber,1] = B$totalPatients[j]
      
    }
    
    ILINUM = cbind(ILINUM, TEMP)
    PATIENT = cbind(PATIENT,PATIENTTEMP)
  }
}


colnames(ILINUM) = clinic_id
colnames(PATIENT) = clinic_id

### Data Cleaning ###

clinicGps <- list( Vic_135    = c(26, 52:56, 73),
                   Vic_079    = c(44 : 51),
                   VietMy     = c(43, 57, 77),
                   HoangKhang = c(33, 71),
                   ThanhCong  = c(35, 85),
                   CongHoa_1  = c(31),
                   CongHoa_2  = c(36),
                   CongHoa_4  = c(34),
                   GiaDinh    = c(88),
                   PhoiViet   = c(91) )


removedcols <- NULL
for (i in 1 : length(clinicGps)) {
  clinicName <- names(clinicGps)[i]
  
  clinicTotalP <- rep( NA, times = nrow(PATIENT) )
  clinicIliNum <- rep( NA, times = nrow(ILINUM) )
  
  for (gp in clinicGps[[i]]) {
    if ( gp %in% colnames(ILINUM) ) {
      gpcol <- which(colnames(ILINUM) == gp)
      removedcols <- append(removedcols, gpcol)
      
      clinicTotalP <- vectorSum(clinicTotalP, PATIENT[,gpcol])
      clinicIliNum <- vectorSum(clinicIliNum, ILINUM[,gpcol])
    }
  }
  
  PATIENT <- cbind(PATIENT, clinicTotalP)
  ILINUM <- cbind(ILINUM, clinicIliNum)
  
  colnames(PATIENT)[ncol(PATIENT)] <- clinicName
  colnames(ILINUM)[ncol(ILINUM)] <- clinicName
}
PATIENT <- PATIENT[,-removedcols ]
ILINUM <- ILINUM[,-removedcols ]
dim(PATIENT)

rm(gp, gpcol, i, removedcols, clinicTotalP, clinicIliNum, clinicName, clinicGps)

## Calculate the ILI Percentage

PERCENT = ILINUM/PATIENT

## Remove the clinics on the blacklist ###

blackList <- as.character( c(30, 83, 93 : 104) )
ILINUM = ILINUM[,-which(colnames(ILINUM) %in% blackList)]
PATIENT = PATIENT[,-which(colnames(PATIENT) %in% blackList)]
PERCENT = PERCENT[,-which(colnames(PERCENT) %in% blackList)]

## Only clinics with more than 300 reports are selected to do analysis ##
selected = which(colSums(!is.na(ILINUM))>= 300)

ILINUM = ILINUM[,selected]
PATIENT = PATIENT[,selected]
PERCENT = PERCENT[,selected]
dim(PERCENT)

rm(blackList,selected)

## Remove the clinics that report more than 50 % 0 ilinum  ##
report_threshold = 0.5
total_report = colSums(!is.na(ILINUM))
zero_report = colSums(ILINUM == 0,na.rm = T)
zero_report_percent = zero_report/total_report

removedclinics = which(zero_report_percent > report_threshold)

ILINUM = ILINUM[,-removedclinics]
PATIENT = PATIENT[,-removedclinics]
PERCENT = PERCENT[,-removedclinics]
dim(PERCENT)


### scale the ILI zeta score into ILI incident cases ###

## detrend for each clinic ###
ZETA_PERC = apply(PERCENT,2,zeta_score,window_width = 365,min_available_days = 150)
colnames(ZETA_PERC) = colnames(PERCENT)

## Average zeta scores across all the clinics
zeta_perc_avg = rowMeans(ZETA_PERC,na.rm = T)
rm(PERCENT,ZETA_PERC)

##### 21-day averaged zeta score of ILI percent and stack by years
zeta_perc_avg_smth7 = moving_average(zeta_perc_avg,window_width = 7)

### get the daily ILI number by multiplying the average daily ILI number ###
daily_ili = sum(ILINUM, na.rm = T)/nrow(ILINUM)

### assume 20-year burn-in period, set 1990-01-01 as day 1
### 2010-01-01 then is day 7305

inc_df = data.frame(daynum = c(7305:(7305+length(zeta_perc_avg_smth7)-1)),
                    ili = round(daily_ili * zeta_perc_avg_smth7))

inc_df$date = as.Date('1990-01-01') + inc_df$daynum
save(inc_df, file='Rdata/smoothed_daily_inc_df.Rdata')

#### France ILI data ####
fra_ili = read.csv("data/France_Weekly ILI cases per 100k_1984_2021.csv",header = T)

#### Check if there is any missing weeks
# Start: 1984-W44: End: 2021-W07
complete_weeks = seq(as.Date("1984-44-6","%Y-%U-%u"),as.Date("2021-7-6","%Y-%U-%u"),"7 days")
length(complete_weeks) == nrow(fra_ili)

fra_ili$lastday = complete_weeks

fra_ili = data.frame(date = fra_ili$lastday,
                     inc100weekly = fra_ili$inc100 * 100000) # inc100 is per 100,000

fra_ili$inc100weekly = as.numeric(fra_ili$inc100weekly)

# write.csv(fra_ili,file = "../_DATA/Global ILI/Fuhan/France/France_Weekly ILI cases per 100k_1984_2021.csv",
#           row.names = F)

#### Get zeta score of cases per 100k ####
## Only consider the same period as HCMC: 2010-2019
fra_ili = fra_ili[fra_ili$date > as.Date("2009-12-31") & fra_ili$date < as.Date("2020-01-01"),]
fra_ili_zeta = zeta_score(fra_ili$inc100weekly,window_width = 52,min_available_days = 21)

fra_ili$zeta = fra_ili_zeta

## Convert zeta to daily ILI number ##
# zeta * daily average ILI number 
fra_ili$inc = fra_ili$zeta * (sum(fra_ili$inc100weekly)/nrow(fra_ili))

par(mfrow = c(3,1),mar = c(2,2,2,2))
plot(fra_ili$inc100weekly,type = "l",ylim = c(0,max(fra_ili$inc100weekly)))
plot(fra_ili_zeta,type = "l")
plot(fra_ili$inc,type = "l")

save(fra_ili,file = 'Rdata/France_weekly_ilipercent_2010_2019.Rdata')









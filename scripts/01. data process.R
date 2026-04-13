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

#### DFT ####
spec = spectrum(na.omit(inc_df$ili),
                fast = F,log = 'no')
which.max(spec$spec)
1/spec$freq[which.max(spec$spec)]

cycle_spec = cbind(1/spec$freq,log(spec$spec))
cycle_spec = cycle_spec[order(cycle_spec[,2],decreasing = T),]

#### plotting ####

### Two plots ###
jpeg("plot/Fig1.jpeg",width = 9, height = 6,unit = 'in',res = 300)
par(mfrow = c(2,1), mar = c(3,2.5,2,2), mgp = c(1.5,0.5,0))
plot(inc_df$date,inc_df$ili,type ='l', xaxt ='n', xlab = 'Date',
     ylab = 'Standardized ILI cases')
axis(1, at = seq(min(inc_df$date),max(inc_df$date),'1 year'), 
     label = format(seq(min(inc_df$date),max(inc_df$date),'1 year'), '%Y'))
abline(v = seq(min(inc_df$date),max(inc_df$date),'1 year'), lty = 'dashed', col = 'grey')
mtext("A", side = 3, line = 0.5, adj = 0, cex = 1.5, font = 2)

plot(x = 1/spec$freq ,y = log(spec$spec) ,type = "h",xlim = c(100,450),
     ylim = c(0,10),
     xlab = "Cycle (days)",ylab = "Log(spectral density)",
     lwd = 2)

#### The two cycles with the highest spectral density ##
points(x = cycle_spec[1,1], y = cycle_spec[1,2],pch = 20,cex = 1.5)
points(x = cycle_spec[2,1], y = cycle_spec[2,2],pch = 20,cex = 1.5)
mtext("B", side = 3, line = 0.5, adj = 0, cex = 1.5, font = 2)
dev.off()






library(WaveletComp)
library(dplyr)
load("Rdata/smoothed_daily_inc_df.Rdata")

inc_df$date = as.Date('1990-01-01') + inc_df$daynum


##### DFT #####
spec = spectrum(na.omit(inc_df$ili),
                fast = F,log = 'no')
which.max(spec$spec)
1/spec$freq[which.max(spec$spec)]

cycle_spec = cbind(1/spec$freq,log(spec$spec))
cycle_spec = cycle_spec[order(cycle_spec[,2],decreasing = T),]


##### Morlet wavelet #####
analyze.wavelet(inc_df, "ili", loess.span = 0, 
                dt = 1, method = "AR", dj = 1/100,
                lowerPeriod = 100, upperPeriod = 450,
                make.pval = T,params = list(p = 1)) -> wavelet

### Two plots combined ###
jpeg("plot/fig1.jpeg",width = 9, height = 6,unit = 'in',res = 300)

layout(matrix(c(1,1,2,3), nrow = 2, byrow = T))
par(mar = c(3,3,2,2), mgp = c(2,0.8,0))
plot(inc_df$date,inc_df$ili,type ='l', xaxt ='n', xlab = 'Date',
     ylab = 'Standardized ILI cases')
axis(1, at = seq(min(inc_df$date),max(inc_df$date),'1 year'), 
     label = format(seq(min(inc_df$date),max(inc_df$date),'1 year'), '%Y'))
abline(v = seq(min(inc_df$date),max(inc_df$date),'1 year'), lty = 'dashed', col = 'grey')
mtext("A", side = 3, line = 0.5, adj = 0, cex = 1.5, font = 2)

# par(mar = c(4,4,1,1),mgp = c(1.5, 1, 0))
plot(x = 1/spec$freq ,y = log(spec$spec) ,type = "h",xlim = c(100,450),
     ylim = c(0,10),
     xlab = "Cycle (days)",ylab = "Log(spectral density)",
     lwd = 2)

#### The two cycles with the highest spectral density ##
points(x = cycle_spec[1,1], y = cycle_spec[1,2],pch = 20,cex = 1.5)
points(x = cycle_spec[2,1], y = cycle_spec[2,2],pch = 20,cex = 1.5)
mtext("B", side = 3, line = 0.5, adj = 0, cex = 1.5, font = 2)

### wavelet image ###
wt.image(wavelet, 
         exponent = 1, 
         plot.ridge = F, show.date = T, 
         col.contour = 'black',
         siglvl = 0.05,
         spec.time.axis = list(at = seq(min(inc_df$date), max(inc_df$date), "1 year"), 
                               labels = format(seq(min(inc_df$date), max(inc_df$date), "1 year"), "%Y")),
         spec.period.axis = list(at = c(100, 150, 215, 365, 400, 450), 
                                 labels = c(100, 150, 215, 365, 400, 450)), 
         graphics.reset = F, 
         color.key = "q")

abline(h = c(log2(215), log2(365)), lty = "dashed", lwd = 2)
mtext("C", side = 3, line = 0.5, adj = 0, cex = 1.5, font = 2)

layout(1)

dev.off()




library(dplyr)
library(pomp)
### peak day in ACF ###
cycle_acf = function(y) {
  
  ili = y['ili',]
  if(all(is.finite(ili)) & any(ili != 0)) {
    
    acf_ili = acf(ili, lag.max = 1095, plot = F,na.action = na.pass)
    # nonannual = acf_ili$acf[which.max(acf_ili$acf[190:220]) + 190] 
    
    ### find the peak day ###
    peak = which.max(acf_ili$acf[150:450]) + 150
    
    return(peak)
  } else {
    
    0
  } 
  
}

cycle_log_acf = function(y) {
  
  ili = y['ili',]
  if(all(is.finite(ili)) & any(ili != 0)) {
    
    acf_ili = acf(ili, lag.max = 1095, plot = F,na.action = na.pass)
    # nonannual = acf_ili$acf[which.max(acf_ili$acf[190:220]) + 190] 
    
    ### find the peak day ###
    peak = which.max(acf_ili$acf[150:450]) + 150
    
    return(log(peak))
  } else {
    
    0
  } 
  
}

### ACF at peak day ###
amp_acf = function(y) {
  
  ili = y['ili',]
  if(all(is.finite(ili)) & any(ili != 0)) {
  acf_ili = acf(ili, lag.max = 1095, plot = F, na.action = na.pass)
  
  peak = which.max(acf_ili$acf[150:450]) + 150
  acf_ili$acf[peak]
  } else {
    
   0
  }
  
}

amp_log_acf = function(y) {
  
  ili = y['ili',]
  if(all(is.finite(ili)) & any(ili != 0)) {
    acf_ili = acf(ili, lag.max = 1095, plot = F, na.action = na.pass)
    
    peak = which.max(acf_ili$acf[150:450]) + 150
    log(acf_ili$acf[peak])
  } else {
    
    0
  }
  
}

### ACF at annual cycle ###
annual_acf = function(y) {
  
  ili = y['ili',]
  if(all(is.finite(ili)) & any(ili != 0)){
  acf_ili = acf(ili, lag.max = 1095, plot = F, na.action = na.pass)
  
  acf_ili$acf[365]
  } else {
    0
    
  }
}

annual_log_acf = function(y) {
  
  ili = y['ili',]
  if(all(is.finite(ili)) & any(ili != 0)){
    acf_ili = acf(ili, lag.max = 1095, plot = F, na.action = na.pass)
    
    log(acf_ili$acf[365])
  } else {
    0
    
  }
}

### ACF at nonannual cycle ###
nonannual_acf = function(y) {
  
  ili = y['ili',]
  if(all(is.finite(ili)) & any(ili != 0)){
    acf_ili = acf(ili, lag.max = 1095, plot = F, na.action = na.pass)
    
    nonannual_acf = acf_ili$acf[200:220]
    max(nonannual_acf)
    
  } else {
    0
    
  }
}

### peak day in DFT
cycle_dft = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
  spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
  cycle_spec = data.frame(cycle = 1/spec$freq,
                          spec = spec$spec)
  
  ## only the cycle between 50-450 will be selected
  cycle_spec = cycle_spec[which(cycle_spec$cycle >=50),]
  cycle_spec = cycle_spec[which(cycle_spec$cycle <=450),]
  
  cycle_spec = cycle_spec[order(cycle_spec$spec,decreasing = T),]
  c(cycle_spec$cycle[1],cycle_spec$cycle[2])
  } else {
    c(0,0)
  }
}

cycle_log_dft = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
    spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
    cycle_spec = data.frame(cycle = 1/spec$freq,
                            spec = spec$spec)
    
    ## only the cycle between 50-450 will be selected
    cycle_spec = cycle_spec[which(cycle_spec$cycle >=50),]
    cycle_spec = cycle_spec[which(cycle_spec$cycle <=450),]
    
    cycle_spec = cycle_spec[order(cycle_spec$spec,decreasing = T),]
    log(c(cycle_spec$cycle[1],cycle_spec$cycle[2]))
  } else {
    c(0,0)
  }
}

### peak amp in DFT
spec_dft = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
  spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
  cycle_spec = data.frame(cycle = 1/spec$freq,
                          spec = spec$spec)
  
  ## only the cycle between 50-450 will be selected
  cycle_spec = cycle_spec[which(cycle_spec$cycle >=50),]
  cycle_spec = cycle_spec[which(cycle_spec$cycle <=450),]
  
  cycle_spec = cycle_spec[order(cycle_spec$spec,decreasing = T),]
  
  c(cycle_spec$spec[1],cycle_spec$spec[2])
  } else {
    c(0,0)
  }
}

spec_log_dft = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
    spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
    cycle_spec = data.frame(cycle = 1/spec$freq,
                            spec = spec$spec)
    
    ## only the cycle between 50-450 will be selected
    cycle_spec = cycle_spec[which(cycle_spec$cycle >=50),]
    cycle_spec = cycle_spec[which(cycle_spec$cycle <=450),]
    
    cycle_spec = cycle_spec[order(cycle_spec$spec,decreasing = T),]
    
    c(log(cycle_spec$spec[1]),log(cycle_spec$spec[2]))
  } else {
    c(0,0)
  }
}


### amp at annual cycle ###
annual_spec = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
  spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
  cycle_spec = data.frame(cycle = 1/spec$freq,
                          spec = spec$spec)
  
  cycle_spec$cycle = round(cycle_spec$cycle)
  
  cycle_spec$spec[cycle_spec$cycle == 365]
  } else {
    0
  }
}

annual_log_spec = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
    spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
    cycle_spec = data.frame(cycle = 1/spec$freq,
                            spec = spec$spec)
    
    cycle_spec$cycle = round(cycle_spec$cycle)
    
    log(cycle_spec$spec[cycle_spec$cycle == 365])
  } else {
    0
  }
}

### amp at non-annual cycle ###
nonannual_spec = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
  spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
  cycle_spec = data.frame(cycle = 1/spec$freq,
                          spec = spec$spec)
  
  cycle_spec$cycle = round(cycle_spec$cycle)
  
  ### choose the highest amp between [200, 220]
  cycle_spec %>%
    filter(cycle >199 & cycle < 221) %>%
    select(spec) %>%
    filter(spec == max(spec)) -> spec
  
  as.numeric(spec)
  } else {
    0
  }
}

nonannual_log_spec = function(y) {
  
  ili = y['ili',]
  ili = na.omit(ili)
  if(all(is.finite(ili)) & any(ili != 0)) {
    spec = spectrum(ili, method = 'pgram',fast = F,plot = F)
    cycle_spec = data.frame(cycle = 1/spec$freq,
                            spec = spec$spec)
    
    cycle_spec$cycle = round(cycle_spec$cycle)
    
    ### choose the highest amp between [200, 220]
    cycle_spec %>%
      filter(cycle == 215) %>%
      select(spec) %>%
      filter(spec == max(spec)) -> spec
    
    log(as.numeric(spec))
  } else {
    0
  }
}


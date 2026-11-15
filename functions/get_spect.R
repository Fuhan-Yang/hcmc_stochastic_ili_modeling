get_spect = function(y,log = F) {
  
  spec = spectrum(y, method = 'pgram',fast = F, plot = F)
  
  if(log) {
    power = log(spec$spec)
  } else {
    power = spec$spec
  }
  cycle_spec = data.frame(cycle = 1/spec$freq,
                          spec = power)
  
  cycle_spec[which(cycle_spec$cycle > 100 & cycle_spec$cycle < 450),]
}

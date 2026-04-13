# Noisy periodicity in tropical respiratory disease dynamics

This is the public repository for the code to reproduce the results in **Noisy periodicity in tropical respiratory disease dynamics**. 

## Data preprocess ##
- Data cleaning and processing on NASA weather data using `scripts/00. weather data from NASA.R`.
- Data cleaning and processing on ILI raw data using `scripts/01. data process.R`. 

## Model fitting ##
- Estimate the mean of the parameters using `mif2.R` and the 95% confidence interval using `prof_lik.R` under 7 model candidates. 

- Plot the fitted trajectories in `scripts/02. trajectory match.R`. 

## Post processing ##
- Simulate the spectrum given the fitted models and calculate the discrepancies in the spectrum between the data and the fitted models in `scripts/03. spectrum match.R`. 

- Estimate R0 from 7 models in `scripts/04. R0 estimate.R`

- Plot R0 against temperature and specific humidity in `scripts/05. R0 by temperature and SH.R`. 

- Calculate and plot the spectrum between deterministic and stochastic model of SIRS with specific humidity, temperature and school term in `scripts/06. deterministic and stochastic spectrum.R`.

## Supplementary materials ##
- Select the number of I stages and R stages that fits the data the best in `scripts/07. multi_I_R.test.R`. 

- Plot the distribution of cyclic summary statistics from 7 models in `scripts/08. summary probe.R`. 

- Diagnosis of model fitting in `scripts/09. likelihood projection.R`. 

- Plot the 10 simulations with the lowest MSE from trajectory matching from the selected model in `scripts/10. top 10 sims.R`. 
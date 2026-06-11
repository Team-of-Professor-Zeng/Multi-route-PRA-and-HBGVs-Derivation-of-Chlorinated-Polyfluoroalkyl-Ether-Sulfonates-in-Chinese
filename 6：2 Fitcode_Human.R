## Load libraries
library(mrgsolve)    # Needed for Loading mrgsolve code into r via mcode from the 'mrgsolve' pckage
library(magrittr)    # The pipe, %>% , comes from the magrittr package by Stefan Milton Bache
library(dplyr)       # The pipe, %>% , comes from the magrittr package by Stefan Milton Bache
library(ggplot2)     # Needed for plot
library(FME)         # Package for MCMC simulation and model fitting
library(minpack.lm)  # Package for model fitting
library(reshape)     # Package for melt function to reshape the table
library(truncnorm)   # Package for the truncated normal distribution function   
library(EnvStats)    # Package for Environmental Statistics, Including US EPA Guidance
library(invgamma)    # Package for inverse gamma distribution function
library(foreach)     # Package for parallel computing
library(doParallel)  # Package for parallel computing
library(bayesplot)   # Package for MCMC traceplot
library(gridExtra)   # Package for combine ggplot
library(ggExtra)     # R-package for extend the ggplot2
library(reshape2)    # melt function to reshape the table
library(tidyverse)   # Needed for the pipe %>% operator
library(coda)        # for convergence diagnosis
library(DescTools)   # descriptive statistics and exploratory data analysis 
library(scales)      # for plotting the figure
library(grid)        # for plotting the figure
library(lattice)     # for plotting the figure
library(ggbreak)     # for plotting the figure
library(readxl)

## Input mrgsolve-based PBPK Model
source (file = "6：2 Hmod.R")

## Build mrgsolve-based PBPK Model
mod <- mcode ("HumanPBPK.code", HumanPBPK.code)

theta.int <- log(c(
  Vmax_baso_invitro              = 479,                      
  Km_baso                        = 64.4,                        
  Vmax_apical_invitro            = 51803,                        
  Km_apical                      = 20.1,                        
  RAFapi                         = 0.001,                       
  RAFbaso                        = 1,                        
  KeffluxC                       = 0.74,                        
  KbileC                         = 3.55e-4,                       
  KurineC                        = 5.68e-6,                        
  Free                           = 0.0041,                        
  PL                             = 4.43,                        
  PK                             = 0.75,                         
  PLu                            = 0.48,
  PF                             = 0.028,
  PRest                          = 0.73,                         
  K0C                            = 0.13,                           
  Kabsc                          = 0.020,                        
  Kdif                           = 0.001,                       
  KunabsC                        = 1.49e-3                    
))

# Evaluation Dose 
DOSE_JS_Oral <- 0.273e-6   #Jiangsu Province, Sixth China Total Diet Study; mg/kg/d
C_JS_Water <- 2.384 #ng/L
C_JS_Air <- 1.624 #pg/m³
BW <- 63 #Kg
IR_Water <- 2480 #mL/d
IR_Air <- 16.1 #m3/d

DOSE_JS_Water <- (C_JS_Water*10^-9)*IR_Water*365*30/(BW*(365*30))   #mg/kg/d
DOSE_JS_Air <- (C_JS_Air*10^-9)*IR_Air*30*350/(BW*(365*30))    #mg/kg/d

Pred.child <- function(pars,DOSE) {
  
  ## Get out of log domain
  pars <- exp(pars)
  
  tinterval <- 24  
  TDoses    <- 365 * 17 
  ex <- tibble(
    ID   = rep(1, TDoses - 365 + 1), 
    time = seq(from = 24 * 365, to = tinterval * TDoses, by = tinterval)  
  ) %>%
    mutate(
      DAY   = time / 24,  
      YEAR  = DAY / 365, 
      BW    = if_else(YEAR <= 17, 
                      true  = (9.86 + 0.370*YEAR)/(1 - 0.0789*YEAR + 0.00205*YEAR^2),
                      ifelse(YEAR > 17, 63, 63)),           ##Equation from Chang 2022
      amt   = DOSE * BW,  
      cmt   = "AST",        
      ii    = tinterval,    
      evid  = 1)
  
  tsamp <- tgrid(start = 24 * 365, end = tinterval * TDoses, delta = tinterval)
  
  out <- mod %>%
    param (pars) %>%
    update(atol = 1E-8, maxsteps = 500000) %>%
    mrgsim_d(data = ex, tgrid = tsamp)%>%
    filter (time > 0) %>%
    mutate(Time = time / (24 * 365)) %>%  
    select(Time, everything())  
  
  out <- out %>% distinct(time, .keep_all = TRUE)
  
  return(out)
}

## The assumed exposure dose were estiamted from previous literatures
Init_O <- Pred.child(theta.int,DOSE_JS_Oral) %>% filter (row_number()== n()) %>% select(-c("Plas"))
Init_W <- Pred.child(theta.int,DOSE_JS_Water) %>% filter (row_number()== n()) %>% select(-c("Plas"))

## Exposure sceinario 
pred.adult <- function(pars, DOSE,Init) {
  
  ## Get out of log domain
  pars <- lapply(pars, exp)## Return a list of exp parametrs from log scale
  
  ## Exposure scenario 
  GBW          = 63                 ## Body weight during gestation 
  tinterval    = 24                 ## Time interval; 
  GTDOSE       = 365 * 33           ## Total dosing/Dose times; 
  GDOSE        = DOSE               ## Input oral dose  
  GDOSEoral    = GDOSE*GBW          ## Amount of oral dose
  
  # To create exposure scenario
  Gex.oral <- ev (ID   = 1, 
                  time = 0,             ## Dosing start time
                  amt  = GDOSEoral,     ## Amount of dose 
                  ii   = tinterval,     ## Time interval
                  addl = GTDOSE - 1,    ## Additional doseing 
                  cmt  = "AST",         ## dosing: AST Stomach  
                  replicate = FALSE)    ## No replicate
  
  Gtsamp  = tgrid(0, tinterval*(GTDOSE - 1) + 24*1, 24) ## Simulation time 
  
  ## Simulation of exposure scenario
  Gout <- 
    mod %>%
    init(AVPlas_free = Init$AVPlas_free, AAPlas_free = Init$AAPlas_free, APTC = Init$APTC, AFil = Init$AFil, AKb = Init$AKb,
         ARest = Init$ARest,AL = Init$AL, ALu = Init$ALu, AF = Init$AF, A_baso = Init$A_baso, A_apical = Init$A_apical, 
         Adif = Init$Adif,Aefflux = Init$Aefflux, ACI = Init$ACI, Aurine = Init$Aurine, AST = Init$AST, ASI= Init$ASI, 
         Afeces= Init$Afeces, Ameta= Init$Ameta, ADOSE = Init$AT+GDOSEoral) %>% 
    param (pars) %>%
    update(atol = 1E-3, maxsteps = 500000) %>%          
    mrgsim_d (data = Gex.oral, tgrid = Gtsamp)
  
  Goutdf = cbind.data.frame(Time   = Gout$time/(24 * 365), 
                            Plas  = Gout$Plas*1000)
  
  return (Goutdf)
}

outdf.O <- pred.adult (pars = theta.int, DOSE_JS_Oral, Init = Init_O)
C_O <- outdf.O %>%  mutate(Time = Time + 17) 

outdf.W <- pred.adult (pars = theta.int, DOSE_JS_Water, Init = Init_W)
C_W <- outdf.W %>%  mutate(Time = Time + 17) 

Pred.child.i <- function(pars,DOSE) {
  
  ## Get out of log domain
  pars <- exp(pars)
  
  tinterval <- 24  
  TDoses    <- 365 * 17 
  ex <- tibble(
    ID   = rep(1, TDoses - 365 + 1), 
    time = seq(from = 24 * 365, to = tinterval * TDoses, by = tinterval)  
  ) %>%
    mutate(
      DAY   = time / 24,  
      YEAR  = DAY / 365, 
      BW    = if_else(YEAR <= 17, 
                      true  = (9.86 + 0.370*YEAR)/(1 - 0.0789*YEAR + 0.00205*YEAR^2),
                      ifelse(YEAR > 17, 63, 63)),           ##Equation from Chang 2022
      amt   = DOSE * BW,  
      cmt   = "ALu",        
      ii    = tinterval,    
      evid  = 1)
  
  tsamp <- tgrid(start = 24 * 365, end = tinterval * TDoses, delta = tinterval)
  
  out <- mod %>%
    param (pars) %>%
    update(atol = 1E-8, maxsteps = 500000) %>%
    mrgsim_d(data = ex, tgrid = tsamp)%>%
    filter (time > 0) %>%
    mutate(Time = time / (24 * 365)) %>%  
    select(Time, everything())  
  
  out <- out %>% distinct(time, .keep_all = TRUE)
  
  return(out)
}

## The assumed exposure dose were estiamted from previous literatures
Init_I <- Pred.child.i(theta.int,DOSE_JS_Air) %>% filter (row_number()== n()) %>% select(-c("Plas"))

## Exposure sceinario 
pred.adult.i <- function(pars, DOSE, Init) {
  
  ## Get out of log domain
  pars <- lapply(pars, exp)## Return a list of exp parametrs from log scale
  
  ## Exposure scenario 
  GBW          = 63                 ## Body weight during gestation 
  tinterval    = 24                 ## Time interval; 
  GTDOSE       = 365 * 33           ## Total dosing/Dose times; 
  GDOSE        = DOSE               ## Input oral dose  
  GDOSEoral    = GDOSE*GBW          ## Amount of oral dose
  
  # To create exposure scenario
  Gex.oral <- ev (ID   = 1, 
                  time = 0,             ## Dosing start time
                  amt  = GDOSEoral,     ## Amount of dose 
                  ii   = tinterval,     ## Time interval
                  addl = GTDOSE - 1,    ## Additional doseing 
                  cmt  = "ALu",         ## dosing: Lung  
                  replicate = FALSE)    ## No replicate
  
  Gtsamp  = tgrid(0, tinterval*(GTDOSE - 1) + 24*1, 24) ## Simulation time 
  
  ## Simulation of exposure scenario
  Gout <- 
    mod %>%
    init(AVPlas_free = Init$AVPlas_free, AAPlas_free = Init$AAPlas_free, APTC = Init$APTC, AFil = Init$AFil, AKb = Init$AKb,
         ARest = Init$ARest,AL = Init$AL, ALu = Init$ALu, AF = Init$AF, A_baso = Init$A_baso, A_apical = Init$A_apical, 
         Adif = Init$Adif,Aefflux = Init$Aefflux, ACI = Init$ACI, Aurine = Init$Aurine, AST = Init$AST, ASI= Init$ASI, 
         Afeces= Init$Afeces, Ameta= Init$Ameta, ADOSE = Init$AT+GDOSEoral) %>% 
    param (pars) %>%
    update(atol = 1E-3, maxsteps = 500000) %>%          
    mrgsim_d (data = Gex.oral, tgrid = Gtsamp)
  
  Goutdf = cbind.data.frame(Time   = Gout$time/(24 * 365), 
                            Plas  = Gout$Plas*1000)
  
  return (Goutdf)
}

outdf.i <- pred.adult (pars = theta.int, DOSE_JS_Air, Init = Init_I)
C_I <- outdf.i %>%  mutate(Time = Time + 17) 

C_Jiangsu <- bind_rows(
  C_I %>% mutate(Source = "I"),
  C_O %>% mutate(Source = "O"),
  C_W %>% mutate(Source = "W")) %>%
  group_by(Time) %>%
  summarise(Plas_total = sum(Plas, na.rm = TRUE), .groups = "drop")

################################ NSC ###################################
Human.theta <- log(c(
  # Physiological parameters
  BW                             = 63,
  Htc                            = 0.44,
  QCC                            = 15,
  QLC                            = 0.255, 
  QKC                            = 0.19,
  QLuC                           = 1,
  QFC                            = 0.05,
  VLC                            = 0.022,
  VKC                            = 0.0046,
  VFC                            = 0.143,
  VLuC                           = 0.02,
  VPlasC                         = 0.0411,
  VFilC                          = 4.6e-4,  
  VPTCC                          = 1.35e-4, 
  # Chemical-specific parameters 
  Vmax_baso_invitro              = 479,                      
  Km_baso                        = 64.4,                        
  Vmax_apical_invitro            = 51803,                        
  Km_apical                      = 20.1,                        
  RAFapi                         = 0.001,                       
  RAFbaso                        = 1,                        
  KeffluxC                       = 0.74,                        
  KbileC                         = 3.55e-4,                      
  KurineC                        = 5.68e-6,                    
  Free                           = 0.0041,    # fitting parameter                     
  PL                             = 4.43,      # fitting parameter                   
  PK                             = 0.75,                    
  PLu                            = 0.48,      # fitting parameter
  PF                             = 0.028,    
  PRest                          = 0.73,      # fitting parameter 
  K0C                            = 0.13,                      
  Kabsc                          = 0.020,     # fitting parameter                   
  Kdif                           = 0.001,                       
  KunabsC                        = 1.49e-3    
))

pred.Human <- function(pars, DOSE) {
  
  ## Get out of log domain
  pars <- lapply(pars, exp)## Return a list of exp parametrs from log scale
  
  ## Exposure scenario
  GBW          = 63                 ## Body weight during gestation 
  tinterval    = 24                 ## Time interval; 
  GTDOSE       = 365 * 30           ## Total dosing/Dose times; 
  GDOSE        = DOSE               ## Input oral dose  
  GDOSEoral    = GDOSE*GBW          ## Amount of oral dose
  
  # To create exposure scenario
  Gex.oral <- ev (ID   = rep(1, 24*365*30+1), 
                  time = 0,             ## Dosing start time
                  amt  = GDOSEoral,     ## Amount of dose 
                  ii   = tinterval,     ## Time interval
                  addl = GTDOSE - 1,    ## Additional doseing 
                  cmt  = "AST",         ## dosing: AST Stomach  
                  replicate = FALSE)    ## No replicate
  
  Gtsamp  = tgrid(0, tinterval*(GTDOSE - 1) + 24*1, 1) ## Simulation time 
  
  ## Simulation of exposure scenario
  Gout <- 
    mod %>%
    param (pars) %>%
    update(atol = 1E-3, maxsteps = 500000) %>%          
    mrgsim_d (data = Gex.oral, tgrid = Gtsamp)
  
  Goutdf = cbind.data.frame(Time   = Gout$time/(24 * 365),
                            AUCCV = Gout$AUC_CV)
  
  Goutdf <- Goutdf %>% filter (Time == 30) 
  return (list("G" = Goutdf))
}


pred.Human.i <- function(pars, DOSE) {
  
  ## Get out of log domain
  pars <- lapply(pars, exp)## Return a list of exp parametrs from log scale
  
  ## Exposure scenario
  GBW          = 63                 ## Body weight during gestation 
  tinterval    = 24                 ## Time interval; 
  GTDOSE       = 365 * 30           ## Total dosing/Dose times; 
  GDOSE        = DOSE               ## Input oral dose  
  GDOSEoral    = GDOSE*GBW          ## Amount of oral dose
  
  # To create exposure scenario
  Gex.oral <- ev (ID   = rep(1, 24*365*30+1), 
                  time = 0,             ## Dosing start time
                  amt  = GDOSEoral,     ## Amount of dose 
                  ii   = tinterval,     ## Time interval
                  addl = GTDOSE - 1,    ## Additional doseing 
                  cmt  = "ALu",         ## dosing: AST Stomach  
                  replicate = FALSE)    ## No replicate
  
  Gtsamp  = tgrid(0, tinterval*(GTDOSE - 1) + 24*1, 1) ## Simulation time 
  
  ## Simulation of exposure scenario
  Gout <- 
    mod %>%
    param (pars) %>%
    update(atol = 1E-3, maxsteps = 500000) %>%          
    mrgsim_d (data = Gex.oral, tgrid = Gtsamp)
  
  Goutdf = cbind.data.frame(Time   = Gout$time/(24 * 365), 
                            AUCCV = Gout$AUC_CV)
  
  Goutdf <- Goutdf %>% filter (Time == 30) 
  return (list("G" = Goutdf))
}

NSC_func <- function (pars, Pred, DOSE) {
  nG <- length(pars)
  NSC_H    = matrix(NA, nrow = length(pars) ,ncol = 1)
  
  for (i in 1:nG) {
    pars.new      <- pars %>% replace(i, log(exp((pars[i]))*1.01))
    Rnew.G         <- Pred(pars.new, DOSE)
    R.G            <- Pred(pars, DOSE)
    delta.pars    <- exp(pars[i])/(exp(pars[i])*0.01)
    
    ## Estimated the AUC
    AUC.Plas.new       =  Rnew.G$G %>% select (AUCCV)
    AUC.Plas.ori       =  R.G$G    %>% select (AUCCV)
    
    delta.AUC.Plas     =  AUC.Plas.new - AUC.Plas.ori
    
    NSC_H     [i, 1]   <- as.numeric((delta.AUC.Plas/AUC.Plas.ori) * delta.pars)
  }
  return (NSC_H)
}

## Gather all the data for plotting
O <- NSC_func (Human.theta, pred.Human, DOSE_JS_Oral)
I <- NSC_func(Human.theta, pred.Human.i, DOSE_JS_Air) 

rownames (O)  = names(Human.theta)
colnames(O) <- "NSC_Oral"
rownames(I) <- names(Human.theta)
colnames(I) <- "NSC_Inhalation"

NSC_combined <- cbind(O, I)
NSC_combined <- data.frame(
  Parameter = rownames(NSC_combined),
  NSC_Oral = NSC_combined[, 1],
  NSC_Inhalation = NSC_combined[, 2])

NSC_Clean <- NSC_combined %>%
  mutate_if(is.numeric, ~ifelse(. == 0, "<1e-5", 
                                ifelse(abs(.) > 0.1, round(., 2), 
                                       formatC(., format = "e", digits = 2))))
write.csv(NSC_Clean, file = "NSC_H.csv", row.names = FALSE)

################################ Monte Carlo simulation ###################################
set.seed(123)
PBPK_H_pop <- function(pars, DOSE_A, BW_ext, n_sim) {
  
  Init <- Pred.child (theta.int,DOSE_A) %>% filter (row_number()== n()) %>% select(-c("Plas"))
  
  ## Get out of log domain
  pars <- exp(pars)
  
  ## Time parameters
  tinterval <- 24  
  TDoses    <- 365 * 33     # Modeled exposure duration of >50 years
  
  ## Generate individual-specific parameters
  idata <- tibble(ID = 1:n_sim) %>% 
    mutate(
      BW        = BW_ext,
      QluC      = rnormTrunc(n_sim, min = 0.41, max = 1.59, mean = 1, sd = 0.3),
      VLC       = rnormTrunc(n_sim, min = 0.009, max = 0.034, mean = 0.022, sd = 6.60e-3),
      PL        = rlnormTrunc(n_sim, min = 2.95, max = 6.40, meanlog = 1.47, sdlog = 0.20),
      Free      = rlnormTrunc(n_sim, min = 0.0022, max = 0.007, meanlog = -5.54, sdlog = 0.29),
      PRest     = rlnormTrunc(n_sim, min = 0.49, max = 1.06, meanlog = -0.33, sdlog = 0.20),
      DOSEoral.A = DOSE_A * BW
    )
  
  ## Define time grid for simulation
  tsamp <- tgrid(start = 24 * 365, end = tinterval * TDoses, delta = 24 * 365)
  
  ## Define dosing events using idata
  Gex.oral_1 <- ev(
    ID   = 1:n_sim,             # One individual
    time = 0,               # Dose start time
    amt  = idata$DOSEoral.A, # Individual-specific dose
    ii   = tinterval,       # Time interval
    addl = TDoses - 1,      # Additional dosing
    cmt  = "AST",           # The dosing compartment: AST Stomach  
    replicate = FALSE       # No replicate
  )
  
  ## Run the simulation
  out <- mod %>%
    init(AVPlas_free = Init$AVPlas_free, AAPlas_free = Init$AAPlas_free, APTC = Init$APTC, AFil = Init$AFil, AKb = Init$AKb,
         ARest = Init$ARest,AL = Init$AL, ALu = Init$ALu, AF = Init$AF, A_baso = Init$A_baso, A_apical = Init$A_apical, 
         Adif = Init$Adif,Aefflux = Init$Aefflux, ACI = Init$ACI, Aurine = Init$Aurine, AST = Init$AST, ASI= Init$ASI, 
         Afeces= Init$Afeces, Ameta= Init$Ameta) %>% 
    param(pars) %>%
    data_set(Gex.oral_1) %>%
    idata_set(idata) %>%
    update(atol = 1E-8, maxsteps = 500000) %>%
    mrgsim(obsonly = TRUE, tgrid = tsamp)
  
  ## Format output
  out <- cbind.data.frame(
    ID    = out$ID,
    Time  = out$time / (24 * 365),  # Convert time to years
    CVP   = out$VP * 1000)          # Convert concentration to ng/mL
  
  return(out) }

n_sim = 1000
Date_O   <- PBPK_H_pop (theta.int,DOSE_JS_Oral, BW_ext=63, n_sim = n_sim)
Date_W   <- PBPK_H_pop (theta.int,DOSE_JS_Water, BW_ext=63,n_sim = n_sim)

PBPK_H_pop_i <- function(pars, DOSE_A, BW_ext, n_sim) {
  
  Init <- Pred.child.i(theta.int,DOSE_A) %>% filter (row_number()== n()) %>% select(-c("Plas"))
  
  ## Get out of log domain
  pars <- exp(pars)
  
  ## Time parameters
  tinterval <- 24  
  TDoses    <- 365 * 33     # Modelled exposure duration of 50 years
  
  ## Generate individual-specific parameters
  idata <- tibble(ID = 1:n_sim) %>% 
    mutate(
      BW        = BW_ext,
      QluC      = rnormTrunc(n_sim, min = 0.41, max = 1.59, mean = 1, sd = 0.3),
      VLC       = rnormTrunc(n_sim, min = 0.009, max = 0.034, mean = 0.022, sd = 6.60e-3),
      PL        = rlnormTrunc(n_sim, min = 2.95, max = 6.40, meanlog = 1.47, sdlog = 0.20),
      Free      = rlnormTrunc(n_sim, min = 0.0022, max = 0.007, meanlog = -5.54, sdlog = 0.29),
      PRest     = rlnormTrunc(n_sim, min = 0.49, max = 1.06, meanlog = -0.33, sdlog = 0.20),
      DOSEoral.A = DOSE_A * BW
    )
  
  ## Define time grid for simulation
  tsamp <- tgrid(start = 24 * 365, end = tinterval * TDoses, delta = 24 * 365)
  
  ## Define dosing events using idata
  Gex.II_1 <- ev(
    ID   = 1:n_sim,             # One individual
    time = 0,               # Dose start time
    amt  = idata$DOSEoral.A, # Individual-specific dose
    ii   = tinterval,       # Time interval
    addl = TDoses - 1,      # Additional dosing
    cmt  = "ALu",           # The dosing compartment: AST Stomach  
    replicate = FALSE       # No replicate
  )
  
  ## Run the simulation
  out <- mod %>%
    init(AVPlas_free = Init$AVPlas_free, AAPlas_free = Init$AAPlas_free, APTC = Init$APTC, AFil = Init$AFil, AKb = Init$AKb,
         ARest = Init$ARest,AL = Init$AL, ALu = Init$ALu, AF = Init$AF, A_baso = Init$A_baso, A_apical = Init$A_apical, 
         Adif = Init$Adif,Aefflux = Init$Aefflux, ACI = Init$ACI, Aurine = Init$Aurine, AST = Init$AST, ASI= Init$ASI, 
         Afeces= Init$Afeces, Ameta= Init$Ameta) %>% 
    param(pars) %>%
    data_set(Gex.II_1) %>%
    idata_set(idata) %>%
    update(atol = 1E-8, maxsteps = 500000) %>%
    mrgsim(obsonly = TRUE, tgrid = tsamp)
  
  ## Format output
  out <- cbind.data.frame(
    ID    = out$ID,
    Time  = out$time / (24 * 365),  # Convert time to years
    CVP   = out$VP * 1000)          # Convert concentration to ng/mL
  
  return(out) }

Date_I   <- PBPK_H_pop_i (theta.int,DOSE_JS_Air, BW_ext=63,n_sim = n_sim)

names(Date_O)[names(Date_O) == "CVP"] <- "CVP_O"
names(Date_W)[names(Date_W) == "CVP"] <- "CVP_W"
names(Date_I)[names(Date_I) == "CVP"] <- "CVP_I"

C_total <- full_join(Date_O, Date_W, by = c("ID", "Time"))
C_total <- full_join(C_total, Date_I, by = c("ID", "Time"))
C_total$CVP_total <- C_total$CVP_O + C_total$CVP_W + C_total$CVP_I
head(C_total)

summary_data <- C_total %>%
  group_by(Time) %>%
  summarise(
    mean = mean(CVP_total, na.rm = TRUE),
    sd = sd(CVP_total, na.rm = TRUE),
    median = median(CVP_total, na.rm = TRUE),
    q25 = quantile(CVP_total, 0.25, na.rm = TRUE),
    q75 = quantile(CVP_total, 0.75, na.rm = TRUE),
    ci_lower = quantile(CVP_total, 0.025, na.rm = TRUE),
    ci_upper = quantile(CVP_total, 0.975, na.rm = TRUE),
    .groups = "drop") %>%
  mutate(Time = Time + 17)  

print(summary_data)

###########################Compare Jiangsu###########################
data_plot <- data.frame(
  Study = factor(c("Pan et al. 2019", "Wang et al. 2018", "Simulation"), 
                 levels = c("Pan et al. 2019", "Wang et al. 2018", "Simulation")),
  Median = c(6.088, 5.677, 6.160947),
  Q25 = c(3.356, 3.113, 5.640612),
  Q75 = c(9.895, 13, 6.497156))

ggplot(data_plot, aes(x = Study, y = Median, color = Study)) +
  geom_point(size = 4) +
  geom_errorbar(aes(ymin = Q25, ymax = Q75), width = 0.2, size = 1) +
  scale_color_manual(values = c("#BF5960", "#6F99AD","#F9A363")) + 
  labs(x = "", y = "Plasma Concentration (ng/mL)") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 0.9, size = 11,color = "black"),
    axis.title.y = element_text(size = 11,color = "black"),
    axis.line = element_line(color = "black"),  
    axis.ticks = element_line(color = "black"),  
    legend.position = "none"  )


############################nationwide###############################
dist_params <- read_excel("62 Exposure.xls", sheet = "Distribution")

# norm
rnorm_trunc <- function(n, mean, sd, min = 0) {
  rtruncnorm(n, a = min, mean = mean, sd = sd)
}

#lognorm
rlnorm_trunc <- function(n, meanlog, sdlog, min = 0) {
  rlnormTrunc(n, meanlog = meanlog, sdlog = sdlog, min = min)
}

# For all area
regions <- unique(dist_params$Area)
regions <- regions[!is.na(regions)]

params_by_region <- list()

for (region in regions) {
  region_params <- dist_params %>% filter(Area == region)
  
  params_by_region[[region]] <- list(
    EDI_diet = region_params %>% filter(Parameter == "EDI_diet") %>% 
      {if(nrow(.) > 0) {
        if(.$Distribution == "Constant")
          list(type = "constant", value = .$Median)
        else if(.$Distribution == "Lognormal")
          list(type = "lognormal", meanlog = .$Meanlog, sdlog = .$SDlog)
        else NULL
      } else NULL},
    
    C_water = region_params %>% filter(Parameter == "C_water") %>% 
      {if(nrow(.) > 0) {
        if(.$Distribution == "Constant")
          list(type = "constant", value = .$Median)
        else if(.$Distribution == "Lognormal")
          list(type = "lognormal", meanlog = .$Meanlog, sdlog = .$SDlog)
        else NULL
      } else NULL},
    
    C_air = region_params %>% filter(Parameter == "C_air") %>% 
      {if(nrow(.) > 0) {
        if(.$Distribution == "Constant")
          list(type = "constant", value = .$Median)
        else if(.$Distribution == "Lognormal")
          list(type = "lognormal", meanlog = .$Meanlog, sdlog = .$SDlog)
        else NULL
      } else NULL},
    
    BW = region_params %>% filter(Parameter == "Body Weight") %>% 
      {if(nrow(.) > 0 && .$Distribution == "Normal")
        list(type = "normal", mean = .$Mean, sd = .$SD)
        else NULL},
    
    IR_water = region_params %>% filter(Parameter == "Water Intake") %>% 
      {if(nrow(.) > 0 && .$Distribution == "Lognormal")
        list(type = "lognormal", meanlog = .$Meanlog, sdlog = .$SDlog)
        else NULL},
    
    IR_air = region_params %>% filter(Parameter == "Air Intake") %>% 
      {if(nrow(.) > 0 && .$Distribution == "Lognormal")
        list(type = "lognormal", meanlog = .$Meanlog, sdlog = .$SDlog)
        else NULL}
  )}

# Using PBTK model

run_oral_simulation <- function(DOSE_oral_per_kg, BW_vec, N, set_seed = NULL) {
  if (!is.null(set_seed)) set.seed(set_seed)
  out <- PBPK_H_pop(theta.int, DOSE_oral_per_kg, BW_vec, N)
  return(out)
}

run_water_simulation <- function(DOSE_water_per_kg, BW_vec, N, set_seed = NULL) {
  if (!is.null(set_seed)) set.seed(set_seed)
  out <- PBPK_H_pop(theta.int, DOSE_water_per_kg, BW_vec, N)
  return(out)
}

run_inhalation_simulation <- function(DOSE_air_per_kg, BW_vec, N, set_seed = NULL) {
  if (!is.null(set_seed)) set.seed(set_seed)
  out <- PBPK_H_pop_i(theta.int, DOSE_air_per_kg, BW_vec, N)
  return(out)
}

# For every area, set a fuction

simulate_region <- function(region_params, region_name, n_sim, 
                            seed_oral = 123, seed_water = 456, seed_air = 789) {
  
  cat("Simulating", region_name, "...\n")
  
  # ========== Diet EDI ==========
  if (!is.null(region_params$EDI_diet)) {
    if (region_params$EDI_diet$type == "constant") {
      EDI_diet_ng <- rep(region_params$EDI_diet$value, n_sim)
    } else if (region_params$EDI_diet$type == "lognormal") {
      EDI_diet_ng <- rlnorm(n_sim, 
                            region_params$EDI_diet$meanlog, 
                            region_params$EDI_diet$sdlog)
    }
    EDI_diet_mg <- EDI_diet_ng * 1e-6
  } else {
    EDI_diet_mg <- rep(0, n_sim)
  }
  
  # ========== Water concentration ==========
  if (!is.null(region_params$C_water)) {
    if (region_params$C_water$type == "constant") {
      C_water_ng <- rep(region_params$C_water$value, n_sim)
    } else if (region_params$C_water$type == "lognormal") {
      C_water_ng <- rlnorm(n_sim,
                           region_params$C_water$meanlog,
                           region_params$C_water$sdlog)
    }
    C_water_mg <- C_water_ng * 1e-6  # ng/L → mg/L
  } else {
    C_water_mg <- rep(0, n_sim)
  }
  
  # ========== Air concentration ==========
  if (!is.null(region_params$C_air)) {
    if (region_params$C_air$type == "constant") {
      C_air_pg <- rep(region_params$C_air$value, n_sim)
    } else if (region_params$C_air$type == "lognormal") {
      C_air_pg <- rlnorm(n_sim,
                         region_params$C_air$meanlog,
                         region_params$C_air$sdlog)
    }
    C_air_mg <- C_air_pg * 1e-9  # pg/m³ → mg/m³
  } else {
    C_air_mg <- rep(0, n_sim)
  }
  
  # ========== BW ==========
  if (!is.null(region_params$BW)) {
    BW_vec <- rnorm_trunc(n_sim, region_params$BW$mean, region_params$BW$sd, min = 20)
  } else {
    BW_vec <- rep(61.9, n_sim)
  }
  
  # ========== Intake Rate_water ==========
  if (!is.null(region_params$IR_water)) {
    IR_water_mL <- rlnorm_trunc(n_sim, 
                                region_params$IR_water$meanlog,
                                region_params$IR_water$sdlog)
    IR_water_L <- IR_water_mL / 1000
  } else {
    IR_water_L <- rep(2.3, n_sim)
  }
  
  # ========== Intake Rate_air ==========
  if (!is.null(region_params$IR_air)) {
    IR_air <- rlnorm_trunc(n_sim,
                           region_params$IR_air$meanlog,
                           region_params$IR_air$sdlog)
  } else {
    IR_air <- rep(16.1, n_sim)
  }
  
  # ========== EDI (mg/kg/day) ==========
  DOSE_oral_per_kg <- EDI_diet_mg
  DOSE_water_per_kg <- (C_water_mg * IR_water_L) / BW_vec
  exposure_freq_air <- 350 / 365
  DOSE_air_per_kg <- (C_air_mg * IR_air * exposure_freq_air) / BW_vec
  
  # ========== PBPK ==========
  if (any(DOSE_oral_per_kg > 0)) {
    oral_out <- run_oral_simulation(DOSE_oral_per_kg, BW_vec, n_sim, seed_oral)
    serum_oral <- oral_out %>%
      group_by(ID) %>%
      summarise(CVP_oral = last(CVP)) %>%
      pull(CVP_oral)
  } else {
    serum_oral <- rep(0, n_sim)
  }
  
  if (any(DOSE_water_per_kg > 0)) {
    water_out <- run_water_simulation(DOSE_water_per_kg, BW_vec, n_sim, seed_water)
    serum_water <- water_out %>%
      group_by(ID) %>%
      summarise(CVP_water = last(CVP)) %>%
      pull(CVP_water)
  } else {
    serum_water <- rep(0, n_sim)
  }
  
  if (any(DOSE_air_per_kg > 0)) {
    air_out <- run_inhalation_simulation(DOSE_air_per_kg, BW_vec, n_sim, seed_air)
    serum_air <- air_out %>%
      group_by(ID) %>%
      summarise(CVP_air = last(CVP)) %>%
      pull(CVP_air)
  } else {
    serum_air <- rep(0, n_sim)
  }
  
  serum_total <- serum_oral + serum_water + serum_air
  
  results <- data.frame(
    ID = 1:n_sim,
    Region = region_name,
    DOSE_oral_per_kg = DOSE_oral_per_kg,
    DOSE_water_per_kg = DOSE_water_per_kg,
    DOSE_air_per_kg = DOSE_air_per_kg,
    serum_oral = serum_oral,
    serum_water = serum_water,
    serum_air = serum_air,
    serum_total = serum_total,
    BW = BW_vec,
    IR_water_L = IR_water_L,
    IR_air = IR_air
  )
  
  return(results)
}

# Perform Monte Carlo simulations for all regions
library(parallel)
library(doParallel)
library(foreach)

# ===== configuration parameter  =====
batch_size <- 2000         # 2,000 times per batch
batches_per_region <- 5    # Five batches (a total of 10,000 times) for each region
n_cores <- 35              # 35 cores

# Obtain the list of areas that need to be simulated
regions_to_run <- names(params_by_region)

# Create a list of all tasks
tasks <- expand.grid(
  region = regions_to_run,
  batch = 1:batches_per_region,
  stringsAsFactors = FALSE
)

# Register a cluster
cl <- makeCluster(n_cores)
registerDoParallel(cl)

# Export variables and functions
clusterExport(cl, c(
  "params_by_region",
  "simulate_region",
  "run_oral_simulation",
  "run_water_simulation",
  "run_inhalation_simulation",
  "PBPK_H_pop",
  "PBPK_H_pop_i",
  "theta.int",
  "mod",
  "rnorm_trunc",
  "rlnorm_trunc",
  "batch_size",
  "tasks",
  "regions_to_run"
))

clusterEvalQ(cl, {
  library(dplyr)
  library(mrgsolve)
  library(truncnorm)
  library(EnvStats)
})

# ============================================================
#  Execute all tasks in parallel 
# ============================================================

start_time <- Sys.time()

all_batch_results <- foreach(task_idx = 1:nrow(tasks), 
                             .combine = rbind,
                             .packages = c("dplyr", "mrgsolve", "truncnorm", "EnvStats"),
                             .errorhandling = "stop") %dopar% {
                               
                               region <- tasks$region[task_idx]
                               batch <- tasks$batch[task_idx]
                               
                               region_params <- params_by_region[[region]]
                               
                               has_diet <- !is.null(region_params$EDI_diet)
                               has_water <- !is.null(region_params$C_water)
                               has_air <- !is.null(region_params$C_air)
                               
                               if (!has_diet && !has_water && !has_air) {
                                 return(NULL)
                               }
                               
                               # Generate unique seeds for each region + batch
                               region_idx <- which(regions_to_run == region)
                               seed_base <- region_idx * 10000 + batch * 100
                               
                               result <- simulate_region(
                                 region_params, 
                                 region, 
                                 batch_size,
                                 seed_oral = seed_base,
                                 seed_water = seed_base + 500,
                                 seed_air = seed_base + 1000
                               )
                               
                               # Add indentation
                               result$batch_id <- batch
                               
                               return(result)
                             }

end_time <- Sys.time()
cat("\n Simulation is complete! Total time consumption:", round(difftime(end_time, start_time, units = "mins"), 2), "mins\n")

stopCluster(cl)

# Filter out NULL results
all_batch_results <- all_batch_results[!is.null(all_batch_results)]

# Merge the results and summarize by region
final_results <- all_batch_results %>%
  select(-batch_id) %>%
  mutate(Region = factor(Region, levels = regions_to_run))

# Check the sample size of each area
sample_counts <- final_results %>%
  group_by(Region) %>%
  summarise(n = n())

print(sample_counts)

# ============================================================
# Results Summary
# ============================================================

summary_table <- final_results %>%
  group_by(Region) %>%
  summarise(
    n = n(),
    # serum_total
    serum_total_P5 = quantile(serum_total, 0.05, na.rm = TRUE),
    serum_total_P50 = median(serum_total, na.rm = TRUE),
    serum_total_P95 = quantile(serum_total, 0.95, na.rm = TRUE),
    # serum_oral
    serum_oral_P5 = quantile(serum_oral, 0.05, na.rm = TRUE),
    serum_oral_P50 = median(serum_oral, na.rm = TRUE),
    serum_oral_P95 = quantile(serum_oral, 0.95, na.rm = TRUE),
    # serum_water
    serum_water_P5 = quantile(serum_water, 0.05, na.rm = TRUE),
    serum_water_P50 = median(serum_water, na.rm = TRUE),
    serum_water_P95 = quantile(serum_water, 0.95, na.rm = TRUE),
    # serum_air
    serum_air_P5 = quantile(serum_air, 0.05, na.rm = TRUE),
    serum_air_P50 = median(serum_air, na.rm = TRUE),
    serum_air_P95 = quantile(serum_air, 0.95, na.rm = TRUE)
  )

print(summary_table)

write.csv(final_results, "Final_Results.csv", row.names = FALSE)
write.csv(summary_table, "Summary_Table.csv", row.names = FALSE)


# Recreate the all_results list format
regions_to_check <- unique(final_results$Region)

# Create a list, each data frame for each area
all_results_list <- list()
for (reg in regions_to_check) {
  all_results_list[[reg]] <- final_results %>% 
    filter(Region == reg) %>%
    arrange(ID)
}

pdf("Convergence_Diagnosis.pdf", width = 12, height = 8)

par(mfrow = c(2, 4), mar = c(4, 4, 2, 1))
final_means <- c()

for (reg in regions_to_check) {
  region_df <- all_results_list[[reg]]
  serum_total <- region_df$serum_total
  cumulative_mean <- cumsum(serum_total) / seq_along(serum_total)
  final_means <- c(final_means, mean(serum_total))
  
  plot(cumulative_mean, type = "l", 
       xlab = "Iteration", ylab = "Cumulative Mean (ng/mL)",
       main = paste0(reg, " (n=", length(serum_total), ")"), 
       col = "blue", lwd = 1.5)
  abline(h = mean(serum_total), col = "red", lty = 2, lwd = 1.5)
  abline(h = mean(serum_total) * 0.95, col = "gray", lty = 3)
  abline(h = mean(serum_total) * 1.05, col = "gray", lty = 3)
}

plot(1, type = "n", axes = FALSE, xlab = "", ylab = "", main = "Legend")
legend("center", 
       legend = c("Cumulative Mean", "Final Mean", "±5% Range"),
       col = c("blue", "red", "gray"), 
       lty = c(1, 2, 3), 
       lwd = c(1.5, 1.5, 1),
       cex = 0.8)

dev.off()

################### Compare the measured values and predicted values across the country#############
Final_Results <- read.csv("Final_Results.csv")
Nation_pred <- Final_Results %>%   filter(Region == "Nation")

pred_stats <- data.frame(
  P5 = quantile(Nation_pred$serum_total, probs = 0.05, na.rm = TRUE),
  Q1 = quantile(Nation_pred$serum_total, probs = 0.25, na.rm = TRUE),
  Median = quantile(Nation_pred$serum_total, probs = 0.50, na.rm = TRUE),
  Mean = mean(Nation_pred$serum_total, na.rm = TRUE),
  Q3 = quantile(Nation_pred$serum_total, probs = 0.75, na.rm = TRUE),
  P95 = quantile(Nation_pred$serum_total, probs = 0.95, na.rm = TRUE)
)

print(pred_stats)

NationE <- read.csv("Human Evaluation Nation.csv")

p1 <- ggplot(data = NationE, aes(x = factor(No), y = Median, ymin = Q1, ymax = Q3)) + 
  geom_pointrange(color = "#00AFBB", fill = "#00AFBB", size = 0.8) +
  scale_x_discrete(labels = NationE$References) +
  labs(x = "", y = "6:2 Cl-PFESA concentration in plasma (ng/mL)") +
  theme(
    plot.background = element_rect(fill = "White"),
    text = element_text(family = "Times"),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    panel.background = element_rect(fill = "White"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_blank(),
    axis.text.y = element_text(size = 14, colour = "black"),
    axis.text.x = element_text(size = 10, colour = "black", 
                               angle = 30, hjust = 0.9, vjust = 0.9),
    axis.title.y = element_text(size = 14, colour = "black"),
    axis.title.x = element_blank(),
    legend.position = 'none'  )

p1

# 过滤数据（只保留 serum_total <= 20 的观测值）
Nation_pred_filtered <- Nation_pred %>% filter(serum_total <= 25)

p2 <- ggplot(Nation_pred_filtered, aes(x = ID, y = serum_total)) + 
  geom_point(color = "#00AFBB", alpha = 0.4) + 
  theme_bw() +
  theme(
    text = element_text(family = "Times"),
    axis.text = element_text(size = 12, colour = "black", face = "bold"),
    axis.title = element_text(size = 14, colour = "black", face = "bold")
  )

p2M <- ggMarginal(p2, type = "histogram", margins = "y", size = 4,
           color = "black", alpha = 0.4, bins = 40,
           fill = "#00AFBB", position = "identity")

ggsave("Observed_Plasma_Concentrations.pdf", 
       plot = p1, 
       width = 12, 
       height = 6)
ggsave("Predicted_Histogram.pdf", 
       plot = p2M, 
       width = 10, 
       height = 6)

###################################### MOIE ######################################
data <- read.csv("Final_Results.csv")
head(data)
str(data)

BMDL_human <- 8.52
region_order <- c("East China", "North China", "Northeast China", 
                  "Northwest China", "South China", "Southwest China", "Nation")

data <- data %>%
  mutate(
    MOIE = BMDL_human / serum_total,
    Region = factor(Region, levels = region_order)  )

# Check the MOIE distribution
summary(data$MOIE)

summary_stats <- data %>%
  group_by(Region) %>%
  summarise(
    n = n(),
    # MOIE summary
    MOIE_P50 = median(MOIE, na.rm = TRUE),
    MOIE_P5 = quantile(MOIE, 0.05, na.rm = TRUE),
    MOIE_P95 = quantile(MOIE, 0.95, na.rm = TRUE),
    # Proportion of high-risk 
    risk_proportion = mean(MOIE < 1, na.rm = TRUE),
    risk_proportion_TD   = mean(MOIE < 3.16, na.rm = TRUE))

print(summary_stats)

cumulative_data_desc <- data %>%
  group_by(Region) %>%
  arrange(desc(MOIE)) %>%
  mutate(
    cum_prob = (1:n()) / n(),
    cum_prob_percent = cum_prob * 100,
    log10_MOIE = log10(MOIE)   )

# Calculate the P95 intersection of each route

# Define metrics
metrics <- c("serum_oral", "serum_water", "serum_air", "serum_total")
metric_names <- c("Dietary", "Drinking Water", "Inhalation", "Total")

all_p95_table <- data.frame()

for (i in seq_along(metrics)) {
  metric <- metrics[i]
  metric_name <- metric_names[i]
  
  # Calculate MOIE
  data_temp <- data %>%
    mutate(
      MOIE_metric = BMDL_human / !!sym(metric),
      Region = as.character(Region)
    ) %>%
    filter(!is.na(MOIE_metric) & is.finite(MOIE_metric) & MOIE_metric > 0)
  
  # Calculate the cumulative distribution and the intersection point of P95 by region
  p95_temp <- data_temp %>%
    group_by(Region) %>%
    arrange(desc(MOIE_metric)) %>%
    mutate(
      cum_prob = (1:n()) / n(),
      cum_prob_percent = cum_prob * 100
    ) %>%
    summarise(
      MOIE_at_P95 = MOIE_metric[which.min(abs(cum_prob_percent - 95))],
      .groups = "drop"
    ) %>%
    mutate(
      Metric = metric_name,
      MOIE_at_P95 = round(MOIE_at_P95, 2)
    )
  
  all_p95_table <- rbind(all_p95_table, p95_temp)
}

# Convert to wide format 
p95_wide <- all_p95_table %>%
  pivot_wider(
    id_cols = Region,
    names_from = Metric,
    values_from = MOIE_at_P95
  ) %>%
  arrange(Region)

print(p95_wide)


# ============================================================
# Only National
# ============================================================

nation_data <- cumulative_data_desc %>% filter(Region == "Nation")

p_nation <- ggplot(nation_data, aes(x = log10_MOIE, y = cum_prob_percent)) +
  geom_line(size = 1.5, color = "#e31a1c", alpha = 0.9) +
  scale_x_reverse(
    breaks = c(3, 2, 1, 0, -1, -2, -3),
    labels = c("1000", "100", "10", "1", "0.1", "0.01", "0.001"),
    expand = c(0.02, 0.02)
  ) +
  scale_y_continuous( 
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  labs(
    title = "Cumulative Distribution of MOIE - Nationwide",
    x = "Margin of Internal Exposure",
    y = "Cumulative Probability (%)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, face = "bold", color = "black"),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )
p_nation

ggsave("MOIE_Cumulative_Nation.pdf", p_nation, width = 6.5, height = 6, dpi = 300)

# ============================================================
# 3. Other six areas
# ============================================================
other_regions <- c("East China", "North China", "Northeast China", 
                   "Northwest China", "South China", "Southwest China")

other_data <- cumulative_data_desc %>% filter(Region %in% other_regions)
other_p95 <- p95_wide %>% 
  filter(Region %in% other_regions) %>%
  mutate(log10_MOIE_at_P95 = log10(Total))

# Define Colors 
region_colors <- c(
  "East China" = "#1f77b4",
  "North China" = "#ff7f0e",
  "Northeast China" = "#33a02c",
  "Northwest China" = "#fb8072",
  "South China" = "#9467bd",
  "Southwest China" = "#8c564b"
)

p_other <- ggplot(other_data, aes(x = log10_MOIE, y = cum_prob_percent, color = Region)) +
  geom_line(size = 1.2, alpha = 0.9) +
  geom_hline(yintercept = 95, linetype = "dotted", color = "gray50", size = 0.6) +
  geom_segment(data = other_p95,
               aes(x = log10_MOIE_at_P95, xend = log10_MOIE_at_P95, 
                   y = 95, yend = 0, color = Region),
               linetype = "dotted", size = 0.5, show.legend = FALSE) +
  geom_point(data = other_p95,
             aes(x = log10_MOIE_at_P95, y = 95, color = Region),
             size = 3, shape = 18, show.legend = FALSE) +
  scale_x_reverse(
    breaks = c(3, 2, 1, 0, -1, -2),
    labels = c("1000", "100", "10", "1", "0.1", "0.01"),
    limits = c(2.5, 0),
    expand = c(0.02, 0.02)
  ) +
  scale_y_continuous(
    labels = percent_format(scale = 1), 
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  scale_color_manual(values = region_colors) +
  labs(
    title = "Cumulative Distribution of MOIE by Region",
    x = "Margin of Internal Exposure",
    y = "Cumulative Probability (%)",
    color = "Region"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 8, color = "black"),
    plot.title = element_text(size = 14, face = "bold", color = "black"),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  ) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE))

p_other

ggsave("MOIE_Cumulative_OtherRegions.pdf", p_other, width = 11, height = 6, dpi = 300)

###################################MOIE divided into different routes##################################

# ============================================================
# Cumulative distribution diagrams of MOIE for the three routes
# ============================================================
# format: c(min_log10, max_log10)
axis_ranges <- list(
  serum_oral = list(
    Nation = c(-2, 2),      
    Other = c(0, 2.5)      
  ),
  serum_water = list(
    Nation = c(-2, 2.5),      
    Other = c(0, 3.5)        
  ),
  serum_air = list(
    Nation = c(-1, 3.5),   
    Other = c(0, 5)         
  )
)

all_breaks_log10 <- c(-3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7)
all_labels <- c( "0.001", "0.01", "0.1", 
                "1", "10", "100", "1000", "10000", "100000", "1000000","10000000")

# ============================================================
# Define a general drawing function
# ============================================================

plot_moie <- function(data, serum_col, BMDL, region_order, 
                      title_prefix, axis_range,
                      other_regions = c("East China", "North China", "Northeast China", 
                                        "Northwest China", "South China", "Southwest China")) {
  
  # Screen valid data
  data_filtered <- data %>%
    filter(!!sym(serum_col) > 0) %>%
    mutate(
      MOIE = BMDL / !!sym(serum_col),
      Region = factor(Region, levels = region_order),
      log10_MOIE = log10(MOIE)
    )
  
  if (nrow(data_filtered) == 0) {
    cat("No valid data for", serum_col, "\n")
    return(NULL)
  }
  
  # Calculate the cumulative distribution
  cumulative_data <- data_filtered %>%
    group_by(Region) %>%
    arrange(desc(MOIE)) %>%
    mutate(
      cum_prob = (1:n()) / n(),
      cum_prob_percent = cum_prob * 100
    )
  
  # Calculate the intersection point of P95
  p95_intersections <- cumulative_data %>%
    group_by(Region) %>%
    summarise(
      log10_MOIE_at_P95 = log10(MOIE[which.min(abs(cum_prob_percent - 95))])
    )
  
  # ========== Nation  ==========
  nation_data <- cumulative_data %>% filter(Region == "Nation")
  nation_p95 <- p95_intersections %>% filter(Region == "Nation")
  
  if (nrow(nation_data) > 0) {
    range_log10 <- axis_range$Nation
    valid_breaks <- all_breaks_log10[all_breaks_log10 >= range_log10[1] & all_breaks_log10 <= range_log10[2]]
    valid_labels <- all_labels[all_breaks_log10 >= range_log10[1] & all_breaks_log10 <= range_log10[2]]
    
    p_nation <- ggplot(nation_data, aes(x = log10_MOIE, y = cum_prob_percent)) +
      geom_line(size = 1.5, color = "#e31a1c", alpha = 0.9) +
      scale_x_reverse(
        breaks = valid_breaks,
        labels = valid_labels,
        limits = c(range_log10[2], range_log10[1]),
        expand = c(0.02, 0.02)
      ) +
      scale_y_continuous(
        labels = percent_format(scale = 1), 
        limits = c(0, 100),
        breaks = seq(0, 100, 20),
        expand = c(0, 0)
      ) +
      labs(
        title = paste(title_prefix, "- Nationwide"),
        x = "Margin of Internal Exposure (MOIE)",
        y = "Cumulative Probability (%)"
      ) +
      theme_bw(base_size = 12) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(size = 14, face = "bold", color = "black"),
        axis.title = element_text(color = "black"),
        axis.text = element_text(color = "black"),
        axis.line = element_line(color = "black"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
      )
    
    ggsave(paste0("MOIE_Cumulative_Nation_", serum_col, ".pdf"), 
           p_nation, width = 6.5, height = 6, dpi = 300)
    p_nation
  }
  
  # ================== Other region ==================
  other_data <- cumulative_data %>% filter(Region %in% other_regions)
  other_p95 <- p95_intersections %>% filter(Region %in% other_regions)
  
  if (nrow(other_data) > 0) {
    range_log10 <- axis_range$Other
    valid_breaks <- all_breaks_log10[all_breaks_log10 >= range_log10[1] & all_breaks_log10 <= range_log10[2]]
    valid_labels <- all_labels[all_breaks_log10 >= range_log10[1] & all_breaks_log10 <= range_log10[2]]
    
    available_regions <- unique(other_data$Region)
    region_colors <- c(
      "East China" = "#1f77b4",
      "North China" = "#ff7f0e",
      "Northeast China" = "#33a02c",
      "Northwest China" = "#fb8072",
      "South China" = "#9467bd",
      "Southwest China" = "#8c564b"
    )[available_regions]
    
    p_other <- ggplot(other_data, aes(x = log10_MOIE, y = cum_prob_percent, color = Region)) +
      geom_line(size = 1.2, alpha = 0.9) +
      geom_hline(yintercept = 95, linetype = "dotted", color = "gray50", size = 0.6) +
      geom_segment(data = other_p95,
                   aes(x = log10_MOIE_at_P95, xend = log10_MOIE_at_P95, 
                       y = 95, yend = 0, color = Region),
                   linetype = "dotted", size = 0.5, show.legend = FALSE) +
      geom_point(data = other_p95,
                 aes(x = log10_MOIE_at_P95, y = 95, color = Region),
                 size = 3, shape = 18, show.legend = FALSE) +
      scale_x_reverse(
        breaks = valid_breaks,
        labels = valid_labels,
        limits = c(range_log10[2], range_log10[1]),
        expand = c(0.02, 0.02)
      ) +
      scale_y_continuous(
        labels = percent_format(scale = 1), 
        limits = c(0, 100),
        breaks = seq(0, 100, 20),
        expand = c(0, 0)
      ) +
      scale_color_manual(values = region_colors) +
      labs(
        title = paste(title_prefix, "by Region"),
        x = "Margin of Internal Exposure (MOIE)",
        y = "Cumulative Probability (%)",
        color = "Region"
      ) +
      theme_bw(base_size = 12) +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 10, color = "black"),
        legend.text = element_text(size = 8, color = "black"),
        plot.title = element_text(size = 14, face = "bold", color = "black"),
        axis.title = element_text(color = "black"),
        axis.text = element_text(color = "black"),
        axis.line = element_line(color = "black"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
      ) +
      guides(color = guide_legend(nrow = 2, byrow = TRUE))
    
    ggsave(paste0("MOIE_Cumulative_OtherRegions_", serum_col, ".pdf"), 
           p_other, width = 11, height = 6, dpi = 300)
   p_other  }}

# ============================================================
# three Routes respectively
# ============================================================

# 1. diet (serum_oral)
cat("\n========== Processing serum_oral ==========\n")
plot_moie(
  data = data,
  serum_col = "serum_oral",
  BMDL = BMDL_human,
  region_order = region_order,
  title_prefix = "MOIE (Dietary Exposure)",
  axis_range = axis_ranges$serum_oral)

# 2. drinking water (serum_water)
cat("\n========== Processing serum_water ==========\n")
plot_moie(
  data = data,
  serum_col = "serum_water",
  BMDL = BMDL_human,
  region_order = region_order,
  title_prefix = "MOIE (Drinking Water Exposure)",
  axis_range = axis_ranges$serum_water)

# 3.  Inhalation (serum_air)
cat("\n========== Processing serum_air ==========\n")
plot_moie(
  data = data,
  serum_col = "serum_air",
  BMDL = BMDL_human,
  region_order = region_order,
  title_prefix = "MOIE (Inhalation Exposure)",
  axis_range = axis_ranges$serum_air)



########################### Pie chart of the contributions######################
# For every region
region_contribution <- data %>%
  group_by(Region) %>%
  summarise(
    # P50 
    oral_contrib_P50 = median(serum_oral, na.rm = TRUE) / (median(serum_oral, na.rm = TRUE) + 
                                                             median(serum_water, na.rm = TRUE) + 
                                                             median(serum_air, na.rm = TRUE)) * 100,
    water_contrib_P50 = median(serum_water, na.rm = TRUE) / (median(serum_oral, na.rm = TRUE) + 
                                                               median(serum_water, na.rm = TRUE) + 
                                                               median(serum_air, na.rm = TRUE)) * 100,
    air_contrib_P50 = median(serum_air, na.rm = TRUE) / (median(serum_oral, na.rm = TRUE) + 
                                                           median(serum_water, na.rm = TRUE) + 
                                                           median(serum_air, na.rm = TRUE)) * 100,
    
    # P95 
    oral_contrib_P95 = quantile(serum_oral, 0.95, na.rm = TRUE) / (quantile(serum_oral, 0.95, na.rm = TRUE) + 
                                                                     quantile(serum_water, 0.95, na.rm = TRUE) + 
                                                                     quantile(serum_air, 0.95, na.rm = TRUE)) * 100,
    water_contrib_P95 = quantile(serum_water, 0.95, na.rm = TRUE) / (quantile(serum_oral, 0.95, na.rm = TRUE) + 
                                                                       quantile(serum_water, 0.95, na.rm = TRUE) + 
                                                                       quantile(serum_air, 0.95, na.rm = TRUE)) * 100,
    air_contrib_P95 = quantile(serum_air, 0.95, na.rm = TRUE) / (quantile(serum_oral, 0.95, na.rm = TRUE) + 
                                                                   quantile(serum_water, 0.95, na.rm = TRUE) + 
                                                                   quantile(serum_air, 0.95, na.rm = TRUE)) * 100,
    
    n = n()
  ) %>%
  select(Region, n, 
         oral_contrib_P50, water_contrib_P50, air_contrib_P50,
         oral_contrib_P95, water_contrib_P95, air_contrib_P95) %>%
  arrange(Region)

print(region_contribution)

nation_contribution <- region_contribution %>%
  filter(Region == "Nation")

print(nation_contribution)

# ========== National exposure contribution ratio ==========
#  P50 
p50_data <- data.frame(
  Category = c("Dietary", "Drinking Water", "Inhalation"),
  Percentage = c(
    nation_contribution$oral_contrib_P50,
    nation_contribution$water_contrib_P50,
    nation_contribution$air_contrib_P50
  ))

#  P95 
p95_data <- data.frame(
  Category = c("Dietary", "Drinking Water", "Inhalation"),
  Percentage = c(
    nation_contribution$oral_contrib_P95,
    nation_contribution$water_contrib_P95,
    nation_contribution$air_contrib_P95
  ))

exposure_colors <- c(
  "Dietary" = "#C44569",          
  "Drinking Water" = "#E27B8A",   
  "Inhalation" = "#E8B5C0")

plot_exposure_pie <- function(data, title_text) {
  ggplot(data, aes(x = "", y = Percentage, fill = Category)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.6) +
    coord_polar(theta = "y", start = 0) +
    geom_text(aes(label = paste0(round(Percentage, 1), "%")),
              position = position_stack(vjust = 0.5),
              size = 5.5, fontface = "bold", color = "white") +
    scale_fill_manual(values = exposure_colors) +
    labs(title = title_text, fill = "Exposure Route", x = NULL, y = NULL) +
    theme_void(base_size = 14) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5, margin = margin(b = 10)),
      legend.position = "bottom",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      legend.key.size = unit(0.6, "cm")
    )}

p50_pie <- plot_exposure_pie(p50_data, "P50 Exposure Contribution")
p95_pie <- plot_exposure_pie(p95_data, "P95 Exposure Contribution")

ggsave("Pie_P50_Nationwide.pdf", p50_pie, width = 10, height = 6, dpi = 300)
ggsave("Pie_P95_Nationwide.pdf", p95_pie, width = 10, height = 6, dpi = 300)

################## #### risk of mixure ##################### 

df_62 <- read.csv("Final_Results.csv")    
df_82 <- read.csv("82_Final_Results.csv")  

df_62 <- df_62 %>% 
  filter(Region == "Nation") 

df_82 <- df_82 %>% 
  filter(Region == "Nation") 
 
BMDL_62 <- 8.52    
BMDL_82 <- 4390  

df_62 <- df_62 %>%
  mutate(
    MOE_62 = BMDL_62 / serum_total)

df_82 <- df_82 %>%
  mutate(
    MOE_82 = BMDL_82 / serum_oral)

mix_data <- df_62 %>%
  select(ID, Region, MOE_62) %>%
  bind_cols(df_82 %>% select(MOE_82))

head(mix_data)

### Calculate MOET
mix_data <- mix_data %>%
  mutate( MOET = 1 / ((1 / MOE_62) + (1 / MOE_82)))

summary_stats_mix <- mix_data %>%
  summarise(
    MOET_P50 = median(MOET, na.rm = TRUE),
    MOET_P5 = quantile(MOET, 0.05, na.rm = TRUE),
    MOET_P95 = quantile(MOET, 0.95, na.rm = TRUE),
    #  Proportion of high-risk
    risk_proportion = mean(MOET < 1, na.rm = TRUE),
    risk_proportion_TD   = mean(MOET < 3.16, na.rm = TRUE))

print(summary_stats_mix)

###Calculate the cumulative distribution of MOET
mix_data <- mix_data %>%
  arrange(desc(MOET)) %>%
  mutate(
    cum_prob = (1:n()) / n(),
    cum_prob_percent = cum_prob * 100,
    log10_MOET = log10(MOET)  )

moet_p95 <- mix_data %>%
  summarise(
    log10_MOET_at_P95 = log10(MOET[which.min(abs(cum_prob_percent - 95))]),
    MOET_at_P95 = MOET[which.min(abs(cum_prob_percent - 95))]  )

print(moet_p95)

p_moet <- ggplot(mix_data, aes(x = log10_MOET, y = cum_prob_percent)) +
  geom_line(size = 1.5, color = "#1975BA", alpha = 0.9) +
  geom_hline(yintercept = 95, linetype = "dotted", color = "gray50", size = 0.6) +
  geom_segment(data = moet_p95,
               aes(x = log10_MOET_at_P95, xend = log10_MOET_at_P95, 
                   y = 95, yend = 0),
               linetype = "dotted", color = "gray50", size = 0.6) +
  geom_point(data = moet_p95,
             aes(x = log10_MOET_at_P95, y = 95),
             size = 3, color = "#1975BA", shape = 18) +
  scale_x_reverse(
    breaks = c(3, 2, 1, 0, -1, -2, -3),
    labels = c("1000", "100", "10", "1", "0.1", "0.01", "0.001"),
    expand = c(0.02, 0.02)
  ) +
  scale_y_continuous( 
    limits = c(0, 100),
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Cumulative Distribution of MOET - Nationwide",
    x = "Combined MOIE",
    y = "Cumulative Probability (%)"
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 14, face = "bold", color = "black"),
    axis.title = element_text(color = "black"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

p_moet

ggsave("MOET_Nation.pdf", p_moet, width = 6.5, height = 6, dpi = 300)


##############################  HED Derivation  ##############################################
##Linear validation
linearity_validation <- function(pars, dose_range, route) {
  
  results <- data.frame(Dose = numeric(), Css = numeric())
  
  for(DOSE_A in dose_range) {
    # Select the initial state and administration compartment 
    if (route == "oral") {
      Init <- Pred.child(pars, DOSE_A) %>% 
        filter(row_number() == n()) %>% 
        select(-c("Plas"))
      cmt_name <- "AST"
    } else if (route == "inhalation") {
      Init <- Pred.child.i(pars, DOSE_A) %>% 
        filter(row_number() == n()) %>% 
        select(-c("Plas"))
      cmt_name <- "ALu"
    }
    
    pars_exp <- exp(pars)
    
    tinterval <- 24  
    TDoses <- 365 * 33
    BW <- 63
    DOSEoral.A <- DOSE_A * BW
    
    tsamp <- tgrid(start = 0, end = tinterval * TDoses, delta = 24 * 365)
    
    Gex.oral_1 <- ev(
      ID = 1, time = 0, amt = DOSEoral.A, ii = tinterval,
      addl = TDoses - 1, cmt = cmt_name, replicate = FALSE
    )
    
    out <- mod %>%
      init(AVPlas_free = Init$AVPlas_free, AAPlas_free = Init$AAPlas_free, 
           APTC = Init$APTC, AFil = Init$AFil, AKb = Init$AKb,
           ARest = Init$ARest, AL = Init$AL, ALu = Init$ALu, AF = Init$AF, 
           A_baso = Init$A_baso, A_apical = Init$A_apical, 
           Adif = Init$Adif, Aefflux = Init$Aefflux, ACI = Init$ACI, 
           Aurine = Init$Aurine, AST = Init$AST, ASI = Init$ASI, 
           Afeces = Init$Afeces, Ameta = Init$Ameta) %>%
      param(pars_exp) %>%
      data_set(Gex.oral_1) %>%
      update(atol = 1E-8, maxsteps = 500000) %>%
      mrgsim(obsonly = TRUE, tgrid = tsamp)
    
    Css_33 <- out$VP[out$time == 33 * 24 * 365]
    
    results <- rbind(results, data.frame(Dose = DOSE_A, Css = Css_33))  }
  
  return(results)}


# EDI of 6:2 Cl-PFESA
current_dose_6_2 <- 0.393e-6   # 2.75 ng/kg/week -> mg/kg/day

# Create a dose range (0.1x to 100x)
dose_range_6_2 <- current_dose_6_2 * 10^seq(-1, 2, length.out = 6)

cat("Range:ng/kg/day")
print(dose_range_6_2 * 1e6)

# Linear validation
results_oral <- linearity_validation(theta.int, dose_range_6_2, "oral")
results_inhalation <- linearity_validation(theta.int, dose_range_6_2, "inhalation")

# Linear regression analysis
lm_oral <- lm(Css ~ Dose, data = results_oral)
summary(lm_oral)
lm_inhalation <- lm(Css ~ Dose, data = results_inhalation)
summary(lm_inhalation)

plot_linearity <- function(results) {
  r_squared <- summary(lm(Css ~ Dose, data = results))$r.squared
  
  ggplot(results, aes(x = Dose * 1e6, y = Css * 1e3)) +
    geom_point(size = 3, color = "#1f77b4") + 
    geom_smooth(method = "lm", se = TRUE, color = "grey1", 
                fill = "grey1", alpha = 0.3) +
    labs(
      title = NULL,  
      x = "Dose (ng/kg/day)", 
      y = "Steady-state Concentration (ng/mL)"
    ) +
    annotate("text", x = Inf, y = Inf, 
             label = paste("R² =", round(r_squared, 4)),
             hjust = 1.1, vjust = 1.5, size = 4) +
    theme_classic() +  
    theme(
      axis.line = element_line(color = "black"),
      axis.title = element_text(size = 11, face = "bold"),
      axis.text = element_text(size = 10, color = "black")
    )}

plot_linearity(results_oral)
plot_linearity(results_inhalation)


###################################### transform BMDL to HBGVs ######################################
############## For Rat BMDL ##############
HED <- function(pars, DOSE, N) {
  
  Init <- Pred.child (theta.int,DOSE) %>% filter (row_number()== n()) %>% select(-c("Plas"))
  
  ## Get out of log domain
  pars <- exp(pars)
  
  ## Time parameters
  tinterval <- 24  
  TDoses    <- 365 * 33 
  
  ## Generate individual-specific parameters
  idata <- tibble(ID = 1:N) %>% 
    mutate(
       BW        = rnormTrunc(N, min = 25.96, max = 100.04, mean = 63, sd = 18.9),
       QluC      = rnormTrunc(N, min = 0.41, max = 1.59, mean = 1, sd = 0.3),
       VLC       = rnormTrunc(N, min = 0.009, max = 0.034, mean = 0.022, sd = 6.60e-3),
       PL        = rlnormTrunc(N, min = 2.95, max = 6.40, meanlog = 1.47, sdlog = 0.20),
       Free      = rlnormTrunc(N, min = 0.0022, max = 0.007, meanlog = -5.54, sdlog = 0.29),
       PRest     = rlnormTrunc(N, min = 0.49, max = 1.06, meanlog = -0.33, sdlog = 0.20),
       DOSEoral.A = DOSE * BW    )
  
  ## Define time grid for simulation
  tsamp <- tgrid(start = 24 * 365, end = tinterval * TDoses, delta = 24 * 365)
  
  ## Define dosing events using idata
  Gex.oral_1 <- ev(
    ID   = 1:N,             # One individual
    time = 0,               # Dose start time
    amt  = idata$DOSEoral.A, # Individual-specific dose
    ii   = tinterval,       # Time interval
    addl = TDoses - 1,      # Additional dosing
    cmt  = "AST",           # The dosing compartment: AST Stomach  
    replicate = FALSE       # No replicate
  )
  
  ## Run the simulation
  out <- mod %>%
    init(AVPlas_free = Init$AVPlas_free, AAPlas_free = Init$AAPlas_free, APTC = Init$APTC, AFil = Init$AFil, AKb = Init$AKb,
         ARest = Init$ARest,AL = Init$AL, ALu = Init$ALu, AF = Init$AF, A_baso = Init$A_baso, A_apical = Init$A_apical, 
         Adif = Init$Adif,Aefflux = Init$Aefflux, ACI = Init$ACI, Aurine = Init$Aurine, AST = Init$AST, ASI= Init$ASI, 
         Afeces= Init$Afeces, Ameta= Init$Ameta) %>% 
    param(pars) %>%
    data_set(Gex.oral_1) %>%
    idata_set(idata) %>%
    update(atol = 1E-8, maxsteps = 500000) %>%
    mrgsim(obsonly = TRUE, tgrid = tsamp)
  
  ## Format output
  out <- cbind.data.frame(
    ID    = out$ID,
    Time  = out$time / (24 * 365),  # Convert time to years
    CVP   = out$VP,
    AUCCV = out$AUC_CV,
    AUCCL = out$AUC_CL)   
  
  out <- out %>% filter(Time == 33) }

HED_II <- function(pars, DOSE, N) {
  
  Init <- Pred.child.i (theta.int,DOSE) %>% filter (row_number()== n()) %>% select(-c("Plas"))
  
  ## Get out of log domain
  pars <- exp(pars)
  
  ## Time parameters
  tinterval <- 24  
  TDoses    <- 365 * 33 
  
  ## Generate individual-specific parameters
  idata <- tibble(ID = 1:N) %>% 
    mutate(
      BW        = rnormTrunc(N, min = 25.96, max = 100.04, mean = 63, sd = 18.9),
      QluC      = rnormTrunc(N, min = 0.41, max = 1.59, mean = 1, sd = 0.3),
      VLC       = rnormTrunc(N, min = 0.009, max = 0.034, mean = 0.022, sd = 6.60e-3),
      PL        = rlnormTrunc(N, min = 2.95, max = 6.40, meanlog = 1.47, sdlog = 0.20),
      Free      = rlnormTrunc(N, min = 0.0022, max = 0.007, meanlog = -5.54, sdlog = 0.29),
      PRest     = rlnormTrunc(N, min = 0.49, max = 1.06, meanlog = -0.33, sdlog = 0.20),
      DOSEoral.A = DOSE * BW    )
  
  ## Define time grid for simulation
  tsamp <- tgrid(start = 24 * 365, end = tinterval * TDoses, delta = 24 * 365)
  
  ## Define dosing events using idata
  Gex.oral_1 <- ev(
    ID   = 1:N,             # One individual
    time = 0,               # Dose start time
    amt  = idata$DOSEoral.A, # Individual-specific dose
    ii   = tinterval,       # Time interval
    addl = TDoses - 1,      # Additional dosing
    cmt  = "ALu",           # The dosing compartment: AST Stomach  
    replicate = FALSE       # No replicate
  )
  
  ## Run the simulation
  out <- mod %>%
    init(AVPlas_free = Init$AVPlas_free, AAPlas_free = Init$AAPlas_free, APTC = Init$APTC, AFil = Init$AFil, AKb = Init$AKb,
         ARest = Init$ARest,AL = Init$AL, ALu = Init$ALu, AF = Init$AF, A_baso = Init$A_baso, A_apical = Init$A_apical, 
         Adif = Init$Adif,Aefflux = Init$Aefflux, ACI = Init$ACI, Aurine = Init$Aurine, AST = Init$AST, ASI= Init$ASI, 
         Afeces= Init$Afeces, Ameta= Init$Ameta) %>% 
    param(pars) %>%
    data_set(Gex.oral_1) %>%
    idata_set(idata) %>%
    update(atol = 1E-8, maxsteps = 500000) %>%
    mrgsim(obsonly = TRUE, tgrid = tsamp)
  
  ## Format output
  out <- cbind.data.frame(
    ID    = out$ID,
    Time  = out$time / (24 * 365),  # Convert time to years
    CVP   = out$VP,
    AUCCV = out$AUC_CV,
    AUCCL = out$AUC_CL)   
  
  out <- out %>% filter(Time == 33) }


N = 10000

DOSE_B = 1 #mg/kg/day，same as rat toxic experience

HAUC    <- HED (theta.int,DOSE_B,N = N) %>% select(c("ID","Time","AUCCV","AUCCL"))

HAUC$Avg.CV = HAUC$AUCCV/(50*365*24) 
HAUC$Avg.CL = HAUC$AUCCL/(50*365*24)
RAUC <- read.csv(file ="RAUC.csv")

##Calculate HED values from rat toxicity test
BMDL_values <- c(1.030, 0.180, 0.01130, 105.0)
BMD_names <- c("TC", "TG", "LDL","HDL")

#Rat_Css_values <- c(0.06943719, 0.01213465, 0.0007617867, 7.078552)#mg/L

HED_results <- list()

for (i in seq_along(BMDL_values)) {
  BMDL <- BMDL_values[i]
  
  HED_results[[paste0(BMD_names[i], ".Plas")]] <- ((RAUC$Avg.CV) / (HAUC$Avg.CV)) * BMDL
  HED_results[[paste0(BMD_names[i], ".Liver")]] <- ((RAUC$Avg.CL) / (HAUC$Avg.CL)) * BMDL
}

for (i in seq_along(BMDL_values)) {
  HAUC[[paste0("HED.Plas.", BMD_names[i])]] <- HED_results[[paste0(BMD_names[i], ".Plas")]]
  HAUC[[paste0("HED.Liver.", BMD_names[i])]] <- HED_results[[paste0(BMD_names[i], ".Liver")]]
}

HED.Rat.range <- do.call(cbind.data.frame, lapply(seq_along(BMDL_values), function(i) {
  data.frame(
    setNames(
      list(
        quantile(HAUC[[paste0("HED.Plas.", BMD_names[i])]], probs = 0.5, names = FALSE, na.rm = TRUE),
        quantile(HAUC[[paste0("HED.Plas.", BMD_names[i])]], probs = 0.025, names = FALSE, na.rm = TRUE),
        quantile(HAUC[[paste0("HED.Plas.", BMD_names[i])]], probs = 0.975, names = FALSE, na.rm = TRUE),
        quantile(HAUC[[paste0("HED.Liver.", BMD_names[i])]], probs = 0.5, names = FALSE, na.rm = TRUE),
        quantile(HAUC[[paste0("HED.Liver.", BMD_names[i])]], probs = 0.025, names = FALSE, na.rm = TRUE),
        quantile(HAUC[[paste0("HED.Liver.", BMD_names[i])]], probs = 0.975, names = FALSE, na.rm = TRUE)
      ),
      c(
        paste0(BMD_names[i], ".Median"),
        paste0(BMD_names[i], ".lower"),
        paste0(BMD_names[i], ".upper"),
        paste0(BMD_names[i], ".Median.CL"),
        paste0(BMD_names[i], ".lower.CL"),
        paste0(BMD_names[i], ".upper.CL"))))
  }))

##Change the BMDL(POD) unit from μg/kg/d to ng/kg/d
HED.Rat.range <- HED.Rat.range %>%
  mutate(across(where(is.numeric), ~ . * 10^3))

##Divided by UFs(3.16*10)
HBGV.Rat.range10 <- HED.Rat.range %>%
  mutate(across(where(is.numeric), ~ . /31.6))

##Divided by UFs(3.16*1)
HBGV.Rat.range1 <- HED.Rat.range %>%
  mutate(across(where(is.numeric), ~ . /3.16))

##Calculate HED values from population epidemiology data
DOSE_C =   0.393e-6 #mg/kg/day, to calculate stable concentration
HBMDL_values <- c(21.41, 20.33, 8.52, 12.65)
HBMD_names <- c("TC", "TG", "LDL", "HDL")

Css     <- HED (theta.int,DOSE_C,N = N) %>% select(c("ID","Time","CVP"))
Css$inverse_Css <- DOSE_C / (Css$CVP/10^3)      ##Change the CVP unit from mg/L to mg/mL 

Css_II     <- HED_II (theta.int,DOSE_C,N = N) %>% select(c("ID","Time","CVP"))
Css_II$inverse_Css <- DOSE_C / (Css_II$CVP/10^3)      ##Change the CVP unit from mg/L to mg/mL 
 
# Calculate quantiles（2.5%, 50%, 97.5%）
quantiles_oral <- quantile(Css_oral$inverse_Css, probs = c(0.025, 0.5, 0.975))
quantiles_inhalation <- quantile(Css_inhalation$inverse_Css, probs = c(0.025, 0.5, 0.975))

HED.Human.range_oral <- data.frame()
for (i in seq_along(HBMDL_values)) {
  HBMDL <- HBMDL_values[i]
  HBMD_name <- HBMD_names[i]
  
  P2.5 <- quantiles_oral[1] * HBMDL
  P50 <- quantiles_oral[2] * HBMDL
  P97.5 <- quantiles_oral[3] * HBMDL
  
  HED.Human.range_oral <- rbind(HED.Human.range_oral, 
                                data.frame(Route = "Oral",
                                           Name = HBMD_name, 
                                           HBMDL = HBMDL, 
                                           P2.5 = P2.5, 
                                           P50 = P50, 
                                           P97.5 = P97.5))}

HED.Human.range_inhalation <- data.frame()
for (i in seq_along(HBMDL_values)) {
  HBMDL <- HBMDL_values[i]
  HBMD_name <- HBMD_names[i]
  
  P2.5 <- quantiles_inhalation[1] * HBMDL
  P50 <- quantiles_inhalation[2] * HBMDL
  P97.5 <- quantiles_inhalation[3] * HBMDL
  
  HED.Human.range_inhalation <- rbind(HED.Human.range_inhalation, 
                                      data.frame(Route = "Inhalation",
                                                 Name = HBMD_name, 
                                                 HBMDL = HBMDL, 
                                                 P2.5 = P2.5, 
                                                 P50 = P50, 
                                                 P97.5 = P97.5))}

HED.Human.range_all <- rbind(HED.Human.range_oral, HED.Human.range_inhalation)

##Divided by UFs(10)
HBGV.Human.range_all <- HED.Human.range_all %>%
  mutate(across(c(P2.5, P50, P97.5), ~ . / 10))

write.csv(HED.Human.range_all,"HED.Human.range_all.csv") 
write.csv(HBGV.Human.range,"HBGV.Human.range_all.csv") 

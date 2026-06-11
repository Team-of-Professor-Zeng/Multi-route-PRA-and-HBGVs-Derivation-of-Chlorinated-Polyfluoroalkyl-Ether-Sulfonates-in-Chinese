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

## Input mrgsolve-based PBPK Model
source (file = "6：2 RMod.R")

## Build mrgsolve-based PBPK Model
mod <- mcode ("Ratpbpk", RatPBPK.code)

## input data set for model calibration/ oral
Data_A1    <- read.csv(file = "A1(ug ml).csv")
Data_C1    <- read.csv(file = "C1(ug ml).csv")

# Model calibration for PBPK model based on the data of TK study                                                                              #
# Dose regimen: oral(A): 0.09 mg/kg; IV(B): 0.09 mg/kg; (publish in DOI: 10.1021/acs.est.5c18780) 
# Abreviation: venous plasma (VP), liver, Kidney, Lung
# A1. : SD rat, matrix: VP, Sampling time: 2,4,8,12,24,36,48,72,120h
# A2. : SD rat, matrix: Liver, Sampling time: 2,4,8,12,24,48,72,168h  
# A3. : SD rat, matrix: Kidney, Sampling time: 2,4,8,12,24,48,72,168h    
# A4. : SD rat, matrix: Lung, Sampling time: 2,4,8,12,24,48,72,168h    
# B1. : SD rat, matrix: VP, Sampling time: 0.5,1,2,4,8,12,24,48,72h                                 
# B2. : SD rat, matrix: Liver, Sampling time: 2,4,8,12,24,48,72,168h  
# B3. : SD rat, matrix: Kidney, Sampling time: 2,4,8,12,24,48,72,168h    
# B4. : SD rat, matrix: Lung, Sampling time: 2,4,8,12,24,48,72,168h 

# Dose regimen: II-Single(C): 0.09 mg/kg; II-Repeat(D): 0.009 mg/kg; 
# Abreviation: venous plasma (VP), liver, Kidney, Lung, fat
# C1. : SD rat, matrix: VP, Sampling time: 4, 8, 12, 24, 48, 120, 240, 384, 528, 672h
# C2. : SD rat, matrix: Liver, Sampling time: 4, 8, 12, 24, 48, 120, 240, 384, 528, 672h
# C3. : SD rat, matrix: Kidney, Sampling time: 4, 8, 12, 24, 48, 120, 240, 384, 528, 672h   
# C4. : SD rat, matrix: Lung, Sampling time: 4, 8, 12, 24, 48, 120, 240, 384, 528, 672h  
# D1. : SD rat, matrix: VP, Sampling time: 72, 144, 216, 288, 360, 432, 504, 576, 648 h

#===================================================================================================

## Read these datasets and later used in model calibration
OBS.A1  <- Data_A1 %>% filter(Study == 1 & Sample == "VP" & Dose == 0.09) %>% select(Time = "Time", CVP = "Conc")
OBS.A2  <- Data_A1 %>% filter(Study == 1 & Sample == "Liver" & Dose == 0.09) %>% select(Time = "Time", CL= "Conc")
OBS.A3  <- Data_A1 %>% filter(Study == 1 & Sample == "Kidney" & Dose == 0.09) %>% select(Time = "Time", CK = "Conc")
OBS.A4  <- Data_A1 %>% filter(Study == 1 & Sample == "Lung" & Dose == 0.09) %>% select(Time = "Time", CLu = "Conc")

OBS.B1  <- Data_A1 %>% filter(Study == 2 & Sample == "VP" & Dose == 0.09) %>% select(Time = "Time", CVP = "Conc")
OBS.B2  <- Data_A1 %>% filter(Study == 2 & Sample == "Liver" & Dose == 0.09) %>% select(Time = "Time", CL= "Conc")
OBS.B3  <- Data_A1 %>% filter(Study == 2 & Sample == "Kidney" & Dose == 0.09) %>% select(Time = "Time", CK = "Conc")
OBS.B4  <- Data_A1 %>% filter(Study == 2 & Sample == "Lung" & Dose == 0.09) %>% select(Time = "Time", CLu = "Conc")

OBS.C1  <- Data_C1 %>% filter(Study == 1 & Sample == "VP"      & Dose == 0.09) %>% select(Time = "Time", CVP = "Conc")
OBS.C2  <- Data_C1 %>% filter(Study == 1 & Sample == "Liver"   & Dose == 0.09) %>% select(Time = "Time", CL  = "Conc")
OBS.C3  <- Data_C1 %>% filter(Study == 1 & Sample == "Kidney"  & Dose == 0.09) %>% select(Time = "Time", CK  = "Conc")
OBS.C4  <- Data_C1 %>% filter(Study == 1 & Sample == "Lung"    & Dose == 0.09) %>% select(Time = "Time", CLu = "Conc")
OBS.D1  <- Data_C1 %>% filter(Study == 2 & Sample == "VP"      & Dose == 0.009) %>% select(Time = "Time", CVP = "Conc")

## Define the prediction function (for least squres fit using levenberg-marquart algorithm)
pred.rat <- function(pars) {
  
  ## Get out of log domain
  pars %<>% lapply(exp)                 ## return a list of exp (parameters) from log domain
  
  ## Define the exposure scenario
  BW          = 0.3                                       # Rat body weight
  tinterval   = 720                                       # Time interval
  TDoses      = 1                                         # Total dosing/Dose times
  PDOSE       = 0.09                                      # Single oral/IV/II dose from In-house experiment
  DOSE        = PDOSE*BW                                  # Amount of dose
  
  ex.oral.A<- ev  (ID = 1,               ## One individual
                   amt  = DOSE,          ## Amount of dose 
                   ii   = tinterval,     ## Time interval
                   addl = TDoses-1,      ## Addtional doseing 
                   cmt  = "AST",         ## The dosing comaprtment: AST Stomach  
                   replicate = FALSE)    ## No replicate
  
  ex.IV.B  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE,          ## Amount of dose 
                   ii   = tinterval,     ## Time interval
                   addl = TDoses-1,      ## Addtional doseing 
                   cmt  = "AVPlas_free", ## The dosing comaprtment: IV  
                   replicate = FALSE)    ## No replicate
 
                            
  ex.II.C  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE,          ## Amount of dose 
                   ii   = tinterval,     ## Time interval
                   addl = TDoses-1,      ## Addtional doseing 
                   cmt  = "ALu",         ## The dosing comaprtment: II  
                   replicate = FALSE)    ## No replicate
  
  
  tinterval.D  = 72
  TDoses.D     = 10                                         # Total dosing/Dose times
  PDOSE.D      = 0.009                                      # Repeat II dose from In-house experiment
  DOSE.D       = PDOSE.D*BW
  
  
  ex.II.D  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE.D,        ## Amount of dose 
                   ii   = tinterval.D,   ## Time interval
                   addl = TDoses.D-1,    ## Addtional doseing 
                   cmt  = "ALu",         ## The dosing comaprtment: II
                   replicate = FALSE)    ## No replicate
  
  ## set up the exposure time
  tsamp   = tgrid(0,tinterval*(TDoses-1)+24*10,0.5)
  tsamp.C = tgrid(0,tinterval*(TDoses-1)+24*30,0.5)
  tsamp.D = tgrid(0,tinterval.D*(TDoses.D-1)+24*3,0.5)   ## Siumuation 24*30 hours (30 days in total) 
  
  ## Get a prediction
  out.A <- 
    mod %>%                                               # model object
    param(pars) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-20, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.oral.A, tgrid=tsamp)               # Set up the simulation run
  out.A<-cbind.data.frame(Time=out.A$time, 
                          CVP=out.A$VP, 
                          CL=out.A$Liver,
                          CK=out.A$Kidney,
                          CLu=out.A$Lung,
                          BAL=out.A$Balance)
  
  out.B <- 
    mod %>%                                               # model object
    param(pars) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-20, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.IV.B, tgrid=tsamp)                 # Set up the simulation run
  out.B<-cbind.data.frame(Time=out.B$time, 
                          CVP=out.B$VP,
                          CL=out.B$Liver,
                          CK=out.B$Kidney,
                          CLu=out.B$Lung,
                          BAL=out.B$Balance)
  out.C <- 
    mod %>%                                               # model object
    param(pars) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-20, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.II.C, tgrid=tsamp.C)               # Set up the simulation run
  out.C<-cbind.data.frame(Time=out.C$time, 
                          CVP=out.C$VP,
                          CL=out.C$Liver,
                          CK=out.C$Kidney,
                          CLu=out.C$Lung,
                          BAL=out.C$Balance)
  
  out.D <- 
    mod %>%                                               # model object
    param(pars) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-20, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.II.D, tgrid=tsamp.D)                 # Set up the simulation run
  out.D<-cbind.data.frame(Time=out.D$time, 
                          CVP=out.D$VP, 
                          BAL=out.D$Balance)
  
  
  out.A <- out.A %>% filter (Time > 0)                    # filter the value at time = 0
  out.B <- out.B %>% filter (Time > 0)                                 
  out.C <- out.C %>% filter (Time > 0)     
  out.D <- out.D %>% filter (Time > 0)     
  
  return (list("out.A"=out.A,
               "out.B"=out.B,
               "out.C"=out.C,
               "out.D"=out.D))                            # Return Dataframe
}

## initial parmaeters
theta.int <- log(c(
  Vmax_baso_invitro              = 1248.68,                    ## Vmax of basolateral transporters (pmol/mg Protein/min)
  Km_baso                        = 354.22,                     ## Km of basolateral transporters (mg/L)
  Vmax_apical_invitro            = 1808,                       ## Vmax of apical transporters (pmol/mg protein/min)
  Km_apical                      = 211.84,                     ## Km of apical transporters (mg/L)
  RAFapi                         = 1.9,                        ## Relative activity factor of apical transporter
  RAFbaso                        = 4.15,                       ## Relative activity factor of basolateral transporter
  KeffluxC                       = 2.09,                       ## Rate of clearance of 6:2 Cl-PFESA from proximal tubule cells into blood (1/(h*BW^-0.25))
  KbileC                         = 9.99e-4,                    ## Biliary elimination rate (1/(h*BW^-0.25))
  KurineC                        = 1.6e-5,                     ## Urinary elimination rate (1/(h*BW^-0.25))
  Free                           = 4.33e-3,                    ## Free fraction in plasma
  PL                             = 3.73,                       ## Liver/plasma partition coefficient (PC)
  PK                             = 0.75,                       ## Kidney/plasma PC
  PLu                            = 0.63,                       ## Lung/plasma PC
  PF                             = 0.028,                      ## Fat/plasma PC
  PRest                          = 0.64,                       ## Rest of body/plasma PC
  K0C                            = 0.38,                       ## Rate of uptake from the stomach into the liver (1/(h*BW^-0.25))
  KabsC                          = 0.042,                      ## Rate of absorption from small intestine to liver (1/(h*BW^-0.25))
  Kdif                           = 5.1e-4,                     ## Diffusion rate from proximal tubule cells to kidney serum (L/h)
  KunabsC                        = 4.21e-3,                    ## Rate of unabsorbed dose to appear in feces (1/(h*BW^-0.25))
  KmetaC                         = 3.56e-5                     ## Rate of Metabolic extraction (1/(h*BW^-0.25))
))
result <- pred.rat(theta.int)

## Check mass balance and unfitted curve
plot(result$out.C$Time,result$out.C$CVP,type="l",lwd=2,xlab="Time(hour)",ylab="6:2 Cl-PFESA concentration in plasma")
plot(result$out.C$Time,result$out.C$CL,type="l",lwd=2,xlab="Time(hour)",ylab="6:2 Cl-PFESA concentration in liver")
plot(result$out.D$Time,result$out.D$CVP,type="l",lwd=2,xlab="Time(hour)",ylab="6:2 Cl-PFESA concentration in plasma-repeat")
plot(result$out.C$Time,result$out.C$BAL,type="l",lwd=2,xlab="Time(hour)",ylab="Mass Balance")

## Cost fuction (FME) 
MCcost <- function(pars){
  outdf <- pred.rat(pars)
  
  cost <- modCost(model = outdf$out.A, obs = OBS.A1, x = "Time", weight = "mean")
  cost <- modCost(model = outdf$out.A, obs = OBS.A2, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.A, obs = OBS.A3, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.A, obs = OBS.A4, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.B, obs = OBS.B1, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.B, obs = OBS.B2, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.B, obs = OBS.B3, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.B, obs = OBS.B4, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.C, obs = OBS.C1, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.C, obs = OBS.C2, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.C, obs = OBS.C3, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.C, obs = OBS.C4, x = "Time", weight = "mean", cost = cost)
  cost <- modCost(model = outdf$out.D, obs = OBS.D1, x = "Time", weight = "mean", cost = cost)
  return(cost)
}

## Local sensitivity analysis

## Senstivity function (FME) 
## Check the senstive parameters in the model
SnsPlasma <- sensFun(func = MCcost, parms = theta.int, varscale = 1)
Sen       <- summary(SnsPlasma)
plot(Sen)

## Selected senstive parameters
theta <- theta.int[abs(Sen$Mean) > 1.2*mean(abs(Sen$Mean))]
theta 

## Selected parameters
theta.int <- log(c(
  #Vmax_baso_invitro              = 1248.68,                    ## Vmax of basolateral transporters (pmol/mg Protein/min) 
  #Km_baso                        = 354.22,                     ## Km of basolateral transporters (mg/L) 
  #Vmax_apical_invitro            = 1808,                       ## Vmax of apical transporters (pmol/mg protein/min) 
  #Km_apical                      = 211.84,                     ## Km of apical transporters (mg/L) 
  #RAFapi                         = 1.9,                        ## Relative activity factor of apical transporter 
  #RAFbaso                        = 4.15,                       ## Relative activity factor of basolateral transporter 
  #KeffluxC                       = 2.09,                       ## Rate of clearance of 6:2 Cl-PFESA from proximal tubule cells into blood (1/(h*BW^-0.25))
  #KbileC                         = 9.99e-4,                    ## Biliary elimination rate (1/(h*BW^-0.25)) 
  #KurineC                        = 1.6e-5,                     ## Urinary elimination rate (1/(h*BW^-0.25)) 
  KmetaC                         = 3.56e-5,                     ## Rate of Metabolic extraction (1/(h*BW^-0.25))
  #PK                             = 0.75,                       ## Kidney/plasma PC 
  PLu                            = 0.63,                        ## Lung/plasma PC 
  #PF                             = 0.028,                      ## Fat/plasma PC 
  #K0C                            = 0.38,                       ## Rate of uptake from the stomach into the liver (1/(h*BW^-0.25)) 
  #Kdif                           = 5.1e-4,                     ## Diffusion rate from proximal tubule cells to kidney serum (L/h) 
  #KunabsC                        = 4.21e-3,                     ## Rate of unabsorbed dose to appear in feces (1/(h*BW^-0.25))
  Free                           = 4.33e-3,                    ## Free fraction in plasma 
  PL                             = 3.73,                       ## Liver/plasma partition coefficient (PC) 
  PRest                          = 0.64,                       ## Rest of body/plasma PC
  KabsC                          = 0.042                       ## Rate of absorption from small intestine to liver (1/(h*BW^-0.25)) 
))

## PBPK model fitting 
## least squres fit using levenberg-marquart (method "Marq") algorithm

Fit <- modFit(f=MCcost, p=theta.int, method ="Marq",
       control = nls.lm.control(nprint=1))

summary(Fit)                                 ## Summary of fit 
exp(Fit$par)                                 ## Get the arithmetic value out of the log domain
Cost <- MCcost(Fit$par)

## Save the fitting results to RDS files
saveRDS(Fit, file = "Fit_R2.rds") 


#############################Global fitting analysis##################################### 
FDataA <- cbind.data.frame (name= Cost$residuals$name,
                            OBS = Cost$residuals$obs, 
                            PRE = Cost$residuals$mod)
#Add route
lookup_table <- rbind(
  data.frame(OBS = OBS.A1$CVP, name = "CVP", route = "Oral"),
  data.frame(OBS = OBS.A2$CL,  name = "CL",  route = "Oral"),
  data.frame(OBS = OBS.A3$CK,  name = "CK",  route = "Oral"),
  data.frame(OBS = OBS.A4$CLu, name = "CLu", route = "Oral"),
  data.frame(OBS = OBS.B1$CVP, name = "CVP", route = "IV"),
  data.frame(OBS = OBS.B2$CL,  name = "CL",  route = "IV"),
  data.frame(OBS = OBS.B3$CK,  name = "CK",  route = "IV"),
  data.frame(OBS = OBS.B4$CLu, name = "CLu", route = "IV"),
  data.frame(OBS = OBS.C1$CVP, name = "CVP", route = "II"),
  data.frame(OBS = OBS.C2$CL,  name = "CL",  route = "II"),
  data.frame(OBS = OBS.C3$CK,  name = "CK",  route = "II"),
  data.frame(OBS = OBS.C4$CLu, name = "CLu", route = "II"),
  data.frame(OBS = OBS.D1$CVP, name = "CVP", route = "II")
)

FDataA <- FDataA %>%
  left_join(lookup_table, by = c("OBS", "name"))

## Transformed the predicted and obseved values using log10-sacle to do the plot
FDataA %<>% mutate (Log.OBS = log(OBS,10), Log.PRE = log(PRE,10), Species = "Rat")

## Estimating the R-squared and goodness-of-fit using linear regression model
fit <- lm(Log.OBS ~Log.PRE, data = FDataA)
summary(fit)

FDataA %<>% mutate(res = residuals(fit), 
                   prediction = predict(fit), 
                   OPR = PRE/OBS,            ## OPR: the ratio of prediction value and observed data
                   log.OPR =  log(OPR,10),
                   ID = 1:nrow(FDataA),
                   Label = "C8") 

p <- ggplot(FDataA, aes(Log.OBS, Log.PRE, color = route)) +
  geom_abline(intercept = 0, slope = 1,
              color = "black", linetype = "dashed", linewidth = 1.2, alpha = 0.8) +
  geom_abline(intercept = log10(2), slope = 1,
              color = "gray30", linetype = "dotted", linewidth = 1, alpha = 0.6) +
  geom_abline(intercept = -log10(2), slope = 1,
              color = "gray30", linetype = "dotted", linewidth = 1, alpha = 0.6) +
  geom_point(aes(shape = as.factor(name)), size = 4) +
  annotation_logticks() +
  scale_y_continuous(limits = c(-2, 1), labels = scales::math_format(10^.x)) +
  scale_x_continuous(limits = c(-2, 1), labels = scales::math_format(10^.x)) +
  scale_color_manual(name = "Exposure routes", 
                     values = c("Oral" = "#D55E00",
                                "IV" = "#4DBBD5", 
                                "II" = "#009E73"))+
  scale_shape_manual(name = "Sample", 
                     values = c(16, 17, 15, 18))
## Set up your theme and font
windowsFonts("Times" = windowsFont("Times New Roman"))

p1 <- p + 
  theme (
    plot.background         = element_rect (fill="White"),
    text                    = element_text (family = "Times"),   # text front (Time new roman)
    panel.border            = element_rect (colour = "black", fill=NA, linewidth =2),
    panel.background        = element_rect (fill="White"),
    panel.grid.major        = element_blank(),
    panel.grid.minor        = element_blank(), 
    axis.text               = element_text (size   = 15, colour = "black", face = "bold"),    # tick labels along axes 
    axis.title              = element_text (size   = 18, colour = "black", face = "bold"),    # label of axes
    legend.position         ="right",) +
  labs (x = "",  y = "")
p1

## Model calibration plot using ggplot2 
Sim.fit.A = pred.rat(Fit$par)
df.sim.A1 <- cbind.data.frame(Time = Sim.fit.A$out.A$Time,
                              CVP = Sim.fit.A$out.A$CVP,
                              CL = Sim.fit.A$out.A$CL,
                              CK = Sim.fit.A$out.A$CK,
                              CLu = Sim.fit.A$out.A$CLu)

df.sim.B1 <- cbind.data.frame(Time = Sim.fit.A$out.B$Time,
                              CVP = Sim.fit.A$out.B$CVP,
                              CL = Sim.fit.A$out.B$CL,
                              CK = Sim.fit.A$out.B$CK,
                              CLu = Sim.fit.A$out.B$CLu)

df.sim.C1 <- cbind.data.frame(Time = Sim.fit.A$out.C$Time,
                              CVP = Sim.fit.A$out.C$CVP,
                              CL = Sim.fit.A$out.C$CL,
                              CK = Sim.fit.A$out.C$CK,
                              CLu = Sim.fit.A$out.C$CLu)

df.sim.D1 <- cbind.data.frame(Time = Sim.fit.A$out.D$Time,
                              CVP = Sim.fit.A$out.D$CVP)
## Setting an initial value
df.sim.A1 <- rbind(data.frame(Time = 0, CVP = 1e-6, CL = 1e-6, CK = 1e-6, CLu = 1e-6),df.sim.A1)
df.sim.B1 <- rbind(data.frame(Time = 0, CVP = 1e-6, CL = 1e-6, CK = 1e-6, CLu = 1e-6),df.sim.B1)
df.sim.C1 <- rbind(data.frame(Time = 0, CVP = 1e-6, CL = 1e-6, CK = 1e-6, CLu = 1e-6),df.sim.C1)
df.sim.D1 <- rbind(data.frame(Time = 0, CVP = 1e-6),df.sim.D1)

OBS.A1.1  <- Data_A1 %>% filter(Study == 1 & Sample == "VP" & Dose == 0.09) %>% select(Time = "Time", CVP = "Conc", SD = "SD")
OBS.A2.1  <- Data_A1 %>% filter(Study == 1 & Sample == "Liver" & Dose == 0.09) %>% select(Time = "Time", CL= "Conc", SD = "SD")
OBS.A3.1  <- Data_A1 %>% filter(Study == 1 & Sample == "Kidney" & Dose == 0.09) %>% select(Time = "Time", CK = "Conc", SD = "SD")
OBS.A4.1  <- Data_A1 %>% filter(Study == 1 & Sample == "Lung" & Dose == 0.09) %>% select(Time = "Time", CLu   = "Conc", SD = "SD")
OBS.B1.1  <- Data_A1 %>% filter(Study == 2 & Sample == "VP" & Dose == 0.09) %>% select(Time = "Time", CVP = "Conc", SD = "SD")
OBS.B2.1  <- Data_A1 %>% filter(Study == 2 & Sample == "Liver" & Dose == 0.09) %>% select(Time = "Time", CL= "Conc", SD = "SD")
OBS.B3.1  <- Data_A1 %>% filter(Study == 2 & Sample == "Kidney" & Dose == 0.09) %>% select(Time = "Time", CK = "Conc", SD = "SD")
OBS.B4.1  <- Data_A1 %>% filter(Study == 2 & Sample == "Lung" & Dose == 0.09) %>% select(Time = "Time", CLu   = "Conc", SD = "SD")

OBS.C1.1  <- Data_C1 %>% filter(Study == 1 & Sample == "VP"      & Dose == 0.09) %>% select(Time = "Time", CVP = "Conc", SD = "SD")
OBS.C2.1  <- Data_C1 %>% filter(Study == 1 & Sample == "Liver"   & Dose == 0.09) %>% select(Time = "Time", CL  = "Conc", SD = "SD")
OBS.C3.1  <- Data_C1 %>% filter(Study == 1 & Sample == "Kidney"  & Dose == 0.09) %>% select(Time = "Time", CK  = "Conc", SD = "SD")
OBS.C4.1  <- Data_C1 %>% filter(Study == 1 & Sample == "Lung"    & Dose == 0.09) %>% select(Time = "Time", CLu = "Conc", SD = "SD")
OBS.D1.1  <- Data_C1 %>% filter(Study == 2 & Sample == "VP"      & Dose == 0.009) %>% select(Time = "Time", CVP = "Conc", SD = "SD")

plot.C1 <- ggplot() +
  geom_line(data = df.sim.C1, aes(Time, CVP), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.C1, aes(Time, CVP), col = "#009E73", size = 2.5) +
  geom_errorbar(data = OBS.C1.1, aes(x = Time, ymin = CVP - SD, ymax = CVP + SD), col = "#009E73", width = 2, size = 0.8) +
  ylab("Concentration in the plasma (ug/mL)")+
  xlab("Time (h)") +
  xlim(c(0, 720)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.C2 <- ggplot() +
  geom_line(data = df.sim.C1, aes(Time, CL), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.C2, aes(Time, CL), col = "#009E73", size = 2.5) + 
  geom_errorbar(data = OBS.C2.1, aes(x = Time, ymin = CL - SD, ymax = CL + SD), col = "#009E73", width = 2, size = 0.8) +
  ylab("Concentration in the liver (ug/g)")+
  xlab("Time (h)") +
  xlim(c(0, 720)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.C3 <- ggplot() +
  geom_line(data = df.sim.C1, aes(Time, CK), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.C3, aes(Time, CK), col = "#009E73", size = 2.5) + 
  geom_errorbar(data = OBS.C3.1, aes(x = Time, ymin = CK - SD, ymax = CK + SD), col = "#009E73", width = 2, size = 0.8) +
  ylab("Concentration in the kidney (ug/g)")+
  xlab("Time (h)") + 
  xlim(c(0, 720)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.C4 <- ggplot() +
  geom_line(data = df.sim.C1, aes(Time, CLu), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.C4, aes(Time, CLu), col = "#009E73", size = 2.5) + 
  geom_errorbar(data = OBS.C4.1, aes(x = Time, ymin = CLu - SD, ymax = CLu + SD), col = "#009E73", width = 2, size = 0.8) +
  ylab("Concentration in the lung (ug/g)")+
  xlab("Time (h)") + 
  xlim(c(0, 720)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.D1 <- ggplot() +
  geom_line(data = df.sim.D1, aes(Time, CVP), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.D1, aes(Time, CVP), col = "#009E73", size = 2.5) +
  geom_errorbar(data = OBS.D1.1, aes(x = Time, ymin = CVP - SD, ymax = CVP + SD), col = "#009E73", width = 2, size = 0.8) +
  ylab("Concentration in the plasma (ug/mL)")+
  xlab("Time (h)") +
  xlim(c(0, 720)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.A1 <- ggplot() +
  geom_line(data = df.sim.A1, aes(Time, CVP), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.A1, aes(Time, CVP), col = "#D55E00", size = 2.5) +
  geom_errorbar(data = OBS.A1.1, aes(x = Time, ymin = CVP - SD, ymax = CVP + SD), col = "#D55E00", width = 2, size = 0.8) +
  ylab("Concentration in the plasma (ug/mL)")+
  xlab("Time (h)") +
  xlim(c(0, 125)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.A2 <- ggplot() +
  geom_line(data = df.sim.A1, aes(Time, CL), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.A2, aes(Time, CL), col = "#D55E00", size = 2.5) + 
  geom_errorbar(data = OBS.A2.1, aes(x = Time, ymin = CL - SD, ymax = CL + SD), col = "#D55E00", width = 2, size = 0.8) +
  ylab("Concentration in the liver (ug/g)")+
  xlab("Time (h)") +
  xlim(c(0, 200)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.A3 <- ggplot() +
  geom_line(data = df.sim.A1, aes(Time, CK), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.A3, aes(Time, CK), col = "#D55E00", size = 2.5) + 
  geom_errorbar(data = OBS.A3.1, aes(x = Time, ymin = CK - SD, ymax = CK + SD), col = "#D55E00", width = 2, size = 0.8) +
  ylab("Concentration in the kidney (ug/g)")+
  xlab("Time (h)") + 
  xlim(c(0, 200)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.A4 <- ggplot() +
  geom_line(data = df.sim.A1, aes(Time, CLu), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.A4, aes(Time, CLu), col = "#D55E00", size = 2.5) + 
  geom_errorbar(data = OBS.A4.1, aes(x = Time, ymin = CLu - SD, ymax = CLu + SD), col = "#D55E00", width = 2, size = 0.8) +
  ylab("Concentration in the lung (ug/g)")+
  xlab("Time (h)") + 
  xlim(c(0, 200)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.B1 <- ggplot() +
  geom_line(data = df.sim.B1, aes(Time, CVP), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.B1, aes(Time, CVP), shape = 17, col = "#4DBBD5", size = 2.5) +
  geom_errorbar(data = OBS.B1.1, aes(x = Time, ymin = CVP - SD, ymax = CVP + SD), col = "#4DBBD5", width = 2, size = 0.8) +
  ylab("Concentration in the plasma (ug/mL)")+
  xlab("Time (h)") +
  xlim(c(0, 100)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.B2 <- ggplot() +
  geom_line(data = df.sim.B1, aes(Time, CL), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.B2, aes(Time, CL), shape = 17, col = "#4DBBD5", size = 2.5) + 
  geom_errorbar(data = OBS.B2.1, aes(x = Time, ymin = CL - SD, ymax = CL + SD), col = "#4DBBD5", width = 2, size = 0.8) +
  ylab("Concentration in the liver (ug/g)")+
  xlab("Time (h)") + 
  xlim(c(0, 200)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.B3 <- ggplot() +
  geom_line(data = df.sim.B1, aes(Time, CK), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.B3, aes(Time, CK), shape = 17, col = "#4DBBD5", size = 2.5) + 
  geom_errorbar(data = OBS.B3.1, aes(x = Time, ymin = CK - SD, ymax = CK + SD), col = "#4DBBD5", width = 2, size = 0.8) +
  ylab("Concentration in the kidney (ug/g)")+
  xlab("Time (h)") + 
  xlim(c(0, 200)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

plot.B4 <- ggplot() +
  geom_line(data = df.sim.B1, aes(Time, CLu), col = "#5A5A5A", lwd = 0.8) +
  geom_point(data = OBS.B4, aes(Time, CLu), shape = 17, col = "#4DBBD5", size = 2.5) + 
  geom_errorbar(data = OBS.B4.1, aes(x = Time, ymin = CLu - SD, ymax = CLu + SD), col = "#4DBBD5", width = 2, size = 0.8) +
  ylab("Concentration in the lung (ug/g)")+
  xlab("Time (h)") + 
  xlim(c(0, 200)) +
  theme_classic()+
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2))

p1 <- grid.arrange(plot.A1, plot.B1, plot.A2, plot.B2, 
                   plot.A3, plot.B3, plot.A4, plot.B4, ncol = 2)
ggsave("Fitting_Oral_IV.pdf", p1, width = 10, height = 12, dpi = 300)

p2 <- grid.arrange(plot.C1, plot.C2, plot.C3, plot.C4, plot.D1, ncol = 2)
ggsave("Fitting_II.pdf", p2, width = 10, height = 9, dpi = 300)


############################################# Optimization with MCMC Analaysis ####################################################
## Fixed the physiological parameters;
## Input a new initial parameters
## Population mean and model error (sig2)
theta.MCMC<-log(c(
  Vmax_baso_invitro              = 1248.68,                     ## Vmax of basolateral transpoters
  Km_baso                        = 354.22,                      ## Km of basolateral transpoters
  Vmax_apical_invitro            = 1808,                        ## Vmax of apical transpoters
  Km_apical                      = 211.84,                      ## Km of apical transpoters
  RAFapi                         = 1.9,                         ## Relative acitivty factor of apical transpoter
  RAFbaso                        = 4.15,                        ## Relative activity factor of basolateral transpoter
  KeffluxC                       = 2.09,                        ## Rate of clearance of 6:2 Cl-PFESA  from proximal tubule cells into bloods
  KbileC                         = 9.99e-4,                     ## Biliary elimiatnion rate
  KurineC                        = 1.6e-5,                      ## Urinary elimination rate
  KmetaC                         = 0.00248,                     ## Rate of Metabolic extraction (1/(h*BW^-0.25))
  Free                           = 4.06e-3,                     ## Free fraction in plasma
  PL                             = 4.43,                        ## Liver/plasma partition coefficient (PC)
  PK                             = 0.75,                        ## Kidney/plasma PC
  PLu                            = 0.48,                        ## Lung/plasma PC
  PF                             = 0.028,                       ## Fat/plasma PC
  PRest                          = 0.73,                        ## Rest of body/plasma PC
  K0C                            = 0.38,                        ## Rate of absorption of 6:2 Cl-PFESA in the stomach
  KabsC                          = 0.056,                       ## Rate of absorption of 6:2 Cl-PFESA in the small intestines
  Kdif                           = 5.1e-4,                      ## Diffusion rate from proximal tubule cells;
  KunabsC                        = 4.21e-3,                     ## Rate of unabobded dose to appear in feces
  sig2                           = 0.5,                         ## Model error (residuals); mostly between 0.3 and 0.5 (corresponding to coefficients of variation of about 30-50%); Bois et al. (1998, 2000)
  
  ## population variance; equal to the CV of parameters (this study assued the cv of most parametesr is 0.3, some parameters is 0.5 due to possible variation)
  sig_Vmax.baso                  = 0.5,               ## Default value of 0.3 and 0.5 was used to represent a moderate level of variation (Hack et al., 2006; Chiu et al., 2009)
  sig_Km.baso                    = 0.5,
  sig_Vmax.apical                = 0.5,
  sig_Km.apical                  = 0.5,
  sig_RAFapi                     = 0.5, 
  sig_RAFbaso                    = 0.5,
  sig_KeffluxC                   = 0.5,
  sig_KbileC                     = 0.5,
  sig_KurineC                    = 0.5,
  sig_KmetaC                     = 0.5,
  sig_Free                       = 0.3,
  sig_PL                         = 0.3,
  sig_PK                         = 0.3,
  sig_PLu                        = 0.3,
  sig_PF                         = 0.3,
  sig_PRest                      = 0.3,
  sig_K0C                        = 0.3,
  sig_KabsC                      = 0.3,
  sig_Kdif                       = 0.3,
  sig_KunabsC                    = 0.3
))
which_sig <- grep("sig", names(theta.MCMC))           ## Get a list of parameters with "sig" character

## Maximum likelihood estimation (MLE) fuction for MCMC
mcmc.fun <- function (pars, pred=FALSE){
  
  ## Get out of log domain
  pars.data <- pars [-which_sig] %>% lapply(exp)      ## Return a list of exp (parametrs) from log scale
  
  ## Define the exposure scenario
  BW          = 0.3                                       # Rat body weight
  tinterval   = 720                                       # Time interval
  TDoses      = 1                                         # Total dosing/Dose times
  PDOSE       = 0.09                                      # Single oral/IV/II dose from In-house experiment
  DOSE        = PDOSE*BW                                  # Amount of dose
  
  ex.oral.A<- ev  (ID = 1,               ## One individual
                   amt  = DOSE,          ## Amount of dose 
                   ii   = tinterval,     ## Time interval
                   addl = TDoses-1,      ## Addtional doseing 
                   cmt  = "AST",         ## The dosing comaprtment: AST Stomach  
                   replicate = FALSE)    ## No replicate
  
  ex.IV.B  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE,          ## Amount of dose 
                   ii   = tinterval,     ## Time interval
                   addl = TDoses-1,      ## Addtional doseing 
                   cmt  = "AVPlas_free", ## The dosing comaprtment: IV  
                   replicate = FALSE)    ## No replicate
  
  
  ex.II.C  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE,          ## Amount of dose 
                   ii   = tinterval,     ## Time interval
                   addl = TDoses-1,      ## Addtional doseing 
                   cmt  = "ALu",         ## The dosing comaprtment: II  
                   replicate = FALSE)    ## No replicate
  
  
  tinterval.D  = 72
  TDoses.D     = 10                                         # Total dosing/Dose times
  PDOSE.D      = 0.009                                      # Repeat II dose from In-house experiment
  DOSE.D       = PDOSE.D*BW
  
  
  ex.II.D  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE.D,        ## Amount of dose 
                   ii   = tinterval.D,   ## Time interval
                   addl = TDoses.D-1,    ## Addtional doseing 
                   cmt  = "ALu",         ## The dosing comaprtment: II
                   replicate = FALSE)    ## No replicate
  
  ## set up the exposure time
  tsamp   = tgrid(0,tinterval*(TDoses-1)+24*10,0.5)
  tsamp.C = tgrid(0,tinterval*(TDoses-1)+24*30,0.5)
  tsamp.D = tgrid(0,tinterval.D*(TDoses.D-1)+24*3,0.5)   ## Siumuation 24*30 hours (30 days in total) 
  
  ## Get a prediction
  out.A <- 
    mod %>%                                               # model object
    param(pars.data) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-8, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.oral.A, tgrid=tsamp)%>%            # Set up the simulation run
    filter(time!=0) 
  
  out.A1<-cbind.data.frame(Time=out.A$time, 
                           CVP=out.A$VP)
  out.A2<-cbind.data.frame(Time=out.A$time,
                           CL=out.A$Liver,
                           CK=out.A$Kidney,
                           CLu=out.A$Lung)
  
  out.B <- 
    mod %>%                                               # model object
    param(pars.data) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-8, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.IV.B, tgrid=tsamp)%>%              # Set up the simulation run
    filter(time!=0) 
  out.B1<-cbind.data.frame(Time=out.B$time, 
                           CVP=out.B$VP)
  out.B2<-cbind.data.frame(Time=out.B$time,
                           CL=out.B$Liver,
                           CK=out.B$Kidney,
                           CLu=out.B$Lung)
  out.C <- 
    mod %>%                                               # model object
    param(pars.data) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-8, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.II.C, tgrid=tsamp.C) %>%           # Set up the simulation run
    filter(time!=0) 
  out.C<-cbind.data.frame(Time=out.C$time, 
                          CVP=out.C$VP,
                          CL=out.C$Liver,
                          CK=out.C$Kidney,
                          CLu=out.C$Lung)
  
  out.D <- 
    mod %>%                                               # model object
    param(pars.data) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-8, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.II.D, tgrid=tsamp.D)%>%            # Set up the simulation run
    filter(time!=0) 
  out.D<-cbind.data.frame(Time=out.D$time, 
                          CVP=out.D$VP)
  
  if (pred) return(list("out.A" = out.A,              ## Exposure scenario A and B
                        "out.B" = out.B,
                        "out.C" = out.C,
                        "out.D" = out.D))   
  
  ## Get the same time-course profiles with experiment data from the simulation
  out.A1 = out.A1[which(out.A1$Time %in% OBS.A1$Time),]    
  out.A2 = out.A2[which(out.A2$Time %in% OBS.A2$Time),]    
  out.B1 = out.B1[which(out.B1$Time %in% OBS.B1$Time),]
  out.B2 = out.B2[which(out.B2$Time %in% OBS.B2$Time),]
  out.C  = out.C[which(out.C$Time %in% OBS.C1$Time),]
  out.D  = out.D[which(out.D$Time %in% OBS.D1$Time),]
  
  ## log.Predition 
  log.yhat.oral1.CV     <-log(out.A1$CVP)
  log.yhat.oral1.CL     <-log(out.A2$CL)
  log.yhat.oral1.CK     <-log(out.A2$CK)
  log.yhat.oral1.CLu    <-log(out.A2$CLu)
  
  log.yhat.iv.CV     <-log(out.B1$CVP)
  log.yhat.iv.CL     <-log(out.B2$CL)
  log.yhat.iv.CK     <-log(out.B2$CK)
  log.yhat.iv.CLu    <-log(out.B2$CLu)
  
  log.yhat.ii.CV      <- log(out.C$CVP)
  log.yhat.ii.CL      <- log(out.C$CL)
  log.yhat.ii.CK      <- log(out.C$CK)
  log.yhat.ii.CLu     <- log(out.C$CLu)
  
  log.yhat.ii.repeat.CV <- log(out.D$CVP)
  
  ## log.Observed data
  log.y.oral1.CV     <-log(OBS.A1$CVP)
  log.y.oral1.CL     <-log(OBS.A2$CL)
  log.y.oral1.CK     <-log(OBS.A3$CK)
  log.y.oral1.CLu    <-log(OBS.A4$CLu)
  
  log.y.iv.CV     <-log(OBS.B1$CVP)
  log.y.iv.CL     <-log(OBS.B2$CL)
  log.y.iv.CK     <-log(OBS.B3$CK)
  log.y.iv.CLu    <-log(OBS.B4$CLu)
  
  log.y.ii.CV      <- log(OBS.C1$CVP)
  log.y.ii.CL      <- log(OBS.C2$CL)
  log.y.ii.CK      <- log(OBS.C3$CK)
  log.y.ii.CLu     <- log(OBS.C4$CLu)
  
  log.y.ii.repeat.CV <- log(OBS.D1$CVP)
  
  ## The method of Maximum likelihood
  log.yhat        <- c(log.yhat.oral1.CV, log.yhat.oral1.CL, log.yhat.oral1.CK, log.yhat.oral1.CLu, log.yhat.iv.CV, log.yhat.iv.CL,
                       log.yhat.iv.CK, log.yhat.iv.CLu,log.yhat.ii.CL, log.yhat.ii.CK, log.yhat.ii.CLu,
                       log.yhat.ii.repeat.CV)
  log.y           <- c(log.y.oral1.CV,log.y.oral1.CL, log.y.oral1.CK, log.y.oral1.CLu,log.y.iv.CV,log.y.iv.CL,
                       log.y.iv.CK,log.y.iv.CLu,log.y.ii.CV, log.y.ii.CL, log.y.ii.CK, log.y.ii.CLu,
                       log.y.ii.repeat.CV)
  
  sig2            <- as.numeric((exp(pars[which_sig][1]))) # Get the parameter of sig2 from the parameters
  
  log_likelihood  <- -2*sum ((dnorm (log.y,
                                     mean =log.yhat,
                                     sd = sqrt(sig2),
                                     log = TRUE)))
  return(log_likelihood)
  
}

log_likelihood <- mcmc.fun(theta.MCMC)

## Define the Prior distributions: either normal or lognormal distribution
## nomral distribution
Prior <- function(pars) {
  
  ## Population level
  # The likelihood for population mean (parameters)
  pars.data <- exp(pars[-which_sig]) 
  sig_all   <- as.numeric(exp(pars[which_sig]))
  sig2      <- sig_all[1]                                         # Coefficient of variation from population variance; sigmal0
  sig       <- sig_all[2:length(sig_all)]                         # error variances from model residual
  
  mean           = exp(theta.MCMC[-which_sig])
  CV             = 0.3                                            # Coefficient of variation; Default value of 0.5 in all parameters (Bois,2000; Bois et al., 1996)
  sd             = mean*CV
  
  # Calculate likelihoods of each parameters; P(u|M,S)
  prior_pars     = dtruncnorm(pars.data, 
                              a = qnorm(0.025, mean = mean, sd = sd), 
                              b = qnorm(0.975, mean = mean, sd = sd), 
                              mean = mean, sd = sd ) 
  
  # The likelihood for population variance; P(sigmal^2|sigmal0^2)
  CU             = 1                                              # Coefficient of uncertainty (CU) (Hack et al., 2006)
  CV.sig         = exp(theta.MCMC[which_sig])[2:20]               # Singmal0
  alpha          = (2+1)/(CU^2)                                   # Shape parametrer of gamma distribution; Appendix Table A-7 from EPA (2011) :EPA/635/R-09/011F
  beta           = (alpha-1)*CV.sig^2                             # Scale parameter  of gamma distribution; Appendix Table A-7 from EPA (2011) :EPA/635/R-09/011F
  
  # Calculate likelihoods of model error (sig2) and population variance (sig) parameters
  prior_sig      = dinvgamma (sig, shape = alpha , scale = beta)  # Prior distribution for population vraicne; sigma2
  prior_sig2     = dunif (sig2, min = 0.01, max = 3.3)            # Error variances, Lower and upper boundary from Chiu et al., 2009; Chiu et al., 2014)   
  
  ## individual level; P(theta|u,sigmal^2)
  mean_i         = prior_pars
  sd_i           = sqrt(prior_sig)
  prior_pars_i   = dtruncnorm (prior_pars, 
                               a = qnorm(0.025, mean = mean_i, sd = sd_i), 
                               b = qnorm(0.975, mean = mean_i, sd = sd_i), 
                               mean = mean_i, sd = sd_i) 
  
  # log-transformed (log-likelihoods of each parameters)
  log.pri.pars   = log (prior_pars)
  log.pri.sig    = log (prior_sig)
  log.pri.pars.i = log (prior_pars_i)
  log.pri.sig2   = log (prior_sig2)
  
  # maximau likelihood estimation (MLE): negative log-likelihood function, (-2 times sum of log-likelihoods)
  MLE =  -2*sum(log.pri.pars, log.pri.sig , log.pri.pars.i,log.pri.sig2)  
  
  return(MLE)
}

#################### MCMC simulation with parallel computing ############################
detectCores()                                ## check the cores
cl<- makeCluster(detectCores())              ## use all cores in our system     
registerDoParallel(cl)                       ## registers a cluster of all the cores on our system

# start time
strt<-Sys.time()

# parallel
#need a Supercomputing Center 
system.time(
  MCMC <- foreach( i = 1:4, .packages = c('mrgsolve','magrittr','FME','truncnorm','EnvStats','invgamma','dplyr')) %dopar% {
    mod <- mcode ("Ratpbpk", RatPBPK.code)
    modMCMC(f             = mcmc.fun, 
            p             = theta.MCMC, 
            niter         = 500000,           ## iteration number 
            jump          = 0.01,             ## jump function generation new parameters distribution using covariate matrix
            prior         = Prior,            ## prior function
            updatecov     = 50,               ## Adaptative Metropolis
            var0          = NULL,             ## initial model variance;
            wvar0         = 0.01,             ## "Weight" for the initial model variance
            ntrydr        = 2,                ## Delayed Rejection
            burninlength  = 250000,           ## number of initial iterations to be removed from output.
            outputlength  = 50000)            ## number of output iterations           
  }
)

#end time
print(Sys.time()-strt)

stopCluster(cl)   

## Performance four chains to check the convergences
MC.rat.1 = as.mcmc (MCMC[[1]]$pars)   # first  chain
combinedchains = mcmc.list(MC.rat.1,MC.rat.2,MC.rat.3,MC.rat.4) ## combine all chains
diag<-gelman.diag (combinedchains)          # Gelman convergence diagnosis
diagpsrf <- diag$psrf

## Save the Posterior parameters (95% CI)
## Median (2.5%, 97.5%) for Posterior parameters of population mean
quan.rat = exp(summary(MC.rat.1)$quantiles)  

## Trace plot using bayesplot
## Covergences plot
mcmc_trace (
  combinedchains,
  pars       = names(theta.MCMC[1:20]),
  size       = 0.5,
  facet_args = list(nrow = 4)) +
  ggplot2::scale_color_brewer()

## output the MCMC results with .csv and .rds
write.csv(quan.rat,file="rat.summary_pos.csv")
write.csv(MC.rat.1,file="rat.pos.csv")
saveRDS(MCMC[[1]],file ='rat.MCMC.rds')
saveRDS(names(theta.MCMC),file ="theta.names.rds")

rat.MCMC <- readRDS(file = "rat.MCMC.rds")
theta.names <- readRDS(file = "theta.names.rds")
which_sig   <- grep("sig", theta.names)

# Median (2.5%, 97.5%) of Prior distribution and Posterior distribution

## Prior parameters
## M value: Mean of population mean u
## S vaelu: SD of population mean u: set the CV equal to 50%
mean    = (exp(theta.MCMC[-which_sig]))  # M-value for rat
sd      = mean*0.5                       # S-value for Rat

## 50%, 2.5% and 97.5% for prior population mean u
a.rat    = qnorm(0.025, mean = mean, sd = sd)
b.rat    = qnorm(0.975, mean = mean, sd = sd)
c.rat    = qnorm(0.5, mean = mean, sd = sd)

prior <-  cbind(theta.names[-which_sig], c.rat, a.rat,b.rat)
colnames(prior) <- c("parameter", "50%", "2.5%", "97.5%")


###################################NCA##############################################
### Sensitivity analysis
pred.NSC <- function(pars) {
  
  ## Get out of log domain
  pars <- exp(pars)                   ## Return a list of exp parametrs from log scale
  
  ## Exposure scenario for exposure
  BW          = 0.3                                       # Rat body weight
  tinterval   = 720                                       # Time interval
  TDoses      = 1                                         # Total dosing/Dose times
  PDOSEoral.A = 0.09                                      # Single oral dose from TK experience
  DOSEoral.A  = PDOSEoral.A*BW                            # Amount of oral dose
  
  # To create a exposure scenario
  ex.oral <- ev (ID   = 1,             ## One individual
                 amt  = DOSEoral.A,   ## Amount of dose 
                 ii   = tinterval,    ## Time interval
                 addl = TDoses-1,     ## Addtional doseing 
                 cmt  = "AST",        ## The dosing comaprtment: AST Stomach  
                 replicate = FALSE)   ## No replicate
  
  ## set up the exposure time
  tsamp=tgrid(0,tinterval*(TDoses-1)+24*30,1)
  
  ## Simulation of exposure scenaior (oral dose to 0.09 mg/kg)
  out <- 
    mod %>%
    param (pars) %>%
    update(atol = 1E-6, maxsteps = 500000) %>%          
    mrgsim_d (data = ex.oral, tgrid = tsamp)
  
  outdf = cbind.data.frame (Time   = out$time,
                            AUCCV = out$AUC_CV)
  
  outdf <- outdf %>% filter (Time == 30*24) ## The model output on last days
  
  return (list("R" = outdf))
}

pred.NSC.i <- function(pars) {
  
  ## Get out of log domain
  pars <- exp(pars)                   ## Return a list of exp parametrs from log scale
  
  ## Exposure scenario for exposure
  BW          = 0.3                                       # Rat body weight
  tinterval   = 720                                       # Time interval
  TDoses      = 1                                         # Total dosing/Dose times
  PDOSEoral.A = 0.09                                      # Single oral dose from TK experience
  DOSEoral.A  = PDOSEoral.A*BW                            # Amount of oral dose
  
  # To create a exposure scenario
  ex.oral <- ev (ID   = 1,             ## One individual
                 amt  = DOSEoral.A,   ## Amount of dose 
                 ii   = tinterval,    ## Time interval
                 addl = TDoses-1,     ## Addtional doseing 
                 cmt  = "ALu",        ## The dosing comaprtment: Lung  
                 replicate = FALSE)   ## No replicate
  
  ## set up the exposure time
  tsamp=tgrid(0,tinterval*(TDoses-1)+24*30,1)
  
  ## Simulation of exposure scenaior (oral dose to 0.09 mg/kg)
  out <- 
    mod %>%
    param (pars) %>%
    update(atol = 1E-6, maxsteps = 500000) %>%          
    mrgsim_d (data = ex.oral, tgrid = tsamp)
  
  outdf = cbind.data.frame (Time   = out$time,
                            AUCCV = out$AUC_CV)
  
  outdf <- outdf %>% filter (Time == 30*24) ## The model output on last days
  
  return (list("R" = outdf))
}


NSC_func <- function (pars, Pred) {
  n <- length(pars)
  NSC_R     = matrix(NA, nrow = length(pars) , ncol = 1)
  
  for (i in 1:n) {
    pars.new       <- pars %>% replace(i, log(exp((pars[i]))*1.01))
    Mnew.G         <- Pred(pars.new)
    M.G            <- Pred(pars)
    delta.pars     <- exp(pars[i])/(exp(pars[i])*0.01)
    
    ## Estimated the AUC
    AUC.Plas.new       =  Mnew.G$R %>% select (AUCCV)
    AUC.Plas.ori       =  M.G$R    %>% select (AUCCV)
    
    delta.AUC.Plas     =  AUC.Plas.new - AUC.Plas.ori
    
    NSC_R     [i, 1]   <- as.numeric((delta.AUC.Plas/AUC.Plas.ori) * delta.pars)
  }
  return (NSC_R)
}

Rat.theta <- log(c(
  # Physiological parameters
  BW                             = 0.3,
  Htc                            = 0.46,
  QCC                            = 14.1,
  QLC                            = 0.183,
  QKC                            = 0.141,
  QLuC                           = 1,   
  QFC                            = 0.07,
  VLC                            = 0.037,
  VKC                            = 0.0073,
  VLuC                           = 0.005, 
  VFC                            = 0.07,
  VPlasC                         = 0.0312,
  VFilC                          = 0.00073,
  VPTCC                          = 1.35e-4,
  protein                        = 2.0e-6,
  # Chemical-specific parameters (final mean values)
  Vmax_baso_invitro              = 1248.68,                     ## Vmax of basolateral transpoters
  Km_baso                        = 354.22,                      ## Km of basolateral transpoters
  Vmax_apical_invitro            = 1808,                        ## Vmax of apical transpoters
  Km_apical                      = 211.84,                      ## Km of apical transpoters
  RAFapi                         = 1.9,                         ## Relative acitivty factor of apical transpoter
  RAFbaso                        = 4.15,                        ## Relative activity factor of basolateral transpoter
  KeffluxC                       = 2.09,                        ## Rate of clearance of 6:2 Cl-PFESA  from proximal tubule cells into bloods
  KbileC                         = 9.99e-4,                     ## Biliary elimiatnion rate
  KurineC                        = 1.6e-5,                      ## Urinary elimination rate
  KmetaC                         = 0.00248,                     ## Rate of Metabolic extraction (1/(h*BW^-0.25))
  Free                           = 4.06e-3,                     ## Free fraction in plasma
  PL                             = 4.43,                        ## Liver/plasma partition coefficient (PC)
  PK                             = 0.75,                        ## Kidney/plasma PC
  PLu                            = 0.48,                        ## Lung/plasma PC
  PF                             = 0.028,                       ## Fat/plasma PC
  PRest                          = 0.73,                        ## Rest of body/plasma PC
  K0C                            = 0.38,                        ## Rate of absorption of 6:2 Cl-PFESA in the stomach
  KabsC                          = 0.056,                       ## Rate of absorption of 6:2 Cl-PFESA in the small intestines
  Kdif                           = 5.1e-4,                      ## Diffusion rate from proximal tubule cells;
  KunabsC                        = 4.21e-3                      ## Rate of unabobded dose to appear in feces    
))

# Model results
O <- NSC_func (Rat.theta, pred.NSC)
I <- NSC_func (Rat.theta, pred.NSC.i) 

rownames (O)  = names(Rat.theta)
colnames(O) <- "NSC_Oral"
rownames(I) <- names(Rat.theta)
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
write.csv(NSC_Clean, file = "NSC_R.csv", row.names = FALSE)

############################## Model Evalution  ##########################################                                                                                                                  #      
## lnput data sets
Data_B1 <- read.csv(file ="B1(ug ml).csv")      # Evaluation dataset

## Prediction function
pred.ratE.MC <- function(pars, N) {
  
  ## Get out of log domain
  pars_exp <- lapply(pars, exp)                  ## return a list of exp (parameters) from log domain
  
  ## Generate individual-specific parameters
  idata <- tibble(ID = 1:N) %>% 
    mutate(
      BW        = rnormTrunc (N, min = 0.14, max = 0.56, mean = 0.35, sd = 0.105),
      QluC      = rnormTrunc (N, min = 0.41, max = 1.59, mean = 1, sd = 0.3),
      VLC       = rnormTrunc (N, min = 0.015, max = 0.059, mean = 0.037, sd = 0.0111),
      PL        = rlnormTrunc (N, min = 2.95, max = 6.40, meanlog = 1.47, sdlog = 0.20),
      Free      = rlnormTrunc (N, min = 0.0022, max = 0.007, meanlog = -5.54, sdlog = 0.29),
      PRest     = rlnormTrunc (N, min = 0.49, max = 1.06, meanlog = -0.33, sdlog = 0.20),
      PLu       = 0.48,
      KmetaC    = 2.48E-03,
      KabsC     = 0.056,
      DOSE_single = 0.09 * BW,
      DOSE_repeat = 0.009 * BW
    )
  tinterval.C <- 720
  TDoses.C <- 1
  
  ex.II.C <- ev(ID = 1:N,
                time = 0,
                amt = idata$DOSE_single,
                ii = tinterval.C,
                addl = TDoses.C - 1,
                cmt = "ALu",
                replicate = FALSE)
  
  tsamp.C <- tgrid(0, tinterval.C * (TDoses.C - 1) + 24 * 30, 0.5)
  
  out.C <- mod %>%
    param(pars_exp) %>%
    data_set(ex.II.C) %>%
    idata_set(idata) %>%
    update(atol = 1E-20, maxsteps = 50000) %>%
    mrgsim(obsonly = TRUE, tgrid = tsamp.C)
  
  out.C <- data.frame(ID = out.C$ID,
                      Time = out.C$time,
                      CF = out.C$Fat)
  # =================== Repreat Dose ===================
  tinterval.D <- 72
  TDoses.D <- 10
  
  ex.II.D <- ev(ID = 1:N,
                time = 0,
                amt = idata$DOSE_repeat,
                ii = tinterval.D,
                addl = TDoses.D - 1,
                cmt = "ALu",
                replicate = FALSE)
  
  tsamp.D <- tgrid(0, tinterval.D * (TDoses.D - 1) + 24 * 3, 0.5)
  
  out.D <- mod %>%
    param(pars_exp) %>%
    data_set(ex.II.D) %>%
    idata_set(idata) %>%
    update(atol = 1E-20, maxsteps = 50000) %>%
    mrgsim(obsonly = TRUE, tgrid = tsamp.D)
  
  out.D <- data.frame(ID = out.D$ID,
                      Time = out.D$time,
                      CL = out.D$Liver,
                      CK = out.D$Kidney,
                      CLu = out.D$Lung,
                      CF = out.D$Fat)
  
  out.C <- out.C %>% filter (Time == 672)       
  out.D <- out.D %>% filter (Time == 672) 
  
  return(list(Single_Dose = out.C, Repeat_Dose = out.D))
  }

N = 1000

Reva   <- pred.ratE.MC (Rat.theta, N = N)
single_df <- Reva$Single_Dose
repeat_df <- Reva$Repeat_Dose

single_stats <- data.frame(
  Dose_Type = "Single_Dose",
  Parameter = "CF",
  Mean = mean(single_df$CF, na.rm = TRUE),
  SD = sd(single_df$CF, na.rm = TRUE))

repeat_stats <- data.frame(
  Dose_Type = "Repeat_Dose",
  Parameter = c("CL", "CK", "CLu", "CF"),
  Mean = c(mean(repeat_df$CL, na.rm = TRUE),
           mean(repeat_df$CK, na.rm = TRUE),
           mean(repeat_df$CLu, na.rm = TRUE),
           mean(repeat_df$CF, na.rm = TRUE)),
  SD = c(sd(repeat_df$CL, na.rm = TRUE),
         sd(repeat_df$CK, na.rm = TRUE),
         sd(repeat_df$CLu, na.rm = TRUE),
         sd(repeat_df$CF, na.rm = TRUE)))

Reva_summary <- rbind(single_stats, repeat_stats)


pred.ratE <- function (pars) {
  
  ## Get out of log domain
  pars %<>% lapply(exp)                 ## return a list of exp (parameters) from log domain
  ## Define the exposure scenario
  BW          = 0.3                                       # Rat body weight
  tinterval   = 720                                       # Time interval
  TDoses      = 1                                         # Total dosing/Dose times
  PDOSE       = 0.09                                      # Single oral/IV/II dose from In-house experiment
  DOSE        = PDOSE*BW                                  # Amount of dose
  
  ex.II.C  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE,          ## Amount of dose 
                   ii   = tinterval,     ## Time interval
                   addl = TDoses-1,      ## Addtional doseing 
                   cmt  = "ALu",         ## The dosing comaprtment: II  
                   replicate = FALSE)    ## No replicate
  
  tinterval.D  = 72
  TDoses.D     = 10                                         # Total dosing/Dose times
  PDOSE.D      = 0.009                                      # Repeat II dose from In-house experiment
  DOSE.D       = PDOSE.D*BW
  
  
  ex.II.D  <- ev  (ID = 1,               ## One individual
                   amt  = DOSE.D,        ## Amount of dose 
                   ii   = tinterval.D,   ## Time interval
                   addl = TDoses.D-1,    ## Addtional doseing 
                   cmt  = "ALu",         ## The dosing comaprtment: II
                   replicate = FALSE)    ## No replicate
  
  ## set up the exposure time
  tsamp.C = tgrid(0,tinterval*(TDoses-1)+24*30,0.5)
  tsamp.D = tgrid(0,tinterval.D*(TDoses.D-1)+24*3,0.5)   ## Siumuation 24*30 hours (30 days in total) 
  
  ## Get a prediction
  out.C <- 
    mod %>%                                               # model object
    param(pars) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-20, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.II.C, tgrid=tsamp.C)               # Set up the simulation run
  out.C<-cbind.data.frame(Time=out.C$time, 
                          CF=out.C$Fat)
  
  out.D <- 
    mod %>%                                               # model object
    param(pars) %>%                                       # to update the parameters in the model subject
    update(atol = 1E-20, maxsteps=50000) %>%              # solver setting, atol: Absolute tolerance parameter
    mrgsim_d(data = ex.II.D, tgrid=tsamp.D)                 # Set up the simulation run
  out.D<-cbind.data.frame(Time=out.D$time,
                          CL=out.D$Liver,
                          CK=out.D$Kidney,
                          CLu=out.D$Lung,
                          CF=out.D$Fat)
  
  out.C <- out.C %>% filter (Time == 672)       
  out.D <- out.D %>% filter (Time == 672)                
  
  return (list("out.C"=out.C,
               "out.D"=out.D))                           # Return Dataframe
}

Newtime.r   = pred.ratE(theta.MCMC[-which_sig])$out.C$Time  # this is the new time variable.
nrwo.r = length (Newtime.r)

# Create the matrix 
MC.rat.c.CF    = matrix(nrow = nrwo.r, ncol = 5000) # nrow is the number of rows or the number of hours. 
MC.rat.d.CL    = matrix(nrow = nrwo.r, ncol = 5000)
MC.rat.d.CK    = matrix(nrow = nrwo.r, ncol = 5000)
MC.rat.d.CLu   = matrix(nrow = nrwo.r, ncol = 5000)
MC.rat.d.CF    = matrix(nrow = nrwo.r, ncol = 5000)

## Input paramters
for(i in 1:500) {
  
  j <- i * 10  
  pars.rat <- rat.MCMC$pars[j, ]     
  
  MCdata <- pred.ratE(pars.rat)
  
  MC.rat.c.CF[, i] <- MCdata$out.C$CF
  MC.rat.d.CL[, i] <- MCdata$out.D$CL
  MC.rat.d.CK[, i] <- MCdata$out.D$CK
  MC.rat.d.CLu[, i] <- MCdata$out.D$CLu
  MC.rat.d.CF[, i] <- MCdata$out.D$CF
  
  cat("iteration = ", i, "\n")
}

# get the simulation

# Single-ii-Fat
M.rat.c.CF <- apply(MC.rat.c.CF, 1, mean, na.rm = TRUE)
SD.rat.c.CF <- apply(MC.rat.c.CF, 1, sd, na.rm = TRUE)

# Repeat-ii
M.rat.d.CL <- apply(MC.rat.d.CL, 1, mean, na.rm = TRUE)
SD.rat.d.CL <- apply(MC.rat.d.CL, 1, sd, na.rm = TRUE)

M.rat.d.CK <- apply(MC.rat.d.CK, 1, mean, na.rm = TRUE)
SD.rat.d.CK <- apply(MC.rat.d.CK, 1, sd, na.rm = TRUE)

M.rat.d.CLu <- apply(MC.rat.d.CLu, 1, mean, na.rm = TRUE)
SD.rat.d.CLu <- apply(MC.rat.d.CLu, 1, sd, na.rm = TRUE)

M.rat.d.CF <- apply(MC.rat.d.CF, 1, mean, na.rm = TRUE)
SD.rat.d.CF <- apply(MC.rat.d.CF, 1, sd, na.rm = TRUE)

result <- data.frame(
  Time = Newtime.r,
  SFat_mean = M.rat.c.CF,
  SFat_sd = SD.rat.c.CF,
  Liver_mean = M.rat.d.CL,
  Liver_sd = SD.rat.d.CL,
  Kidney_mean = M.rat.d.CK,
  Kidney_sd = SD.rat.d.CK,
  Lung_mean = M.rat.d.CLu,
  Lung_sd = SD.rat.d.CLu,
  Fat_mean = M.rat.d.CF,
  Fat_sd = SD.rat.d.CF)

Combined <- rbind(
  data.frame(
    Group = Data_B1$Group,
    Tissue = Data_B1$Sample,
    Time = Data_B1$Time,
    Mean = Data_B1$Conc,
    SD = Data_B1$SD,
    Type = "Observed"  ),
  data.frame(
    Group = c("Repeat", "Repeat", "Repeat", "Repeat", "Single"),
    Tissue = c("Liver", "Kidney", "Lung", "Fat", "Fat"),
    Time = result$Time,
    Mean = c(result$Liver_mean, result$Kidney_mean, result$Lung_mean, 
             result$Fat_mean, result$SFat_mean),
    SD = c(result$Liver_sd, result$Kidney_sd, result$Lung_sd,
           result$Fat_sd, result$SFat_sd),
    Type = "Predicted"  ))

##############################  HED Derivation  ##############################################
Pop_Rat_A <- function (pars, N) {
  
  pars <- exp(pars)           ## Return a list of exp parametrs from log scale
  
  ## Exposure scenario
  BW          = 0.3                                       # Rat body weight
  tinterval   = 24                                        # Time interval
  TDoses      = 183                                       # Total dosing/Dose times
  PDOSEoral.A = 1                                     # repeat oral dose from Li et al.,2024
  DOSEoral.A  = PDOSEoral.A*BW                            # Amount of oral dose
  
  ## Amount of oral dose
  idata <- tibble(ID = 1:N) %>% 
    mutate(
      BW        = rnormTrunc (N, min = 0.14, max = 0.56, mean = 0.35, sd = 0.105),
      QluC      = rnormTrunc (N, min = 0.41, max = 1.59, mean = 1, sd = 0.3),
      VLC       = rnormTrunc (N, min = 0.015, max = 0.059, mean = 0.037, sd = 0.0111),
      PL        = rlnormTrunc (N, min = 2.95, max = 6.40, meanlog = 1.47, sdlog = 0.20),
      Free      = rlnormTrunc (N, min = 0.0022, max = 0.007, meanlog = -5.54, sdlog = 0.29),
      PRest     = rlnormTrunc (N, min = 0.49, max = 1.06, meanlog = -0.33, sdlog = 0.20),
      PLu       = 0.48,
      KmetaC    = 2.48E-03,
      KabsC     = 0.056,
      DOSEoral.A = PDOSEoral.A*BW)   
  
  Gex.oral_1 <- ev (ID   = 1:N,           ## One individual
                    time = 0,             ## Dossed strat time
                    amt  = idata$DOSEoral.A, ## Amount of dose 
                    ii   = tinterval,     ## Time interval
                    addl = TDoses - 1,    ## Addtional doseing 
                    cmt  = "AST",         ## The dosing comaprtment: AST Stomach  
                    replicate = FALSE)    ## No replicate
  
  ex_1 <- Gex.oral_1
  
  ## set up time grid
  Gtsamp  = tgrid(0, tinterval*(TDoses - 1) + 24*183, 1) 
  
  # Combine data and run the simulation
  Gout_1 <- mod %>%data_set(ex_1) %>%
    idata_set(idata) %>% 
    update(atol = 1e-6, maxstep = 50000) %>%
    mrgsim(obsonly=TRUE, tgrid = Gtsamp)   
  
  Goutdf_1 = cbind.data.frame ( ID     = Gout_1$ID,
                                Time   = Gout_1$time,
                                AUCCV  = Gout_1$AUC_CV,
                                AUCCL  = Gout_1$AUC_CL)
  
  outdf <- Goutdf_1 %>% filter(Time == 24*183)
}

N = 1000

RAUC   <- Pop_Rat_A (Rat.theta,N = N)
RAUC$Avg.CV = RAUC$AUCCV/(183*24) 
RAUC$Avg.CL = RAUC$AUCCL/(183*24) 
write.csv(RAUC,"RAUC.csv")

# Run MSOM on habitat covariates

# Cody Lane
# Last edited: June 2025

setwd("C:/Users/cl204684/OneDrive - Hugo Enterprises, LLC/Aspen Fire Birds")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# MONUMENT RIDGE SINGLE-SCALE, AUTO-LOGISTIC MSOM
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

sink("models/MR_habitat_autolog_final.jags")

cat("
  
  model {
    
    # prior distributions
    
    # parameter correlation
    rho.ab ~ dbeta(1,1) # Detection - point occupancy correlation
    
    # Detection intercept
    alpha0 ~ dlogis(0,1)
    sigma.a0 ~ dgamma(1,1)
    
    # Point occupancy intercept
    beta0 ~ dlogis(0,1)
    sigma.b0 ~ dgamma(1,1)
    
    # metacommunity parameter
    omega ~ dbeta(1, 1)
    
    # auto-logistic term (effect of species being present in t-1)
    mu.phi ~ dlogis(0, 1)
    sigma.phi ~ dgamma(1, 1)
    
    # initial occupancy adjustment
    mu.init.occ ~ dlogis(0, 1)
    sigma.init.occ ~ dgamma(1, 1)
    
    # covariates for theta (b) point occupancy
      # Shrub Volume
      Betab.ShrVol ~ dlogis(0,1)
      sigma.Betab.ShrVol ~ dgamma(1,1)
      
      # Canopy Cover
      Betab.CanCov ~ dlogis(0,1)
      sigma.Betab.CanCov ~ dgamma(1,1)
      
      # Percent of shrub cover composed of aspen
      Betab.RShrCov_AS ~ dlogis(0,1)
      sigma.Betab.RShrCov_AS ~ dgamma(1,1)
        
      # Percent of canopy cover composed of aspen
      Betab.RCanCov_AS ~ dlogis(0,1)
      sigma.Betab.RCanCov_AS ~ dgamma(1,1)
    
    # Detection covariates
      # Time of day - linear
      Alphab.tod ~ dlogis(0,1)
      sigma.Alphab.tod ~ dgamma(1,1)
      
      # Julian day - linear
      Alphab.jday ~ dlogis(0,1)
      sigma.Alphab.jday ~ dgamma(1,1)
      
      # Julian day - quadratic
      Alphab.jday.sq ~ dlogis(0,1)
      sigma.Alphab.jday.sq ~ dgamma(1,1)
      
    # Sample survey-specific habitat covariates for years after the second year (use missing values only if not surveyed)
    for(j in 1:n.site) {
    
    # Assign covariate values to covariate objects for year 1
      ShrVol.b[j,f[j]] <- ShrVol[j,f[j]] 
      CanCov.b[j,f[j]] <- CanCov[j,f[j]]
      
      RShrCov_AS.b[j,f[j]] <- RShrCov_AS[j,f[j]]
      ShrCov_AS_pres.b[j,f[j]] <- step(RShrCov_AS.b[j,f[j]] - RShrCov_AS.z.cut)
      
      RCanCov_AS.b[j,f[j]] <- RCanCov_AS[j,f[j]]
      CanCov_AS_pres.b[j,f[j]] <- step(RCanCov_AS.b[j,f[j]] - RCanCov_AS.z.cut)
    
      for(t in (f[j]+1):n.years) {
        # Shrub Volume
        ShrVol.b.imp[j,t] ~ dnorm(ShrVol.b[j,t-1] + delta.ShrVol, pow(sigma.delta.ShrVol, -2)) T(ShrVol.z.min, ShrVol.z.max)                
        ShrVol.b[j,t] <- ShrVol[j,t] * (1 - missed[j,t]) + ShrVol.b.imp[j,t] * missed[j,t]
        
        # % Canopy Cover
        CanCov.b.imp[j,t] ~ dnorm(CanCov.b[j,t-1] + delta.CanCov, pow(sigma.delta.CanCov, -2)) T(CanCov.z.min, CanCov.z.max)
        CanCov.b[j,t] <- CanCov[j,t] * (1 - missed[j,t]) + CanCov.b.imp[j,t] * missed[j,t]

        # Aspen % Shrub Cover
        RShrCov_AS.b.imp[j,t] ~ dnorm(RShrCov_AS.b[j,t-1] + delta.RShrCov_AS, pow(sigma.delta.RShrCov_AS, -2)) T(RShrCov_AS.z.min, RShrCov_AS.z.max)
        RShrCov_AS.b[j,t] <- RShrCov_AS[j,t] * (1-missed[j,t]) + RShrCov_AS.b.imp[j,t] * missed[j,t]          # only use imputed values for missing data
        ShrCov_AS_pres.b[j,t] <- step(RShrCov_AS.b[j,t] - RShrCov_AS.z.cut)        # Create binary presnece absence covariate, 1 if original value >= 1, else 0
        
        # Aspen % Canopy Cover
        RCanCov_AS.b.imp[j,t] ~ dnorm(RCanCov_AS.b[j,t-1] + delta.RCanCov_AS, pow(sigma.delta.RCanCov_AS, -2)) T(RCanCov_AS.z.min, RCanCov_AS.z.max)
        RCanCov_AS.b[j,t] <- RCanCov_AS[j,t] * (1-missed[j,t]) + RCanCov_AS.b.imp[j,t] * missed[j,t]
        CanCov_AS_pres.b[j,t] <- step(RCanCov_AS.b[j,t] - RCanCov_AS.z.cut)
      }
    }
      
    # Sample species-specific intercept and betas  
    for (i in 1:n.spp) {
      
      # Bivariate normal correlation between mean detectability and occupancy
      b0[i] ~ dnorm(beta0, pow(sigma.b0,-2))
      a0[i] ~ dnorm(alpha0 + (rho.ab*sigma.a0/sigma.b0)*(b0[i] - beta0), pow(sigma.a0,-2)/(1 - pow(rho.ab,2)))
      
      # covariates for theta (b)()
      bb.ShrVol.star[i] ~ dnorm(0,1)
      bb.ShrVol[i] <- bb.ShrVol.star[i] * sigma.Betab.ShrVol + Betab.ShrVol
      
      bb.CanCov.star[i] ~ dnorm(0,1)
      bb.CanCov[i] <- bb.CanCov.star[i] * sigma.Betab.CanCov + Betab.CanCov
          
      bb.RShrCov_AS.star[i] ~ dnorm(0,1)
      bb.RShrCov_AS[i] <- bb.RShrCov_AS.star[i] * sigma.Betab.RShrCov_AS + Betab.RShrCov_AS
      
      bb.RCanCov_AS.star[i] ~ dnorm(0,1)
      bb.RCanCov_AS[i] <- bb.RCanCov_AS.star[i] * sigma.Betab.RCanCov_AS + Betab.RCanCov_AS
      
      # covariates for alpha (a)
      aa.tod.star[i] ~ dnorm(0,1)
      aa.tod[i] <- aa.tod.star[i] * sigma.Alphab.tod + Alphab.tod
      
      aa.jday.star[i] ~ dnorm(0,1)
      aa.jday[i] <- aa.jday.star[i] * sigma.Alphab.jday + Alphab.jday
      
      aa.jday.sq.star[i] ~ dnorm(0,1)
      aa.jday.sq[i] <- aa.jday.sq.star[i] * sigma.Alphab.jday.sq + Alphab.jday.sq
      
      # species inclusion probability
      w[i] ~ dbern(omega) # species inclusion probability in the community
      
      # Species-specific auto-logistic term
      phi.star[i] ~ dnorm(0,1)
      phi[i] <- phi.star[i] * sigma.phi + mu.phi
      
      # Initial occupancy adjustment
      init.occ.star[i] ~ dnorm(0,1)
      b.init.occ[i] <- init.occ.star[i] * sigma.init.occ + mu.init.occ
      
      # Loop through each site
      for(j in 1:n.site) {
        
        # occupancy probability at first survey
        logit(theta[j, f[j], i]) <- b0[i] + bb.ShrVol[i] * ShrVol.b[j,f[j]] +
          bb.CanCov[i] * CanCov.b[j,f[j]] +
          bb.RShrCov_AS[i] * ShrCov_AS_pres.b[j,f[j]] + 
          bb.RCanCov_AS[i] * CanCov_AS_pres.b[j,f[j]] + 
          b.init.occ[i]
        
        # latent occupancy at first survey  
        u[j, f[j], i] ~ dbern(theta[j, f[j], i] * w[i])
        
        # detection probability at first survey
        logit(p[j, f[j], i]) <- a0[i] + aa.tod[i] * ToD.a[j, f[j]] + 
          aa.jday[i] * JDay.a[j, f[j]] +
          aa.jday.sq[i] * pow(JDay.a[j, f[j]], 2)
        
        # loop through subsequent surveys at sites
        for(t in (f[j]+1):n.years) {
          
          # occupancy prob at subsequent surveys
          logit(theta[j,t,i]) <- b0[i] + bb.ShrVol[i] * ShrVol.b[j,t] +
          bb.CanCov[i] * CanCov.b[j,t] +
          bb.RShrCov_AS[i] * ShrCov_AS_pres.b[j,t] + 
          bb.RCanCov_AS[i] * CanCov_AS_pres.b[j,t] + 
          phi[i] * u[j,t-1,i]
          
          # latent occ at subsequent surveys
          u[j,t,i] ~ dbern(theta[j,t,i] * w[i]) 
          
          # Probability of detection for subsequent surveys, becomes mean detection (a0 only) when not surveyed. Not sure if this matters but it seemed like a workaround?
          logit(p[j,t,i]) <- a0[i] + aa.tod[i] * ToD.a[j,t] + 
            aa.jday[i] * JDay.a[j,t] +
            aa.jday.sq[i] * pow(JDay.a[j,t], 2)
        } 
      }
      
      # Observation process for each survey, only indexing values from p and u with valid survey indices
      for(s in 1:n.surveys) {
        Y[s, i] ~ dbinom(p[siteID[s], yearID[s], i] * u[siteID[s], yearID[s], i], TPeriod[s, i])
      }
    }
  } 
  ",fill = TRUE)

sink()

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in packages.
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(jagsUI)
library(stringr)
library(tidyverse)
library(coda)
library(MCMCvis)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prepare data for analysis
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Bring in data
# Observation data frame
Y.FR <- read.csv("analysis data/Y.FR.csv") # Bring in Y (observation) data frame
Y.FR <- Y.FR[,-1]
rownames(Y.FR) <- Y.FR$survey
Y.mat <- as.matrix(Y.FR[, -1]) # Convert data frame to matrix

# Time removal data
TR.FR <- read.csv("analysis data/TR.FR.csv") # Bring in removal data frame
TR.FR <- TR.FR[,-1]
rownames(TR.FR) <- TR.FR$survey
TR.mat <- as.matrix(TR.FR[, -1]) 

# Covariate data
cov <- read.csv("analysis data/cov.csv") # Bring in removal data frame
det.cov <- read.csv("analysis data/detection_covariates.csv")

cov <- cov %>% # remove extraneous column
  select(-1)

det.cov <- det.cov %>% # remove extraneous column
  select(-1)

cov <- merge(cov, det.cov, by="survey") # combine occ and det cov df's

rownames(cov) <- cov[,1]  # Convert survey IDs to data frame
Cov <- cov[, -1]  

# f index (year of first survey for each site)
f <- Cov$Year.ID[match(unique(Cov$point.ID), Cov$point.ID)]

# year-specific covariate matrices
# Shrub vol
shr.vol <- Cov %>%
  mutate(shr.vol.sqrt = sqrt(shrub.vol)) %>% # Square root transform
  mutate(shrvol.z = (shr.vol.sqrt - mean(shr.vol.sqrt, na.rm = TRUE)) / 
           sd(shr.vol.sqrt, na.rm = TRUE)) %>%
  select(c(point.ID, Year.ID, shrvol.z)) %>%
  pivot_wider(names_from = Year.ID, values_from = shrvol.z) %>%
  select(c(2:7)) 

shr.vol <- shr.vol[, order(names(shr.vol))]

# Missed data frame
missed <- ifelse(is.na(shr.vol), 1, 0)

# Back to shrub volume
shr.vol <- as.matrix(shr.vol)

d.shr.vol <- t(apply(shr.vol, 1, diff, na.rm=T))
sigma.delta.ShrVol <- sd(d.shr.vol, na.rm = T)
delta.ShrVol <- mean(d.shr.vol, na.rm = T)

shr.vol[is.na(shr.vol)] <- 0

ShrVol.z.min <- (sqrt(0) - mean(sqrt(Cov$shrub.vol))) / sd(sqrt(Cov$shrub.vol))
ShrVol.z.max <- (sqrt(21598) - mean(sqrt(Cov$shrub.vol))) / sd(sqrt(Cov$shrub.vol))

# Canopy Cover
can.cov <- Cov %>%
  mutate(cancov.z = (canopy.cover - mean(canopy.cover, na.rm = TRUE)) 
         / sd(canopy.cover, na.rm = TRUE)) %>%
  select(c(point.ID, Year.ID, cancov.z)) %>%
  pivot_wider(names_from = Year.ID, values_from = cancov.z) %>%
  select(c(2:7))

can.cov <- can.cov[, order(names(can.cov))]
can.cov <- as.matrix(can.cov)

d.cancov <- t(apply(can.cov, 1, diff, na.rm=T))
sigma.delta.CanCov <- sd(d.cancov, na.rm = T)
delta.CanCov <- mean(d.cancov, na.rm = T)

can.cov[is.na(can.cov)] <- 0

CanCov.z.min <- (0 - mean(Cov$canopy.cover)) / sd(Cov$canopy.cover)
CanCov.z.max <- (100 - mean(Cov$canopy.cover)) / sd(Cov$canopy.cover)

# Aspen Shrub
asp.shr <- Cov %>%
  mutate(aspshr.z = (AS.shrub - mean(AS.shrub, na.rm = TRUE)) 
         / sd(AS.shrub, na.rm = TRUE)) %>%
  select(c(point.ID, Year.ID, aspshr.z)) %>%
  pivot_wider(names_from = Year.ID, values_from = aspshr.z) %>%
  select(c(2:7)) 

asp.shr <- asp.shr[, order(names(asp.shr))]
asp.shr <- as.matrix(asp.shr)

d.asp.shr <- t(apply(asp.shr, 1, diff))
sigma.delta.RShrCov_AS <- sd(d.asp.shr, na.rm = T)
delta.RShrCov_AS <- mean(d.asp.shr, na.rm = T)

asp.shr[is.na(asp.shr)] <- 0

RShrCov_AS.z.min <- (0 - mean(Cov$AS.shrub)) / sd(Cov$AS.shrub)
RShrCov_AS.z.max <- (100 - mean(Cov$AS.shrub)) / sd(Cov$AS.shrub)

RShrCov_AS.z.cut <- (1 - mean(Cov$AS.shrub)) / sd(Cov$AS.shrub)

# Aspen Canopy
asp.can <- Cov %>%
  mutate(aspcan.z = (live.aspen.canopy - mean(live.aspen.canopy, na.rm = TRUE)) / 
           sd(live.aspen.canopy, na.rm = TRUE)) %>%
  select(c(point.ID, Year.ID, aspcan.z)) %>%
  pivot_wider(names_from = Year.ID, values_from = aspcan.z) %>%
  select(c(2:7)) 

asp.can <- asp.can[, order(names(asp.can))]
asp.can <- as.matrix(asp.can)

d.asp.can <- t(apply(asp.can, 1, diff))
sigma.delta.RCanCov_AS <- sd(d.asp.can, na.rm = T)
delta.RCanCov_AS <- mean(d.asp.can, na.rm = T)

asp.can[is.na(asp.can)] <- 0

RCanCov_AS.z.min <- (0 - mean(Cov$live.aspen.canopy)) / sd(Cov$live.aspen.canopy)
RCanCov_AS.z.max <- (100 - mean(Cov$live.aspen.canopy)) / sd(Cov$live.aspen.canopy)

RCanCov_AS.z.cut <- (1 - mean(Cov$live.aspen.canopy)) / sd(Cov$live.aspen.canopy)

# tod cov matrix
tod <- Cov %>%
  rename(tod = time.since.sunrise) %>%
  mutate(tod.z = (tod - mean(tod, na.rm = TRUE)) / sd(tod, na.rm = TRUE)) %>%
  select(c(point.ID, Year.ID, tod.z)) %>%
  pivot_wider(names_from = Year.ID, values_from = tod.z)

tod <- tod[, c(2:7)]
tod <- tod[, order(names(tod))]
tod[is.na(tod)] <- 0

tod <- as.matrix(tod)

# jday cov matrix
jday <- Cov %>%
  mutate(jday.z = (jday - mean(jday, na.rm = TRUE)) / sd(jday, na.rm = TRUE)) %>%
  select(c(point.ID, Year.ID, jday.z)) %>%
  pivot_wider(names_from = Year.ID, values_from = jday.z)

jday <- jday[, c(2:7)]
jday <- jday[, order(names(jday))]
jday <- apply(jday, 2, as.numeric)
jday[is.na(jday)] <- 0

jday <- as.matrix(jday)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Collate data for analysis
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
model.file <- "models/MR_habitat_autolog_final.jags"

# MCMC values
nc <- 3 # number of chains
nb <- 3000 # burn in
ni <- 30000 # number of iterations
nt <- 10 # thinning

# Detection data #
Y <- Y.mat
TPeriod <- TR.mat
yearID <- Cov[, "Year.ID"]
n.years <- max(yearID)
n.surveys <- dim(Y)[1]
n.spp <- dim(Y)[2]
siteID <- Cov[, "point.ID"]
n.site <- length(unique(siteID))

# Assemble the initial values for JAGS.
# Create the empty array with dimensions (site, year, species)
u.init <- array(NA, dim = c(n.site, n.years, n.spp))

# Fill the array with the matrix data based on the site and year indices
for (i in 1:nrow(Y)) {
  site <- siteID[i]   # Get site for this site-year
  year <- yearID[i]   # Get year for this site-year
  
  # Populate the corresponding array elements
  u.init[site, year, ] <- Y[i, ]
}

w.init <- apply(Y, 2, max) %>% as.integer

# Data objects to send to JAGS
data <- list("Y" = Y, "TPeriod" = TPeriod, "yearID" = yearID,  "n.years" = n.years, "f" = f,
             "n.surveys" = n.surveys, "n.spp" = n.spp, "n.site" = n.site, "siteID" = siteID,
             
             "ShrVol" = shr.vol, "RShrCov_AS" = asp.shr, "RCanCov_AS" = asp.can,
             "CanCov" = can.cov, #"Snags" = snags.cov, #"RCanCov_DD" = dd.can,
             "ToD.a" = tod, "JDay.a" = jday,
             "missed" = missed, 
             
             "ShrVol.z.min" = ShrVol.z.min, "ShrVol.z.max" = ShrVol.z.max,
             "CanCov.z.min" = CanCov.z.min, "CanCov.z.max" = CanCov.z.max,
             "RShrCov_AS.z.min" = RShrCov_AS.z.min, "RShrCov_AS.z.max" = RShrCov_AS.z.max,
             "RCanCov_AS.z.min" = RCanCov_AS.z.min, "RCanCov_AS.z.max" = RCanCov_AS.z.max,
             
             "RShrCov_AS.z.cut" = RShrCov_AS.z.cut,
             "RCanCov_AS.z.cut" = RCanCov_AS.z.cut,
            
             "sigma.delta.ShrVol" = sigma.delta.ShrVol, "delta.ShrVol" = delta.ShrVol,
             "sigma.delta.RShrCov_AS" = sigma.delta.RShrCov_AS, "delta.RShrCov_AS" = delta.RShrCov_AS,
             "sigma.delta.RCanCov_AS" = sigma.delta.RCanCov_AS, "delta.RCanCov_AS" = delta.RCanCov_AS,
             "sigma.delta.CanCov" = sigma.delta.CanCov, "delta.CanCov" = delta.CanCov)

# Stuff to save from JAGS
parameters <- c("omega", "rho.ab", "mu.phi", "sigma.phi",
                "mu.init.occ", "sigma.init.occ",
                "alpha0", "sigma.a0", "beta0", "sigma.b0", 
                
                "Betab.ShrVol", "sigma.Betab.ShrVol",
                "Betab.RShrCov_AS", "sigma.Betab.RShrCov_AS",
                "Betab.RCanCov_AS", "sigma.Betab.RCanCov_AS",
                "Betab.CanCov", "sigma.Betab.CanCov",
                
                "Alphab.tod", "sigma.Alphab.tod",
                "Alphab.jday", "sigma.Alphab.jday", 
                "Alphab.jday.sq", "sigma.Alphab.jday.sq", 
                
                "b0", "a0", 
                
                "bb.ShrVol", "bb.RShrCov_AS","bb.RCanCov_AS",
                "bb.CanCov", 
                
                "aa.tod", "aa.jday", "aa.jday.sq",
                
                "b.init.occ", "phi",
                
                "ShrVol.b.imp", "RShrCov_AS.b.imp", "RCanCov_AS.b.imp",
                "CanCov.b.imp",
                
                "u") 

# Function for setting initial values in JAGS
inits <- function()
  list(u = u.init,
       w = w.init,
       
       sigma.a0 = rgamma(1,1,1),
       sigma.b0 = rgamma(1,1,1),
       
       sigma.Betab.ShrVol = rgamma(1,1,1),
       sigma.Betab.RShrCov_AS = rgamma(1,1,1),
       sigma.Betab.RCanCov_AS = rgamma(1,1,1),
       sigma.Betab.CanCov = rgamma(1,1,1),
       
       sigma.Alphab.tod = rgamma(1,1,1),
       sigma.Alphab.jday = rgamma(1,1,1),
       sigma.Alphab.jday.sq = rgamma(1,1,1),

       sigma.phi = rgamma(1,1,1),
       sigma.init.occ = rgamma(1,1,1)
  )

require(jagsUI)

# Fit model
st.time <- Sys.time()
print(st.time)
out <- jagsUI(data, inits, parameters.to.save = parameters, model.file, n.thin=nt, n.chains=nc,
              n.burnin=nb, n.iter=ni, parallel=T)
end.time <- Sys.time()
print(end.time)
run.time <- end.time - st.time
run.time
rm(st.time,end.time)

saveRDS(out, file = "model runs/MR_JAGS_20250725_habitat_autolog.rds")

# Store Results
MR_JAGS_20250725_habitat_autolog <- 
  MCMCsummary(out,
              params = c("omega", "rho.ab", "mu.phi", "sigma.phi",
                         "mu.init.occ", "sigma.init.occ",
                         "alpha0", "sigma.a0", "beta0", "sigma.b0", 
                         
                         "Betab.ShrVol", "sigma.Betab.ShrVol",
                         "Betab.RShrCov_AS", "sigma.Betab.RShrCov_AS",
                         "Betab.RCanCov_AS", "sigma.Betab.RCanCov_AS",
                         "Betab.CanCov", "sigma.Betab.CanCov",
                         
                         "Alphab.tod", "sigma.Alphab.tod",
                         "Alphab.jday", "sigma.Alphab.jday", 
                         "Alphab.jday.sq", "sigma.Alphab.jday.sq", 
                         
                         "b0", "a0", 
                         
                         "bb.ShrVol", "bb.RShrCov_AS","bb.RCanCov_AS", 
                         "bb.CanCov",
                         
                         "aa.tod", "aa.jday", "aa.jday.sq",
                         
                         "b.init.occ", "phi",
                         
                         "ShrVol.b.imp", "RShrCov_AS.b.imp", "RCanCov_AS.b.imp",
                         "CanCov.b.imp"),
              Rhat = TRUE, 
              n.eff = TRUE, 
              probs = c(0.05, 0.5, 0.95), 
              HPD = F,
              hpd_prob = 0.95,
              round = 3,
              pg0=T)

params <- c("omega", "rho.ab", "mu.phi", "sigma.phi",
            "mu.init.occ", "sigma.init.occ",
            "alpha0", "sigma.a0", "beta0", "sigma.b0", 
            
            "Betab.ShrVol", "sigma.Betab.ShrVol",
            "Betab.RShrCov_AS", "sigma.Betab.RShrCov_AS",
            "Betab.RCanCov_AS", "sigma.Betab.RCanCov_AS",
            "Betab.CanCov", "sigma.Betab.CanCov",
            
            "Alphab.tod", "sigma.Alphab.tod",
            "Alphab.jday", "sigma.Alphab.jday", 
            "Alphab.jday.sq", "sigma.Alphab.jday.sq", 
            
            "b0", "a0", 
            
            "bb.ShrVol","bb.RShrCov_AS","bb.RCanCov_AS", 
            "bb.CanCov",
            
            "aa.tod", "aa.jday", "aa.jday.sq",
            
            "b.init.occ", "phi",
            
            "ShrVol.b.imp", "RShrCov_AS.b.imp", "RCanCov_AS.b.imp",
            "CanCov.b.imp")

write.csv(MR_JAGS_20250725_habitat_autolog, 
          "model runs/MR_JAGS_20250725_habitat_autolog.csv")

MCMCtrace(out, 
          ISB = T, 
          params = params,
          exact = TRUE,
          pdf = T,
          Rhat = T,
          n.eff = T,
          filename = "MCMCtrace_MR_JAGS_20250725_habitat_autolog.pdf")


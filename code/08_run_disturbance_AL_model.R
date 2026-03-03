# Run MSOM on disturbance covariates, write model, prepare data for JAGS, save
# results

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# MONUMENT RIDGE SINGLE-SCALE, AUTO-LOGISTIC MSOM
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

sink("models/MR_disturb_autolog.jags")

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
    # years since fire
    Betab.YSF ~ dlogis(0,1)
    sigma.Betab.YSF ~ dgamma(1,1)
    
    # fire severity
    Betab.FireSev ~ dlogis(0,1)
    sigma.Betab.FireSev ~ dgamma(1,1)
    
    # Pre-fire stand composition (percent aspen land cover)
    Betab.PreFire_AS ~ dlogis(0,1)
    sigma.Betab.PreFire_AS ~ dgamma(1,1)
    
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
    
    # Sample species-specific intercept and betas  
    for (i in 1:n.spp) {
      
      # Bivariate normal correlation between mean detectability and occupancy
      b0[i] ~ dnorm(beta0, pow(sigma.b0,-2))
      a0[i] ~ dnorm(alpha0 + (rho.ab*sigma.a0/sigma.b0)*(b0[i] - beta0),  pow(sigma.a0,-2)/(1 - pow(rho.ab,2)))
      
      # covariates for theta (b)()
      bb.YSF.star[i] ~ dnorm(0,1)
      bb.YSF[i] <- bb.YSF.star[i] * sigma.Betab.YSF + Betab.YSF
      
      bb.FireSev.star[i] ~ dnorm(0,1)
      bb.FireSev[i] <- bb.FireSev.star[i] * sigma.Betab.FireSev + Betab.FireSev
      
      bb.PreFire_AS.star[i] ~ dnorm(0,1)
      bb.PreFire_AS[i] <- bb.PreFire_AS.star[i] * sigma.Betab.PreFire_AS + Betab.PreFire_AS
      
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
        logit(theta[j, f[j], i]) <- b0[i] + bb.YSF[i] * YSF.b[f[j]] + 
          bb.FireSev[i] * FireSev.b[j] + 
          bb.PreFire_AS[i] * PreFire_AS.b[j] + 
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
          logit(theta[j,t,i]) <- b0[i] + bb.YSF[i] * YSF.b[t] + 
            bb.FireSev[i] * FireSev.b[j] + 
            bb.PreFire_AS[i] * PreFire_AS.b[j] + 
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

# site-specific covariates
# NVC
NVC <- Cov %>%
  distinct(point.ID, aspen.NVC) %>%
  select(aspen.NVC)

# fire severity      
fire <- Cov %>%
  distinct(point.ID, fire.severity) %>%
  select(fire.severity)

# detection covariates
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

model.file <- "models/MR_disturb_autolog.jags"

# MCMC values
nc <- 3 # number of chains
nb <- 3000 # burn in
ni <- 30000 # number of iterations
nt <- 10 # thinning

# Detection/observation data 
Y <- Y.mat
TPeriod <- TR.mat
yearID <- Cov[, "Year.ID"]
n.years <- max(yearID)
n.surveys <- dim(Y)[1]
n.spp <- dim(Y)[2]
siteID <- Cov[, "point.ID"]
n.site <- length(unique(siteID))

# Scale Covariates 
PreFire_AS.b <- as.vector(scale(NVC)) 
FireSev.b <- as.vector(scale(fire))
YSF.b <- as.vector(scale(c(1:6)))

# Assemble the initial values for JAGS.
# Create the empty array of species observed occupancy with dimensions (site, year, species)
u.init <- array(NA, dim = c(n.site, n.years, n.spp)) 

# Fill the array with the matrix data based on the site and year indices
for (i in 1:nrow(Y)) {
  site <- siteID[i]   # Get site for this site-year
  year <- yearID[i]   # Get year for this site-year
  
  u.init[site, year, ] <- Y[i, ] # Populate the corresponding array elements
}

# species inclusion vector
w.init <- apply(Y, 2, max) %>% as.integer

# Data objects to send to JAGS
data <- list("Y" = Y, "TPeriod" = TPeriod, "yearID" = yearID,  "n.years" = n.years, "f" = f,
             "n.surveys" = n.surveys, "n.spp" = n.spp, "n.site" = n.site, "siteID" = siteID,
             
             "YSF.b" = YSF.b,  "PreFire_AS.b" = PreFire_AS.b, "FireSev.b" = FireSev.b,

             "ToD.a" = tod,
             "JDay.a" = jday)


# Stuff to save from JAGS
parameters <- c("omega", "rho.ab","mu.phi", "sigma.phi",
                "mu.init.occ", "sigma.init.occ",
                "alpha0", "sigma.a0", "beta0", "sigma.b0", 
                
                "Betab.YSF", "sigma.Betab.YSF",
                "Betab.FireSev", "sigma.Betab.FireSev",
                "Betab.PreFire_AS", "sigma.Betab.PreFire_AS",
                
                "Alphab.tod", "sigma.Alphab.tod",
                "Alphab.jday", "sigma.Alphab.jday", 
                "Alphab.jday.sq", "sigma.Alphab.jday.sq", 
                
                "b0", "a0", 
                
                "bb.YSF", "bb.PreFire_AS", "bb.FireSev",
                
                "b.init.occ", "phi",

                "aa.tod", "aa.jday", "aa.jday.sq",
                
                "u") 

# Function for setting initial values in JAGS
inits <- function()
  list(u = u.init,
       w = w.init,
       
       sigma.a0 = rgamma(1,1,1),
       sigma.b0 = rgamma(1,1,1),
       
       sigma.Betab.YSF = rgamma(1,1,1),
       sigma.Betab.FireSev = rgamma(1,1,1),
       sigma.Betab.PreFire_AS = rgamma(1,1,1),
       
       sigma.Alphab.tod = rgamma(1,1,1),
       sigma.Alphab.jday = rgamma(1,1,1),
       sigma.Alphab.jday.sq = rgamma(1,1,1),
       
       sigma.phi = rgamma(1,1,1),
       sigma.init.occ = rgamma(1,1,1)
  )

require(jagsUI)

# Fit model
st.time <- Sys.time()
out <- jagsUI(data, inits, parameters.to.save = parameters, model.file, n.thin=nt, n.chains=nc,
              n.burnin=nb, n.iter=ni, parallel=T)
end.time <- Sys.time()
run.time <- end.time - st.time
run.time
rm(st.time,end.time)

saveRDS(out, file = "model runs/MR_JAGS_20250701_disturb_autolog.rds") # save RDS of model

# Save Results as csv
MR_JAGS_20250701_disturb_autolog <- 
  MCMCsummary(out,
                  params = c("omega","rho.ab",
                             "alpha0","sigma.a0",
                             "beta0","sigma.b0",
                             "mu.phi", "sigma.phi",
                             "mu.init.occ", "sigma.init.occ",
                             
                             "Betab.YSF","sigma.Betab.YSF",
                             "Betab.FireSev","sigma.Betab.FireSev",
                             "Betab.PreFire_AS","sigma.Betab.PreFire_AS",
                             
                             "Alphab.tod", "sigma.Alphab.tod",
                             "Alphab.jday", "sigma.Alphab.jday", 
                             "Alphab.jday.sq", "sigma.Alphab.jday.sq",
                             
                             "b0","a0",
                              
                             "bb.YSF","bb.FireSev","bb.PreFire_AS", 
                             
                             "aa.tod","aa.jday", "aa.jday.sq",
                             
                             "b.init.occ","phi"),
                  Rhat = TRUE, 
                  n.eff = TRUE, 
                  probs = c(0.05, 0.5, 0.95), 
                  HPD = F,
                  hpd_prob = 0.95,
                  round = 3,
                  pg0 = T)

write.csv(MR_JAGS_20250701_disturb_autolog, 
          "model runs/aspen_JAGS_MR_JAGS_20250701_disturb_autolog.csv")

# Create traceplot
params <- c("omega","rho.ab",
            "alpha0","sigma.a0",
            "beta0","sigma.b0",
            "mu.phi", "sigma.phi",
            "mu.init.occ", "sigma.init.occ",
            
            "Betab.YSF","sigma.Betab.YSF",
            "Betab.FireSev","sigma.Betab.FireSev",
            "Betab.PreFire_AS","sigma.Betab.PreFire_AS",
            
            "Alphab.tod", "sigma.Alphab.tod",
            "Alphab.jday", "sigma.Alphab.jday", 
            "Alphab.jday.sq", "sigma.Alphab.jday.sq",
            
            "b0","a0",
            
            "bb.YSF","bb.FireSev","bb.PreFire_AS", 
            
            "aa.tod","aa.jday", "aa.jday.sq",
            
            "b.init.occ", "phi")

MCMCtrace(out, 
          ISB = T, 
          params = params,
          exact = TRUE,
          pdf = T,
          Rhat = T,
          n.eff = T,
          filename = "MCMCtrace_MR_JAGS_20250701_disturb_autolog.pdf")

# Create summaries of occupancy and detection covariate and parameter tables

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(MCMCvis)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prepare data
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Cov <- read_csv("analysis data/cov.csv")
det.cov <- read_csv("analysis data/detection_covariates.csv")

out.dist <- readRDS(file = "model runs/MR_JAGS_20250701_disturb_autolog.rds")
out.hab <- readRDS(file = "model runs/MR_JAGS_20250725_habitat_autolog.rds")

# Create bird species and taxon number list
Y <- read_csv("analysis data/Y.FR.csv")
bird.list <- read_csv("analysis data/augmented_MR_spp_list.csv")

analysis.birds <- bird.list %>%
  filter(inclusion.status %in% c("incl", "aug")) %>%
  select(c(2,4,5,7,8))

species <- colnames(Y[3:88])
model.num <- seq(from = 1, to = length(species), by =1)
species.df <- data.frame(code = species, model.num = model.num)

bird.model.nums <- full_join(analysis.birds, species.df, by = "code") %>%
  mutate(common_name = paste(common_name, " (", code, ")", sep = "")) 

# Create 90% credible interval data frames
param.dist.results <- MCMCsummary(out.dist,
                                  params = c("omega", "rho.ab",
                                             "alpha0", "sigma.a0",
                                             "beta0", "sigma.b0",
                                             
                                             "Betab.YSF","sigma.Betab.YSF",
                                             "Betab.FireSev","sigma.Betab.FireSev",
                                             "Betab.PreFire_AS","sigma.Betab.PreFire_AS",
                                             
                                             "Alphab.tod", "sigma.Alphab.tod",
                                             "Alphab.jday", "sigma.Alphab.jday", 
                                             "Alphab.jday.sq", "sigma.Alphab.jday.sq",
                                             
                                             "b0","a0",
                                             
                                             "bb.PreFire_AS","bb.FireSev", "bb.YSF", 
                                             
                                             "phi", "b.init.occ",
                                             
                                             "aa.tod", "aa.jday", "aa.jday.sq"),
                                  
                                  Rhat = TRUE, 
                                  n.eff = TRUE, 
                                  probs = c(0.05, 0.5, 0.95), 
                                  HPD = F,
                                  hpd_prob = 0.9,
                                  round = 5,
                                  pg0=T)

param.dist.results <- param.dist.results %>%
  mutate(model = rep("disturb", times = nrow(param.dist.results))) 

param.dist.results$param <- row.names(param.dist.results)

param.hab.results <- MCMCsummary(out.hab,
                                 params = c("omega", "rho.ab",
                                            "alpha0", "sigma.a0",
                                            "beta0", "sigma.b0",
                                            
                                            "Betab.ShrVol","sigma.Betab.ShrVol",
                                            "Betab.CanCov","sigma.Betab.CanCov",
                                            "Betab.RShrCov_AS","sigma.Betab.RShrCov_AS",
                                            "Betab.RCanCov_AS","sigma.Betab.RCanCov_AS",
                                            
                                            "Alphab.tod", "sigma.Alphab.tod",
                                            "Alphab.jday", "sigma.Alphab.jday", 
                                            "Alphab.jday.sq", "sigma.Alphab.jday.sq",
                                            
                                            "b0","a0",
                                            
                                            "bb.ShrVol","bb.RShrCov_AS",
                                            "bb.RCanCov_AS", "bb.CanCov",
                                            
                                            "phi", "b.init.occ",
                                            
                                            "aa.tod", "aa.jday", "aa.jday.sq"),
                                 
                                 Rhat = TRUE, 
                                 n.eff = TRUE, 
                                 probs = c(0.05, 0.5, 0.95), 
                                 HPD = F,
                                 hpd_prob = 0.9,
                                 round = 5,
                                 pg0=T)

param.hab.results <- param.hab.results %>%
  mutate(model = rep("habitat", times = nrow(param.hab.results)))

param.hab.results$param <- rownames(param.hab.results)

param.results <- rbind(param.dist.results, param.hab.results) %>%
  rename(median = 4) %>%
  rename(lo90 = 3) %>%
  rename(hi90 = 5) 

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create detection prob and covariate coeffs table for appendices ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Transform all a0 draws onto probability scale for disturbance model
a0.dist.samples <- out.dist$sims.list$a0
a0.dist.prob <- 1 / (1 + exp(-a0.dist.samples))

# Calculate 5%, median, and 95%iles for disturbance model
a0.dist.lo90 <- apply(a0.dist.prob, 2, quantile, 0.05)
a0.dist.median <- apply(a0.dist.prob, 2, quantile, 0.5)
a0.dist.hi90 <- apply(a0.dist.prob, 2, quantile, 0.95)

# Calculate cummulative detection probability for disturbance model
dist.lo90.cumm.det.prob <- round(1 - ((1 - a0.dist.lo90)^3), 2)
dist.med.cumm.det.prob <- round(1 - ((1 - a0.dist.median)^3), 2)
dist.hi90.cumm.det.prob <- round(1 - ((1 - a0.dist.hi90)^3), 2)

# Transform all a0 draws onto probability scale for habitat model
a0.hab.samples <- out.hab$sims.list$a0
a0.hab.prob <- 1 / (1 + exp(-a0.hab.samples))

# Calculate 5%, median, and 95%iles for habitat model
a0.hab.lo90 <- apply(a0.hab.prob, 2, quantile, 0.05)
a0.hab.median <- apply(a0.hab.prob, 2, quantile, 0.5)
a0.hab.hi90 <- apply(a0.hab.prob, 2, quantile, 0.95)

# Calculate cummulative detection probability for habitat model
hab.lo90.cumm.det.prob <- round(1 - ((1 - a0.hab.lo90)^3), 2)
hab.med.cumm.det.prob <- round(1 - ((1 - a0.hab.median)^3), 2)
hab.hi90.cumm.det.prob <- round(1 - ((1 - a0.hab.hi90)^3), 2)

# Create mean detection data frame for disturbance
mean.detection <- data.frame(
  Number = 1:ncol(a0.dist.samples),
  dist.med.cumm.det.prob = dist.med.cumm.det.prob,
  dist.lo90.cumm.det.prob = dist.lo90.cumm.det.prob,
  dist.hi90.cumm.det.prob = dist.hi90.cumm.det.prob,
  dist.cumm.det.prob = paste(dist.med.cumm.det.prob, " (", dist.lo90.cumm.det.prob, 
                       ", ", dist.hi90.cumm.det.prob, ")", sep = ""),
  hab.med.cumm.det.prob = hab.med.cumm.det.prob,
  hab.lo90.cumm.det.prob = hab.lo90.cumm.det.prob,
  hab.hi90.cumm.det.prob = hab.hi90.cumm.det.prob,
  hab.cumm.det.prob = paste(hab.med.cumm.det.prob, " (", hab.lo90.cumm.det.prob, 
                             ", ", hab.hi90.cumm.det.prob, ")", sep = "")
)

mean.det <- mean.detection %>% 
  select(Number, dist.cumm.det.prob, hab.cumm.det.prob) %>%
  rename(disturb.a0 = dist.cumm.det.prob,
         habitat.a0 = hab.cumm.det.prob)
  
# Create detection coefficient data frame for both models ####
det.coeff <- param.results %>%
  filter(str_detect(param, "aa")) %>%
  mutate(lo90 = round(lo90,2), median = round(median, 2), hi90 = round(hi90, 2)) %>%
  mutate(det.coeff.cov = paste(median, " (" , lo90, ", ", hi90, ")", sep = "")) %>%
  mutate(det.coeff.cov = ifelse(lo90 > 0, paste0(det.coeff.cov, "*"), 
                    ifelse(lo90 < 0 & hi90 < 0, paste0(det.coeff.cov,"*"), det.coeff.cov))) %>%
  select(model, param, det.coeff.cov) %>%
  mutate(Number = as.numeric(str_extract(param, "(?<=\\[)\\d+(?=\\])"))) %>%
  mutate(Cov = str_extract(param, "^[^\\[]+")) %>%
  unite(model.param, model, Cov, sep = ".", remove = F) %>%
  select(c(model.param, det.coeff.cov, Number)) %>%
  pivot_wider(names_from = model.param, values_from = det.coeff.cov) 

# Combine cumm detection with detection coefficients
det.coeff <- merge(mean.det, det.coeff, by = "Number") %>%
  rename(model.num = Number) 

det.coeff.final <-merge(det.coeff, bird.model.nums, by = "model.num") %>%
  select(c(1:11, 13)) %>%
  filter(model.num < 67) %>%
  arrange(taxon_rank) %>%
  select(c(common_name, code, disturb.a0, disturb.aa.tod, disturb.aa.jday,
           disturb.aa.jday.sq, habitat.a0, habitat.aa.tod, 
           habitat.aa.jday, habitat.aa.jday.sq))

# Find species with 
spp.signif.dist.dets <- det.coeff.final[apply(det.coeff.final[, c(4:6)], 1, function(row) any(grepl("\\*", row))), ]
spp.signif.hab.dets <- det.coeff.final[apply(det.coeff.final[, c(8:10)], 1, function(row) any(grepl("\\*", row))), ]

write.csv(det.coeff.final, "draft figures/detection_coeffs.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Estimate mean occupancy probability for all species in disturbance model
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create iteration x species matrices for all variables from disturb model
b0.dist <- out.dist$sims.list$b0
init.occ.dist <- out.dist$sims.list$b.init.occ
phi.dist <- out.dist$sims.list$phi

occ.dist.array <- array(c(b0.dist, init.occ.dist, phi.dist), 
                        dim = c(nrow(b0.dist), ncol(b0.dist), 3))

# Create matrix of weighted mean occupancy probability across all years 
occ.dist.mean <- matrix(NA, nrow = dim(occ.dist.array)[1], ncol = dim(occ.dist.array)[2])

for (i in 1:dim(occ.dist.array)[1]) {
  for (s in 1:dim(occ.dist.array)[2]) {
    params <- occ.dist.array[i, s, ]  # values along third dimension
    
    year.occ <- rep(NA, times = 6) # Create empty vector of occ for all years
    
    occ.persist <- plogis(params[1] + params[3])
    occ.colonize <- plogis(params[1])
    
    year.occ[1] <- plogis(params[1] + params[2])
    
    # Calculate occupancy probability weighted by prior year occupancy probability
    for (t in 2:length(year.occ)) {
      year.occ[t] <- year.occ[t-1]*occ.persist + (1-year.occ[t-1])*occ.colonize 
    }
    
    occ.dist.mean[i,s] <- mean(year.occ)
  }
}

# Calculate 5, 50, and 95% quantiles for each species across iterations
occ.dist.quants <- apply(occ.dist.mean, 2, quantile, probs = c(0.05, 0.5, 0.95))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Estimate mean occupancy probability for all species in habitat model
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create iteration x species matrices for all variables from habitat model
b0.hab <- out.hab$sims.list$b0
init.occ.hab <- out.hab$sims.list$b.init.occ
phi.hab <- out.hab$sims.list$phi
asp.shr.hab <- out.hab$sims.list$bb.RShrCov_AS
asp.can.hab <- out.hab$sims.list$bb.RCanCov_AS
 
occ.hab.array <- array(c(b0.hab, init.occ.hab, phi.hab, asp.shr.hab, asp.can.hab), 
                        dim = c(nrow(b0.hab), ncol(b0.hab), 5))

# Create matrix of weighted mean occupancy probability across all years 
occ.hab.mean <- matrix(NA, nrow = dim(occ.hab.array)[1], ncol = dim(occ.hab.array)[2])

for (i in 1:dim(occ.hab.array)[1]) {
  for (s in 1:dim(occ.hab.array)[2]) {
    params <- occ.hab.array[i, s, ]  # values along third dimension
    
    year.occ <- rep(NA, times = 6) # Create empty vector of occ for all years
    
    # Create average year one occupancy term across all categorical cov. scenarios
    yr.one.both <- plogis(params[1] + params[2] + params[4] + params[5])
    yr.one.neither <- plogis(params[1] + params[2])
    yr.one.shrub <- plogis(params[1] + params[2] + params[4])
    yr.one.canopy <- plogis(params[1] + params[2] + params[5])
    year.occ[1] <- (yr.one.both + yr.one.neither + yr.one.shrub + yr.one.canopy) / 4
    
    # Create average persistence condition across all categorical cov. scenarios
    occ.persist.neither <- plogis(params[1] + params[3])
    occ.persist.both <- plogis(params[1] + params[3] + params[4] + params[5])
    occ.persist.shrub <- plogis(params[1] + params[3] + params[4])
    occ.persist.canopy <- plogis(params[1] + params[3] + params[5])
    occ.persist <- (occ.persist.neither + occ.persist.both + occ.persist.shrub +
                      occ.persist.canopy) / 4
    
    # Create average colonization condition across all categorical cov. scenarios
    occ.colonize.neither <- plogis(params[1])
    occ.colonize.both <- plogis(params[1] + params[4] + params[5])
    occ.colonize.shrub <- plogis(params[1] + params[4])
    occ.colonize.canopy <- plogis(params[1] + params[5])
    occ.colonize <- (occ.colonize.neither + occ.colonize.both + occ.colonize.shrub +
                      occ.colonize.canopy) / 4
    
    # Calculate occupancy probability weighted by prior year occupancy
    for (t in 2:length(year.occ)) {
      year.occ[t] <- year.occ[t-1] * occ.persist + (1-year.occ[t-1]) * occ.colonize 
    }
    
    occ.hab.mean[i,s] <- mean(year.occ)
  }
}

# Calculate 5, 50, and 95% quantiles for each species across iterations
occ.hab.quants <- apply(occ.hab.mean, 2, quantile, probs = c(0.05, 0.5, 0.95))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create occupancy covariate coeffs table for appendices ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create mean occupancy prob columns for both models
# Habitat model
mu.occ.hab <- t(occ.hab.quants) 

colnames(mu.occ.hab) <- c("lo90", "median", "hi90")

Number <- c(1:86)

mu.occ.hab <- as.data.frame(mu.occ.hab) %>%
  mutate(lo90 = round(lo90,2), median = round(median, 2), hi90 = round(hi90, 2)) %>%
  mutate(mu.occ.hab = paste(median, " (", lo90, ", ", hi90, ")", sep="")) %>%
  select(mu.occ.hab)

mu.occ.hab <- cbind(mu.occ.hab, Number)

# Disturbance model
mu.occ.dist <- t(occ.dist.quants) 

colnames(mu.occ.dist) <- c("lo90", "median", "hi90")

Number <- c(1:86)

mu.occ.dist <- as.data.frame(mu.occ.dist) %>%
  mutate(lo90 = round(lo90,2), median = round(median, 2), hi90 = round(hi90, 2)) %>%
  mutate(mu.occ.dist = paste(median, " (", lo90, ", ", hi90, ")", sep="")) %>%
  select(mu.occ.dist)

mu.occ.dist <- cbind(mu.occ.dist, Number)

# Combine df's from both models
mu.occ <- merge(mu.occ.dist, mu.occ.hab, by = "Number")

# Create occupancy coefficient data frame for both models 
occ.coeff <- param.results %>%
  filter(str_detect(param, "bb|b0|phi|init")) %>%
  filter(!str_detect(param, "sigma")) %>%
  mutate(lo90 = round(lo90,2), median = round(median, 2), hi90 = round(hi90, 2)) %>%
  mutate(occ.coeff.cov = paste(median, " (" , lo90, ", ", hi90, ")", sep = "")) %>%
  mutate(occ.coeff.cov = ifelse(lo90 >= 0, paste0(occ.coeff.cov, "*"), 
                                ifelse(lo90 <= 0 & hi90 <= 0, paste0(occ.coeff.cov,"*"), occ.coeff.cov))) %>%
  mutate(occ.coeff.cov = if_else(
    !grepl("bb", param),                 # condition based on another column
    gsub("\\*", "", occ.coeff.cov),     # remove asterisks if condition TRUE
    occ.coeff.cov                       # otherwise keep original
  )) %>%
  select(model, param, occ.coeff.cov) %>%
  mutate(Number = as.numeric(str_extract(param, "(?<=\\[)\\d+(?=\\])"))) %>%
  mutate(Cov = str_extract(param, "^[^\\[]+")) %>%
  unite(model.param, model, Cov, sep = ".", remove = F) %>%
  select(c(model.param, occ.coeff.cov, Number)) %>%
  pivot_wider(names_from = model.param, values_from = occ.coeff.cov) 

# Combine occ detection with occupancy coefficients
occ.coeff <- merge(mu.occ, occ.coeff, by = "Number") %>%
  rename(model.num = Number) 

occ.coeff.final <- merge(occ.coeff, bird.model.nums, by = "model.num") %>%
  filter(model.num < 67) %>%
  arrange(taxon_rank) %>%
  select(c(common_name, code, mu.occ.dist, disturb.bb.YSF, disturb.bb.FireSev, disturb.bb.PreFire_AS, 
           disturb.b0, disturb.b.init.occ, disturb.phi,
           mu.occ.hab, habitat.bb.ShrVol, habitat.bb.CanCov, habitat.bb.RShrCov_AS, 
           habitat.bb.RCanCov_AS, habitat.b0, habitat.b.init.occ, habitat.phi))

# Find species with significant covariate relationships
spp.signif.dist.occs <- occ.coeff.final[apply(occ.coeff.final[, c(4:6)], 1, function(row) any(grepl("\\*", row))), ]
spp.signif.hab.occs <- occ.coeff.final[apply(occ.coeff.final[, c(11:14)], 1, function(row) any(grepl("\\*", row))), ]

paste(sort(occ.coeff.final$common_name), collapse = ", ")

write.csv(occ.coeff.final, "draft figures/occ-coeffs.csv")

# Summarize hyper parameter posteriors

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

out.dist <- readRDS(file = "model runs/MR_JAGS_20250701_disturb_autolog.rds")
out.hab <- readRDS(file = "model runs/MR_JAGS_20250725_habitat_autolog.rds")

# Create 90% credible interval data frames
param.dist.results <- MCMCsummary(out.dist,
                                  params = c("omega", "rho.ab",
                                             "alpha0", "sigma.a0",
                                             "beta0", "sigma.b0",
                                             
                                             "mu.phi","sigma.phi",
                                             "mu.init.occ","sigma.init.occ",
                                             
                                             "Betab.YSF","sigma.Betab.YSF",
                                             "Betab.FireSev","sigma.Betab.FireSev",
                                             "Betab.PreFire_AS","sigma.Betab.PreFire_AS",
                                             
                                             "Alphab.tod", "sigma.Alphab.tod",
                                             "Alphab.jday", "sigma.Alphab.jday", 
                                             "Alphab.jday.sq", "sigma.Alphab.jday.sq"),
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
                                            
                                            "mu.phi","sigma.phi",
                                            "mu.init.occ","sigma.init.occ",
                                            
                                            "Betab.ShrVol","sigma.Betab.ShrVol",
                                            "Betab.CanCov","sigma.Betab.CanCov",
                                            "Betab.RShrCov_AS","sigma.Betab.RShrCov_AS",
                                            "Betab.RCanCov_AS","sigma.Betab.RCanCov_AS",
                                            
                                            "Alphab.tod", "sigma.Alphab.tod",
                                            "Alphab.jday", "sigma.Alphab.jday", 
                                            "Alphab.jday.sq", "sigma.Alphab.jday.sq"),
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

param.results <- rbind(param.dist.results, param.hab.results)

# Select hyper-params
hyper.posteriors <- param.results %>% 
  rename(median = 4) %>%
  rename(lo90 = 3) %>%
  rename(hi90 = 5) %>%
  select(param, lo90, median, hi90, model) %>%
  mutate(median = round(median,3), low90 = round(lo90,3), hi90 = round(hi90,3)) %>%
  mutate(posterior.dist = paste(median, " (" , low90, ", ", hi90, ")", sep = "")) %>%
  select(param,model,posterior.dist) %>%
  pivot_wider(names_from = model, values_from = posterior.dist)

write.csv(hyper.posteriors, "draft figures/both-models_hyper-posteriors.csv")

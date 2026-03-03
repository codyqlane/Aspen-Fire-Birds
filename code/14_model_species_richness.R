# Model species richness estimated from disturbance and habitat models

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(HDInterval)
library(brms)
library(tidyverse)
library(ggplot2)
library(MCMCvis)
library(bayesplot)
library(truncnorm)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov <- read.csv("analysis data/cov.csv") 
Y.FR <- read.csv("analysis data/Y.FR.csv")

### Change these two based on which model ###
out.hab <- readRDS(file = "model runs/MR_JAGS_20250725_habitat_autolog.rds")
#out.dist <- readRDS(file = "model runs/MR_JAGS_20250701_disturb_autolog.rds")

### CHANGE THIS BASED ON WHICH MODEL YOU ARE USING ###
#out <- out.dist
out <- out.hab

guilds <- read.csv("analysis data/augmented_MR_spp_guilds.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Remove latent occupancy (u) observations from data imputation
remove_imputed <- function(u, missed) {
  for (j in 1:nrow(missed)) {
    for (t in 1:ncol(missed)) {
      if (missed[j, t] == 1) {
        u[, j, t, ] <- NA
      }
    }
  }
  return(u)
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prepare data
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov <- cov %>% arrange(survey) # Arrange covariate values in same order as site in model output

# Create species list
spp <- colnames(Y.FR)
spp <- spp[3:ncol(Y.FR)]

# Create site list
site <- unique(cov$trans.pt)

# Create covariates - make sure to scale disturbance covariates by UNIQUE year (6) or 
#                     site-specific (87) values rather than all observed values (443)

# Fire severity
fire.site <- unique(cov$fire.severity) 
fire.site <- as.data.frame(fire.site) %>%
  mutate(fire.z = as.vector(scale(fire.site))) %>% # Scale site-specific values
  rename(fire.severity = fire.site)

fire.severity <- as.data.frame(cov$fire.severity)

colnames(fire.severity)[1] <- "fire.severity"

fire.severity <- fire.severity %>%
  left_join(fire.site, by = "fire.severity") %>%
  select(fire.z)

fire.severity <- fire.severity$fire.z

# Years since Fire
years <- c(1:6)
years <- as.data.frame(years) %>%
  mutate(ysf.z = as.vector(scale(years))) # Scale by six year values

ysf <- as.data.frame(cov$YSF)

colnames(ysf)[1] <- "years"
  
ysf <- ysf %>%
  left_join(years, by = "years") %>%
  select(ysf.z)

ysf <- ysf$ysf.z

# Aspen NVC
aspenNVC.site <- cov %>%
  distinct(point.ID, aspen.NVC, .keep_all = F) %>%
  mutate(nvc.z = as.vector(scale(aspen.NVC))) # Scale distinct values

aspen.NVC <- cov %>% select(aspen.NVC, point.ID)

aspen.NVC <- aspen.NVC %>%
  left_join(aspenNVC.site, by = c("aspen.NVC", "point.ID")) %>%
  select(nvc.z)

aspen.NVC <- aspen.NVC$nvc.z

# Habitat covariates
canopy.cover <- cov$canopy.cover %>% (function(x) (x - mean(x, na.rm = T)) / sd(x, na.rm = T))

cov$sqrt.shrub.vol <- sqrt(cov$shrub.vol)
shrub.vol <- cov$sqrt.shrub.vol %>% (function(x) (x - mean(x, na.rm = T)) / sd(x, na.rm = T))

cov$AS.shrub.cat <- ifelse(cov$AS.shrub > 0, 1, 0)
aspen.shrub <- factor(cov$AS.shrub.cat, levels = c(0,1))

cov$live.aspen.canopy.cat <- ifelse(cov$live.aspen.canopy > 0, 1, 0)
aspen.canopy <- factor(cov$live.aspen.canopy.cat, levels = c(0,1))

point.ID <- factor(cov$point.ID, levels = c(1:87))

# Create missed data frame
missed <- cov %>%
  select(c(point.ID, Year.ID, survey.ID)) %>%
  pivot_wider(names_from = Year.ID, values_from = survey.ID) %>%
  select(c(2:7)) %>%
  select(order(names(.))) %>%
  mutate(across(everything(), ~if_else(is.na(.), 1, 0)))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Calculate richness by guilds and total ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

u <- out$sims.list$u

# Label dimensions
dimnames(u) <- list(
  c(1:8100), # rows are iterations x
  c(site), # columns are sites y
  c(2019:2024), # slices are years z
  c(spp)) # spp are cubes (xyz)

# Remove imputed latent occupancy (u) values replacing them with NAs
u <- remove_imputed(u, missed)

# Create site and year name lists
site.names <- as.vector(dimnames(u)[[2]])
year.names <- as.vector(dimnames(u)[[3]])

# Create list of site-year names for labeling 3d array
surveys <- as.vector(t(outer(site.names, year.names, paste, sep = "-")))

# Condense into site x years
u <- aperm(u, c(1,3,2,4)) # swap site and year dimensions so R fills year columns first when creating 3d array

# Create 3D array (iter x year-site x spp)
u <- array(u, dim = c(dim(u)[[1]], dim(u)[[3]]*dim(u)[[2]], dim(u)[[4]])) 

# Lable dimensions of new 3D array
dimnames(u) <- list(
  c(1:8100),
  surveys,
  spp)

na_mask <- is.na(u) # label each array value as TRUE if NA
na_cols <- apply(na_mask, 2, all) # label as TRUE columns for which all vals are NAs
u <- u[, !na_cols, ,drop = F] # drop missed surveys 

# Species richness
rich_draws <- apply(u, c(1,2), sum)
rich_mn <- apply(rich_draws, 2, mean)
rich_md <- apply(rich_draws, 2, median)
rich_sd <- apply(rich_draws, 2, sd)
rich_quant <- apply(rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
rich_max <- apply(rich_draws, 2, max)
rich_min <- apply(rich_draws, 2, min)

# Separate out guilds
spp.df <- as.data.frame(spp)
spp.df <- spp.df %>%
  mutate(model.list = c(1:dim(u)[[3]]))

colnames(spp.df) <- c("BirdCode","model.list")
spp.guilds <- merge(spp.df, guilds, by = "BirdCode")

spp.guilds <- spp.guilds %>%
  select(c("BirdCode", "Foraging.Guild", "Nesting.Guild"))

# Create list of species in each guild
# Nesting Guilds
cavity.p <- filter(spp.guilds, Nesting.Guild %in% "Cp") %>% 
  pull(BirdCode)

cavity.s <- filter(spp.guilds, Nesting.Guild %in% "Cs") %>% 
  pull(BirdCode)

canopy <- filter(spp.guilds, Nesting.Guild %in% c("CA")) %>% 
  pull(BirdCode)

ground <- filter(spp.guilds, Nesting.Guild %in% "GR") %>% 
  pull(BirdCode)

shrub <- filter(spp.guilds, Nesting.Guild %in% "SH") %>% 
  pull(BirdCode)

# Foraging Guilds
gr.insect <- filter(spp.guilds, Foraging.Guild %in% "GI") %>%
  pull(BirdCode)

bark.insect <- filter(spp.guilds, Foraging.Guild %in% "BI") %>%
  pull(BirdCode)

air.insect <- filter(spp.guilds, Foraging.Guild %in% "AI") %>%
  pull(BirdCode)

foliage.insect <- filter(spp.guilds, Foraging.Guild %in% "FI") %>%
  pull(BirdCode)

# Calculate Nesting Guild Richness Distributions
# Secondary Cavity Nesters
cavitys_rich_draws <- u[,,cavity.s] %>% 
  apply(c(1,2), sum)
cavitys_rich_mn <- apply(cavitys_rich_draws, 2, mean)
cavitys_rich_md <- apply(cavitys_rich_draws, 2, median)
cavitys_rich_sd <- apply(cavitys_rich_draws, 2, sd)
cavitys_rich_quant <- apply(cavitys_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
cavitys_rich_max <- apply(cavitys_rich_draws, 2, max)
cavitys_rich_min <- apply(cavitys_rich_draws, 2, min)

# Primary Cavity Nesters
cavityp_rich_draws <- u[,,cavity.p] %>% 
  apply(c(1,2), sum)
cavityp_rich_mn <- apply(cavityp_rich_draws, 2, mean)
cavityp_rich_md <- apply(cavityp_rich_draws, 2, median)
cavityp_rich_sd <- apply(cavityp_rich_draws, 2, sd)
cavityp_rich_quant <- apply(cavityp_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
cavityp_rich_max <- apply(cavityp_rich_draws, 2, max)
cavityp_rich_min <- apply(cavityp_rich_draws, 2, min)

# Canopy Nesters
canopy_rich_draws <- u[,,canopy] %>% 
  apply(c(1,2), sum)
canopy_rich_mn <- apply(canopy_rich_draws, 2, mean)
canopy_rich_md <- apply(canopy_rich_draws, 2, median)
canopy_rich_sd <- apply(canopy_rich_draws, 2, sd)
canopy_rich_quant <- apply(canopy_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
canopy_rich_max <- apply(canopy_rich_draws, 2, max)
canopy_rich_min <- apply(canopy_rich_draws, 2, min)

# Shrub Nesters
shrub_rich_draws <- u[,,shrub] %>% 
  apply(c(1,2), sum)
shrub_rich_mn <- apply(shrub_rich_draws, 2, mean)
shrub_rich_md <- apply(shrub_rich_draws, 2, median)
shrub_rich_sd <- apply(shrub_rich_draws, 2, sd)
shrub_rich_quant <- apply(shrub_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
shrub_rich_max <- apply(shrub_rich_draws, 2, max)
shrub_rich_min <- apply(shrub_rich_draws, 2, min)

# Ground Nesters
ground_rich_draws <- u[,,ground] %>% 
  apply(c(1,2), sum)
ground_rich_mn <- apply(ground_rich_draws, 2, mean)
ground_rich_md <- apply(ground_rich_draws, 2, median)
ground_rich_sd <- apply(ground_rich_draws, 2, sd)
ground_rich_quant <- apply(ground_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
ground_rich_max <- apply(ground_rich_draws, 2, max)
ground_rich_min <- apply(ground_rich_draws, 2, min)

# Foraging Guilds
# Ground Insectivore
gr.insect_rich_draws <- u[,,gr.insect] %>% 
  apply(c(1,2), sum)
gr.insect_rich_mn <- apply(gr.insect_rich_draws, 2, mean)
gr.insect_rich_md <- apply(gr.insect_rich_draws, 2, median)
gr.insect_rich_sd <- apply(gr.insect_rich_draws, 2, sd)
gr.insect_rich_quant <- apply(gr.insect_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
gr.insect_rich_max <- apply(gr.insect_rich_draws, 2, max)
gr.insect_rich_min <- apply(gr.insect_rich_draws, 2, min)

# Bark Insectivore
bark.insect_rich_draws <- u[,,bark.insect] %>% 
  apply(c(1,2), sum)
bark.insect_rich_mn <- apply(bark.insect_rich_draws, 2, mean)
bark.insect_rich_md <- apply(bark.insect_rich_draws, 2, median)
bark.insect_rich_sd <- apply(bark.insect_rich_draws, 2, sd)
bark.insect_rich_quant <- apply(bark.insect_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
bark.insect_rich_max <- apply(bark.insect_rich_draws, 2, max)
bark.insect_rich_min <- apply(bark.insect_rich_draws, 2, min)

# Aerial Insectivores
air.insect_rich_draws <- u[,,air.insect] %>% 
  apply(c(1,2), sum)
air.insect_rich_mn <- apply(air.insect_rich_draws, 2, mean)
air.insect_rich_md <- apply(air.insect_rich_draws, 2, median)
air.insect_rich_sd <- apply(air.insect_rich_draws, 2, sd)
air.insect_rich_quant <- apply(air.insect_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
air.insect_rich_max <- apply(air.insect_rich_draws, 2, max)
air.insect_rich_min <- apply(air.insect_rich_draws, 2, min)

# Foliage Insectivores
foliage.insect_rich_draws <- u[,,foliage.insect] %>% 
  apply(c(1,2), sum)
foliage.insect_rich_mn <- apply(foliage.insect_rich_draws, 2, mean)
foliage.insect_rich_md <- apply(foliage.insect_rich_draws, 2, median)
foliage.insect_rich_sd <- apply(foliage.insect_rich_draws, 2, sd)
foliage.insect_rich_quant <- apply(foliage.insect_rich_draws, 2, quantile, probs = c(0.025, 0.05, 0.1, 0.9, 0.95, 0.975))
foliage.insect_rich_max <- apply(foliage.insect_rich_draws, 2, max)
foliage.insect_rich_min <- apply(foliage.insect_rich_draws, 2, min)

# Create data frame for running models
d <- data.frame(rich_mn, rich_md, rich_sd, 
                rich_lo95 = rich_quant[1,], rich_lo90 = rich_quant[2,],
                rich_lo80 = rich_quant[3,], rich_hi80 = rich_quant[4,],
                rich_hi90 = rich_quant[5,], rich_hi95 = rich_quant[6,],
                rich_max, rich_min,
                
                cavitys_rich_mn, cavitys_rich_md, cavitys_rich_sd, 
                cavitys_rich_lo95 = cavitys_rich_quant[1,], cavitys_rich_lo90 = cavitys_rich_quant[2,],
                cavitys_rich_lo80 = cavitys_rich_quant[3,], cavitys_rich_hi80 = cavitys_rich_quant[4,],
                cavitys_rich_hi90 = cavitys_rich_quant[5,], cavitys_rich_hi95 = cavitys_rich_quant[6,],
                cavitys_rich_max, cavitys_rich_min, 
                
                cavityp_rich_mn, cavityp_rich_md, cavityp_rich_sd, 
                cavityp_rich_lo95 = cavityp_rich_quant[1,], cavityp_rich_lo90 = cavityp_rich_quant[2,],
                cavityp_rich_lo80 = cavityp_rich_quant[3,], cavityp_rich_hi80 = cavityp_rich_quant[4,],
                cavityp_rich_hi90 = cavityp_rich_quant[5,], cavityp_rich_hi95 = cavityp_rich_quant[6,],
                cavityp_rich_max, cavityp_rich_min, 
                
                canopy_rich_mn, canopy_rich_md, canopy_rich_sd, 
                canopy_rich_lo95 = canopy_rich_quant[1,], canopy_rich_lo90 = canopy_rich_quant[2,],
                canopy_rich_lo80 = canopy_rich_quant[3,], canopy_rich_hi80 = canopy_rich_quant[4,],
                canopy_rich_hi90 = canopy_rich_quant[5,], canopy_rich_hi95 = canopy_rich_quant[6,],
                canopy_rich_max, canopy_rich_min, 
                
                shrub_rich_mn, shrub_rich_md, shrub_rich_sd, 
                shrub_rich_lo95 = shrub_rich_quant[1,], shrub_rich_lo90 = shrub_rich_quant[2,],
                shrub_rich_lo80 = shrub_rich_quant[3,], shrub_rich_hi80 = shrub_rich_quant[4,],
                shrub_rich_hi90 = shrub_rich_quant[5,], shrub_rich_hi95 = shrub_rich_quant[6,],
                shrub_rich_max, shrub_rich_min,
                
                ground_rich_mn, ground_rich_md, ground_rich_sd, 
                ground_rich_lo95 = ground_rich_quant[1,], ground_rich_lo90 = ground_rich_quant[2,],
                ground_rich_lo80 = ground_rich_quant[3,], ground_rich_hi80 = ground_rich_quant[4,],
                ground_rich_hi90 = ground_rich_quant[5,], ground_rich_hi95 = ground_rich_quant[6,],
                ground_rich_max, ground_rich_min,
                
                gr.insect_rich_mn, gr.insect_rich_md, gr.insect_rich_sd, 
                gr.insect_rich_lo95 = gr.insect_rich_quant[1,], gr.insect_rich_lo90 = gr.insect_rich_quant[2,],
                gr.insect_rich_lo80 = gr.insect_rich_quant[3,], gr.insect_rich_hi80 = gr.insect_rich_quant[4,],
                gr.insect_rich_hi90 = gr.insect_rich_quant[5,], gr.insect_rich_hi95 = gr.insect_rich_quant[6,],
                gr.insect_rich_max, gr.insect_rich_min,
                
                bark.insect_rich_mn, bark.insect_rich_md, bark.insect_rich_sd, 
                bark.insect_rich_lo95 = bark.insect_rich_quant[1,], bark.insect_rich_lo90 = bark.insect_rich_quant[2,],
                bark.insect_rich_lo80 = bark.insect_rich_quant[3,], bark.insect_rich_hi80 = bark.insect_rich_quant[4,],
                bark.insect_rich_hi90 = bark.insect_rich_quant[5,], bark.insect_rich_hi95 = bark.insect_rich_quant[6,],
                bark.insect_rich_max, bark.insect_rich_min,
                
                air.insect_rich_mn, air.insect_rich_md, air.insect_rich_sd, 
                air.insect_rich_lo95 = air.insect_rich_quant[1,], air.insect_rich_lo90 = air.insect_rich_quant[2,],
                air.insect_rich_lo80 = air.insect_rich_quant[3,], air.insect_rich_hi80 = air.insect_rich_quant[4,],
                air.insect_rich_hi90 = air.insect_rich_quant[5,], air.insect_rich_hi95 = air.insect_rich_quant[6,],
                air.insect_rich_max, air.insect_rich_min,
                
                foliage.insect_rich_mn, foliage.insect_rich_md, foliage.insect_rich_sd, 
                foliage.insect_rich_lo95 = foliage.insect_rich_quant[1,], foliage.insect_rich_lo90 = foliage.insect_rich_quant[2,],
                foliage.insect_rich_lo80 = foliage.insect_rich_quant[3,], foliage.insect_rich_hi80 = foliage.insect_rich_quant[4,],
                foliage.insect_rich_hi90 = foliage.insect_rich_quant[5,], foliage.insect_rich_hi95 = foliage.insect_rich_quant[6,],
                foliage.insect_rich_max, foliage.insect_rich_min,
                
                shrub.vol, aspen.shrub, fire.severity, 
                ysf, aspen.NVC, aspen.canopy, canopy.cover,
                point.ID) 

### CHOOSE BASED ON WHICH MODEL YOU USED ###
write.csv(d, "derived data/derived_rich_habitat.csv")

#write.csv(d, "derived data/derived_rich_disturb.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Model richness with disturbance covariates ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

### CHOOSE BASED ON WHICH MODEL YOU USED ###
#d.dist <- read.csv("derived data/derived_rich_disturb.csv")

d.hab <- read.csv("derived data/derived_rich_habitat.csv")

### CHOOSE BASED ON WHICH MODEL YOU USED ###
#d <- d.dist 
d <- d.hab

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Disturbance Models ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Total Species Richness
m_rich <- brm(rich_mn | se(rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
              data = d, family = gaussian(link = "log"),
              prior = c(set_prior("normal(2,1)", class = "Intercept"),
                        set_prior("normal(0,1)", class = "b"),
                        set_prior("normal(0,1)", lb = 0, class = "sigma"),
                        set_prior("normal(0,1)", lb = 0, class = "sd")),     # group-level SD (random effect)
              chains = 3, cores = 3, iter = 3000)

# Secondary Cavity Nester Richness
m_rich_cavitys <- brm(cavitys_rich_mn | se(cavitys_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                      family = gaussian(link = "log"),
                      prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                set_prior("normal(0,1)", class = "b"),
                                set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                set_prior("normal(0,1)", lb = 0, class = "sd")),
                      data = d, chains = 3, cores = 3, iter = 3000)

# Primary Cavity Nester Richness
m_rich_cavityp <- brm(cavityp_rich_mn | se(cavityp_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                      family = gaussian(link = "log"),
                      prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                set_prior("normal(0,1)", class = "b"),
                                set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                set_prior("normal(0,1)", lb = 0, class = "sd")),
                      control = list(adapt_delta = 0.95), 
                      data = d, chains = 3, cores = 3, iter = 3000)

# Canopy Cup Nester Richness
m_rich_canopy <- brm(canopy_rich_mn | se(canopy_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                     family = gaussian(link = "log"),
                     prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                               set_prior("normal(0,1)", class = "b"),
                               set_prior("normal(0,1)", lb = 0, class = "sigma"),
                               set_prior("normal(0,1)", lb = 0, class = "sd")),
                     data = d, chains = 3, cores = 3, iter = 3000)

# Shrub Cup Nester Richness
m_rich_shrub <- brm(shrub_rich_mn | se(shrub_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                    family = gaussian(link = "log"),
                    prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                              set_prior("normal(0,1)", class = "b"),
                              set_prior("normal(0,1)", lb = 0, class = "sigma"),
                              set_prior("normal(0,1)", lb = 0, class = "sd")),
                    data = d, chains = 3, cores = 3, iter = 3000)

# Ground Nester Richness
m_rich_ground <- brm(ground_rich_mn | se(ground_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                     family = gaussian(link = "log"),
                     prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                               set_prior("normal(0,1)", class = "b"),
                               set_prior("normal(0,1)", lb = 0, class = "sigma"),
                               set_prior("normal(0,1)", lb = 0, class = "sd")),
                     data = d, chains = 3, cores = 3, iter = 3000)

# Ground Insectivore Richness
m_rich_gr.insect <- brm(gr.insect_rich_mn | se(gr.insect_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                        family = gaussian(link = "log"),
                        prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                  set_prior("normal(0,1)", class = "b"),
                                  set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                  set_prior("normal(0,1)", lb = 0, class = "sd")),
                        data = d, chains = 3, cores = 3, iter = 3000)

# Bark Insectivore Richness
m_rich_bark.insect <- brm(bark.insect_rich_mn | se(bark.insect_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                          family = gaussian(link = "log"),
                          prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                    set_prior("normal(0,1)", class = "b"),
                                    set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                    set_prior("normal(0,1)", lb = 0, class = "sd")),
                          data = d, chains = 3, cores = 3, iter = 3000)

# Aerial Insectivore Richness
m_rich_air.insect <- brm(air.insect_rich_mn | se(air.insect_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                         family = gaussian(link = "log"),
                         prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                   set_prior("normal(0,1)", class = "b"),
                                   set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                   set_prior("normal(0,1)", lb = 0, class = "sd")),
                         data = d, chains = 3, cores = 3, iter = 3000)

# Foliage Insectivore Richness
m_rich_foliage.insect <- brm(foliage.insect_rich_mn | se(foliage.insect_rich_sd, sigma = TRUE) ~ fire.severity * aspen.NVC + ysf * aspen.NVC + (1|point.ID), 
                             family = gaussian(link = "log"),
                             prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                       set_prior("normal(0,1)", class = "b"),
                                       set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                       set_prior("normal(0,1)", lb = 0, class = "sd")),
                             data = d, chains = 3, cores = 3, iter = 3000)

models <- list(m_rich = m_rich, m_rich_air.insect = m_rich_air.insect, 
               m_rich_bark.insect = m_rich_bark.insect, 
               m_rich_foliage.insect = m_rich_foliage.insect,
               m_rich_gr.insect = m_rich_gr.insect, m_rich_canopy = m_rich_canopy, 
               m_rich_ground = m_rich_ground, m_rich_shrub = m_rich_shrub,
               m_rich_cavityp = m_rich_cavityp, m_rich_cavitys = m_rich_cavitys)

save(models, file = "model runs/richness_models_disturb.RData")

# Check traceplots

# Extract posterior samples from brms model
posterior.samples <- as_draws_array(as_draws(models["m_rich"]))

# Rearrange dimensions for compatibility with MCMCtrace
posterior.samples <- aperm(posterior.samples, c(1, 3, 2))

# Convert to an mcmc.list object
mcmc_list <- lapply(1:dim(posterior.samples)[3], function(chain) {
  mcmc(as.matrix(posterior.samples[, , chain]))
})

mcmc_list <- as.mcmc.list(mcmc_list)

iter <- 3 * 3000 - 1500

# Define prior samples
prior_samples <- cbind(
  b_Intercept = rnorm(iter, 2, 1),  
  b_shrub.vol = rnorm(iter, mean = 0, sd = 1),  
  b_aspen.shrub = rnorm(iter, mean = 0, sd = 1),
  b_aspen.canopy = rnorm(iter, mean = 0, sd = 1), 
  sigma = rtruncnorm(iter, a = 0, mean = 0, sd = 1),
  sd = rtruncnorm(iter, a = 0, mean = 0, sd = 1)
)

# Generate trace plots ### DOUBLE CHECK THESE COVARIATE COEFFICIENT NAMES ###
MCMCtrace(
  object = mcmc_list,
  params = c("b_Intercept", "b_fire.severity", "b_aspen.NVC", "b_ysf", "b_ysf_aspen.NVC", "b_fire.severity_aspen.NVC", "b_sigma"),  
  priors = prior_samples,
  ISB = TRUE,  
  pdf = TRUE,   
  ind = TRUE,
  Rhat = TRUE,
  n.eff = TRUE, 
  post_zm = F,
  filename = "trace_BRMS_richbarkinsecthab_norm2.1",
)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Habitat Models ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Total Species Richness
m_rich <- brm(rich_mn | se(rich_sd, sigma = TRUE) ~ 
                shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
              data = d, family = gaussian(link = "log"),
              prior = c(set_prior("normal(2,1)", class = "Intercept"),
                        set_prior("normal(0,1)", class = "b"),
                        set_prior("normal(0,1)", lb = 0, class = "sigma"),
                        set_prior("normal(0,1)", lb = 0, class = "sd")),     # group-level SD (random effect)
              chains = 3, cores = 3, iter = 3000)

# Secondary Cavity Nester Richness
m_rich_cavitys <- brm(cavitys_rich_mn | se(cavitys_rich_sd, sigma = TRUE) ~ 
                        shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                      family = gaussian(link = "log"),
                      prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                set_prior("normal(0,1)", class = "b"),
                                set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                set_prior("normal(0,1)", lb = 0, class = "sd")),
                      data = d, chains = 3, cores = 3, iter = 3000)

# Primary Cavity Nester Richness
m_rich_cavityp <- brm(cavityp_rich_mn | se(cavityp_rich_sd, sigma = TRUE) ~ 
                        shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                      family = gaussian(link = "log"),
                      prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                set_prior("normal(0,1)", class = "b"),
                                set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                set_prior("normal(0,1)", lb = 0, class = "sd")),
                      control = list(adapt_delta = 0.95), 
                      data = d, chains = 3, cores = 3, iter = 3000)

# Canopy Cup Nester Richness
m_rich_canopy <- brm(canopy_rich_mn | se(canopy_rich_sd, sigma = TRUE) ~ 
                       shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                     family = gaussian(link = "log"),
                     prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                               set_prior("normal(0,1)", class = "b"),
                               set_prior("normal(0,1)", lb = 0, class = "sigma"),
                               set_prior("normal(0,1)", lb = 0, class = "sd")),
                     data = d, chains = 3, cores = 3, iter = 3000)

# Shrub Cup Nester Richness
m_rich_shrub <- brm(shrub_rich_mn | se(shrub_rich_sd, sigma = TRUE) ~ 
                      shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID), 
                    family = gaussian(link = "log"),
                    prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                              set_prior("normal(0,1)", class = "b"),
                              set_prior("normal(0,1)", lb = 0, class = "sigma"),
                              set_prior("normal(0,1)", lb = 0, class = "sd")),
                    data = d, chains = 3, cores = 3, iter = 3000)

# Ground Nester Richness
m_rich_ground <- brm(ground_rich_mn | se(ground_rich_sd, sigma = TRUE) ~ 
                       shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                     family = gaussian(link = "log"),
                     prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                               set_prior("normal(0,1)", class = "b"),
                               set_prior("normal(0,1)", lb = 0, class = "sigma"),
                               set_prior("normal(0,1)", lb = 0, class = "sd")),
                     data = d, chains = 3, cores = 3, iter = 3000)

# Ground Insectivore Richness
m_rich_gr.insect <- brm(gr.insect_rich_mn | se(gr.insect_rich_sd, sigma = TRUE) ~ 
                          shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                        family = gaussian(link = "log"),
                        prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                  set_prior("normal(0,1)", class = "b"),
                                  set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                  set_prior("normal(0,1)", lb = 0, class = "sd")),
                        data = d, chains = 3, cores = 3, iter = 3000,
                        control = list(adapt_delta = 0.95))

# Bark Insectivore Richness
m_rich_bark.insect <- brm(bark.insect_rich_mn | se(bark.insect_rich_sd, sigma = TRUE) ~ 
                            shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                          family = gaussian(link = "log"),
                          prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                    set_prior("normal(0,1)", class = "b"),
                                    set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                    set_prior("normal(0,1)", lb = 0, class = "sd")),
                          data = d, chains = 3, cores = 3, iter = 3000)

# Aerial Insectivore Richness
m_rich_air.insect <- brm(air.insect_rich_mn | se(air.insect_rich_sd, sigma = TRUE) ~ 
                           shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                         family = gaussian(link = "log"),
                         prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                   set_prior("normal(0,1)", class = "b"),
                                   set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                   set_prior("normal(0,1)", lb = 0, class = "sd")),
                         data = d, chains = 3, cores = 3, iter = 3000)

# Foliage Insectivore Richness
m_rich_foliage.insect <- brm(foliage.insect_rich_mn | se(foliage.insect_rich_sd, sigma = TRUE) ~ 
                               shrub.vol + aspen.shrub + aspen.canopy + canopy.cover + (1|point.ID),
                             family = gaussian(link = "log"),
                             prior = c(set_prior("normal(1,1.25)", class = "Intercept"),
                                       set_prior("normal(0,1)", class = "b"),
                                       set_prior("normal(0,1)", lb = 0, class = "sigma"),
                                       set_prior("normal(0,1)", lb = 0, class = "sd")),
                             data = d, chains = 3, cores = 3, iter = 3000)

models <- list(m_rich = m_rich, m_rich_air.insect = m_rich_air.insect, 
               m_rich_bark.insect = m_rich_bark.insect, 
               m_rich_foliage.insect = m_rich_foliage.insect,
               m_rich_gr.insect = m_rich_gr.insect, m_rich_canopy = m_rich_canopy, 
               m_rich_ground = m_rich_ground, m_rich_shrub = m_rich_shrub,
               m_rich_cavityp = m_rich_cavityp, m_rich_cavitys = m_rich_cavitys)

save(models, file = "model runs/richness_models_habitat.RData")

# Check traceplots

# Extract posterior samples from brms model
posterior.samples <- as_draws_array(as_draws(models["m_rich"]))

# Rearrange dimensions for compatibility with MCMCtrace
posterior.samples <- aperm(posterior.samples, c(1, 3, 2))

# Convert to an mcmc.list object
mcmc_list <- lapply(1:dim(posterior.samples)[3], function(chain) {
  mcmc(as.matrix(posterior.samples[, , chain]))
})

mcmc_list <- as.mcmc.list(mcmc_list)

iter <- 3 * 3000 - 1500

# Define prior samples
prior_samples <- cbind(
  b_Intercept = rnorm(iter, 2, 1),  
  b_shrub.vol = rnorm(iter, mean = 0, sd = 1),  
  b_aspen.shrub = rnorm(iter, mean = 0, sd = 1),
  b_aspen.canopy = rnorm(iter, mean = 0, sd = 1), 
  sigma = rtruncnorm(iter, a = 0, mean = 0, sd = 1),
  sd = rtruncnorm(iter, a = 0, mean = 0, sd = 1)
)

# Generate trace plots
MCMCtrace(
  object = mcmc_list,
  params = c("b_Intercept", "b_shrub.vol", "b_aspen.shrub", "b_aspen.canopy", "sigma"),  
  priors = prior_samples,
  ISB = TRUE,  
  pdf = TRUE,   
  ind = TRUE,
  Rhat = TRUE,
  n.eff = TRUE, 
  post_zm = F,
  filename = "trace_BRMS_richbarkinsecthab_norm2.1",
)

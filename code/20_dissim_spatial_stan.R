# Create between site, within-year dissim .rds file
# Model spatial dissimilarity

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Install packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(sf)
library(rstan)
library(tidyverse)
library(coda)
library(posterior)
library(MCMCvis)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Generate pairwise combinations
generate_pairwise_combinations <- function(surveys) {
  combn(surveys, 2, FUN = paste, collapse = "_") # Generate all pairwise combinations
}

# Removes everything after the last hyphen
extract_prefix <- function(x) {
  sub("-[^-]+$", "", x)  
}

# EXtract everything after last hyphen
extract_suffix <- function(x) {
  as.numeric(sub(".*-(\\d+)$", "\\1", x)) 
}

# Calculate mean, median, sd, 90% and 95% quantiles of distance for each survey-survey pair
dist.stat <- function(mat) {
  mean.dis <- apply(mat, 2, mean)
  sd.dis <- apply(mat, 2, sd)
  median.dis <- apply(mat, 2, median)
  quantile.dis <- apply(mat, 2, quantile, probs = c(0.05, 0.95))
  
  quantile.dis <- t(quantile.dis)
  
  summ.dist <- data.frame(
    mean = mean.dis,
    sd = sd.dis,
    median = median.dis,
    perc5 = quantile.dis[,1],
    perc95 = quantile.dis[,2]
  ) 
  return(summ.dist)
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

load("derived data/dissim_intrayear_and_intrasite2019to24.RData")
cov <- read.csv("analysis data/cov.csv")
Y.FR <- read.csv("analysis data/Y.FR.csv")
site.coords <- read.csv("GIS data/2019_transect_locations.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prep covariate distance data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create site NVC data frame
cov.dissim <- cov %>% 
  arrange(survey) %>%
  select(c(survey, aspen.NVC, trans.pt, Year)) %>%
  rename(site = trans.pt, year = Year) %>%
  distinct(site, .keep_all = T) %>%
  select(-c(survey, year))

# Create site coordinate data frame
survey.site.coords <- site.coords %>% # Filter site coordinates list to sites that are in the analysis
  filter(TransectNum %in% cov.dissim$site) %>%
  rename(site = TransectNum)

cov.dissim <- merge(cov.dissim, survey.site.coords, by = "site") # Merge site coordinate with covariate data frame

site.pairs <- apply(combn(cov.dissim$site, 2), 2, paste, collapse = "_") # Create site-pair list

split.pairs <- strsplit(site.pairs, "_") # Create list of split site pairs

# Extract the first and second elements of above list into separate vectors
site1 <- sapply(split.pairs, `[`, 1)
site2 <- sapply(split.pairs, `[`, 2) 

# Downsize site ID data frame
site.df <- cov %>%
  arrange(survey) %>%
  select(trans.pt, point.ID) %>%
  rename(sites = trans.pt, site.ids = point.ID) %>%
  distinct(sites, .keep_all = T)

# Create data frames of site and site IDs for each pair of sites
site1.df <- data.frame(site1.name = site1) %>%
  rename(sites = site1.name) %>%
  left_join(site.df, by ="sites")

site2.df <- data.frame(site2.name = site2) %>%
  rename(sites = site2.name) %>%
  left_join(site.df, by = "sites")

# Calculate UTM coords for all 87 sites
coords <- cov.dissim[, c("site", "Lat", "Long")]
coords.sf <- st_as_sf(coords, coords = c("Long", "Lat"), crs = 4326)
coords.utm <- st_transform(coords.sf, crs = 32612) 
coords.utm <- st_coordinates(coords.utm)

# Calculate distances objects for geographic and aspen difference
geo.dist <- dist(coords.utm)
geo.mat <- as.matrix(geo.dist)
rownames(geo.mat) <- coords$site
colnames(geo.mat) <- coords$site

nvc.dist <- dist(cov.dissim$aspen.NVC)
nvc.mat <- as.matrix(nvc.dist)
rownames(nvc.mat) <- cov.dissim$site
colnames(nvc.mat) <- cov.dissim$site

# Create geographic distance z-standardized covariate
geo.dist.mu <- mean(geo.dist)
geo.dist.sd <- sd(geo.dist)
geo.dist.z <- (geo.dist - geo.dist.mu) / geo.dist.sd
geo.dist.z.vec <- as.vector(geo.dist.z)

# Create pre-fire aspen cover difference z-standardized covariate
nvc.dist.mu <- mean(nvc.dist)
nvc.dist.sd <- sd(nvc.dist)
nvc.dist.z <- (nvc.dist - nvc.dist.mu) / nvc.dist.sd
nvc.dist.z.vec <- as.vector(nvc.dist.z)

# Collate site distance into df
site.dist <- data.frame(            
  site1 = site1,
  site2 = site2,
  site.pair = site.pairs,
  site1ID = site1.df$site.ids,
  site2ID = site2.df$site.ids,
  geo_dist = geo.dist.z.vec,        
  nvc_diff = nvc.dist.z.vec    
)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prep dissim data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create survey ID vector
surveys <- Y.FR$survey

# Create list of pairs
survey.pairs <- as.vector(generate_pairwise_combinations(surveys)) 

# Create list of pairs to remove from betapair matrices
survey.pairs.df <- as.data.frame(survey.pairs) %>%
  separate(survey.pairs, into = c("survey1", "survey2"), sep = "_", remove = F) %>%
  mutate(site1 = extract_prefix(survey1),
         site2 = extract_prefix(survey2),
         site1.yr = extract_suffix(survey1),
         site2.yr = extract_suffix(survey2),
         keep.pair = ifelse(site1.yr == site2.yr | site1 == site2, 1, 0))

# Create index list of intrayear pairs to keep
survey.pairs.intrayear <- survey.pairs.df %>%
  filter(keep.pair == 1) %>%
  mutate(keep.pair.intrayear = ifelse(site1.yr == site2.yr, 1, 0))

# Filter matrix to pairs that are within the same year
year.dist <- lapply(iter.dist, function(mat) {
  keep <- survey.pairs.intrayear$keep.pair.intrayear == 1
  mat[, keep, drop = FALSE]  # Filter columns where the condition is TRUE
})

year.dist.summ <- lapply(year.dist, function(mat) dist.stat(mat))

year.dist.final <- lapply(year.dist.summ, function(df) {
  df$survey.pair <- rownames(df)
  df <- df %>%
    mutate(year = extract_suffix(survey.pair)) %>%
    mutate(year.z = as.vector(scale(year - 2018))) %>%
    separate(survey.pair, into = c("survey1", "survey2"), sep = "_") %>%
    mutate(survey1 = extract_prefix(survey1),
           survey2 = extract_prefix(survey2)) %>%
    unite(site.pair, survey1, survey2, sep = "_") %>%
    left_join(site.dist, by = "site.pair")
  return(df)
})

saveRDS(year.dist.final, "derived data/intersite_dissim.rds")

# Create data lists for running models
jacc.data <- list(
  sites = length(unique(c(year.dist.final[[1]]$site1, 
                          year.dist.final[[1]]$site2))), # Number of unique sites
  pairs = nrow(year.dist.final[[1]]),                    # Number of pairs 
  
  site1_ID = year.dist.final[[1]]$site1ID,               # Site 1 indices
  site2_ID = year.dist.final[[1]]$site2ID,               # Site 2 indices
    
  geo_dist = year.dist.final[[1]]$geo_dist,              # Geo dist z 
  nvc_diff = year.dist.final[[1]]$nvc_diff,              # NVC diff z
  ysf = year.dist.final[[1]]$year.z,                     # year z
  dissim = year.dist.final[[1]]$mean,                    # Dissim values mu
  sd_dissim = year.dist.final[[1]]$sd                    # Dissim values sd
)

turn.data <- list(
  sites = length(unique(c(year.dist.final[[1]]$site1, 
                          year.dist.final[[1]]$site2))), # Number of unique sites
  pairs = nrow(year.dist.final[[1]]),                    # Number of pairs 
  
  site1_ID = year.dist.final[[1]]$site1ID,               # Site 1 indices
  site2_ID = year.dist.final[[1]]$site2ID,               # Site 2 indices
  
  geo_dist = year.dist.final[[1]]$geo_dist,              # Geo dist z 
  nvc_diff = year.dist.final[[1]]$nvc_diff,              # NVC diff z
  ysf = year.dist.final[[1]]$year.z,                     # year z
  dissim = year.dist.final[[2]]$mean,                    # Dissim values mu
  sd_dissim = year.dist.final[[2]]$sd                    # Dissim values sd
)

nest.data <- list(
  sites = length(unique(c(year.dist.final[[1]]$site1, 
                          year.dist.final[[1]]$site2))), # Number of unique sites
  pairs = nrow(year.dist.final[[1]]),                    # Number of pairs 
  
  site1_ID = year.dist.final[[1]]$site1ID,               # Site 1 indices
  site2_ID = year.dist.final[[1]]$site2ID,               # Site 2 indices
  
  geo_dist = year.dist.final[[1]]$geo_dist,              # Geo dist z 
  nvc_diff = year.dist.final[[1]]$nvc_diff,              # NVC diff z
  ysf = year.dist.final[[1]]$year.z,                     # year z
  dissim = year.dist.final[[3]]$mean,                    # Dissim values mu
  sd_dissim = year.dist.final[[3]]$sd                    # Dissim values sd
)

site.count <- length(unique(c(year.dist.final[[1]]$site1, 
                year.dist.final[[1]]$site2)))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Run models ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

stan_model_file <- "models/spatial_dissim_FINAL.stan"

ni <- 8000
nb <- 2000
nc <- 3
nt <- 1

init_fun <- function() {
  list(
    alpha_mu = rlogis(1, 0, 1),      # Small variation around 0
    geo_dist_b = rnorm(1, 0, 1),
    geo_dist_sq_b = rnorm(1, 0, 1),
    nvc_diff_b = rnorm(1, 0, 1),
    ysf_b = rnorm(1, 0, 1),
    ysf_x_nvc_b = rnorm(1, 0, 1),
    sigma = rgamma(1,1,1),           # Ensure positivity
    sigma_site = rgamma(1,1,1),
    sigma_site_nc = rnorm(site.count, 0, 1)
  )
}

monitor_params <- c(
  "alpha_mu",
  "geo_dist_b", "geo_dist_sq_b", "nvc_diff_b", "ysf_b", "ysf_x_nvc_b",
  "sigma", "sigma_site",
  "alpha_site"  # optional: only if you want random effects
)


# Nestedness model
st.time <- Sys.time()
print(st.time)
nest.dissim <- stan(file = stan_model_file, 
                          data = nest.data,
                          chains = nc, iter = ni, warmup = nb, thin = nt, cores = nc,
                          open_progress = FALSE, control = list(adapt_delta = 0.95, max_treedepth = 12),
                          pars = monitor_params, init = rep(list(init_fun()), nc))  
end.time <- Sys.time()
run.time <- end.time - st.time
run.time
rm(st.time,end.time)

saveRDS(nest.dissim, file="model runs/intersite_nestedness_stan.rds")

# Turnover model
st.time <- Sys.time()
print(st.time)
turn.dissim <- stan(file = stan_model_file, 
                    data = turn.data,
                    chains = nc, iter = ni, warmup = nb, thin = nt, cores = nc,
                    open_progress = FALSE, control = list(adapt_delta = 0.95, max_treedepth = 12),
                    pars = monitor_params, init = rep(list(init_fun()), nc))  
end.time <- Sys.time()
run.time <- end.time - st.time
run.time
rm(st.time,end.time)

summary(turn.dissim)$summary[1:8,]
min(summary(turn.dissim)$summary[, "n_eff"])
max(summary(turn.dissim)$summary[, "Rhat"])

saveRDS(turn.dissim, file="model runs/intersite_turnover_stan.rds")

# Total dissimilarity model
st.time <- Sys.time()
print(st.time)
jacc.dissim <- stan(file = stan_model_file, 
                    data = jacc.data,
                    chains = nc, iter = ni, warmup = nb, thin = nt, cores = nc,
                    open_progress = FALSE, control = list(adapt_delta = 0.95, max_treedepth = 12),
                    pars = monitor_params, init = rep(list(init_fun()), nc))  
end.time <- Sys.time()
run.time <- end.time - st.time
run.time
rm(st.time,end.time)

summary(jacc.dissim)$summary[1:8,]
min(summary(jacc.dissim)$summary[, "n_eff"])
max(summary(jacc.dissim)$summary[, "Rhat"])

saveRDS(jacc.dissim, file="model runs/intersite_jaccard_stan.rds")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check model diagnostics ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

prior_samples <- cbind(
  alpha_mu = rlogis(nc*(ni-nb), 0, 1),
  geo_dist_b = rnorm(nc*(ni-nb), mean = 0, sd = 1), # Change based on actual priors
  geo_dist_sq_b = rnorm(nc*(ni-nb), mean = 0, sd = 1),
  nvc_diff_b = rnorm(nc*(ni-nb), mean = 0, sd = 1),
  ysf_b = rnorm(nc*(ni-nb), mean = 0, sd = 1),
  ysf_x_nvc_b = rnorm(nc*(ni-nb), mean = 0, sd = 1),
  sigma_site = rgamma(nc*(ni-nb),1,1),  # Example weak prior
  sigma = rgamma(nc*(ni-nb), 1,1)
)

### CHANGE THESE ###
mod.fit <- jacc.dissim

mod.fit <- turn.dissim

mod.fit <- nest.dissim
### CHANGE THESE ###

posterior.samples <- as_draws_array(mod.fit)
posterior.samples <- aperm(posterior.samples, c(1,3,2))

mcmc_list <- lapply(1:dim(posterior.samples)[3], function(chain) {
  # Extract the chain and convert it to a matrix, then to an mcmc object
  mcmc(as.matrix(posterior.samples[, , chain]))
})

mcmc_list <- as.mcmc.list(mcmc_list)

### CHANGE THESE ###
MCMCtrace(
  object = mcmc_list,
  params = c("alpha_mu","geo_dist_b","geo_dist_sq_b","nvc_diff_b","ysf_b",
             "ysf_x_nvc_b", "sigma_site", "sigma"),  # Replace with your parameter names
  priors = prior_samples,
  ISB = T,  # Turn off in-sample Bayesian p-values
  pdf = T,   # Turn off PDF output (plots will show in the R graphics window)
  ind = T,
  Rhat = T,
  n.eff = T, 
  post_zm = T,
  filename = "trace_STAN_nest")


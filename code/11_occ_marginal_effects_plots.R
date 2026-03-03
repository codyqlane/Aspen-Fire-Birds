# Plot occupancy marginal effects from disturbance and habitat models

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(jagsUI)
library(stringr)
library(dplyr)
library(coda)
library(MCMCvis)
library(patchwork)
library(tidyverse)
library(gridExtra)
library(grid)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prediction and plotting functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Function for predicting values for disturbance covariates
predict_for_spp_disturb_variables <- function(model, full_spp_list, signif_spp, variables) {
  predictions <- list()
  
  for (variable in variables) {
    
    predictions[[variable]] <- list() # create empty list for storing predicted values
    
    # Matrices of MCMC iteration values for parameters (iteration x species)
    coeff <- model[[variable]]
    intercept <- model[["b0"]] 
    init.occ <- model[["b.init.occ"]] # initial occupancy adjustment vect
    phi <- model[["phi"]] # auto logistic term
    
    px.quant <- quantile(cov[[variable]], probs = c(0.05, 0.95)) # 5 and 95%ile value for covariates 

    px.noz <- seq(px.quant[1], px.quant[2], length.out = res) # seq from 5% to 95% covariate values
    
    # Apply sqrt transformation to ONLY shrub volume for predictions
    if (variable == "bb.ShrVol") {
      px.sqrt.noz <- sqrt(px.noz)
      px <- (px.sqrt.noz - shrvol.sqrt.mu) / shrvol.sqrt.sigma
    } else {
    px <- (px.noz - cov.mu[[variable]]) / cov.sigma[[variable]] # standardize these covariate values 
    }
    
    for (species in full_spp_list) {
      
      # Check if the species is in the corresponding variable list
      if (species %in% signif_spp[[variable]]) {
        # Create vectors for the species from matrices
        b0 <- intercept[, species] # occ intercept vector
        b1 <- coeff[, species] # covariate of interest
        b.init <- init.occ[, species] # initial occ adjustment term
        b.phi <- phi[, species] # auto-logistic term
        
        py <- matrix(NA, nrow = nrow(coeff), ncol = res)  # Matrix for predictions (iterations x covariate values)
        qy <- matrix(NA, nrow = res, ncol = 3)  # Matrix to store quantiles (covariate values x quantiles)
        
        for (j in 1:res) { # iterate across 1000 values of the covariate from 5% to 95% values for all iterations
          psi <- matrix(NA, nrow = nrow(coeff), ncol = 6) # matrix of occ prob (iterations x years)
          psi[, 1] <- plogis(b0 + b.init + b1 * px[j])  # year 1 occ prob
          psi.persist <- plogis(b0 + b1 * px[j] + b.phi) # occ prob given previously occupied
          psi.colonize <- plogis(b0 + b1 * px[j]) # occ prob given no previous unoccupancy
          
          # recursive prediction of occupancy probability based on previous year's occupancy probability
          for (t in 2:6) {
            psi[, t] <- psi[, t-1] * psi.persist + (1-psi[, t-1]) * psi.colonize # probability-weighted average of colonized and persistence occupancy
          }  
          
          py[, j] <- rowMeans(psi) # average probability across years for each draw
          qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95)) # quantiles across draws
        }
        
        predictions[[variable]][[species]] <- list(
          df = data.frame(
            px = px,
            px.sqrt.noz = if (variable == "bb.ShrVol") px.sqrt.noz else NA,
            px.noz = px.noz,
            lower90 = qy[, 1],
            median = qy[, 2],
            upper90 = qy[, 3],
            species = species,
            variable = variable
          ),
          py = py  # store the full posterior draws for later contrast calculations
        )
      }
    }
  }
  
  return(predictions)
}

# Function for predicting values for continuous habitat covariates
predict_for_spp_habitat_continuous_variables <- function(model, full_spp_list, signif_spp, variables) {
  predictions <- list()
  
  for (variable in variables) {
    
    predictions[[variable]] <- list() # create empty list for storing predicted values
    
    # Matrices of MCMC iteration values for parameters (iteration x species)
    coeff <- model[[variable]]
    intercept <- model[["b0"]] 
    init.occ <- model[["b.init.occ"]] # initial occupancy adjustment vect
    phi <- model[["phi"]] # auto logistic term
    aspshr <- model[["bb.RShrCov_AS"]]
    aspcan <- model[["bb.RCanCov_AS"]]
    
    px.quant <- quantile(cov[[variable]], probs = c(0.05, 0.95)) # 5 and 95%ile value for covariates 
    
    px.noz <- seq(px.quant[1], px.quant[2], length.out = res) # seq from 5% to 95% covariate values
    
    # Apply sqrt transformation to ONLY shrub volume for predictions
    if (variable == "bb.ShrVol") {
      px.sqrt.noz <- sqrt(px.noz)
      px <- (px.sqrt.noz - shrvol.sqrt.mu) / shrvol.sqrt.sigma
    } else {
      px <- (px.noz - cov.mu[[variable]]) / cov.sigma[[variable]] # standardize these covariate values 
    }
    
    for (species in full_spp_list) {
      
      # Check if the species is in the corresponding variable list
      if (species %in% signif_spp[[variable]]) {
        # Create vectors for the species from matrices
        b0 <- intercept[, species] # occ intercept vector
        b1 <- coeff[, species] # covariate of interest
        b.init <- init.occ[, species] # initial occ adjustment term
        b.phi <- phi[, species] # auto-logistic term
        b.aspshr <- aspshr[, species]
        b.aspcan <- aspcan[, species]
        
        py <- matrix(NA, nrow = nrow(coeff), ncol = res)  # Matrix for predictions (iterations x covariate values)
        qy <- matrix(NA, nrow = res, ncol = 3)  # Matrix to store quantiles (covariate values x quantiles)
        
        for (j in 1:res) { # iterate across 1000 values of the covariate from 5% to 95% values for all iterations
          psi <- matrix(NA, nrow = nrow(coeff), ncol = 6) # matrix of occ prob (iterations x years)
          
          # Year 1 categorical variable scenarios
          both.present.1 <- plogis(b0 + b.init + b1 * px[j] + b.aspcan + b.aspshr) 
          
          shrub.present.1 <- plogis(b0 + b.init + b1 * px[j] + b.aspshr) 
          
          canopy.present.1 <- plogis(b0 + b.init + b1 * px[j] + b.aspcan) 
          
          both.absent.1 <- plogis(b0 + b.init + b1 * px[j]) 
          
          psi[, 1] <- (both.present.1 + shrub.present.1 + canopy.present.1 + both.absent.1) / 4  # year 1 occ prob
          
          # Persistence categorical variable scenarios 
          both.present.persist <- plogis(b0 + b.phi + b1 * px[j] + b.aspcan + b.aspshr) 
          
          shrub.present.persist <- plogis(b0 + b.phi + b1 * px[j] + b.aspshr) 
          
          canopy.present.persist <- plogis(b0 + b.phi + b1 * px[j] + b.aspcan) 
          
          both.absent.persist <- plogis(b0 + b.phi + b1 * px[j]) 
          
          psi.persist <- (both.present.persist + shrub.present.persist + 
                            canopy.present.persist + both.absent.persist) / 4 # occ prob given previously occupied
          
          # Colonization categorical variable scenarios 
          both.present.colonize <- plogis(b0 + b1 * px[j] + b.aspcan + b.aspshr) 
          
          shrub.present.colonize <- plogis(b0 + b1 * px[j] + b.aspshr) 
          
          canopy.present.colonize <- plogis(b0 + b1 * px[j] + b.aspcan) 
          
          both.absent.colonize <- plogis(b0 + b1 * px[j]) 
          
          psi.colonize <- (both.present.colonize + shrub.present.colonize + 
                            canopy.present.colonize + both.absent.colonize) / 4 # occ prob given previously occupied
          
          # recursive prediction of occupancy probability based on previous year's occupancy probability
          for (t in 2:6) {
            psi[, t] <- psi[, t-1] * psi.persist + (1-psi[, t-1]) * psi.colonize # probability-weighted average of colonized and persistence occupancy
          }  
          
          py[, j] <- rowMeans(psi) # average probability across years for each draw
          qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95)) # quantiles across draws
        }
        predictions[[variable]][[species]] <- list(
          df = data.frame(
            px = px,
            px.sqrt.noz = if (variable == "bb.ShrVol") px.sqrt.noz else NA,
            px.noz = px.noz,
            lower90 = qy[, 1],
            median = qy[, 2],
            upper90 = qy[, 3],
            species = species,
            variable = variable
          ),
          py = py  # store the full posterior draws for later contrast calculations
        )
      }
    }
  }
  
  return(predictions)
}

# Function for predicting value for categorical covariates
predict_for_spp_categorical_variables <- function(model, full_spp_list, signif_spp, variables) {
  predictions <- list()
  
  for (variable in variables) {
    
    predictions[[variable]] <- list() # create empty list for storing predicted values
    
    # Matrices of MCMC iteration values for parameters (iteration x species)
    coeff <- model[[variable]]
    intercept <- model[["b0"]] 
    init.occ <- model[["b.init.occ"]] # initial occupancy adjustment vector
    phi <- model[["phi"]] # auto logistic term
    aspshr <- model[["bb.RShrCov_AS"]]
    aspcan <- model[["bb.RCanCov_AS"]]
    
    px <- c(0,1)
    
    for (species in full_spp_list) {
      
      # Check if the species is in the corresponding variable list
      if (species %in% signif_spp[[variable]]) {
        # Create vectors for the species from matrices
        b0 <- intercept[, species] # occ intercept vector
        b1 <- coeff[, species] # covariate of interest
        b.init <- init.occ[, species] # initial occ adjustment term
        b.phi <- phi[, species] # auto-logistic term
        b.aspshr <- aspshr[, species]
        b.aspcan <- aspcan[, species]
        
        py <- matrix(NA, nrow = nrow(coeff), ncol = 2)  # Matrix for predictions (iterations x covariate values)
        qy <- matrix(NA, nrow = 2, ncol = 3)  # Matrix to store quantiles (covariate values x quantiles)
        
        for (j in 1:2) { # predict at both present and absence
          psi <- matrix(NA, nrow = nrow(coeff), ncol = 6) # matrix of occ prob (iterations x years)
          
          # Create two scenarios where other categorical variable is absent or presnet
          other.var.absent.1 <- plogis(b0 + b.init + b1 * px[j])
          other.var.present.1 <- if (variable == "bb_RShrCov_AS") {
            plogis(b0 + b.init + b1 * px[j] + b.aspcan)
          } else {
            plogis(b0 + b.init + b1 * px[j] + b.aspshr)
          }
          
          psi[, 1] <- (other.var.absent.1 + other.var.present.1) / 2  # year 1 occ prob
          
          # Create two scenarios where other variable is absent or present and bird was persisting
          other.var.absent.persist <- plogis(b0 + b1 * px[j] + b.phi)
          other.var.present.persist <- if (variable == "bb_RShrCov_AS") {
            plogis(b0 + b1 * px[j] + b.aspcan + b.phi)
          } else {
            plogis(b0 + b1 * px[j] + b.aspshr + b.phi)
          }
          
          psi.persist <- (other.var.absent.persist + other.var.present.persist) / 2
          
          # Create two scenarios where other variable is absent or present and bird was absent before
          other.var.absent.colonize <- plogis(b0 + b1 * px[j])
          other.var.present.colonize <- if (variable == "bb_RShrCov_AS") {
            plogis(b0 + b1 * px[j] + b.aspcan)
          } else {
            plogis(b0 + b1 * px[j] + b.aspshr)
          }
          
          psi.colonize <- (other.var.absent.colonize + other.var.present.colonize) / 2 # occ prob given no previous unoccupancy
          
          # recursive prediction of occupancy probability based on previous year's occupancy probability
          for (t in 2:6) {
            psi[, t] <- psi[, t-1] * psi.persist + (1-psi[, t-1]) * psi.colonize # probability-weighted average of colonized and persistence occupancy
          }  
          
          py[, j] <- rowMeans(psi) # average probability across years for each draw
          qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95)) # quantiles across draws
        }
        
        predictions[[variable]][[species]] <- list(
          df = data.frame(
            px = px,
            lower90 = qy[, 1],
            median = qy[, 2],
            upper90 = qy[, 3],
            species = species,
            variable = variable
          ),
          py = py  # store the full posterior draws for later contrast calculations
        )
      }
    }
  }
  
  return(predictions)
}

# Functions to create combined plots for each variable
plot_cont_predictions <- function(predictions, breaks, limits) {
  plot_list <- list()  # Store combined plots
  
  for (variable in names(predictions)) {
    species_plots <- list()
    
    for (species in names(predictions[[variable]])) {
      data <- predictions[[variable]][[species]]$df
      
      p <- ggplot(data) +
        geom_line(aes(x = px.noz, y = median, color = direction), linewidth = 1, 
                  linetype = "solid", show.legend = F) +
        geom_ribbon(aes(x = px.noz, ymin = lower90, ymax = upper90, fill = direction), 
                    alpha = 0.2, color = NA, show.legend = F) +
        labs(title = species, x = variable, y = NULL) +
        scale_color_manual(values = c("neg" = "#D55E00", "pos" = "#56B4E9")) +
        scale_fill_manual(values = c("neg" = "#D55E00", "pos" = "#56B4E9")) + 
        scale_x_continuous(limits = limits[[variable]], breaks = breaks[[variable]]) +
        scale_y_continuous(limits = c(0,1), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
        theme_classic() +
        annotate("text", x = mean(data$px.noz), y = 0.95, label = species, 
                 hjust = 0.5, size = 3.527) + # Species label inside plot
        theme(
          axis.title.x = element_blank(),  # Remove x-axis title
          axis.title.y = element_blank(),  # Remove y-axis title
          plot.title = element_blank(),  # Center species label
          axis.text.x = element_text(color = "black", size = 6),
          axis.text.y = element_text(color = "black", size = 6)
        )
      
      species_plots[[species]] <- p
    }
    
    # Store the list of species plots for this variable
    plot_list[[variable]] <- species_plots
  }
  
  return(plot_list)
}

# Function to create combined plots for each variable
plot_categorical_predictions <- function(predictions) {
  plot_list <- list()  # Store combined plots
  
  for (variable in names(predictions)) {
    species_plots <- list()
    
    for (species in names(predictions[[variable]])) {
      data <- predictions[[variable]][[species]]$df
      
      p <- ggplot(data) +
        geom_point(aes(x = status, y = median, group = 1, color = direction), 
                  size = 1, show.legend = F) +
        geom_errorbar(aes(x = status, ymin = lower90, ymax = upper90, color = direction), 
                      linewidth = 0.5, width = 0, show.legend = F) +
        scale_color_manual(values = c("neg" = "#D55E00", "pos" = "#56B4E9")) + 
        labs(title = species, x = variable, y = NULL) + 
        scale_y_continuous(limits = c(0,1), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
        theme_classic() +
        annotate("text", x = 1.5, y = 0.95, label = species, 
                 hjust = 0.5, size = 3.527) + # Species label inside plot
        theme(
          legend.position = "none",
          axis.title.x = element_blank(),  # Remove x-axis title
          axis.title.y = element_blank(),  # Remove y-axis title
          plot.title = element_blank(),  # Center species label
          axis.text.x = element_text(color = "black", size = 6),
          axis.text.y = element_text(color = "black", size = 6)
        )
      
      print(p)
      
      species_plots[[species]] <- p
    }
    
    # Store the list of species plots for this variable
    plot_list[[variable]] <- species_plots
  }
  
  return(plot_list)
}

# Get BCI for change in occupancy across covariate values
get_min_max_contrast <- function(py, species, variable) {
  diff_draws <- py[, ncol(py)] - py[, 1]
  
  data.frame(
    species = species,
    variable = variable,
    median_diff = round(median(diff_draws), 3),
    lower90 = round(quantile(diff_draws, 0.05), 3),
    upper90 = round(quantile(diff_draws, 0.95), 3)
  )
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

out.dist <- readRDS(file = "model runs/MR_JAGS_20250701_disturb_autolog.rds")
out.hab <- readRDS(file = "model runs/MR_JAGS_20250725_habitat_autolog.rds")

Y.FR <- read.csv("analysis data/Y.FR.csv")
bird.list <- read_csv("analysis data/augmented_MR_spp_list.csv")
cov <- read_csv("analysis data/cov.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prepare general data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create data frame of bird codes with species index from model input
Y.FR <- Y.FR[,-1]
rownames(Y.FR) <- Y.FR$survey
Y.mat <- as.matrix(Y.FR[, -1]) 

spp.codes <- colnames(Y.mat)
spp.nums <- c(1:86)
spp.codes <- cbind(spp.codes, spp.nums)
spp.codes <- as.data.frame(spp.codes)

spp.codes.df <- spp.codes %>%
  rename("spp.index" = "spp.nums")

spp.codes <- spp.codes.df$spp.codes

# Create bird taxon rank list
taxon.rank <- bird.list %>%
  filter(inclusion.status %in% c("incl", "aug")) %>%
  select(c(4,7,"FR.survey.dets.for.included.spp")) %>%
  rename(spp.codes = code)

# Calculate means and sd's to re-transform covariate values for plotting
cov <- cov %>% 
  select(c(aspen.NVC, fire.severity, YSF, AS.shrub, canopy.cover, shrub.vol,
           live.aspen.canopy)) %>% 
  rename(bb.PreFire_AS = aspen.NVC,
         bb.FireSev = fire.severity,
         bb.YSF = YSF,
         bb.CanCov = canopy.cover,
         bb.ShrVol = shrub.vol,
         bb.RShrCov_AS = AS.shrub,
         bb.RCanCov_AS = live.aspen.canopy)

quants <- apply(cov, 2, function(x) quantile(x, probs = c(0.05, 0.95)))

# Extract mean and sigma for transformation
cov.mu <- sapply(cov, mean)
cov.sigma <- sapply(cov, sd)

# Extract mean and sigma of sqrt transformed shrub volume
shrvol.sqrt.mu <- mean(sqrt(cov$bb.ShrVol))
shrvol.sqrt.sigma <- sd(sqrt(cov$bb.ShrVol))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Predict occupancy based on disturbance covariate values ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Prepare disturbance occupancy data 
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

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
                                             
                                             "aa.tod", "aa.jday", "aa.jday.sq"),
                                  
                                  Rhat = TRUE, 
                                  n.eff = TRUE, 
                                  probs = c(0.05, 0.5, 0.95), 
                                  HPD = F,
                                  hpd_prob = 0.9,
                                  round = 5,
                                  pg0=T)

param.dist.results <- param.dist.results %>%
  mutate(model = rep("disturb", times = nrow(param.dist.results))) %>%
  rownames_to_column(var = "param")

# Create table of species with significant relationships
supp.relations <- param.dist.results %>%
  mutate(spp.index = str_extract(param, "\\[\\d+\\]") %>% str_remove_all("\\[|\\]")) %>%
  mutate(param = str_remove(param, "\\[\\d+\\]$")) %>% 
  filter(str_detect(param, "bb.")) %>%
  rename("median" = "50%") %>%
  rename("lower90" = "5%") %>%
  rename("upper90" = "95%") %>%
  mutate(bb.supp = ifelse(lower90 > 0, "pos", 
                          ifelse(lower90 < 0 & upper90 < 0, "neg", "none")))

# List of numbers for species to remove
numbers_to_remove <- supp.relations %>%
  group_by(spp.index) %>%
  filter(!any(bb.supp != "none")) %>%  # Keep numbers where all values are "none"
  pull(spp.index) %>%
  unique() 

spp.remove <- as.numeric(numbers_to_remove)

supp.relations <- supp.relations %>%
  filter(!spp.index %in% spp.remove) %>%
  left_join(spp.codes.df, by = "spp.index") %>%
  left_join(taxon.rank, by = "spp.codes") %>%
  filter(bb.supp != "none") %>%
  filter(FR.survey.dets.for.included.spp > 22) # remove species with less than 5% detection rate

# Create list of spp with significant parameter relations
params <- unique(supp.relations$param)

spp.params.supp <- lapply(params, function(param) {
  supp.relations$spp.codes[supp.relations$param == param]
})

names(spp.params.supp) <- params

# Prep model iteration list
params.dist <- c("b0", "b.init.occ", "phi", "bb.YSF", "bb.PreFire_AS", "bb.FireSev")

# Extract iterations from model for disturbance covariates
occ.dist.sims <- lapply(params.dist, function(param) out.dist$sims.list[[param]])
names(occ.dist.sims) <- params.dist

# Give spp codes to column names
occ.dist.sims <- lapply(occ.dist.sims, function(df) {
  colnames(df) <- spp.codes 
  return(df)})

# Remove spp without statistically supported relationships 
occ.dist.sim.signif <- lapply(occ.dist.sims, function(df) df[, -spp.remove])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Predict values from model coefficients
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

res <- 1000

# List of variables to iterate over
variables.dist <- c("bb.FireSev", "bb.YSF", "bb.PreFire_AS")

# Generate predictions for each variable
dist.predict <- predict_for_spp_disturb_variables(occ.dist.sim.signif, spp.codes, 
                                                  spp.params.supp, variables.dist)

# 
dist.predict.final <- lapply(dist.predict, function(sublist) {
  lapply(sublist, function(species_list) {
    df <- species_list$df  # extract the data frame
    
    # compute direction based on first vs last covariate value
    df$direction <- ifelse((df$median[1] - df$median[nrow(df)]) < 0, "pos", "neg")
    df$direction <- factor(df$direction, levels = c("pos", "neg"))
    
    # put it back in the list with py unchanged
    species_list$df <- df
    return(species_list)
  })
})

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Generate BCIs for change in predicted occupancy
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Calculate 90% BCI for change in predicted occupancy
dist.predict.min.max <- lapply(names(dist.predict.final), function(variable) {
  lapply(names(dist.predict.final[[variable]]), function(species) {
    py <- dist.predict.final[[variable]][[species]]$py
    get_min_max_contrast(py, species, variable)
  })
})

# Flatten into a single data frame
dist.predict.min.max.df <- do.call(rbind, unlist(dist.predict.min.max, recursive = FALSE))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Plot occupancy based on disturbance covariate values ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create disturbance single species plots
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

breaks <- list("bb.FireSev" = c(100, 500, 900),
               "bb.YSF" = c(1, 2, 3, 4, 5, 6),
               "bb.PreFire_AS" = c(0, 20, 40))

limits <- list("bb.FireSev" = c(floor(quants[1,2]), ceiling(quants[2,2])),
               "bb.YSF" = NULL,
               "bb.PreFire_AS" = c(0, ceiling(quants[2,1])))

# Generate the plots
spp_plots <- plot_cont_predictions(dist.predict.final, breaks = breaks, 
                                   limits = limits)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create fire severity marginal plot
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

fire.sev.plots <- spp_plots$bb.FireSev

fire.sev.taxons <- taxon.rank %>% filter(spp.codes %in% spp.params.supp$bb.FireSev)

ordered_taxons <- fire.sev.taxons[order(fire.sev.taxons$taxon_rank), ]

# Reorder the plot list based on the order of taxon_rank
fire.sev.plots <- fire.sev.plots[match(ordered_taxons$spp.codes, names(fire.sev.plots))]

fire.sev.plots <- grid.arrange(
  grobs = fire.sev.plots, 
  ncol = 3, 
  nrow = 4, # Optional: title for the whole plot
  bottom = textGrob("Fire Severity (RdNBR)", gp = gpar(fontsize = 10)),
  left = textGrob("Occupancy Probability", gp = gpar(fontsize = 10), rot = 90)
)

ggsave("draft figures/marginal_occ_fire_severity.png", fire.sev.plots, width = 18, height = 12, 
       units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create prefire aspen marginal plot
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

nvc.plots <- spp_plots$bb.PreFire_AS

nvc.taxons <- taxon.rank %>% filter (spp.codes %in% spp.params.supp$bb.PreFire_AS)

ordered_taxons <- nvc.taxons[order(nvc.taxons$taxon_rank), ]

nvc.plots <- nvc.plots[match(ordered_taxons$spp.codes, names(nvc.plots))]

layout <- rbind(c(1,2,3),
                c(4,5,6),
                c(7,8,9),
                c(10,11,12),
                c(NA,13,NA))

nvc.plots <- grid.arrange(
  grobs = nvc.plots, 
  ncol = 3, 
  nrow = 5, # Optional: title for the whole plot
  layout_matrix = layout,
  bottom = textGrob("Pre-fire Aspen Cover %", gp = gpar(fontsize = 10)),
  left = textGrob("Occupancy Probability", gp = gpar(fontsize = 10), rot = 90)
)

ggsave("draft figures/marginal_occ_aspenNVC.png", nvc.plots, width = 18, height = 15, 
       units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create YSF marginal plot
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

ysf.plots <- spp_plots$bb.YSF

ysf.taxons <- taxon.rank %>% filter (spp.codes %in% spp.params.supp$bb.YSF)

ordered_taxons <- ysf.taxons[order(ysf.taxons$taxon_rank), ]

ysf.plots <- ysf.plots[match(ordered_taxons$spp.codes, names(ysf.plots))]

ysf.plots <- grid.arrange(
  grobs = ysf.plots, 
  ncol = 3, 
  nrow = 7, # Optional: title for the whole plot
  bottom = textGrob("Years since Fire", gp = gpar(fontsize = 10)),
  left = textGrob("Occupancy Probability", gp = gpar(fontsize = 10), rot = 90)
)

ggsave("draft figures/marginal_occ_ysf.png", ysf.plots, width = 18, height = 21, 
       units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Predict occupancy based on habitat covariate values ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Prepare habitat occupancy data 
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

param.hab.results <- MCMCsummary(out.hab,
                                 params = c("omega", "rho.ab",
                                            "alpha0", "sigma.a0",
                                            "beta0", "sigma.b0",
                                            
                                            "Betab.ShrVol","sigma.Betab.ShrVol",
                                            "Betab.RShrCov_AS","sigma.Betab.RShrCov_AS",
                                            "Betab.RCanCov_AS","sigma.Betab.RCanCov_AS",
                                            "Betab.CanCov", "sigma.Betab.CanCov",
                                            
                                            "Alphab.tod", "sigma.Alphab.tod",
                                            "Alphab.jday", "sigma.Alphab.jday", 
                                            "Alphab.jday.sq", "sigma.Alphab.jday.sq",
                                            
                                            "b0","a0",
                                            
                                            "bb.ShrVol","bb.RShrCov_AS","bb.RCanCov_AS",
                                            "bb.CanCov",
                                            
                                            "aa.tod", "aa.jday", "aa.jday.sq"),
                                 
                                 Rhat = TRUE, 
                                 n.eff = TRUE, 
                                 probs = c(0.05, 0.5, 0.95), 
                                 HPD = F,
                                 hpd_prob = 0.9,
                                 round = 5,
                                 pg0=T)

param.hab.results <- param.hab.results %>%
  mutate(model = rep("habitat", times = nrow(param.hab.results))) %>%
  rownames_to_column(var = "param")

# Create table of species with significant relationships
supp.relations <- param.hab.results %>%
  mutate(spp.index = str_extract(param, "\\[\\d+\\]") %>% str_remove_all("\\[|\\]")) %>%
  mutate(param = str_remove(param, "\\[\\d+\\]$")) %>% 
  filter(str_detect(param, "bb.")) %>%
  rename("median" = "50%") %>%
  rename("lower90" = "5%") %>%
  rename("upper90" = "95%") %>%
  mutate(bb.supp = ifelse(lower90 > 0, "pos", 
                          ifelse(lower90 < 0 & upper90 < 0, "neg", "none")))

numbers_to_remove <- supp.relations %>%
  group_by(spp.index) %>%
  filter(!any(bb.supp != "none")) %>%  # Keep numbers where all values are "none"
  pull(spp.index) %>%
  unique() 

spp.remove <- as.numeric(numbers_to_remove)

supp.relations <- supp.relations %>%
  filter(!spp.index %in% spp.remove) %>%
  left_join(spp.codes.df, by = "spp.index") %>%
  left_join(taxon.rank, by = "spp.codes") %>%
  filter(bb.supp != "none") %>%
  filter(FR.survey.dets.for.included.spp > 22) # remove species with less than 5% detection rate

# Create list of spp with significant parameter relations
params <- unique(supp.relations$param)

spp.params.supp <- lapply(params, function(param) {
  supp.relations$spp.codes[supp.relations$param == param]
})

names(spp.params.supp) <- params

params.hab <- c("b0", "bb.ShrVol", "bb.RShrCov_AS", "bb.RCanCov_AS", "bb.CanCov", 
                "b.init.occ", "phi")

occ.hab.sims <- lapply(params.hab, function(param) out.hab$sims.list[[param]])
names(occ.hab.sims) <- params.hab

occ.hab.sims <- lapply(occ.hab.sims, function(df) {
  colnames(df) <- spp.codes 
  return(df)})

occ.hab.sim.signif <- lapply(occ.hab.sims, function(df) df[, -spp.remove])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Predict occupancy based on CONTINUOUS habitat covariate values ####
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

res <- 1000

# List of variables to iterate over
variables.hab <- c("bb.ShrVol", "bb.CanCov")

# Generate predictions for each variable
hab.cont.predict <- predict_for_spp_habitat_continuous_variables(occ.hab.sim.signif, 
                                                         spp.codes, spp.params.supp, variables.hab)

# Add positive/negative factor to tables
hab.cont.predict.final <- lapply(hab.cont.predict, function(sublist) {
  lapply(sublist, function(species_list) {
    df <- species_list$df  # extract the data frame
    
    # compute direction based on first vs last covariate value
    df$direction <- ifelse((df$median[1] - df$median[nrow(df)]) < 0, "pos", "neg")
    df$direction <- factor(df$direction, levels = c("pos", "neg"))
    
    # put it back in the list with py unchanged
    species_list$df <- df
    return(species_list)
  })
})

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Generate BCIs for change in predicted occupancy with habitat continuous cov's
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Calculate 90% BCI for change in predicted occupancy
hab.cont.predict.min.max <- lapply(names(hab.cont.predict.final), function(variable) {
  lapply(names(hab.cont.predict.final[[variable]]), function(species) {
    py <- hab.cont.predict.final[[variable]][[species]]$py
    get_min_max_contrast(py, species, variable)
  })
})

# Flatten into a single data frame
hab.cont.predict.min.max.df <- do.call(rbind, unlist(hab.cont.predict.min.max, recursive = FALSE))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create habitat continuous single species plots
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

breaks <- list("bb.ShrVol" = c(0, 1200, 2400), 
               "bb.CanCov" = c(1, 5, 10, 20))
               

limits <- list("bb.ShrVol" = c(0, 2400), 
               "bb.CanCov" = c(1, 20))

# Generate the plots
spp_plots <- plot_cont_predictions(hab.cont.predict.final, breaks, limits)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create shrub vol marginal plot
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

shrvol.plots <- spp_plots$bb.ShrVol

shrvol.taxons <- taxon.rank %>% filter (spp.codes %in% spp.params.supp$bb.ShrVol)

ordered_taxons <- shrvol.taxons[order(shrvol.taxons$taxon_rank), ]

# Reorder the plot list based on the order of taxon_rank
shrvol.plots <- shrvol.plots[match(ordered_taxons$spp.codes, names(shrvol.plots))]

layout <- rbind(c(1,2,3),
                c(4,5,6),
                c(7,8,9),
                c(10,11,12),
                c(NA,13,NA))

shrvol.plots <- grid.arrange(
  grobs = shrvol.plots, 
  ncol = 3, 
  nrow = 5, 
  layout_matrix = layout,
  bottom = textGrob(expression("Shrub Volume (" * m^3 * ")"), gp = gpar(fontsize = 10)),
  left = textGrob("Occupancy Probability", gp = gpar(fontsize = 10), rot = 90)
)

ggsave("draft figures/marginal_occ_shrvol.png", shrvol.plots, width = 18, height = 15, units = "cm", 
       dpi = 600)  

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create canopy cover marginal plot
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cancov.plots <- spp_plots$bb.CanCov

cancov.taxons <- taxon.rank %>% filter (spp.codes %in% spp.params.supp$bb.CanCov)

ordered_taxons <- cancov.taxons[order(cancov.taxons$taxon_rank), ]

# Reorder the plot list based on the order of taxon_rank
cancov.plots <- cancov.plots[match(ordered_taxons$spp.codes, names(cancov.plots))]

layout <- rbind(c(1,2,3),
                c(NA,4,NA))

cancov.plots <- grid.arrange(
  grobs = cancov.plots, 
  ncol = 3, 
  nrow = 2, 
  layout_matrix = layout,
  bottom = textGrob("Canopy Cover %", gp = gpar(fontsize = 10)),
  left = textGrob("Occupancy Probability", gp = gpar(fontsize = 10), rot = 90)
)

ggsave("draft figures/marginal_occ_cancov.png", cancov.plots, width = 18, height = 6, units = "cm", 
       dpi = 600) 

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Predict occupancy based on CATEGORICAL habitat covariate values ####
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# List of variables to iterate over
variables.hab <- c("bb.RShrCov_AS", "bb.RCanCov_AS")

# Generate predictions for each variable
hab.cat.predict <- predict_for_spp_categorical_variables(occ.hab.sim.signif, 
                                                         spp.codes, spp.params.supp, variables.hab)

# Add positive/negative factor to tables
hab.cat.predict.final <- lapply(hab.cat.predict, function(sublist) {
  lapply(sublist, function(species_list) {
    df <- species_list$df  # extract the data frame
    
    # compute direction based on first vs last covariate value
    df$direction <- ifelse((df$median[1] - df$median[nrow(df)]) < 0, "pos", "neg")
    df$direction <- factor(df$direction, levels = c("pos", "neg"))
    df$status <- ifelse(df$px == 0, "Absent", "Present")
    df$status <- factor(df$status, levels = c("Absent", "Present"))
    
    # put it back in the list with py unchanged
    species_list$df <- df
    return(species_list)
  })
})

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Generate BCIs for change in predicted occupancy with habitat categorical cov's
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Calculate 90% BCI for change in predicted occupancy
hab.cat.predict.min.max <- lapply(names(hab.cat.predict.final), function(variable) {
  lapply(names(hab.cat.predict.final[[variable]]), function(species) {
    py <- hab.cat.predict.final[[variable]][[species]]$py
    get_min_max_contrast(py, species, variable)
  })
})

# Flatten into a single data frame
hab.cat.predict.min.max.df <- do.call(rbind, unlist(hab.cat.predict.min.max, recursive = FALSE))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create habitat categorical single species plots
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Generate the plots
spp_plots <- plot_categorical_predictions(hab.cat.predict.final)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create aspen shrub marginal plot
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

aspshr.plots <- spp_plots$bb.RShrCov_AS

aspshr.taxons <- taxon.rank %>% filter (spp.codes %in% spp.params.supp$bb.RShrCov_AS)

ordered_taxons <- aspshr.taxons[order(aspshr.taxons$taxon_rank), ]

# Reorder the plot list based on the order of taxon_rank
aspshr.plots <- aspshr.plots[match(ordered_taxons$spp.codes, names(aspshr.plots))]

layout <- rbind(c(1,2,3),
                c(4,5,6),
                c(NA,7,NA))

aspshr.plots <- grid.arrange(
  grobs = aspshr.plots, 
  ncol = 3, 
  nrow = 3, 
  layout_matrix = layout,
  bottom = textGrob("Aspen Shrub Presence", gp = gpar(fontsize = 8)),
  left = textGrob("Occupancy Probability", gp = gpar(fontsize = 8), rot = 90)
)

ggsave("draft figures/marginal_occ_aspshr.png", aspshr.plots, width = 18, height = 9, units = "cm", 
       dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create aspen canopy marginal plot
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

aspcan.plots <- spp_plots$bb.RCanCov_AS

aspcan.taxons <- taxon.rank %>% filter (spp.codes %in% spp.params.supp$bb.RCanCov_AS)

ordered_taxons <- aspcan.taxons[order(aspcan.taxons$taxon_rank), ]

# Reorder the plot list based on the order of taxon_rank
aspcan.plots <- aspcan.plots[match(ordered_taxons$spp.codes, names(aspcan.plots))]

aspcan.plots <- grid.arrange(
  grobs = aspcan.plots, 
  ncol = 3, 
  nrow = 3, # Optional: title for the whole plot
  bottom = textGrob("Aspen Canopy Presence", gp = gpar(fontsize = 8)),
  left = textGrob("Occupancy Probability", gp = gpar(fontsize = 8), rot = 90)
)

ggsave("draft figures/marginal_occ_aspcan.png", aspcan.plots, width = 9, height = 9, 
       units = "cm", dpi = 600)

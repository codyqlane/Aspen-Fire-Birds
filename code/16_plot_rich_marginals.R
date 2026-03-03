# Plot relationships of covariates to richness 

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(HDInterval)
library(brms)
library(reshape2)
library(patchwork)
library(purrr)
library(cowplot)
library(grid)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Bring in derived richness data frames 
d.hab <- read_csv("derived data/derived_rich_habitat.csv")
d.dist <- read_csv("derived data/derived_rich_disturb.csv")

d.hab <- d.hab %>% select(-c(1)) 
d.dist <- d.dist %>% select(-c(1))

# Bring in model data - habitat or disturb
load("model runs/richness_models_habitat.RData")
models.hab <- models

load("model runs/richness_models_disturb.RData")
models.dist <- models

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prep data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Calculate means and sd's to re-transform covariate values for plotting
cov <- read_csv("analysis data/cov.csv")

cov <- cov %>% select(c(aspen.NVC, fire.severity, YSF, AS.shrub, live.aspen.canopy, 
                        shrub.vol, canopy.cover)) %>%
  rename(ysf = YSF, aspen.shrub = AS.shrub, aspen.canopy = live.aspen.canopy)

cov.mu <- sapply(cov, mean)
cov.sigma <- sapply(cov, sd)

d.hab <- d.hab %>% mutate(NVC.true = aspen.NVC * cov.sigma[1] + cov.mu[1])
d.dist <- d.dist %>% mutate(NVC.true = aspen.NVC * cov.sigma[1] + cov.mu[1])

# Extract mean and sigma of sqrt transformed shrub volume
shrvol.sqrt.mu <- mean(sqrt(cov$shrub.vol))
shrvol.sqrt.sigma <- sd(sqrt(cov$shrub.vol))

# Turn d.hab data frame of model results into a list with a data frame for each model
d.hab.list <- list()

for (i in seq(1, 110, by = 11)) {
  # Select 7 columns in the current sequence and append the last 6 columns
  temp_df <- cbind(d.hab[, i:(i + 10)], d.hab[, 111:119])
  
  # Append to the list
  d.hab.list[[length(d.hab.list) + 1]] <- temp_df
}

d.hab.list <- lapply(d.hab.list, function(df) {
  colnames(df)[2] <- "median"
  colnames(df)[5] <- "lo90"
  colnames(df)[8] <- "hi90"
  df
})

list.order <- c("m_rich", "m_rich_cavitys","m_rich_cavityp","m_rich_canopy",
                "m_rich_shrub","m_rich_ground","m_rich_gr.insect",
                "m_rich_bark.insect","m_rich_air.insect","m_rich_foliage.insect")

names(d.hab.list) <- list.order

# Turn d.dist data frame of model results into a list with a data frame for each model
d.dist.list <- list()

for (i in seq(1, 110, by = 11)) {
  # Select 7 columns in the current sequence and append the last 6 columns
  temp_df <- cbind(d.dist[, i:(i + 10)], d.dist[, 111:119])
  
  # Append to the list
  d.dist.list[[length(d.dist.list) + 1]] <- temp_df
}

d.dist.list <- lapply(d.dist.list, function(df) {
  colnames(df)[2] <- "median"
  colnames(df)[5] <- "lo90"
  colnames(df)[8] <- "hi90"
  df
})

# Give d.list the same element names as model list
names(d.dist.list) <- list.order

axis.labels <- c("Species Richness", "Aerial Insectivore", "Bark Insectivore",   
                 "Canopy Nester", "1º Cavity Nester", 
                 "2º Cavity Nester", "Foliage Insectivore", 
                 "Ground Insectivore", "Ground Nester", "Shrub Nester")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Predict disturbance covariate interactions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Set up two levels for aspen
NVC.perc <- (c(0,40) - cov.mu["aspen.NVC"]) / cov.sigma["aspen.NVC"]

res <- 1000

# List of variables to iterate over
variables.dist <- c("fire.severity", "ysf")

# Function to make predictions for a single model
predict_for_model_interact <- function(model, variable, NVC.perc) {
  
  px.quant <- quantile(cov[[variable]], probs = c(0.05, 0.95)) # 5 and 95%ile value for covariates 
  px.noz <- seq(px.quant[1], px.quant[2], length.out = res) # seq from 5% to 95% covariate values
  px <- (px.noz - cov.mu[[variable]]) / cov.sigma[[variable]]
  
  posterior <- as_draws_df(model)  # Extract posterior draws
  pred <- list()
  
  interaction_name <- ifelse(variable == "fire.severity", 
                             "b_fire.severity:aspen.NVC",
                             "b_aspen.NVC:ysf")
  
  df_list <- list()
  py_list <- list()
  
  for (nvc in NVC.perc) {
    
    py <- matrix(NA, nrow = nrow(posterior), ncol = res)  # Matrix for predictions
    qy <- matrix(NA, nrow = res, ncol = 3)  # Matrix to store quantiles
    
    for (j in 1:res) {
      py[, j] <- exp(posterior$b_Intercept + 
                       posterior[[paste0("b_", variable)]] * px[j] + 
                       posterior$b_aspen.NVC * nvc +
                       posterior[[interaction_name]] * nvc * px[j])
      
      qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95))
    }
    
    key <- paste(variable, nvc, sep = "_") # label df based on variable and nvc level
    
    df_list[[key]] <- data.frame(
      px = px,
      px.noz = px.noz,
      lower90 = qy[, 1],
      median  = qy[, 2],
      upper90 = qy[, 3],
      variable = variable,
      NVC.level = nvc
    )
    
    py_list[[key]] <- py
  }
  
  # Make a list for each model including all predictions and df of summary stats
  list(
    df = do.call(rbind, df_list),
    py = py_list
  )
  
}

# Run predictions across all 10 models
dist.pred <- setNames(
  lapply(names(models.dist), function(model_name) {
    
    model <- models.dist[[model_name]]
    
    var_preds <- lapply(variables.dist, function(var) {
      predict_for_model_interact(model, var, NVC.perc = NVC.perc)
    })
    
    list(
      df = do.call(rbind, lapply(var_preds, `[[`, "df")),
      py = do.call(c,       lapply(var_preds, `[[`, "py"))
    )
  }),
  names(models.dist)
)

# Extract just summary statistics of predictions
dist.predictions <- lapply(dist.pred, `[[`, "df")

# Add factor level for NVC level
dist.predictions <- lapply(dist.predictions, function(df) {
  df <- df %>% mutate(NVC.level = cov.mu[1] + cov.sigma[1]*NVC.level)
  return(df)
})

# Make sure both list have the same order
d.dist.list <- d.dist.list[order(names(d.dist.list))]
dist.predictions <- dist.predictions[order(names(dist.predictions))]

# Separate into fire list of data frames
dist.fire.predictions <- lapply(dist.predictions, function(df) 
  df[df$variable == "fire.severity", ])

# Separate into ysf list of data frames
dist.ysf.predictions <- lapply(dist.predictions, function(df) 
  df[df$variable == "ysf", ])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Calculate predicted richness changes with disturbance covariates ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Extract all predictions
dist.py <- lapply(dist.pred, `[[`, "py")

# Rename predictions
dist.py <- lapply(dist.py, function(model) {
  names(model) <- c("fire_aspen.0", "fire_aspen.40", "ysf_aspen.0", "ysf_aspen.40")
  model
})

disturb_delta <- lapply(seq_along(dist.py), function(i) {
  
  model <- dist.py[[i]]
  model_name <- names(dist.py)[i]
    
  # Average predicted values between low and high aspen
  fire_aspen.avg <- (model[[1]] + model[[2]]) / 2
  ysf_aspen.avg <- (model[[3]] + model[[4]]) / 2
  
  # Calculate difference in richness between low and high fire and ysf
  fire_diff_draws <- fire_aspen.avg[, ncol(fire_aspen.avg)] - fire_aspen.avg[, 1]
  ysf_diff_draws <- ysf_aspen.avg[, ncol(ysf_aspen.avg)] - ysf_aspen.avg[, 1]
  
  # Calculate difference in richness across aspen averaged between fire and time predictions
  aspen_fire_effect <- rowMeans(model[[2]] - model[[1]])
  aspen_time_effect <- rowMeans(model[[4]] - model[[3]])
  
  aspen_diff_draws <- (aspen_fire_effect + aspen_time_effect) / 2
  
  # Combine
  diff_draws <- rbind(fire = fire_diff_draws, ysf = ysf_diff_draws)
  diff_draws <- rbind(diff_draws, aspen = aspen_diff_draws)
  
  diff_bci <- apply(diff_draws, 1, function(x) {
    c(median  = median(x),
      lower90 = quantile(x, 0.05),
      upper90 = quantile(x, 0.95)
    )
  })
  
  diff_bci <- as.data.frame(diff_bci)
  diff_bci$model <- model_name
  diff_bci$param <- c("median", "lower90", "upper90")
  return(diff_bci)
})

disturb_delta.df <- do.call(rbind, disturb_delta)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Predict continuous habitat covariate marginal effects ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

res <- 1000

# List of variables to iterate over
variables.hab.cont <- c("canopy.cover", "shrub.vol")

# Function to make predictions for a single model
predict_for_model_continuous <- function(model, variable) {
  
  px.quant <- quantile(cov[[variable]], probs = c(0.05, 0.95)) # 5 and 95%ile value for covariates 
  px.noz <- seq(px.quant[1], px.quant[2], length.out = res) # seq from 5% to 95% covariate values
  
  # Apply sqrt transformation to ONLY shrub volume for predictions
  if (variable == "shrub.vol") {
    px.sqrt.noz <- sqrt(px.noz)
    px <- (px.sqrt.noz - shrvol.sqrt.mu) / shrvol.sqrt.sigma
  } else {
    px <- (px.noz - cov.mu[[variable]]) / cov.sigma[[variable]] # standardize these covariate values 
  }
  
  posterior <- as_draws_df(model)  # Extract posterior draws
  
  py <- matrix(NA, nrow = nrow(posterior), ncol = res)  # Matrix for predictions
  qy <- matrix(NA, nrow = res, ncol = 3)  # Matrix to store quantiles
  
  for (j in 1:res) { 
    
    both.present <- exp(posterior$b_Intercept + # both present
                          posterior[[paste0("b_", variable)]] * px[j] + 
                          posterior[["b_aspen.shrub1"]] * 1 +
                          posterior[["b_aspen.canopy1"]] * 1)
    
    shrub.present <- exp(posterior$b_Intercept + 
                           posterior[[paste0("b_", variable)]] * px[j] +
                           posterior[["b_aspen.shrub1"]] * 1)
    
    canopy.present <- exp(posterior$b_Intercept + 
                            posterior[[paste0("b_", variable)]] * px[j] +
                            posterior[["b_aspen.canopy1"]] * 1)
    
    both.absent <- exp(posterior$b_Intercept + 
                         posterior[[paste0("b_", variable)]] * px[j])
    
    py[, j] <- (both.present + shrub.present + canopy.present + both.absent) / 4 
    
    qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95))
  }
  
  df <- data.frame(
    px = px,
    px.noz = px.noz,
    lower90 = qy[, 1],
    median  = qy[, 2],
    upper90 = qy[, 3],
    variable = variable
  )
  
  list(
    df = df,
    py = setNames(list(py), variable)
  )
}

# Run predictions across all 10 models
hab.cont.pred <- setNames(
  lapply(names(models.hab), function(model_name) {
    
    model <- models.hab[[model_name]]
    
    var_preds <- lapply(variables.hab.cont, function(var) {
      predict_for_model_continuous(model, var)
    })
    
    list(
      df = do.call(rbind, lapply(var_preds, `[[`, "df")),
      py = do.call(c,       lapply(var_preds, `[[`, "py"))
    )
  }),
  names(models.hab)
)

# Extract just summary statistics of predictions
hab.cont.predictions <- lapply(hab.cont.pred, `[[`, "df")

# Make sure both list have the same order
d.hab.list <- d.hab.list[order(names(d.hab.list))]
hab.cont.predictions <- hab.cont.predictions[order(names(hab.cont.predictions))]

# Separate into fire and ysf list of data frames
hab.shrvol.predictions <- lapply(hab.cont.predictions, function(df) 
  df[df$variable == "shrub.vol", ])

hab.cancov.predictions <- lapply(hab.cont.predictions, function(df) 
  df[df$variable == "canopy.cover", ])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Calculate predicted richness changes with continous habitat covariates ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Extract all predictions
hab.cont.py <- lapply(hab.cont.pred, `[[`, "py")

# Calculate difference in richness due to can.cov and shr.vol and their bci's
hab_cont_delta <- lapply(seq_along(hab.cont.py), function(i) {
  
  model <- hab.cont.py[[i]]
  model_name <- names(hab.cont.py)[i]
  
  # Calculate difference in richness between low and high shr.vol and can.cov
  can.cov_diff_draws <- model[[1]][, ncol(model[[1]])] - model[[1]][, 1]
  shr.vol_diff_draws <- model[[2]][, ncol(model[[2]])] - model[[2]][, 1]
  
  # Combine
  diff_draws <- rbind(can.cov = can.cov_diff_draws, shr.vol = shr.vol_diff_draws)
  
  diff_bci <- apply(diff_draws, 1, function(x) {
    c(median  = median(x),
      lower90 = quantile(x, 0.05),
      upper90 = quantile(x, 0.95)
    )
  })
  
  diff_bci <- as.data.frame(diff_bci)
  diff_bci$model <- model_name
  diff_bci$param <- c("median", "lower90", "upper90")
  return(diff_bci)
})

hab_cont_delta.df <- do.call(rbind, hab_cont_delta)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Predict categorical habitat covariate marginal effects ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# List of variables to iterate over
variables.hab.cat <- c("aspen.shrub1", "aspen.canopy1")

# Function to make predictions for a single model
predict_for_model_categorical <- function(model, variable) {
  
  px <- c(0,1)
  
  posterior <- as_draws_df(model)  # Extract posterior draws
  
  py <- matrix(NA, nrow = nrow(posterior), ncol = 2)  # Matrix for predictions
  qy <- matrix(NA, nrow = 2, ncol = 3)  # Matrix to store quantiles
  
  for (j in 1:2) {
    
    other.var.absent <- exp(posterior$b_Intercept + posterior[[paste0("b_", variable)]] * px[j])
    
    other.var.present <- if (variable == "aspen.shrub1") {
      exp(posterior$b_Intercept + posterior[[paste0("b_", variable)]] * px[j] 
          + posterior[["b_aspen.canopy1"]] * 1)
    } else {
      exp(posterior$b_Intercept + posterior[[paste0("b_", variable)]] * px[j] 
          + posterior[["b_aspen.shrub1"]] * 1) 
    }
    
    py[, j] <- (other.var.present + other.var.absent) / 2
    
    qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95))
  }
  
  df <- data.frame(
    px = px,
    lower90 = qy[, 1],
    median = qy[, 2],
    upper90 = qy[, 3],
    variable = variable
  )
  
  list(
    df = df,
    py = setNames(list(py), variable)
  )
}

# Run predictions across all 10 models
hab.cat.pred <- setNames(
  lapply(names(models.hab), function(model_name) {
    
    model <- models.hab[[model_name]]
    
    var_preds <- lapply(variables.hab.cat, function(var) {
      predict_for_model_categorical(model, var)
    })
    
    list(
      df = do.call(rbind, lapply(var_preds, `[[`, "df")),
      py = do.call(c,       lapply(var_preds, `[[`, "py"))
    )
  }),
  names(models.hab)
)

# Extract just summary statistics of predictions
hab.cat.predictions <- lapply(hab.cat.pred, `[[`, "df")

# Make sure both list have the same order
d.hab.list <- d.hab.list[order(names(d.hab.list))]
hab.cat.predictions <- hab.cat.predictions[order(names(hab.cat.predictions))]

# Separate into fire and ysf list of data frames
hab.aspshr.predictions <- lapply(hab.cat.predictions, function(df) 
  df[df$variable == "aspen.shrub1", ])

hab.aspcan.predictions <- lapply(hab.cat.predictions, function(df) 
  df[df$variable == "aspen.canopy1", ])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Calculate predicted richness changes with categorical habitat covariates ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Extract all predictions
hab.cat.py <- lapply(hab.cat.pred, `[[`, "py")

# Calculate difference in richness due to can.cov and shr.vol and their bci's
hab_cat_delta <- lapply(seq_along(hab.cat.py), function(i) {
  
  model <- hab.cat.py[[i]]
  model_name <- names(hab.cat.py)[i]
  
  # Calculate difference in richness between low and high shr.vol and can.cov
  asp.shr_diff_draws <- model[[1]][, ncol(model[[1]])] - model[[1]][, 1]
  asp.can_diff_draws <- model[[2]][, ncol(model[[2]])] - model[[2]][, 1]
  
  # Combine
  diff_draws <- rbind(asp.shr = asp.shr_diff_draws, asp.can = asp.can_diff_draws)
  
  diff_bci <- apply(diff_draws, 1, function(x) {
    c(median  = median(x),
      lower90 = quantile(x, 0.05),
      upper90 = quantile(x, 0.95)
    )
  })
  
  diff_bci <- as.data.frame(diff_bci)
  diff_bci$model <- model_name
  diff_bci$param <- c("median", "lower90", "upper90")
  return(diff_bci)
})

hab_cat_delta.df <- do.call(rbind, hab_cat_delta)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Fire Severity x NVC Marginal Effects Plots ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plots.fire <- list() # To store the plots

for (i in 1:10) {
  # Extract the current pair of data frames
  obs_df <- d.dist.list[[i]]
  pred_df <- dist.fire.predictions[[i]]
  
  x.max <- ceiling(quantile(obs_df$fire.severity, probs = 0.95) * cov.sigma["fire.severity"] + cov.mu["fire.severity"])
  x.min <- floor(quantile(obs_df$fire.severity, probs = 0.05) * cov.sigma["fire.severity"] + cov.mu["fire.severity"])
  y.max <- max(max(pred_df$upper90), max(obs_df$hi90))
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    # Observation points and error bars
    geom_errorbar(data = obs_df, aes(x = fire.severity * cov.sigma["fire.severity"] 
                                     + cov.mu["fire.severity"], y = median, 
                                     ymin = lo90, ymax = hi90), width = 0.0, 
                  linewidth = 0.4, color = "lightgray") +
    geom_point(data = obs_df, aes(x = fire.severity * cov.sigma["fire.severity"] 
                                  + cov.mu["fire.severity"], y = median, 
               color = NVC.true), size = 0.6) +
    
    
    # Solid median lines (color and linewidth vary)
    geom_line(data = pred_df, aes(x = px.noz, y = median, color = NVC.level, 
                                  group = NVC.level), linewidth = 1) +
    
    # Shaded ribbons lower and upper quantile lines with same color as median
    geom_ribbon(data = pred_df, aes(x = px.noz, ymin = lower90, ymax = upper90, 
                                    fill = NVC.level, group = NVC.level), 
                alpha = 0.2, color = NA, show.legend = F) + 
    
    guides(color = "none") +
    
    scale_color_viridis_c(option = "C", end = 0.95, name = "Pre-fire Aspen Cover %") +
    scale_fill_viridis_c(option = "C", end = 0.95, guide = "none") +
    
    # Customize labels and appearance
    labs(x = "Fire Severity (RdNBR)", y = axis.labels[i]) +
    scale_y_continuous(breaks = seq(0, ceiling(y.max / 2) * 2, by = 2)) +
    scale_x_continuous(limits = c(x.min, x.max), breaks = c(100, 500, 900)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10),
      legend.position = "none")  
  
  # Store each plot in the list
  plots.fire[[i]] <- p
}

print(plots.fire[[1]])


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Aspen NVC x YSF Marginal Effects Plots ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plots.ysf <- list() # To store the plots

for (i in 1:10) {
  # Extract the current pair of data frames
  obs_df <- d.dist.list[[i]]
  pred_df <- dist.ysf.predictions[[i]]
  
  # Compute the jittered x-values
  # Set a seed for reproducibility if desired
  obs_df <- obs_df %>%
    mutate(ysf.jittered = jitter(ysf * cov.sigma["ysf"] + cov.mu["ysf"], amount = 0.3))
  
  x.min <- min(obs_df$ysf.jittered) 
  y.max <- max(max(pred_df$upper90), max(obs_df$hi90))
  x.max <- max(obs_df$ysf.jittered) 
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    # Observation points and error bars
    geom_errorbar(data = obs_df, aes(x = ysf.jittered, y = median, 
                                     ymin = lo90, ymax = hi90), width = 0.0, 
                  linewidth = 0.4, color = "lightgray") +
    geom_point(data = obs_df, aes(x = ysf.jittered, y = median, color = NVC.true),
               size = 0.6) +
    
    # Solid median lines (color and linewidth vary)
    geom_line(data = pred_df, aes(x = px.noz, y = median, color = NVC.level, 
                                  group = NVC.level), linewidth = 1) +
    
    # Shaded ribbons lower and upper quantile lines with same color as median
    geom_ribbon(data = pred_df, aes(x = px.noz, ymin = lower90, ymax = upper90, 
                                    fill = NVC.level, group = NVC.level), 
                alpha = 0.2, color = NA, show.legend = F) + 
    
    guides(color = "none") +
    
    scale_color_viridis_c(option = "C", end = 0.95, name = "Pre-fire Aspen Cover %") +
    scale_fill_viridis_c(option = "C", end = 0.95, guide = "none") +
    
    # Customize labels and appearance
    labs(x = "Years since Fire", y = axis.labels[i]) +
    scale_y_continuous(breaks = seq(0, ceiling(y.max / 2) * 2, by = 2)) +
    scale_x_continuous(breaks = c(1:6)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10),
      legend.position = "none")  
  
  # Store each plot in the list
  plots.ysf[[i]] <- p
}

print(plots.ysf[[1]])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Shrub Volume Marginal Effects Plots ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plots.shrvol <- list() # To store the plots

for (i in 1:10) {
  # Extract the current pair of data frames
  obs_df <- d.hab.list[[i]]
  pred_df <- hab.shrvol.predictions[[i]]
  
  x.max <- ceiling((quantile(obs_df$shrub.vol, probs = 0.95) * shrvol.sqrt.sigma + shrvol.sqrt.mu)^2)
  x.min <- floor((quantile(obs_df$shrub.vol, probs = 0.05) * shrvol.sqrt.sigma + shrvol.sqrt.mu)^2)
  y.max <- max(max(pred_df$upper90), max(obs_df$hi90))
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    # Observation points and error bars
    geom_errorbar(data = obs_df, aes(x = (shrub.vol * shrvol.sqrt.sigma
                                          + shrvol.sqrt.mu)^2, y = median, 
                                     ymin = lo90, ymax = hi90), width = 0, linewidth = 0.4, color = "lightgray") +
    geom_point(data = obs_df, aes(x = (shrub.vol * shrvol.sqrt.sigma 
                                  + shrvol.sqrt.mu)^2, y = median), color = "darkgray", size = 0.6) +
    
    # Solid median lines (color and linewidth vary)
    geom_line(data = pred_df, aes(x = px.noz, y = median), color = "black", linewidth = 1) +
    
    # Shaded ribbons lower and upper quantile lines with same color as median
    geom_ribbon(data = pred_df, aes(x = px.noz, ymin = lower90, ymax = upper90), 
                alpha = 0.2, fill = "black", show.legend = F) + 
    
    guides(color = "none") +
    
    # Customize labels and appearance
    labs(x = expression("Shrub Volume (" * m^3 * ")"), y = axis.labels[i]) +
    scale_y_continuous(breaks = seq(0, ceiling(y.max / 2) * 2, by = 2)) +
    scale_x_continuous(limits = c(x.min, x.max), breaks = c(0, 1200, 2400)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10))  
  
  # Store each plot in the list
  plots.shrvol[[i]] <- p
}

print(plots.shrvol[[1]])

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Canopy Cover Marginal Effects Plots ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plots.cancov <- list() # To store the plots

for (i in 1:10) {
  # Extract the current pair of data frames
  obs_df <- d.hab.list[[i]]
  pred_df <- hab.cancov.predictions[[i]]
  
  obs_df <- obs_df %>%
    filter(canopy.cover >= quantile(canopy.cover, probs = c(0.05)) &
             canopy.cover <= quantile(canopy.cover, probs = c(0.95))) %>%
    mutate(cancov.jittered = jitter(canopy.cover * cov.sigma["canopy.cover"] 
                                 + cov.mu["canopy.cover"], amount = 1.75))
  
  x.min <- min(obs_df$cancov.jittered) 
  y.max <- max(max(pred_df$upper90), max(obs_df$hi90))
  x.max <- max(obs_df$cancov.jittered) 
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    # Observation points and error bars
    geom_errorbar(data = obs_df, aes(x = cancov.jittered, y = median, ymin = lo90, 
                                     ymax = hi90), width = 0, linewidth = 0.4, color = "lightgray") +
    geom_point(data = obs_df, aes(x = cancov.jittered, y = median), color = "darkgray", size = 0.6) +
    
    # Solid median lines (color and linewidth vary)
    geom_line(data = pred_df, aes(x = px.noz, y = median), color = "black", linewidth = 1) +
    
    # Shaded ribbons lower and upper quantile lines with same color as median
    geom_ribbon(data = pred_df, aes(x = px.noz, ymin = lower90, ymax = upper90), 
                alpha = 0.2, fill = "black", show.legend = F) + 
    
    guides(color = "none") +
    
    # Customize labels and appearance
    labs(x = "Canopy Cover %", y = axis.labels[i]) +
    scale_y_continuous(breaks = seq(0, ceiling(y.max / 2) * 2, by = 2)) +
    scale_x_continuous(limits = c(x.min, x.max), breaks = c(1, 5, 10, 20)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10))  
  
  # Store each plot in the list
  plots.cancov[[i]] <- p
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Aspen Shrub Presence Marginal Effects Plots ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plots.aspshr <- list() # To store the plots

for (i in 1:10) {
  # Extract the current pair of data frames
  obs_df <- d.hab.list[[i]]
  pred_df <- hab.aspshr.predictions[[i]]
  
  obs_df <- obs_df %>%
    mutate(status.jittered = jitter(aspen.shrub, amount = 0.35),
           status.label = factor(aspen.shrub, levels = c(0,1), 
                                 labels = c("Absent", "Present")))
  
  y.max <- max(max(pred_df$upper90), max(obs_df$hi90))
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    # Observation points and error bars
    geom_errorbar(data = obs_df, aes(x = status.jittered, y = median, ymin = lo90, 
                                     ymax = hi90), width = 0, linewidth = 0.4, color = "lightgray") +
    geom_point(data = obs_df, aes(x = status.jittered, y = median), color = "darkgray", size = 0.6) +
    
    # Solid median lines (color and linewidth vary)
    geom_point(data = pred_df, aes(x = px, y = median), color = "black", size = 0) +
    geom_errorbar(data = pred_df, aes(x = px, ymin = lower90, ymax = upper90), color = "black",
                  linewidth = 1, width = 0.15) +
    
    guides(color = "none") +
    
    # Customize labels and appearance
    labs(x = "Aspen Shrub Presence", y = axis.labels[i]) +
    scale_y_continuous(breaks = seq(0, ceiling(y.max / 2) * 2, by = 2)) +
    scale_x_continuous(breaks = c(0,1), labels = levels(obs_df$status.label)) + 
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10))  
  
  # Store each plot in the list
  plots.aspshr[[i]] <- p
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# 
# Aspen Canopy Presence Marginal Effects Plots ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plots.aspcan <- list() # To store the plots

for (i in 1:10) {
  # Extract the current pair of data frames
  obs_df <- d.hab.list[[i]]
  pred_df <- hab.aspcan.predictions[[i]]
  
  obs_df <- obs_df %>%
    mutate(status.jittered = jitter(aspen.canopy, amount = 0.35),
           status.label = factor(aspen.canopy, levels = c(0,1), 
                                 labels = c("Absent", "Present")))
  
  y.max <- max(max(pred_df$upper90), max(obs_df$hi90))
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    # Observation points and error bars
    geom_errorbar(data = obs_df, aes(x = status.jittered, y = median, ymin = lo90, 
                                     ymax = hi90), width = 0, linewidth = 0.4, color = "lightgray") +
    geom_point(data = obs_df, aes(x = status.jittered, y = median), color = "darkgray", size = 0.6) +
    
    # Solid median lines (color and linewidth vary)
    geom_point(data = pred_df, aes(x = px, y = median), color = "black", size = 0) +
    geom_errorbar(data = pred_df, aes(x = px, ymin = lower90, 
                                      ymax = upper90), color = "black", linewidth = 1, width = 0.15) +
    
    guides(color = "none") +
    
    # Customize labels and appearance
    labs(x = "Aspen Canopy Presence", y = axis.labels[i]) +
    scale_y_continuous(breaks = seq(0, ceiling(y.max / 2) * 2, by = 2)) +
    scale_x_continuous(breaks = c(0,1), labels = levels(obs_df$status.label)) +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10))  
  
  # Store each plot in the list
  plots.aspcan[[i]] <- p
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create Species Richness Joint Marginal Effects Plot ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

plots.list <- list(plots.fire, plots.ysf, plots.aspcan, plots.aspshr, plots.cancov, plots.shrvol)

# Extract first element from each sublist
spprich.plots.list <- lapply(plots.list, `[[`, 1) 

# Create plot labels
plot.labels <- c("(e)*\u2020", "(f)*\u2020", "(a)*", "(b)", "(c)", "(d)*")

#*: stat support for main covariate
#single cros: stat support for NVC
#double corss: stat support for interaction (neither)

# Set y axis scale and plot label 
spprich.plots.list <- lapply(seq_along(spprich.plots.list), function(i) {
  spprich.plots.list[[i]] + theme(axis.title.y = element_blank()) +
    scale_y_continuous(breaks = seq(0,25, by = 5)) +
    annotate("text", x = Inf, y = Inf, label = plot.labels[i], 
             hjust = 1.1, vjust = 1.5, color = "black", size = 20/.pt)
})

# Extract the first plot legend (for shared color bar) 
legend_fire <- get_legend(
  spprich.plots.list[[1]] +
    guides(color = guide_colorbar(
      title = "Pre-fire Aspen Cover %",
      title.position = "top",
      barwidth = unit(6, "cm"),
      barheight = unit(0.75, "cm"),
      direction = "horizontal"
    )) +
    theme(legend.position = "bottom",
          legend.title.align = 0.5)
)

# Combine the plots in patchwork layout
combined_plot <- (spprich.plots.list[[3]] | spprich.plots.list[[4]] |
                    spprich.plots.list[[5]] | spprich.plots.list[[6]] |
                    spprich.plots.list[[1]] | spprich.plots.list[[2]]) +
  plot_layout(ncol = 2, nrow = 3)

# Add shared Y-axis label
shared_y_label <- wrap_elements(
  grid::textGrob("Species Richness", rot = 90, gp = gpar(fontsize = 12))
)

combined_plot <- (shared_y_label | combined_plot) +
  plot_layout(widths = c(0.02, 0.98))  # small width for the label

# Add the shared legend below 
final_plot <- combined_plot / wrap_elements(legend_fire) +
  plot_layout(heights = c(0.95, 0.1))  # main plots taller than legend

print(final_plot)

ggsave("draft figures/marginal_spp_rich.png", final_plot, width = 18, height = 24, units = "cm", 
       dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create Joint Plot of Marginal Effects Plot for guilds with significant relations (>1 spp change) ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Guilds with >1 species richness in response to covariates
# *: statistical support
# Shrub Volume - Shrub Nesters*
# Canopy Cover - None
# Aspen Shrub - None
# Aspen Canopy - None
# Fire Severity - Bark Insectivores*, Canopy Nesters, Shrub Nesters*, Foliage Insectivores*,
# Years since Fire - Secondary Cavity Nesters*, Ground Nesters*
# NVC (YSF) - Shrub Nesters*
# NVC (fire) - Ground Nesters*

# Guilds with statistical support for interactions
# YSF x NVC - Secondary Cavity Nesters*, Aerial Insectivores*, Ground Insectivores*
# NVC x Fire - Bark Insectivore*, Ground Nesters*

# Fire x NVC potentials
# >1 spp change with Fire, stat support for fire - Foliage, Shrub
# >1 spp change with NVC, stat support for NVC, stat support for inter. - Ground
# >1 spp change with Fire, stat support for fire, stat support for inter. - Bark

# YSF x NVC potentials
# >1 spp change with YSF, stat support for ysf, stat support for inter. - cavity2
# >1 spp change with YSF, stat support for ysf - ground nester
# >1 spp change with nvc, stat support for nvc - shrub
# <1 spp change with nvc, stat support for inter. - aerial, ground insectivores

# Fire or ysf and stat support: *
# >1 spp change with NVC and stat support: single cross
# Stat support for interaction: double cross

# Guilds must have >1 spp change in richness with either covariate 
# AND statistical support for that covariate 
# OR statistical support for the interaction

# Select plots for main paper focus plot

plots.list <- list(plots.fire, plots.ysf, plots.aspcan, plots.aspshr, plots.cancov, plots.shrvol)

# Select Different indices for each sublist
plot.indices <- list(c(3,7,9,10), c(2,6,8,9,10), NA, NA, NA, NA)

# Select corresponding elements
signif.plots <- Map(function(x, i) x[i], plots.list, plot.indices)

# Eliminate sublists that are not used
signif.plots <- signif.plots[-c(3,4,5,6)]

# Smush into one list
signif.plots <- do.call(c, signif.plots)

# Create plot labels
plot.labels <- c("(e)*\u2021", "(c)*", "(g)\u2020\u2021", "(i)*", "(a)\u2021", 
                 "(d)*\u2021", "(b)\u2021", "(f)*", "(h)\u2020")

# Lable plots
signif.plots <- lapply(seq_along(signif.plots), function(i) {
  signif.plots[[i]] +
    annotate("text", x = Inf, y = Inf, label = plot.labels[i], 
             hjust = 1, vjust = 1, color = "black", size = 20/.pt)
})

# Remove x axis labels from some plots
no.x.labels <- c(1:3,5:8)

signif.plots <- lapply(seq_along(signif.plots), function(i) {
  if (i %in% no.x.labels) {
    signif.plots[[i]] + theme(axis.title.x = element_blank())
  } else {
    signif.plots[[i]]  # No modification for other plots
  }
})

# Add color legend on right side for aspen NVC to plot 5 that will go on top
signif.plots[[5]] <- signif.plots[[5]] +
  guides(
    color = guide_colorbar(
      title = "Pre-fire Aspen Cover %",  # no need for \n since title is now above
      title.position = "top",
      barwidth = unit(6, "cm"),
      barheight = unit(0.75, "cm"),
      direction = "horizontal"
    ),
    fill = "none"
  ) +
  theme(
    legend.position = c(2.1, 0.1),
    legend.justification = c(1, 0),
    legend.title = element_text(size = 10, vjust = 0.5, hjust = 0.5, angle = 0),
    legend.text = element_text(size = 10),
    legend.title.align = 0.5  # centers title above the bar
  )

# patchwork design, with first row having space for the legend
design <- "
AA##
BBCC
DDEE
FFGG
HHII
"

# combine the plots
combined_marginal_plot <- (
  signif.plots[[5]] | signif.plots[[7]] |
    signif.plots[[2]] | signif.plots[[6]] |
    signif.plots[[1]] | signif.plots[[8]] |
    signif.plots[[3]] | signif.plots[[9]] |
    signif.plots[[4]] | plot_spacer()
) +
  plot_layout(design = design)

# Create shared y axis label
shared_y_label <- wrap_elements(
  grid::textGrob("Guild Richness", rot = 90, gp = gpar(fontsize = 12))
)

# Add this as an extra column to the combined plot
combined_marginal_plot <- (shared_y_label | combined_marginal_plot) +
  plot_layout(widths = c(0.02, 0.95))  # small width for label column

print(combined_marginal_plot)

ggsave("draft figures/guild_supported_interaction.png", combined_marginal_plot, width = 18, 
       height = 24, units = "cm", dpi = 600)

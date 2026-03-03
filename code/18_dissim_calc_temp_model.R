# Calculate jaccard dissimlarities for all within-year, between-site pairs and 2019-2024 within-site pairs
# Model dissimilarity (2019-2024) ~ NVC
# Plot dissimilarity ~ NVC

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Install packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(HDInterval)
library(brms)
library(ggplot2)
library(betapart)
library(patchwork)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Removes everything after the last hyphen
extract_prefix <- function(name) {
  sub("-[^-]+$", "", name)  
}

# EXtract everything after last hyphen
extract_suffix <- function(x) {
  as.numeric(sub(".*-(\\d+)$", "\\1", x)) 
}

# Create list of all survey pairwise combinations
generate_pairwise_combinations <- function(surveys) {
  combn(surveys, 2, FUN = paste, collapse = "_") # Generate all pairwise combinations
}

# Remove latent occupancy (u) observations derived from data imputation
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

# Calculate beta dissim values for each pair and create a matrix of iter x pairs for each metric
calculate_beta <- function(mat_list, survey.pairs.df) {
  # Step 1: Generate the list of dissimilarity metrics for each matrix in the list
  beta_list <- lapply(mat_list, function(mat) beta.pair(mat, index.family = "jaccard"))
  
  # Step 2: Extract the `dist` objects for each metric from the list of beta.pair results
  jac_dist_list <- lapply(beta_list, function(beta) beta$beta.jac)
  turn_dist_list <- lapply(beta_list, function(beta) beta$beta.jtu)
  nest_dist_list <- lapply(beta_list, function(beta) beta$beta.jne)
  
  # Step 3: Return the lists of `dist` objects for Jaccard, Turnover, and Nestedness metrics
  dist_list_list <- list(
    jacc = jac_dist_list,
    turn = turn_dist_list,
    nest = nest_dist_list
  )
  
  # Step 4: Turn list of dist objects for each metric into a matrix (rows = iter, cols = pairs)
  dist_matrix_list <- list()
  
  for (i in seq_along(dist_list_list)) {
    # Get the current list of dist objects (e.g., Jaccard, Turnover, Nestedness)
    dist_list <- dist_list_list[[i]]
    
    # Convert each dist object into a vector and combine them into a matrix
    dist_matrix_list[[i]] <- do.call(rbind, lapply(dist_list, function(dist_obj) {
      # Convert each dist object into a vector (excluding the diagonal)
      as.vector(dist_obj)
    }))
  }
  
  # Step 5: Filter columns to keep only pairs with keep.pair == 1
  keep <- survey.pairs.df$keep.pair == 1
  
  for (i in seq_along(dist_matrix_list)) {
    dist_matrix_list[[i]] <- dist_matrix_list[[i]][, keep, drop = FALSE]
    colnames(dist_matrix_list[[i]]) <- survey.pairs.df$survey.pairs[keep]
  }
  
  return(dist_matrix_list)
}

# Calculate mean, median, sd, 90% and 95% quantiles of distance for each survey-survey pair
dist.stat <- function(mat) {
  mean.dis <- apply(mat, 2, mean)
  sd.dis <- apply(mat, 2, sd)
  max.dis <- apply(mat, 2, max)
  min.dis <- apply(mat, 2, min)
  median.dis <- apply(mat, 2, median)
  quantile.dis <- apply(mat, 2, quantile, probs = c(0.025, 0.05, 0.95, 0.975))
  
  quantile.dis <- t(quantile.dis)
  
  summ.dist <- data.frame(
    mean = mean.dis,
    sd = sd.dis,
    median = median.dis,
    minimum = min.dis,
    perc2.5 = quantile.dis[,1],
    perc5 = quantile.dis[,2],
    perc95 = quantile.dis[,3],
    perc97.5 = quantile.dis[,4],
    maximum = max.dis
  ) 
  return(summ.dist)
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

out <- readRDS(file = "model runs/MR_JAGS_20250701_disturb_autolog.rds")
Y.FR <- read.csv("analysis data/Y.FR.csv")
cov <- read.csv("analysis data/cov.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create covariate and survey data frames and vectors ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov <- cov %>% arrange(survey) # Arrange covariate values in same order as site in model output

cov.turn <- cov %>%
  select(c(trans.pt, aspen.NVC)) %>% 
  mutate(NVC.z = (function(x) (x - mean(x, na.rm = T)) / sd(x, na.rm = T))(aspen.NVC)) %>%
  distinct(trans.pt, .keep_all = T) %>%
  rename(site = trans.pt)

cov.mu <- mean(cov.turn$aspen.NVC)
cov.sigma <- sd(cov.turn$aspen.NVC)

# Create species list
spp <- colnames(Y.FR)
spp <- spp[3:ncol(Y.FR)]

# Create site list
site <- unique(cov$trans.pt)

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

# Create missed data frame
missed <- cov %>%
  select(c(point.ID, Year.ID, survey.ID)) %>%
  pivot_wider(names_from = Year.ID, values_from = survey.ID) %>%
  select(c(2:7)) %>%
  select(order(names(.))) %>%
  mutate(across(everything(), ~if_else(is.na(.), 1, 0)))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Calculate pairwise Jaccard, turnover, and nestedness metrics for all survey pairs ####
# in all iterations ### SKIP UNLESS YOU ARE RECALCULATING DISSIM ###
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Prep derived z matrices for dissimilarity calculations
u <- out$sims.list$u

# Label dimensions
dimnames(u) <- list(
  c(1:8100), # rows are iterations x
  c(site), # columns are sites y
  c(2019:2024), # slices are years z
  c(spp)) # spp are cubes (xyz)

# Remove imputed latent occupancy (u) values replacing them with NAs
u <- remove_imputed(u, missed)

# Create site and year name lists based on their orders in the data array
site.names <- as.vector(dimnames(u)[[2]])
year.names <- as.vector(dimnames(u)[[3]])

# Create list of site-year names for labeling 3d array 
surveys.all <- as.vector(t(outer(site.names, year.names, paste, sep = "-")))

# Condense into site x years
u <- aperm(u, c(1,3,2,4)) # swap site and year dimensions so R fills year columns first when creating 3d array

# Create 3D array (iter x year-site x spp)
u <- array(u, dim = c(dim(u)[[1]], dim(u)[[3]]*dim(u)[[2]], dim(u)[[4]])) 

# Lable dimensions of new 3D array
dimnames(u) <- list(
  c(1:8100),
  surveys.all,
  spp)

# Drop missed surveys
na_mask <- is.na(u) # label each array value as TRUE if NA
na_cols <- apply(na_mask, 2, all) # label as TRUE columns for which all vals are NAs
u <- u[, !na_cols, ,drop = F] # drop missed surveys 

# Transform array to the correct dimensions for betapart
dimen <- dim(u) # Create vector of dimensions for transposed array creation
trans.u <- array(NA, dim = c(dimen[2], dimen[3], dimen[1])) 

for(r in 1:dimen[1]) {
  trans.u[,,r] <- u[r,,]
}
dim(trans.u) # check dimensions

# Transform array into a list of matrices
iter.u <- lapply(1:dim(trans.u)[3], function(i) trans.u[,,i])

# Calculate beta dissim values for each pair and create a matrix of iter x pairs for each metric
iter.dist <- calculate_beta(iter.u, survey.pairs.df)

names(iter.dist) <- c("jacc", "turn", "nest")

save(iter.dist, file = "derived data/dissim_intrayear_and_intrasite2019to24.RData")

# Check number of pairs within years 16549
pairs.by.year <- cov %>%
  group_by(Year.ID) %>%
  summarise(count = n()) %>%
  mutate(pairs = (count * (count - 1)) / 2)

sum(pairs.by.year$pairs)

# Check number of sites surveyed in 2019 and 2024 945
pairs.by.site <- cov %>%
  group_by(point.ID) %>%
  summarise(count = n()) %>%
  mutate(pairs = (count * (count - 1)) / 2)

sum(pairs.by.site$pairs)

# This is the number of pairs that should be in iter.dist
sum(sum(pairs.by.year$pairs), sum(pairs.by.site$pairs))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Filter down all pairwise matrices to relevant ones (only intrasite 2019-2024) ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Load data from previous section
load("derived data/dissim_intrayear_and_intrasite2019to24.RData")

# Create vector or column indices to keep in the iter.dist
survey.pairs.intrasite <- survey.pairs.df %>%
  filter(keep.pair == 1) %>%
  mutate(keep.pair.intrasite = ifelse(site1 == site2 & (site1.yr %in% c(2019, 2024) &
                                                          site2.yr %in% c(2019, 2024)), 1, 0))

# Filter matrix to pairs that are between 2019 and 2024
site.dist.19.24 <- lapply(iter.dist, function(mat) {
  keep <- survey.pairs.intrasite$keep.pair.intrasite == 1
  mat[, keep, drop = FALSE]  # Filter columns where the condition is TRUE
})

# Remove parts of column names after the third hyphen
site.dist.19.24 <- lapply(site.dist.19.24, function(mat) {
  colnames(mat) <- sub("^(([^-]*-){3}[^-]*)-.*$", "\\1", colnames(mat))
  return(mat)
})

# Create posterior distribution summary stats for each 2019-2024 site pair
site.dist.19.24.summ <- lapply(site.dist.19.24, function(mat) dist.stat(mat))

# Create site column for each data frame based on rownames
site.dist.19.24.summ <- lapply(site.dist.19.24.summ, function (df) {
  df$site <- rownames(df)
  return(df)
})

# Add covariate columns
site.dist.df <- lapply(site.dist.19.24.summ, function(df) {
  df.merge <- merge(cov.turn, df, by = "site") 
  return(df.merge)
})

save(site.dist.df, file="derived data/temp_dissim_2019to24.RData")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Fit 2019 v 2024 Turnover model ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

load("derived data/temp_dissim_2019to24.RData")

jacc.df <- site.dist.df[[1]]
turn.df <- site.dist.df[[2]]
nest.df <- site.dist.df[[3]]

# Model turnover, dissim, and nestedness as function of pre-fire aspen cover
jacc.fit.NVC <- brm(mean | se(sd, sigma = TRUE) ~ NVC.z, 
                family = gaussian(link = "logit"),
                prior = c(set_prior("logistic(0,1)", class = "Intercept"),
                          set_prior("normal(0,1)", class = "b"),
                          set_prior("normal(0,1)", class = "sigma", lb = 0)),
                data = jacc.df, chains = 3, cores = 3, iter = 3000)

turn.fit.NVC <- brm(mean | se(sd, sigma = TRUE) ~ NVC.z, 
                    family = gaussian(link = "logit"),
                    prior = c(set_prior("logistic(0,1)", class = "Intercept"),
                              set_prior("normal(0,1)", class = "b"),
                              set_prior("normal(0,1)", class = "sigma", lb = 0)),
                    data = turn.df, chains = 3, cores = 3, iter = 3000)

nest.fit.NVC <- brm(mean | se(sd, sigma = TRUE) ~ NVC.z, 
                      family = gaussian(link = "logit"),
                      prior = c(set_prior("logistic(0,1)", class = "Intercept"),
                                set_prior("normal(0,1)", class = "b"),
                                set_prior("normal(0,1)", class = "sigma", lb = 0)),
                      data = nest.df, chains = 3, cores = 3, iter = 3000)

summary(jacc.fit.NVC)
summary(turn.fit.NVC)
summary(nest.fit.NVC)

jacc.models <- list(jacc.fit = jacc.fit.NVC, turn.fit = turn.fit.NVC, nest.fit = nest.fit.NVC)

save(jacc.models, file = "model runs/intrasite_dissim_models.RData")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Summarize data for temporal model ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

load(file = "model runs/intrasite_dissim_models.RData")

# Create summary data frame of intercept and coefficeint posterior distributions
results <- data.frame()

for (model_name in names(jacc.models)) {
  model <- jacc.models[[model_name]]
  
  # Extract 80% credible intervals
  ci_90 <- posterior_summary(model, probs = c(0.05, 0.5, 0.95))
  ci_90 <- ci_90[1:2,]
  params <- rownames(ci_90)
  
  intercept_samples <- as.matrix(as_draws_df(model, variable = params[1]))
  dissim_samples <- plogis(intercept_samples[,1])
  ci_90_dissim <- quantile(dissim_samples, probs = c(0.05, 0.5, 0.95))
  
  # Combine into a data frame
  combined <- data.frame(
    Model = model_name,
    Parameter = c(params, "mean.dissim"),
    CI_90_Lower = c(ci_90[, "Q5"], ci_90_dissim[1]),
    median = c(ci_90[, "Q50"], ci_90_dissim[2]),
    CI_90_Upper = c(ci_90[, "Q95"], ci_90_dissim[3])
  )
  
  # Add the combined results to the list with model index
  results <- rbind(results, combined)
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Summary table for model coefficients ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

temp.diss.posterior <- results %>%
  rename(param = Parameter) %>%
  select(Model, param, CI_90_Lower, median, CI_90_Upper) %>%
  rename(lo90 = CI_90_Lower, hi90 = CI_90_Upper) %>%
  mutate(lo90 = round(lo90, 2),
         hi90 = round(hi90,2),
         median = round(median,2),
         BCI = paste(median, " (" , lo90, ", ", hi90, ")", sep = "")) %>%
  select(param,Model,BCI) %>%
  pivot_wider(names_from = param, values_from = BCI)

write.csv(temp.diss.posterior, "draft figures/2019-2024_temporal-dissim_model-coeffs.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Predict data based on model coefficients for each model ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Set up a sequence for the primary covariate (e.g., fire.severity)
res <- 1000
quants <- quantile(cov.turn$NVC.z, probs = c(0.05, 0.95))
px <- seq(quants[1], quants[2], length.out = res)

# Create a function to make predictions for each model at each level of the second covariate
predict_for_model <- function(model) {
  posterior <- as_draws_df(model)
  py <- matrix(NA, nrow = nrow(posterior), ncol = res)
  qy <- matrix(NA, nrow = res, ncol = 3)
  
  # Loop through `px` sequence to calculate predictions
  for (j in 1:res) {
    py[, j] <- plogis(posterior$b_Intercept +
                     posterior$b_NVC.z * px[j])  # Only include the necessary term
    qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95))
  }
  
  # Convert to data frame without `second_level`
  df <- data.frame(
    px = px,
    lower90 = qy[, 1],
    median = qy[, 2],
    upper90 = qy[, 3]
  )
  
  list(
    df = df,
    py = py
  )
}

# Apply the function to each model storing results in a list
pred <- map(jacc.models, predict_for_model)

predictions <- lapply(pred, `[[`, "df")

# Give prediction same names as observed dissim.df list
list.order <- c("jacc", "turn", "nest")
names(predictions) <- list.order

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Plot predicted data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

load("derived data/temp_dissim_2019to24.RData")

# Create plot and axis labels
plot.labels <- c("(a)", "(b)", "(c)")

axis.labels <- c("Total Dissimilarity", "Turnover", "Nestedness")

# Create three plots of dissim ~ NVC
plots <- list() # To store the plots

for (i in 1:3) {
  # Extract the current pair of data frames
  obs_df <- site.dist.df[[i]]
  pred_df <- predictions[[i]]
  
  x.max <- max(obs_df$aspen.NVC)
  y.max <- 1
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    geom_errorbar(data = obs_df, aes(x = aspen.NVC, y = median, ymin = perc5, 
                                     ymax = perc95), width = 0.0, linewidth = 0.4, 
                  color = "lightgray") +
    geom_point(data = obs_df, aes(x = aspen.NVC, y = median), color = "darkgray",
               size = 0.6) +
    
    # Median line
    geom_line(data = pred_df, aes(x = px * cov.sigma + cov.mu, 
                                  y = median), linewidth = 1, color = "black") +
    
    # Shaded ribbons lower and upper quantile lines with same color as median
    geom_ribbon(data = pred_df, aes(x = px * cov.sigma + cov.mu, ymin = lower90, ymax = upper90), 
                alpha = 0.2, fill = "black", show.legend = F) + 
    
    # Lower and upper quantile lines
    #geom_line(data = pred_df, aes(x = px * cov.sigma + cov.mu, 
     #                             y = lower90), linewidth = 1, linetype = "dashed", color = "black") +
    #geom_line(data = pred_df, aes(x = px * cov.sigma + cov.mu, 
     #                             y = upper90), linewidth = 1, linetype = "dashed", color = "black") +
    
    guides(linetype = "none", linewidth = "none") +
    
    # Customize labels and appearance
    labs(x = "Pre-fire Aspen Cover %", y = axis.labels[i]) +
    theme_classic() +
    scale_y_continuous(limits = c(0, 1)) +
    scale_x_continuous(limits = c(0, 41), breaks = c(0, 10, 20, 30, 40)) +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10)) + 
    
    # Annotation based on df1's max values
    annotate("text", x = 40, y = 1, label = plot.labels[i],
             hjust = 1, vjust = 1, color = "black", size = 20/.pt) 
  
  # Store each plot in the list
  plots[[i]] <- p
}

print(plots)

plot_list <- plots

# Remove x axis labels from some plots
no.x.labels <- c(1:2)

plot_list <- lapply(seq_along(plot_list), function(i) {
  if (i %in% no.x.labels) {
    plot_list[[i]] + theme(axis.title.x = element_blank())
  } else {
    plot_list[[i]]  # No modification for other plots
  }
})

design <- "
A
B
C"

combined_dissim_plot <- (plot_list[[1]] |  plot_list[[2]] | plot_list[[3]]) + 
  plot_layout(design = design)

print(combined_dissim_plot)

ggsave("draft figures/dissim_NVC_plots.png", combined_dissim_plot, width = 9, 
       height = 24, units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Calculate predicted dissim changes with NVC ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Extract all predictions
pred.py <- lapply(pred, `[[`, "py")

# Calculate difference in richness due to can.cov and shr.vol and their bci's
py_delta <- lapply(seq_along(pred.py), function(i) {
  
  model <- pred.py[[i]]
  model_name <- names(pred.py)[i]
  
  # Calculate difference in richness between low and high shr.vol and can.cov
  diff_draws <- model[, ncol(model)] - model[, 1]
  
  diff_bci <- c(median = median(diff_draws),
      lower90 = quantile(diff_draws, 0.05),
      upper90 = quantile(diff_draws, 0.95))
  
  diff_bci <- as.data.frame(diff_bci)
  diff_bci$model <- model_name
  diff_bci$param <- c("median", "lower90", "upper90")
  return(diff_bci)
})

temp_dist_delta.df <- do.call(rbind, py_delta)


# Produce summary table for model coefficients from spatial dissimilarity model
# Produce beta coefficient plots for spatial dissimilarity model
# Produce marginal effects plots for spatial dissimilarity model

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Install packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(patchwork)
library(tidyverse)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Read in intersite dissimilarity estimates
year.dist.final <- readRDS("derived data/intersite_dissim.rds")

# Read in model results
jacc.dissim <- readRDS("model runs/intersite_jaccard_stan.rds")
turn.dissim <- readRDS("model runs/intersite_turnover_stan.rds")
nest.dissim <- readRDS("model runs/intersite_nestedness_stan.rds")

model.list <- list(jacc.dissim, turn.dissim, nest.dissim)

summ <- summary(nest.dissim)$summary

# Read in covariate data
cov <- read.csv("analysis data/cov.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prep covariate data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov.dissim <- cov %>% 
  arrange(survey) %>%
  select(c(survey, aspen.NVC, trans.pt, Year)) %>%
  rename(site = trans.pt, year = Year) %>%
  distinct(site, .keep_all = T) %>%
  select(-c(survey, year))

nvc.dist <- dist(cov.dissim$aspen.NVC)
nvc.dist.mu <- mean(nvc.dist)
nvc.dist.sd <- sd(nvc.dist)
nvc.dist.z <- (nvc.dist - nvc.dist.mu) / nvc.dist.sd

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Produce summary table of posterior distributions for three models ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

dissim.models <- c(jacc.dissim, turn.dissim, nest.dissim)
names(dissim.models) <- c("jacc", "turn", "nest")

# Create summary stats data frame for 2019 models
results <- list()

for (model_name in names(dissim.models)) {
  
  model <- dissim.models[[model_name]]
  
 # model <- dissim.models[["jacc"]]
  
  intercept_draws <- rstan::extract(model, pars = "alpha_mu", 
                                               permuted = T)
  dissim_draws <- plogis(intercept_draws$alpha_mu)
  dissim_quants <- quantile(dissim_draws, probs = c(0.05, 0.5, 0.95))
  
  # Extract posterior summary
  sum_stats <- as.data.frame(rstan::summary(model, probs = c(0.05, 0.5, 0.95), 
                                            pars = c("alpha_mu","geo_dist_b",
                                                     "geo_dist_sq_b","nvc_diff_b",
                                                     "ysf_b", "ysf_x_nvc_b",
                                                     "sigma_site"))$summary)

  params <- rownames(sum_stats)
  
  # Extract 90% credible intervals
  ci_90_Lower <- sum_stats[params, "5%"]
  median <- sum_stats[params, "50%"]
  ci_90_Upper <- sum_stats[params, "95%"]
  
  # Combine into a data frame
  combined <- data.frame(
    Model = rep(model_name, length(c(params, dissim_quants[1]))),
    Parameter = c(params, "mean.dissim"),
    CI_90_Lower = c(ci_90_Lower, dissim_quants[1]),
    Median = c(median, dissim_quants[2]),
    CI_90_Upper = c(ci_90_Upper, dissim_quants[3])
  )
  
  # Store the results in the list
  results[[model_name]] <- combined
}

results.df <- do.call(rbind, results)

# Create summary table from spatial dissimilarity model results
spatial.dissim.posterior <- results.df %>%
  select(Parameter, CI_90_Lower, Median, CI_90_Upper, Model) %>%
  rename(param = Parameter) %>%
  rename(lo90 = CI_90_Lower, hi90 = CI_90_Upper) %>%
  mutate(lo90 = round(lo90,2),
         hi90 = round(hi90,2),
         median = round(Median,2),
         BCI = paste(median, " (" , lo90, ", ", hi90, ")", sep = ""),
         BCI = ifelse(!param %in% c("alpha_mu", "sigma_site") & lo90 > 0, paste0(BCI, "*"), 
                      ifelse(!param %in% c("alpha_mu", "sigma_site") & lo90 < 0 & hi90 < 0, paste0(BCI,"*"), 
                             BCI))) %>%
  select(param,Model,BCI) %>%
  pivot_wider(names_from = param, values_from = BCI)

write.csv(spatial.dissim.posterior, "draft figures/spatial_dissim_posteriors.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create dissim beta plots ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

results.plot <- results.df %>%
  filter(!str_detect(Parameter, "sigma|sigms_site")) %>%
  mutate(param = case_when(
    Parameter == "alpha_mu"      ~ "Intercept",
    Parameter == "nvc_diff_b"    ~ "{gamma^S}[Delta*\"Asp.PreF\"]", 
    Parameter == "ysf_b"         ~ "{gamma^S}[\"Years since Fire (YSF)\"]",
    Parameter == "ysf_x_nvc_b"   ~ "{gamma^S}[Delta*\"Asp.PreF x YSF\"]", 
    Parameter == "geo_dist_b"    ~ "{gamma^S}[\"Distance\"]",
    Parameter == "geo_dist_sq_b" ~ "{gamma^S}[Distance^2]"),
    bb.supp = ifelse(CI_90_Lower > 0, "pos", 
                     ifelse(CI_90_Lower < 0 & CI_90_Upper < 0, 
                            "neg", "none")),
    errorbar = ifelse(bb.supp == "pos" | bb.supp == "neg", 1, 0.5)) %>%
  mutate(Metric = case_when(
    Model == "jacc" ~ "Total",
    Model == "nest" ~ "Nestedness",
    Model == "turn" ~ "Turnover")) 

# Create beta coeff plot
metric.order <- rev(c("Total", "Turnover", "Nestedness"))

results.plot.beta <- results.plot %>%
  filter(param != "Intercept") %>%
  mutate(Metric = factor(Metric, levels = metric.order))

results.plot.beta$param_expr <- parse(text = results.plot.beta$param)

# Okabe-Ito palette
palette <- c("#E6AB02", "#66A61E", "#7570B3")

order <- rev(c("{gamma^S}[Delta*\"Asp.PreF\"]", "{gamma^S}[\"Years since Fire (YSF)\"]", 
               "{gamma^S}[Delta*\"Asp.PreF x YSF\"]", "{gamma^S}[\"Distance\"]", 
               "{gamma^S}[Distance^2]"))

dissim.beta <- ggplot(results.plot.beta, aes(x = factor(param, levels =order), 
                                             y = Median, color = Metric)) +
  geom_point(size = 2, position = position_dodge(width = 0.5)) +   
  geom_errorbar(aes(ymin = CI_90_Lower, ymax = CI_90_Upper), linewidth = results.plot.beta$errorbar, 
                width = 0, position = position_dodge(width = 0.5))  +  # Add error bars
  scale_color_manual(values = palette) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.75) +
  theme_classic(base_size = 10) +
  scale_y_continuous(limits = c(-0.15, 0.1), breaks = c(-0.15, -0.1, -0.05, 0, 0.05, 0.1)) +
  coord_flip() + # Flip coordinates for better readability
  labs(y = "Coefficient Estimate", x = NULL) +
  theme(
    legend.title = element_text(size = 10, color = "black"), 
    legend.text = element_text(size = 8, color = "black"),
    legend.key.height = unit(0.8, "lines"),
    axis.text.x = element_text(size = 8, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    legend.position = c(0.88, 0.14)) +
    guides(color = guide_legend(reverse = TRUE, title = "Metric")) +
  scale_x_discrete(labels = function(x) parse(text = x))
  
print(dissim.beta)

ggsave("draft figures/spatial_dissim_betas.png", plot = dissim.beta, width = 12, height = 9, 
       units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Marginal Effects Plots nvc X dist####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Predict data based on model coefficents for each model
# Set up a sequence for the primary covariate (
res <- 1000
quants <- quantile(nvc.dist.z, probs = c(0.05, 0.95)) # Set 5th and 95th percentiles for plotting

px <- seq(quants[1], quants[2], length.out = res)

years <- as.vector(scale(c(1:6))) # Set up vector of years

# Create a function to make predictions for each model at each level of the second covariate
predict_for_model <- function(model, years) {
  # Set second covariate to the desired level
  
  posterior <- rstan::extract(model, pars = c("alpha_mu", "nvc_diff_b", "ysf_b",
                                              "ysf_x_nvc_b"))
  posterior <- data.frame(alpha_mu = posterior[[1]], nvc_diff_b = posterior[[2]],
                          ysf_b = posterior[[3]], ysf_x_nvc_b = posterior[[4]])
  
  # Number of posterior draws
  n_draws <- length(posterior$alpha_mu)
  
  pred <- list()
  
  for (year in years) {
  
    # Create a matrix for predictions with res columns and posterior draws rows
    py <- matrix(NA, n_draws, ncol = res)
    
    # Empty matrix to store quantiles
    qy <- matrix(NA, nrow = res, ncol = 3)
  
    # Loop through px sequence to calculate predictions
    for (j in 1:res) {
      py[, j] <- plogis(posterior$alpha_mu + posterior$nvc_diff_b * px[j] +
                          posterior$ysf_b * year + 
                          posterior$ysf_x_nvc_b * year * px[j])
      
      qy[j, ] <- quantile(py[, j], probs = c(0.05, 0.5, 0.95))
    }
  
    # Convert to data frame
    pred[[as.character(year)]] <- data.frame(
      px = px,
      lower90 = qy[, 1],
      median = qy[, 2],
      upper90 = qy[, 3],
      year = year,
      year.factor = as.factor(year)
    )
  }
  
  do.call(rbind,pred)
  
}

# Apply the function to each model and each level, storing results in a list
predictions <- map(model.list, predict_for_model, years = years)

# Filter predictions data frames to year one and year six
predictions.yr1.yr6 <- lapply(predictions, function (df) {
  df <- df %>% filter(year == min(year) | year == max(year))
})

# Pull out min and max values
rows_to_keep <- c(1, 1000, 1001, 2000)
min.max.pred <- as.data.frame(
  do.call(rbind, lapply(predictions.yr1.yr6, function(df)
    df[rows_to_keep, , drop = FALSE]))
)

min.max.pred <- min.max.pred %>%
  mutate(year = rep(c(1,1,6,6), times = 3),
         metric = c(rep("jacc", times = 4),
                    rep("turn", times = 4),
                    rep("nest", times = 4)))

min.max.change <- min.max.pred %>%
  group_by(metric, year) %>%
  summarise(diff = first(median) - last(median),
            diff.min = ifelse(first(median) > last(median), 
                              first(lower90) - last(upper90),
                              last(lower90) - first(upper90)), 
            
            diff.max = ifelse(first(median) > last(median),
                              first(upper90) - last(lower90),
                              last(upper90) - first(lower90)))

list.order <- c("jacc", "turn", "nest")
names(predictions.yr1.yr6) <- list.order

# Create plot and axis labels
plot.labels <- c("(a)", "(b)", "(c)")

axis.labels <- c("Total Dissimilarity", "Turnover", "Nestedness")

#y.max <- c(max(ceiling(predictions.yr1.yr6[[1]]$upper90 * 10) / 10), 
 #          max(ceiling(predictions.yr1.yr6[[2]]$upper90 * 10) / 10),
  #         max(ceiling(predictions.yr1.yr6[[3]]$upper90 * 10) / 10))

#y.min <- c(min(floor(predictions.yr1.yr6[[1]]$lower90 * 10) / 10), 
 #          min(floor(predictions.yr1.yr6[[2]]$lower90 * 10) / 10),
  #         min(floor(predictions.yr1.yr6[[3]]$lower90 * 10) / 10))

y.breaks <- list(c(0.65, 0.7, 0.75, 0.8, 0.85),
                 c(0.6, 0.65, 0.7, 0.75, 0.8),
                 c(0, 0.05, 0.1, 0.15, 0.2))

dark2_two <- c("#1B9E77", "#D95F02")

plots <- list() # To store the plots

for (i in 1:3) {
  # Extract the current pair of data frames
  #obs_df <- year.dist.final[[i]]
  pred_df <- predictions.yr1.yr6[[i]]
  
  # Create a ggplot for the current pair of data frames
  p <- ggplot() +
    #geom_errorbar(data = obs_df, aes(x = nvc_diff * nvc.dist.sd + nvc.dist.mu, 
     #                                y = median, ymin = perc5, ymax = perc95), 
      #            width = 0.0, linewidth = 0.4, color = "lightgray") +
    #geom_point(data = obs_df, aes(x = nvc_diff * nvc.dist.sd + nvc.dist.mu, 
     #                             y = median), color = "darkgray", size = 0.6) +
    
    # Median line
    geom_line(data = pred_df, aes(x = px * nvc.dist.sd + nvc.dist.mu, y = median,
                                  color = year.factor), linewidth = 1) +
    
    # Lower and upper quantile lines
    geom_ribbon(data = pred_df, aes(x = px * nvc.dist.sd + nvc.dist.mu, 
                                    ymin = lower90, ymax = upper90, 
                                    fill = year.factor, group = year.factor), 
                alpha = 0.2, color = NA, show.legend = F) +
    
    guides(color = "none") +
    
    scale_color_manual(values = dark2_two) +
    scale_fill_manual(values = dark2_two) +
    
    # Customize labels and appearance
    labs(x = expression(Delta * "Pre-fire Aspen Cover %"), y = axis.labels[i]) +
    scale_y_continuous(limits = c(min(y.breaks[[i]]), max(y.breaks[[i]])), breaks = y.breaks[[i]]) +
    theme_classic() +
    theme(
      axis.text.x = element_text(color = "black", size = 8),
      axis.text.y = element_text(color = "black", size = 8),
      axis.ticks.x = element_line(color = "black"),
      axis.ticks.y = element_line(color = "black"),
      axis.title.y = element_text(size = 10), 
      axis.title.x = element_text(size = 10)) +
      #plot.margin = margin(10, 30, 10, 10)) + 
    
    # Annotation based on df1's max values
    annotate("text", x = max(pred_df$px * nvc.dist.sd + nvc.dist.mu), 
             y = max(y.breaks[[i]]), 
             label = plot.labels[i],
             hjust = 1, vjust = 1, color = "black", size = 20/.pt) 
  
  # Store each plot in the list
  plots[[i]] <- p
}

print(plots[[1]])
print(plots)

# Remove x axis labels from some plots
no.x.labels <- c(1:2)

plots <- lapply(seq_along(plots), function(i) {
  if (i %in% no.x.labels) {
    plots[[i]] + theme(axis.title.x = element_blank())
  } else {
    plots[[i]]  # No modification for other plots
  }
})

design <- "
A
B
C"

combined_dissim_plot <- (plots[[1]] |  plots[[2]] | plots[[3]]) + 
  plot_layout(design = design)

print(combined_dissim_plot)

ggsave("draft figures/spatial_dissim_plots.png", combined_dissim_plot, width = 9, 
       height = 24, units = "cm", dpi = 600)

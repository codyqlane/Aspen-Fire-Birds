# Create covariate correlation summary tables and figures for appendices

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Install packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
library(tidyverse)
library(patchwork)
library(ggplot2)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov <- read_csv("analysis data/cov.csv")
det.cov <- read_csv("analysis data/detection_covariates.csv")

cov <- full_join(cov, det.cov, by="survey")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# create summary stats table for covariates ####
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# filter down to used covariates
cov2 <- cov %>%
  mutate(aspen.canopy.presence = ifelse(live.aspen.canopy > 0, 1, 0),
         aspen.shrub.presence = ifelse(AS.shrub > 0, 1, 0)) %>%
  select(YSF, fire.severity, aspen.NVC, shrub.vol, canopy.cover, aspen.canopy.presence,
         aspen.shrub.presence, time.since.sunrise, jday) 
  
# Create summary table
cov.summary <- data.frame(
  Mean = round(apply(cov2, 2, mean), 2),
  Median = round(apply(cov2, 2, median), 2),
  percentile25 = round(apply(cov2, 2, function(x) quantile(x, probs = 0.25)), 2),
  percentile75 = round(apply(cov2, 2, function(x) quantile(x, probs = 0.75)), 2),
  percentile5 = round(apply(cov2, 2, function(x) quantile(x, probs = 0.05)), 2),
  percentile95 = round(apply(cov2, 2, function(x) quantile(x, probs = 0.95)), 2),
  minimum = round(apply(cov2, 2, min), 2),
  maximum = round(apply(cov2, 2, max), 2)) %>%
  mutate("25%-ile, 75%-ile" = paste(percentile25, ", ", percentile75, sep = ""),
         "5%-ile, 95%-ile" = paste(percentile5, ", ", percentile95, sep = ""),
         "Min, Max" = paste(minimum, ", ", maximum, sep = "")) %>%
  select(Mean, Median, "25%-ile, 75%-ile", "5%-ile, 95%-ile", "Min, Max")

write.csv(cov.summary, "draft figures/covariate_summary.csv")

# Summarize number of 1s and 0s for aspen presence
aspen.canopy.presence <- sum(ifelse (cov$live.aspen.canopy > 0, 1, 0))
aspen.shrub.presence <- sum(ifelse (cov$AS.shrub > 0, 1, 0))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Covariate correlation table ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Compute correlation matrix
cov.occ <- cov2 %>%
  mutate(shrub.vol.sqrt = sqrt(shrub.vol)) %>%
  select(c(YSF, aspen.NVC, fire.severity, aspen.shrub.presence, shrub.vol.sqrt, 
           aspen.canopy.presence, canopy.cover))

# Initialize matrix to store p-values

df <- as.data.frame(lapply(cov.occ, as.numeric))

cov.corr <- data.frame(
  var1 = character(),
  var2 = character(),
  pearson = numeric(),
  p.val = numeric()
)

# Loop through each pair of variables
for (i in 1:(ncol(df) - 1)) {
  for (j in (i + 1):ncol(df)) {
    # Perform correlation test
    corr_test <- cor.test(df[, i], df[, j], method="pearson")
    
    cov.corr <- rbind(
      cov.corr,
      data.frame(
        var1 = names(df)[i],
        var2 = names(df)[j],
        pearson = corr_test$estimate,
        p.val = corr_test$p.value
      )
    )
  }
}

# Adjust p-values for multiple comparisons
cov.corr$p_adj <- p.adjust(cov.corr$p.val, method = "bonferroni")  

write.csv(cov.corr, "draft figures/covariate_correlations.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Linear Plots between covariates of interest ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
df <- cov.occ 

plot_list <- list(
  
  # Aspen NVC
  ggplot(df, aes(x = aspen.NVC, y = fire.severity)) +
    geom_point() +
    geom_smooth(method = "loess", se = T) +
    scale_x_continuous(breaks = c(0, 10, 20, 30, 40, 50)) +
    labs(x = "Pre-fire Aspen Cover %", y = "Fire Severity (RdNBR)") +
    theme_classic(),
  
  ggplot(df, aes(x = aspen.NVC, y = factor(aspen.canopy.presence))) +
    geom_violin( fill = "gray", color = "black") +
    geom_jitter(height = 0.3, alpha = 0.5, size = 2) +
    scale_x_continuous(breaks = c(0, 10, 20, 30, 40, 50)) +
    labs(x = "Pre-fire Aspen Cover %", y = "Aspen Canopy Presence") +
    stat_summary(
      fun = mean,
      fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),
      fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),
      geom = "pointrange",
      color = "blue",
      size = 0.75,
      linewidth = 1
    ) +
    theme_classic(),
  
  ggplot(df, aes(x = aspen.NVC, y = canopy.cover)) +
    geom_jitter(height = 0.7, size = 2, alpha = 0.5) +
    scale_x_continuous(breaks = c(0, 10, 20, 30, 40, 50)) +
    geom_smooth(method = "loess", se = T) +
    labs(x = "Pre-fire Aspen Cover %", 
         y = "Canopy Cover %") +
    theme_classic(),
  
  ggplot(df, aes(x = aspen.NVC, y = factor(aspen.shrub.presence))) +
    geom_violin(fill = "gray", color = "black") +
    geom_jitter(height = 0.3, alpha = 0.5, size = 2, color = "black") +
    scale_x_continuous(breaks = c(0, 10, 20, 30, 40, 50)) +
    labs(x = "Pre-fire Aspen Cover %", y = "Aspen Shrub Presence") +
    stat_summary(
      fun = mean,
      fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),
      fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),
      geom = "pointrange",
      color = "blue",
      size = 0.75,
      linewidth = 1
    ) +
    theme_classic(),

  ggplot(df, aes(x = aspen.NVC, y = shrub.vol.sqrt)) +
    geom_point(size = 2, alpha = 0.5) +
    scale_x_continuous(breaks = c(0, 10, 20, 30, 40, 50)) +
    geom_smooth(method = "loess", se = T) +
    labs(x = "Pre-fire Aspen Cover %", 
         y = expression(paste(sqrt("Shrub Volume (m"^3*")")))) +
    theme_classic(),
  
  # Fire Severity
  ggplot(df, aes(x = fire.severity, y = factor(aspen.canopy.presence))) +
    geom_violin( fill = "gray", color = "black") +
    geom_jitter(height = 0.3, alpha = 0.5, size = 2) +
    scale_x_continuous(limits = c(-10, 1250), breaks = seq(from = -250, to = 1250, by = 250)) +
    labs(x = "Fire Severity (RdNBR)", y = "Aspen Canopy Presence") +
    stat_summary(
      fun = mean,
      fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),
      fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),
      geom = "pointrange",
      color = "blue",
      size = 0.75,
      linewidth = 1
    ) +
    theme_classic(),
  
  ggplot(df, aes(x = fire.severity, y = canopy.cover)) +
    geom_jitter(height = 0.7, size = 2, alpha = 0.5) +
    geom_smooth(method = "loess", se = T) +
    scale_x_continuous(limits = c(-10, 1250), breaks = seq(from = -250, to = 1250, by = 250)) +
    labs(x = "Fire Severity (RdNBR)", 
         y = "Canopy Cover %") +
    theme_classic(),
  
  ggplot(df, aes(x = fire.severity, y = factor(aspen.shrub.presence))) +
    geom_violin( fill = "gray", color = "black") +
    geom_jitter(height = 0.3, alpha = 0.5, size = 2) +
    scale_x_continuous(limits = c(-10, 1250), breaks = seq(from = -250, to = 1250, by = 250)) +
    labs(x = "Fire Severity (RdNBR)", y = "Aspen Shrub Presence") +
    stat_summary(
      fun = mean,
      fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),
      fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),
      geom = "pointrange",
      color = "blue",
      size = 0.75,
      linewidth = 1
    ) +
    theme_classic(),
  
  ggplot(df, aes(x = fire.severity, y = shrub.vol.sqrt)) +
    geom_point(size = 2, alpha = 0.5) +
    scale_x_continuous(limits = c(-10, 1250), breaks = seq(from = -250, to = 1250, by = 250)) +
    geom_smooth(method = "loess", se = T) + 
    labs(x = "Fire Severity (RdNBR)", y = 
           expression(paste(sqrt("Shrub Volume (m"^3*")")))) +
    theme_classic(),
  
  # Years since Fire
  ggplot(df, aes(x = YSF, y = factor(aspen.shrub.presence))) +
    geom_violin(fill = "gray", color = "black") +
    geom_jitter(width = 0.2, height = 0.3, alpha = 0.5, size = 2) +
    scale_x_continuous(breaks = seq(from = 1, to = 6, by = 1)) +
    labs(x = "Years since Fire", y = "Aspen Shrub Presence") +
    stat_summary(
      fun = mean,
      fun.min = function(x) mean(x) - sd(x) / sqrt(length(x)),
      fun.max = function(x) mean(x) + sd(x) / sqrt(length(x)),
      geom = "pointrange",
      color = "blue",
      size = 0.75,
      linewidth = 1
    ) +
    theme_classic(),
  
  ggplot(df, aes(x = YSF, y = shrub.vol.sqrt)) +
    geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
    geom_smooth(method = "loess", se = T) +
    labs(x = "Years since Fire", y = expression(paste(sqrt("Shrub Volume (m"^3*")")))) +
    scale_x_continuous(breaks = seq(from = 1, to = 6, by = 1)) +
    theme_classic()
  
)

# Remove x axis labels from some plots
no.x.labels <- c(1:4,6:8,10)
no.y.labels <- c(6:11)

plot_list <- lapply(seq_along(plot_list), function(i) {
  if (i %in% no.x.labels) {
    plot_list[[i]] + theme(axis.title.x = element_blank())
  } else {
    plot_list[[i]]  # No modification for other plots
  }
})

plot_list <- lapply(seq_along(plot_list), function(i) {
  if (i %in% no.y.labels) {
    plot_list[[i]] + theme(axis.title.y = element_blank())
  } else {
    plot_list[[i]]  # No modification for other plots
  }
})

# Combine plots in a grid (adjust ncol/nrow as needed)

design <- "
A##
BC#
DE#
FGH
IJK"

combined_plot <- (plot_list[[1]] | plot_list[[2]] | plot_list[[6]] | plot_list[[3]] 
        | plot_list[[7]] | plot_list[[4]] | plot_list[[8]] | plot_list[[10]] | plot_list[[5]] 
        | plot_list[[9]] | plot_list[[11]]) + plot_layout(design = design)

# Print the combined plot
print(combined_plot)

ggsave("draft figures/covariate_relations.png", combined_plot, width = 18, 
       height = 24, units = "cm", dpi = 600)

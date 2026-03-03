# Plot species richness and guild richness beta coefficient plots
# Make table for richness model coefficient summary 

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(HDInterval)
library(brms)
library(reshape2)
library(RColorBrewer)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov <- read_csv("analysis data/cov.csv")

load("model runs/richness_models_disturb.RData")
dist.models <- models

load("model runs/richness_models_habitat.RData")
hab.models <- models

dist.model.summaries <- lapply(dist.models, summary)
hab.model.summaries <- lapply(hab.models,summary)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create data frame of richness model results ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Habitat results data frame creation
results.hab <- data.frame()

for (model_name in names(hab.models)) {
  model <- hab.models[[model_name]]
  
  # Extract posterior draws
  draws <- as.data.frame(as_draws_df(model))
  draws_fixed <- draws[, grep("^b_", colnames(draws)), drop = FALSE]
  
  draws_fixed$median.rich <- (
    exp(draws_fixed$b_Intercept) +
      exp(draws_fixed$b_Intercept + draws_fixed$b_aspen.canopy1) +
      exp(draws_fixed$b_Intercept + draws_fixed$b_aspen.shrub1) +
      exp(draws_fixed$b_Intercept + draws_fixed$b_aspen.canopy1 + draws_fixed$b_aspen.shrub1)
  ) / 4
  
  # Extract 90% credible intervals
  ci_90 <- draws_fixed %>%
    pivot_longer(everything(), names_to = "param", values_to = "draw") %>%
    group_by(param) %>%
    summarise(lo90 = quantile(draw, 0.05, na.rm = TRUE),
              median  = quantile(draw, 0.5,  na.rm = TRUE),
              hi90 = quantile(draw, 0.95, na.rm = TRUE),
              mean = mean(draw))
  
  params <- ci_90$param
  
  # Calculate proportion of posterior > 0 for each fixed effect
  prop_gt_zero <- sapply(params, function(p) {
    mean(draws_fixed[[p]] > 0)
  })
  
  # Combine into a data frame
  combined <- data.frame(
    Model = model_name,
    Parameter = ci_90$param,
    Mean_Estimate = ci_90$mean,
    median = ci_90$median,
    CI_90_Lower = ci_90$lo90,
    CI_90_Upper = ci_90$hi90,
    prop.above.zero = prop_gt_zero
  )
  
  # Add the combined results to the list with model index
  results.hab <- rbind(results.hab, combined)
}

results.hab <- results.hab %>%
  mutate(occ.model = rep("habitat", rep = nrow(results.hab)))

# Disturb results data frame creation
results.dist <- data.frame()

for (model_name in names(dist.models)) {
  model <- dist.models[[model_name]]
  
  # Extract posterior draws
  draws <- as.data.frame(as_draws_df(model))
  draws_fixed <- draws[, grep("^b_", colnames(draws)), drop = FALSE]
  
  draws_fixed$median.rich <- exp(draws_fixed$b_Intercept)
  
  # Extract 90% credible intervals
  ci_90 <- draws_fixed %>%
    pivot_longer(everything(), names_to = "param", values_to = "draw") %>%
    group_by(param) %>%
    summarise(lo90 = quantile(draw, 0.05, na.rm = TRUE),
              median  = quantile(draw, 0.5,  na.rm = TRUE),
              hi90 = quantile(draw, 0.95, na.rm = TRUE),
              mean = mean(draw))
  
  params <- ci_90$param
  
  # Calculate proportion of posterior > 0 for each fixed effect
  prop_gt_zero <- sapply(params, function(p) {
    mean(draws_fixed[[p]] > 0)
  })
  
  # Combine into a data frame
  combined <- data.frame(
    Model = model_name,
    Parameter = ci_90$param,
    Mean_Estimate = ci_90$mean,
    median = ci_90$median,
    CI_90_Lower = ci_90$lo90,
    CI_90_Upper = ci_90$hi90,
    prop.above.zero = prop_gt_zero
  )
  
  # Add the combined results to the list with model index
  results.dist <- rbind(results.dist, combined)
}

results.dist <- results.dist %>%
  mutate(occ.model = rep("disturb", rep = nrow(results.dist)))

# Combine results
results <- rbind(results.dist, results.hab)

# Create results data frame - no interactions
results <- results %>%
  filter(!str_detect(Parameter, "sigma|prior|lp")) %>%
  mutate(param = case_when(
    Parameter == "b_Intercept" ~ "Intercept",
    Parameter == "b_shrub.vol" ~ "Shrub Volume",
    Parameter == "b_aspen.shrub1" ~ "Aspen Shrub Cover",
    Parameter == "b_ysf" ~ "Years since Fire",
    Parameter == "b_fire.severity" ~ "Fire Severity",
    Parameter == "b_aspen.NVC" ~ "Prefire Aspen Cover",
    Parameter == "b_aspen.canopy1" ~ "Aspen Canopy Cover",
    Parameter == "b_fire.severity:aspen.NVC" ~ "Fire x Prefire Aspen",
    Parameter == "b_aspen.NVC:ysf" ~ "YSF x Prefire Aspen",
    Parameter == "b_canopy.cover" ~ "Canopy Cover",
    Parameter == "median.rich" ~ "Median Richness"))  %>%
    mutate(bb.supp = ifelse(CI_90_Lower > 0, "pos", 
                            ifelse(CI_90_Lower < 0 & CI_90_Upper < 0, "neg", "none"))) %>%
    mutate(Guild = case_when(
      Model == "m_rich_air.insect" ~ "Aerial Insectivore",
      Model == "m_rich_bark.insect" ~ "Bark Insectivore",
      Model == "m_rich_foliage.insect" ~ "Foliage Insectivore",
      Model == "m_rich_gr.insect" ~ "Ground Insectivore",
      Model == "m_rich_canopy" ~ "Canopy",
      Model == "m_rich_ground" ~ "Ground",
      Model == "m_rich_shrub" ~ "Shrub",
      Model == "m_rich_cavityp" ~ "Cavity - Primary",
      Model == "m_rich_cavitys" ~ "Cavity - Secondary",
      Model == "m_rich" ~ "Total"))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Summary table for posterior estimates ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

rich.posterior <- results %>%
  select(param, CI_90_Lower, median, CI_90_Upper, Guild, occ.model, prop.above.zero) %>%
  filter(param != "Intercept") %>%
  rename(lo90 = CI_90_Lower, hi90 = CI_90_Upper) %>%
  mutate(lo90 = round(lo90,2),
         hi90 = round(hi90,2),
         median = round(median,2),
         BCI = paste(median, " (" , lo90, ", ", hi90, ")", sep = ""),
         prop.above.zero = round(prop.above.zero, 2)) %>%
  mutate(BCI = ifelse(lo90 > 0 & param != "Median Richness", paste0(BCI, "*"), 
                      ifelse(lo90 < 0 & hi90 < 0 & param != "Median Richness", paste0(BCI,"*"), BCI))) %>%
  mutate(param = ifelse(param == "Median Richness" & occ.model == "habitat", paste0(param, " habitat"), 
                        ifelse(param == "Median Richness" & occ.model == "disturb", paste0(param, " disturb"), param))) %>%
  select(param,Guild,BCI, prop.above.zero) %>%
  pivot_wider(names_from = param, values_from = c(BCI, prop.above.zero)) %>%
  select("Guild", "BCI_Median Richness disturb", "BCI_Years since Fire", 
         "BCI_Fire Severity", "BCI_Prefire Aspen Cover", "BCI_Fire x Prefire Aspen",
         "BCI_YSF x Prefire Aspen", "BCI_Median Richness habitat",
         "BCI_Shrub Volume", "BCI_Canopy Cover", "BCI_Aspen Shrub Cover",
         "BCI_Aspen Canopy Cover", c(13:23))

write.csv(rich.posterior, "draft figures/richness_posteriors.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Species Richness Beta Plot ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

results_spp.rich <- results %>%
  filter(str_detect(Model, "^m_rich$")) %>%
  filter(!Parameter %in% c("median.rich","b_Intercept")) %>%
  mutate(plot.param = case_when(
    Parameter == "b_shrub.vol" ~ "{gamma^N}[sqrt(Shrub~Volume~(m^3))]",
    Parameter == "b_aspen.shrub1" ~ "{gamma^N}[\"Aspen Shrub Presence\"]",
    Parameter == "b_ysf" ~ "{gamma^N}[\"Years since Fire (YSF)\"]",
    Parameter == "b_fire.severity" ~ "{gamma^N}[\"Fire Severity (RdNBR)\"]",
    Parameter == "b_aspen.NVC" ~ "{gamma^N}[\"Pre-fire Aspen Cover %\"]",
    Parameter == "b_aspen.canopy1" ~ "{gamma^N}[\"Aspen Canopy Presence\"]",
    Parameter == "b_canopy.cover" ~ "{gamma^N}[\"Canopy Cover %\"]",
    Parameter == "b_fire.severity:aspen.NVC" ~ "{gamma^N}[\"Asp.PreF x RdNBR\"]",
    Parameter == "b_aspen.NVC:ysf" ~ "{gamma^N}[\"Asp.PreF x YSF\"]"))

order <- rev(c("{gamma^N}[\"Pre-fire Aspen Cover %\"]", "{gamma^N}[\"Fire Severity (RdNBR)\"]",
               "{gamma^N}[\"Asp.PreF x RdNBR\"]", "{gamma^N}[\"Years since Fire (YSF)\"]",
               "{gamma^N}[\"Asp.PreF x YSF\"]", "{gamma^N}[\"Aspen Canopy Presence\"]",
               "{gamma^N}[\"Aspen Shrub Presence\"]", "{gamma^N}[\"Canopy Cover %\"]", 
               "{gamma^N}[sqrt(Shrub~Volume~(m^3))]"))

p.spp.rich <- ggplot(results_spp.rich, aes(x = factor(plot.param, levels = order), y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = CI_90_Lower, ymax = CI_90_Upper), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.75) +
  geom_vline(xintercept = 4.5, linetype = "solid", color = "black", linewidth = 0.75) +
  scale_y_continuous(limits = c(-0.1, 0.2), breaks = c( -0.1, -0.05, 0, 0.05, 0.1, 0.15, 0.2)) +
  scale_x_discrete(labels = function(x) parse(text = x)) +
  theme_classic(base_size = 10) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none", 
    axis.text.x = element_text(size = 8, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 10, color = "black")) +
  labs(x = NULL, y = "Coefficient Estimate") +
  annotate("text", x = 9, y = 0.2, label = "(a)", 
           size = 6) +
  annotate("text", x = 4, y = 0.2, label = "(b)", 
           size = 6) 

print(p.spp.rich)  

ggsave("draft figures/total_richness_betas.png", plot = p.spp.rich, width = 12, height = 9, units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Nesting Guild Richness ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
results_nest.rich <- results %>%
  filter(!Parameter %in% c("median.rich","b_Intercept")) %>%
  filter(str_detect(Guild, "Canopy|Ground|Shrub|Cavity - Primary|Cavity - Secondary")) %>%
  filter(!Guild == "Ground Insectivore") %>%
  mutate(Guild = factor(Guild, levels = rev(c("Ground","Shrub","Canopy","Cavity - Primary","Cavity - Secondary")))) %>%
  mutate(errorbar = ifelse(bb.supp == "pos" | bb.supp == "neg", 2, 1)) %>%
  mutate(plot.param = case_when(
    Parameter == "b_shrub.vol" ~ "{gamma^{N*','*g}}[sqrt(Shrub~Volume~(m^3))]",
    Parameter == "b_aspen.shrub1" ~ "{gamma^{N*','*g}}[\"Aspen Shrub Presence\"]",
    Parameter == "b_ysf" ~ "{gamma^{N*','*g}}[\"Years since Fire (YSF)\"]",
    Parameter == "b_fire.severity" ~ "{gamma^{N*','*g}}[\"Fire Severity (RdNBR)\"]",
    Parameter == "b_aspen.NVC" ~ "{gamma^{N*','*g}}[\"Pre-fire Aspen Cover %\"]",
    Parameter == "b_aspen.canopy1" ~ "{gamma^{N*','*g}}[\"Aspen Canopy Presence\"]",
    Parameter == "b_canopy.cover" ~ "{gamma^{N*','*g}}[\"Canopy Cover %\"]",
    Parameter == "b_fire.severity:aspen.NVC" ~ "{gamma^{N*','*g}}[\"Asp.PreF x RdNBR\"]",
    Parameter == "b_aspen.NVC:ysf" ~ "{gamma^{N*','*g}}[\"Asp.PreF x YSF\"]"))

order <- rev(c("{gamma^{N*','*g}}[\"Pre-fire Aspen Cover %\"]", "{gamma^{N*','*g}}[\"Fire Severity (RdNBR)\"]",
               "{gamma^{N*','*g}}[\"Asp.PreF x RdNBR\"]", "{gamma^{N*','*g}}[\"Years since Fire (YSF)\"]",
               "{gamma^{N*','*g}}[\"Asp.PreF x YSF\"]", "{gamma^{N*','*g}}[\"Aspen Canopy Presence\"]",
               "{gamma^{N*','*g}}[\"Aspen Shrub Presence\"]", "{gamma^{N*','*g}}[\"Canopy Cover %\"]", 
               "{gamma^{N*','*g}}[sqrt(Shrub~Volume~(m^3))]"))

# Split Okabe-Ito palette
palette1 <- c("#E69F00", "#999999", "#F0E442", "#CC79A7", "#000000")  # Orange, Blue, Yellow, Pink, Black  
palette2 <- c("#009E73", "#999999", "#0072B2", "#000000")

p.nest <- ggplot(results_nest.rich, aes(x = factor(plot.param, levels=order), 
                                         y = median, 
                                         color = Guild)) +
  geom_point(size = 3, position = position_dodge(width = 0.75)) +   
  geom_errorbar(aes(ymin = CI_90_Lower, ymax = CI_90_Upper), linewidth = results_nest.rich$errorbar, 
                width = 0, position = position_dodge(width = 0.75))  +  # Add error bars
  scale_color_manual(values = palette1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.75) +
  geom_vline(xintercept = 4.5, linetype = "solid", color = "black", linewidth = 0.75) +
  theme_classic(base_size = 10) +
  scale_y_continuous(limits = c(-0.3, 0.5), breaks = c(-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4, 0.5)) +
  scale_x_discrete(labels = function(x) parse(text = x)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.title = element_text(size = 10, color = "black"), 
    legend.text = element_text(size = 8, color = "black"),
    axis.text.x = element_text(size = 8, color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    legend.position = c(0.88, 0.12)) +
  labs(y = "Coefficient Estimate", x = NULL) +
  guides(color = guide_legend(reverse = TRUE, title = "Nesting Guild")) + 
  annotate("text", x = 9, y = 0.5, label = "(a)", size = 10) +
  annotate("text", x = 4, y = 0.5, label = "(b)", size = 10) 

print(p.nest)

ggsave("draft figures/nest_guild_richness_betas.png", plot = p.nest, width = 18, height = 18, 
       units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Foraging Guild Richness ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
results_forage.rich <- results %>%
  filter(!Parameter %in% c("median.rich","b_Intercept")) %>%
  filter(!str_detect(Model, "^m_rich$")) %>%
  filter(str_detect(Guild, "Aerial Insectivore|Bark Insectivore|Ground Insectivore|Foliage Insectivore")) %>%
  mutate(Guild = factor(Guild, levels = rev(c("Aerial Insectivore","Bark Insectivore",
                                              "Foliage Insectivore","Ground Insectivore")))) %>%
  mutate(errorbar = ifelse(bb.supp == "pos" | bb.supp == "neg", 2, 1)) %>%
  mutate(plot.param = case_when(
    Parameter == "b_shrub.vol" ~ "{gamma^{N*','*g}}[sqrt(Shrub~Volume~(m^3))]",
    Parameter == "b_aspen.shrub1" ~ "{gamma^{N*','*g}}[\"Aspen Shrub Presence\"]",
    Parameter == "b_ysf" ~ "{gamma^{N*','*g}}[\"Years since Fire (YSF)\"]",
    Parameter == "b_fire.severity" ~ "{gamma^{N*','*g}}[\"Fire Severity (RdNBR)\"]",
    Parameter == "b_aspen.NVC" ~ "{gamma^{N*','*g}}[\"Pre-fire Aspen Cover %\"]",
    Parameter == "b_aspen.canopy1" ~ "{gamma^{N*','*g}}[\"Aspen Canopy Presence\"]",
    Parameter == "b_canopy.cover" ~ "{gamma^{N*','*g}}[\"Canopy Cover %\"]",
    Parameter == "b_fire.severity:aspen.NVC" ~ "{gamma^{N*','*g}}[\"Asp.PreF x RdNBR\"]",
    Parameter == "b_aspen.NVC:ysf" ~ "{gamma^{N*','*g}}[\"Asp.PreF x YSF\"]"))

order <- rev(c("{gamma^{N*','*g}}[\"Pre-fire Aspen Cover %\"]", "{gamma^{N*','*g}}[\"Fire Severity (RdNBR)\"]",
               "{gamma^{N*','*g}}[\"Asp.PreF x RdNBR\"]", "{gamma^{N*','*g}}[\"Years since Fire (YSF)\"]",
               "{gamma^{N*','*g}}[\"Asp.PreF x YSF\"]", "{gamma^{N*','*g}}[\"Aspen Canopy Presence\"]",
               "{gamma^{N*','*g}}[\"Aspen Shrub Presence\"]", "{gamma^{N*','*g}}[\"Canopy Cover %\"]", 
               "{gamma^{N*','*g}}[sqrt(Shrub~Volume~(m^3))]"))

p.forage <- ggplot(results_forage.rich, aes(x = factor(plot.param, levels=order), y = median, color = Guild)) +
    geom_point(size = 3, position = position_dodge(width = 0.75)) +   
    geom_errorbar(aes(ymin = CI_90_Lower, ymax = CI_90_Upper), linewidth = results_forage.rich$errorbar, 
                  width = 0, position = position_dodge(width = 0.75))  +  # Add error bars
    scale_color_manual(values = palette2) +  
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.75) +
    geom_vline(xintercept = 4.5, linetype = "solid", color = "black", linewidth = 0.75) +
    theme_classic(base_size = 10) +
    scale_y_continuous(limits = c(-0.7, 0.5), breaks = c(-0.7, -0.6, -0.5, -0.4, -0.3, 
                                                          -0.2, -0.1, 0, 0.1, 0.2, 0.3, 0.4, 0.5)) +
    scale_x_discrete(labels = function(x) parse(text = x)) +
    coord_flip() + # Flip coordinates for better readability
    theme(
      legend.title = element_text(size = 10, color = "black"), 
      legend.text = element_text(size = 8, color = "black"),
      axis.text.x = element_text(size = 8, color = "black"),
      axis.text.y = element_text(size = 10, color = "black"),
      axis.title.x = element_text(size = 10, color = "black"),
      legend.position = c(0.88, 0.12)) +
    labs(y = "Coefficient Estimate", x = NULL) +
    guides(color = guide_legend(reverse = TRUE, title = "Foraging Guild")) + 
    annotate("text", x = 9, y = 0.5, label = "(a)", size = 10) +
    annotate("text", x = 4, y = 0.5, label = "(b)", size = 10) 

print(p.forage)

ggsave("draft figures/forage_guild_richness_betas.png", plot = p.forage, width = 18, height = 16, 
       units = "cm", dpi = 600)

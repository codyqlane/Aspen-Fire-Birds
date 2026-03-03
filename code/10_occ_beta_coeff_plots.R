# Generate beta coefficient plots from disturbance and habitat models

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(jagsUI)
library(stringr)
library(dplyr)
library(coda)
library(MCMCvis)
library(patchwork)
library(tidyverse)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
out.dist <- readRDS(file = "model runs/MR_JAGS_20250701_disturb_autolog.rds")
out.hab <- readRDS(file = "model runs/MR_JAGS_20250725_habitat_autolog.rds")

Y.FR <- read.csv("analysis data/Y.FR.csv")
bird.list <- read_csv("analysis data/augmented_MR_spp_list.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prepare data
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create species codes list
Y.FR <- Y.FR[,-1]
rownames(Y.FR) <- Y.FR$survey
Y.mat <- as.matrix(Y.FR[, -1]) 

spp.codes <- colnames(Y.mat)
spp.nums <- c(1:86)
spp.codes <- cbind(spp.codes, spp.nums)
spp.codes <- as.data.frame(spp.codes)

spp.codes <- spp.codes %>%
  rename("spp.index" = "spp.nums")

# Create bird taxon rank list
taxon.rank <- bird.list %>%
  filter(inclusion.status %in% c("incl", "aug")) %>%
  select(c(taxon_rank,code,FR.survey.dets.for.included.spp)) %>%
  rename(spp.codes = code)

max.dist.rhat <- lapply(out.dist$Rhat, max, na.rm = T)
max.hab.rhat <- lapply(out.hab$Rhat, max, na.rm = T)

min.dist.neff <- lapply(out.dist$n.eff, min, na.rm = T)
min.hab.neff <- lapply(out.hab$n.eff, min, na.rm = T)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Disturbance Plots
#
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
  mutate(model = rep("disturb", times = nrow(param.dist.results)))

# Create df of statistical support
supp.relations <- param.dist.results %>%
  rownames_to_column(var = "spp.param") %>%
  mutate(spp.index = str_extract(spp.param, "\\[\\d+\\]") %>% str_remove_all("\\[|\\]")) %>%
  mutate(param = str_remove(spp.param, "\\[\\d+\\]$")) %>% 
  filter(str_detect(param, "bb.")) %>%
  rename("median" = "50%") %>%
  rename("lower90" = "5%") %>%
  rename("upper90" = "95%") %>%
  mutate(bb.supp = ifelse(lower90 > 0, "pos", 
                          ifelse(lower90 < 0 & upper90 < 0, "neg", "none")))

# Create list of species with no supported relationships
numbers_to_remove <- supp.relations %>%
  group_by(spp.index) %>%
  filter(!any(bb.supp != "none")) %>%  # Keep numbers where all values are "none"
  pull(spp.index) %>%
  unique() 

spp.remove <- as.numeric(numbers_to_remove)

# Filter down to supported relationship species
supp.relations <- supp.relations %>%
  filter(!spp.index %in% spp.remove) %>%
  left_join(spp.codes, by="spp.index") %>%
  left_join(taxon.rank, by = "spp.codes") %>%
  filter(FR.survey.dets.for.included.spp > 22) # Remove species with fewer than 5% detection rate

# Disturbance covariate specific Relationships
ysf.relations <- supp.relations %>%
  filter(param %in% "bb.YSF")

ysf.relations$spp.codes <- factor(ysf.relations$spp.codes, 
                                  levels = rev(ysf.relations$spp.codes
                                               [order(ysf.relations$taxon_rank)]))

NVC.relations <- supp.relations %>%
  filter(param %in% "bb.PreFire_AS")

NVC.relations$spp.codes <- factor(NVC.relations$spp.codes, 
                                  levels = rev(NVC.relations$spp.codes
                                               [order(NVC.relations$taxon_rank)]))

fire.relations <- supp.relations %>%
  filter(param %in% "bb.FireSev")

fire.relations$spp.codes <- factor(fire.relations$spp.codes, 
                                   levels = rev(fire.relations$spp.codes
                                                [order(fire.relations$taxon_rank)]))

# Disturbance Covariate Plots
p.ysf <- ggplot(ysf.relations, aes(x = spp.codes, y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = lower90, ymax = upper90), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  theme_classic() +
  scale_y_continuous(limits = c(-0.75, 1.25)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none",  # Hide legend if not needed
    axis.text.x = element_text(size = 6, color="black"),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.title.x = element_text(size = 10, color= "black"),) +
  labs(y = expression(paste(beta["Years since Fire"])), x = NULL) 

print(p.ysf)

p.NVC <- ggplot(NVC.relations, aes(x = spp.codes, y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = lower90, ymax = upper90), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  theme_classic() +
  scale_y_continuous(limits = c(-0.75, 1)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none",  # Hide legend if not needed
    axis.text.x = element_text(size = 6, color="black"),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.title.x = element_text(size = 10, color= "black"),
    axis.title.y = element_text(size = 10, color = "black")) +
  labs(y = expression(paste(beta["Pre-fire Aspen Cover %"])), 
       x = "Species") 

print(p.NVC)

p.fire <- ggplot(fire.relations, aes(x = spp.codes, y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = lower90, ymax = upper90), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  theme_classic() +
  scale_y_continuous(limits = c(-1, 0.75)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none",  # Hide legend if not needed
    axis.text.x = element_text(size = 6, color="black"),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.title.x = element_text(size = 10, color= "black")) +
  labs(y = expression(paste(beta["Fire Severity (RdNBR)"])), x = NULL) 
print(p.fire)

# Create single plot
disturb_plot <- (p.NVC | p.fire | p.ysf) +
  plot_layout(ncol = 3, guides = 'collect')
print(disturb_plot)

ggsave("draft figures/20250701_disturb_autolog_supp-relations.png", plot = disturb_plot, 
       width = 13.5, height = 10, units = "cm", dpi = 600)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Habitat Plots
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

param.hab.results <- MCMCsummary(out.hab,
                                  params = c("omega", "rho.ab",
                                             "alpha0", "sigma.a0",
                                             "beta0", "sigma.b0",
                                             
                                             "Betab.ShrVol","sigma.Betab.ShrVol",
                                             "Betab.RShrCov_AS","sigma.Betab.RShrCov_AS",
                                             "Betab.RCanCov_AS","sigma.Betab.RCanCov_AS",
                                             #"Betab.RCanCov_DD","sigma.Betab.RCanCov_DD",
                                             "Betab.CanCov","sigma.Betab.CanCov",
                                             #"Betab.Snags", "sigma.Betab.Snags",
                                             
                                             "Alphab.tod", "sigma.Alphab.tod",
                                             "Alphab.jday", "sigma.Alphab.jday", 
                                             "Alphab.jday.sq", "sigma.Alphab.jday.sq",
                                             
                                             "b0","a0",
                                             
                                             "bb.ShrVol","bb.RShrCov_AS","bb.RCanCov_AS",
                                             "bb.CanCov", #"bb.Snags",
                                             #"bb.RCanCov_DD",
                                             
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

# Create df of statistical support
supp.relations <- param.hab.results %>%
  rownames_to_column(var = "spp.param") %>%
  mutate(spp.index = str_extract(spp.param, "\\[\\d+\\]") %>% str_remove_all("\\[|\\]")) %>%
  mutate(param = str_remove(spp.param, "\\[\\d+\\]$")) %>% 
  filter(str_detect(param, "bb.")) %>%
  rename("median" = "50%") %>%
  rename("lower90" = "5%") %>%
  rename("upper90" = "95%") %>%
  mutate(bb.supp = ifelse(lower90 > 0, "pos", 
                          ifelse(lower90 < 0 & upper90 < 0, "neg", "none")))

# Create list of species with no supported relationships
numbers_to_remove <- supp.relations %>%
  group_by(spp.index) %>%
  filter(!any(bb.supp != "none")) %>%  # Keep numbers where all values are "none"
  pull(spp.index) %>%
  unique() 

spp.remove <- as.numeric(numbers_to_remove)

# Filter down to supported relationship species
supp.relations <- supp.relations %>%
  filter(!spp.index %in% spp.remove) %>%
  left_join(spp.codes, by="spp.index") %>%
  left_join(taxon.rank, by = "spp.codes") %>%
  filter(FR.survey.dets.for.included.spp > 22) # Remove species with fewer than 5% detection rate

# Break down into covariate specific relations

shrvol.relations <- supp.relations %>%
  filter(param %in% "bb.ShrVol")

shrvol.relations$spp.codes <- factor(shrvol.relations$spp.codes, 
                                     levels = rev(shrvol.relations$spp.codes
                                                  [order(shrvol.relations$taxon_rank)]))

cancov.relations <- supp.relations %>%
  filter(param %in% "bb.CanCov")

cancov.relations$spp.codes <- factor(cancov.relations$spp.codes, 
                                     levels = rev(cancov.relations$spp.codes
                                                  [order(cancov.relations$taxon_rank)]))

aspen.shrub.relations <- supp.relations %>%
  filter(param %in% "bb.RShrCov_AS")

aspen.shrub.relations$spp.codes <- factor(aspen.shrub.relations$spp.codes, 
                                     levels = rev(aspen.shrub.relations$spp.codes
                                                  [order(aspen.shrub.relations$taxon_rank)]))

aspen.canopy.relations <- supp.relations %>%
  filter(param %in% "bb.RCanCov_AS")

aspen.canopy.relations$spp.codes <- factor(aspen.canopy.relations$spp.codes, 
                                     levels = rev(aspen.canopy.relations$spp.codes
                                                  [order(aspen.canopy.relations$taxon_rank)]))

# Plot habitat covariates

p.shrvol <- ggplot(shrvol.relations, aes(x = spp.codes, y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = lower90, ymax = upper90), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  theme_classic() +
  scale_y_continuous(limits = c(-0.75, 0.75), breaks = c(-0.5, 0, 0.5)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none",  # Hide legend if not needed
    axis.text.x = element_text(size = 6, color = "black"),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    axis.title.y = element_text(size = 10, color = "black"),
    plot.margin = margin(5, 10, 5, 5)) +
  labs(y = expression(paste(beta[ sqrt("Shrub Volume (m"^3*")") ])), 
       x = "Species") 

print(p.shrvol)

p.cancov <- ggplot(cancov.relations, aes(x = spp.codes, y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = lower90, ymax = upper90), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  theme_classic() +
  scale_y_continuous(limits = c(-0.5, 0.5), breaks = c(-0.5, 0, 0.5)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none",  # Hide legend if not needed
    axis.text.x = element_text(size = 6, color="black"),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.title.x = element_text(size = 10, color= "black"),
    plot.margin = margin(5, 10, 5, 5)) +
  labs(y = expression(paste(beta["Canopy Cover %"])), x = NULL)

print(p.cancov)
  
p.aspenshrub <- ggplot(aspen.shrub.relations, aes(x = spp.codes, y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = lower90, ymax = upper90), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  theme_classic() +
  scale_y_continuous(limits = c(-1, 1.25)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none",  # Hide legend if not needed
    axis.text.x = element_text(size = 6, color="black"),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.title.x = element_text(size = 10, color= "black"),
    plot.margin = margin(5, 10, 5, 5)) +
  labs(y = expression(paste(beta["Aspen Shrub Presence"])), x = NULL) 

p.aspencanopy <- ggplot(aspen.canopy.relations, aes(x = spp.codes, y = median, color = bb.supp)) +
  geom_point(size = 2) +   
  geom_errorbar(aes(ymin = lower90, ymax = upper90), linewidth = 1, width = 0) +  # Add error bars
  scale_color_manual(values = c("pos" = "#56B4E9", "neg" = "#D55E00", "none" = "black")) +  # Customize colors
  geom_hline(yintercept = 0, linetype = "solid", color = "black") +
  theme_classic() +
  scale_y_continuous(limits = c(-1.25, 2.0), breaks = c(-1, -0.5, 0, 0.5, 1.0, 1.5, 2.0)) +
  coord_flip() + # Flip coordinates for better readability
  theme(
    legend.position = "none",  # Hide legend if not needed
    axis.text.x = element_text(size = 6, color="black"),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.title.x = element_text(size = 10, color= "black"),
    plot.margin = margin(5, 10, 5, 5)) +
  labs(y = expression(paste(beta["Aspen Canopy Presence"])), x = NULL)

habitat_plot <- (p.shrvol | p.cancov | p.aspenshrub | p.aspencanopy) +
  plot_layout(ncol = 4, guides = 'collect')
print(habitat_plot)

ggsave("draft figures/20250725_habitat_autolog_supp_relations.png", plot = habitat_plot, 
       width = 18, height = 10, units = "cm", dpi = 600)

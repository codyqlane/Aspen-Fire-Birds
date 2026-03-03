# Check distribution of IMBCR data for inconsistencies
# Cody Lane

# Investigated potential systematic bias across years in IMBCR vegetation covariates 
# using linear mixed-effects models with categorical year effects.
# 
# Results indicated that 2022 — the uncalibrated year — showed significantly higher 
# estimates of both canopy and shrub cover relative to all other years. Additionally, 
# 2019 exhibited significantly higher shrub height.
# 
# In each case, the year-specific estimates differed significantly from all other years 
# (Tukey-adjusted p < 0.05). 

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(ggplot2)
library(lme4)
library(emmeans)
library(glmmTMB)
library(DHARMa)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Function for producing error bars in ggplots with mean and +- SD
data_summary <- function(x) {
  m <- mean(x)
  ymin <- m-sd(x)
  ymax <- m+sd(x)
  return(c(y=m,ymin=ymin,ymax=ymax))
}

# Function for rounding values to 1, 5, 10, and beyond
custom_round <- function(x) {
  ifelse (x < 2.5, 1, 
          ifelse (x < 7.5, 5,
                  ifelse (x < 15, 10,
                          round(x / 10) * 10)))
}

flag_anomalous_years <- function(pairs_df, n_permute = 1000) {
  # Extract contrasts and compute absolute estimates
  pairs_df$abs_estimate <- abs(pairs_df$estimate)
  
  # Extract unique years from the contrast column (format: "YearYYYY - YearYYYY")
  all_years <- unique(unlist(regmatches(pairs_df$contrast, gregexpr("Year\\d{4}", pairs_df$contrast))))
  
  # Loop through each year and compute anomaly flags
  results_list <- lapply(all_years, function(year_to_test) {
    # Identify contrasts involving the focal year
    focal_rows <- grepl(year_to_test, pairs_df$contrast)
    focal_diffs <- pairs_df$abs_estimate[focal_rows]
    
    # Observed mean of absolute differences for that year
    obs_mean <- mean(focal_diffs)
    
    # Pool of other differences (exclude contrasts involving the focal year)
    pool_diffs <- pairs_df$abs_estimate[!focal_rows]
    
    # Permutation: sample 6 from the remaining, repeat n_permute times
    permuted_means <- replicate(n_permute, mean(sample(pool_diffs, 5, replace = FALSE)))
    
    # Empirical p-value
    empirical_p <- mean(permuted_means >= obs_mean)
    
    # Z-score
    perm_mean <- mean(permuted_means)
    perm_sd <- sd(permuted_means)
    z_score <- (obs_mean - perm_mean) / perm_sd
    
    # Assign flag
    flag <- if (empirical_p <= 0.05) {
      "Anomalous"
    } else if (empirical_p <= 0.10) {
      "Possible"
    } else {
      "Normal"
    }
    
    # Return data frame
    data.frame(
      Year = sub("Year", "", year_to_test),
      ObservedMean = obs_mean,
      PermMean = perm_mean,
      PermSD = perm_sd,
      Z = z_score,
      EmpiricalP = empirical_p,
      Flag = flag,
      stringsAsFactors = FALSE
    )
  })
  
  # Combine results
  results <- do.call(rbind, results_list)
  
  # Adjust empirical p-values for multiple comparisons
  results$P_adj <- p.adjust(results$EmpiricalP, method = "bonferroni")
  
  # Reassign flags based on adjusted p-values
  results$Flag_adj <- ifelse(results$P_adj <= 0.05, "Anomalous",
                             ifelse(results$P_adj <= 0.10, "Possible", "Normal"))
  
  return(results)

}


#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in veg data files ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 2018 - 2023 data
veg <- read_csv("prepped data/MR veg data thru 23 with edits.csv")
canopy <- read.csv("prepped data/MR overstory data thru 23 with edits.csv")
shrub <- read.csv("prepped data/MR shrub data thru 23 with edits.csv")
NVC <- read.csv("GIS data/aspen_percent.csv")
riparian <- read.csv("GIS data/riparian_percent.csv")
severity <- read.csv("GIS data/mean_RdNBR.csv")
bird <- read_csv("raw data/BCR_raw_18-23/MR bird data thru 23.csv")

# Separate 2024 data
veg.24 <- read.csv("raw data/BCR_raw_24/RCF-2024-raw-veg.csv")
shrub.24 <- read.csv("prepped data/RCF_shrub_data_2024.csv")
canopy.24 <- read.csv("prepped data/RCF_canopy_data_2024.csv")
bird.24 <- read.csv("raw data/BCR_raw_24/RCF-2024-raw-birds.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Combine 2018 - 2023 and 2024 data frames ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Combine shrub and canopy data
canopy <- rbind(canopy, canopy.24)
shrub <- rbind(shrub, shrub.24)

# Modify 2024 df to match 2018-2023 data frame
veg.24.improved <- veg.24 %>%
  mutate(SelectionMethod = NA, Date = NA, Easting = NA, Northing = NA, Zone = NA, 
         Stratum = NA, CanopyCover = NA, CanopyHeight = NA, ShrubCover = NA, 
         ShrubHeight = NA, GroundCover = NA, UnusableDataOverstorySpecies = NA,
         UnusableDataShrubSpecies = NA, UnusableDataPrimaryHabitat = NA,
         GrassHeightResidual = NA, GrassHeightLive = NA, edits = NA) %>%
  rename("deadAndDown" = "deepAndDown") %>%
  select(-c(Initials, StartTime, road_100m, road_type, priv_prop, bearing_to_point,
            o_structure, o_canopy, sub_canopy_vol, woody_downfall, cliff_rock,
            human_strc, distanceToRoad, pDogTown, pDogPresent,
            cheatgrass_present, cropland, croplandDesc, urban, urbanDesc, 
            gc_snow, gc_water, gc_cactus, gc_rock, gc_scat, gc_shrub, 
            gc_shrub_lt_30cm, gc_other, midstory_present, tamarisk_present,
            tamarisk_beetle_present, management_type, prairie_dogs)) %>%
  mutate(n = row_number() + 2020)

# Combine veg data frames
veg <- rbind(veg, veg.24.improved)

# Filter veg df to variables to check for calibration errors
calibrate.check <- veg %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  unite(site, TransectNum, Point, sep="-", remove =F) %>%
  select(c(survey, Year, TransectNum, site, shrub_cover, shrub_mean_height, o_canopy_percent, 
           NumSnags, o_mean_height)) %>%
  filter(str_detect(survey, "MONUMENT")) %>% # FILTER TO ONLY MONUMENT SURVEYS
  filter(str_detect(survey, "FR")) %>% 
  mutate(calibrated = case_when(Year == 2022 ~ "NOT_calibrated",
                                Year %in% c(2019, 2020, 2021, 2023, 2024) ~ "calibrated"),
         calibrated = as.factor(calibrated)) %>%
  mutate(Year = as.factor(Year)) %>%
  mutate(site = as.factor(site))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check shrub height estimation over time for FR grids ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Filter out invalid shrub heights
shr.ht.check <- calibrate.check %>%
  filter(!shrub_mean_height < 0.25) # Filter out zero shrub cover sites

ggplot(shr.ht.check, aes(x = Year, y = shrub_mean_height)) +
  geom_violin()

# Examine raw distributions of shrub height over time
shr.ht.yr.dist <- shr.ht.check %>%
  group_by(Year) %>%
  summarise(mean.shr.ht = mean(shrub_mean_height, na.rm=T), 
            sd = sd(shrub_mean_height, na.rm=T))

ggplot(shr.ht.yr.dist, aes(x = Year, y = mean.shr.ht)) +
  geom_point(size = 3) + 
  geom_errorbar(aes(ymin = mean.shr.ht - sd, ymax = mean.shr.ht + sd), 
                width = 0.2) +
  labs(title = "Mean Shrub Height by Year (Raw Averages)",
       x = "Year",
       y = "Mean Shrub Height ± SD") +
  theme_minimal()

### Upon visual examination of raw data, its clear 2019 is weirdly high ###

# Make year a sum-to-zero factor categorical covariate
contrasts(shr.ht.check$Year) <- contr.sum

# Use GLMM to estimate categorical effects of year
model <- lmer(shrub_mean_height ~ Year + (1 | site), data = shr.ht.check)
summary(model)

# Calculates year effects and 95% CIs
emm <- emmeans(model, ~ Year) 
plot(emm, comparisons = T)
print(emm)
pairs.df <- as.data.frame(pairs(emm, adjust = "tukey"))
print(pairs.df)

#year.diffs <- assess_year_differences(pairs.df)
#print(year.diffs)

flag_anomalous_years(pairs.df)

# Plot mean shrub height by year
emm_df <- as.data.frame(emm)
intercept <- fixef(model)["(Intercept)"]

ggplot(emm_df, aes(x = Year, y = emmean)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
  geom_hline(yintercept = intercept, linetype = "dashed", color = "red") +
  labs(title = "Estimated Shrub Height by Year",
       subtitle = "Dashed red line = model intercept (grand mean)",
       x = "Year",
       y = "Estimated Mean Shrub Height") +
  theme_minimal()

### Results point to 2019 being systematically different ###
### Only 2019 significantly different from all years ###

intercept/emm_df$emmean[emm_df$Year == "2019"] 

### Adjust 2019 shrub height values by 0.724 ###

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check canopy cover estimation over time for FR grids ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Filter out invalid canopy cover
can.cov.check <- calibrate.check 

# Examine raw distributions of canopy cover
can.cov.yr.dist <- can.cov.check %>%
  group_by(Year) %>%
  summarise(mean.can.perc = mean(o_canopy_percent, na.rm=T), 
            sd = sd(o_canopy_percent, na.rm=T))

ggplot(can.cov.yr.dist, aes(x = Year, y = mean.can.perc)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean.can.perc - sd, ymax = mean.can.perc + sd), 
                width = 0.2) +
  labs(title = "Mean Percent Canopy by Year (Raw Averages)",
       x = "Year",
       y = "Mean Percent Canopy ± SD") +
  theme_minimal()

# Make year a sum-to-zero factor categorical covariate
contrasts(can.cov.check$Year) <- contr.sum

# Use GLMM to estimate categorical effects of year
model <- lmer(o_canopy_percent ~ Year + (1 | site), data = can.cov.check)
summary(model)

# Calculates year effects and 95% CIs
emm <- emmeans(model, ~ Year) 
plot(emm, comparisons = T)
pairs.df <- as.data.frame(pairs(emm, adjust = "tukey"))
print(pairs.df)

flag_anomalous_years(pairs.df)

# Plot mean shrub height by year
emm_df <- as.data.frame(emm)
intercept <- fixef(model)["(Intercept)"]

ggplot(emm_df, aes(x = Year, y = emmean)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
  geom_hline(yintercept = intercept, linetype = "dashed", color = "red") +
  labs(title = "Estimated Canopy Cover by Year",
       subtitle = "Dashed red line = grand mean with shaded 95% CI",
       x = "Year",
       y = "Estimated Canopy Cover") +
  theme_minimal()

### 2022 is biased upwards ###
((emm_df$emmean[emm_df$Year == "2021"] + emm_df$emmean[emm_df$Year == "2023"]) / 2) /
  emm_df$emmean[emm_df$Year == "2022"]

# Need to change uncalibrated data 0.508

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check shrub cover estimation over time for FR grids ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Filter out invalid shrub heights
shr.cov.check <- calibrate.check 

# Examine raw distributions of shrub height
shr.cov.yr.dist <- shr.cov.check %>%
  group_by(Year) %>%
  summarise(mean.shr.cov = mean(shrub_cover, na.rm=T), 
            sd = sd(shrub_cover, na.rm=T))

ggplot(shr.cov.yr.dist, aes(x = Year, y = mean.shr.cov)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean.shr.cov - sd, ymax = mean.shr.cov + sd), 
                width = 0.2) +
  labs(title = "Mean Percent Shrub Cover by Year (Raw Averages)",
       x = "Year",
       y = "Mean Percent Shrub ± SD") +
  theme_minimal()

# Make year a sum-to-zero factor categorical covariate
contrasts(shr.cov.check$Year) <- contr.sum

# Use GLMM to estimate categorical effects of year
model <- lmer(shrub_cover ~ Year + (1 | site), data = shr.cov.check)
summary(model)

# Calculates year effects and 95% CIs
emm <- emmeans(model, ~ Year) 
plot(emm, comparisons = T)
pairs.df <- as.data.frame(pairs(emm, adjust = "tukey"))

flag_anomalous_years(pairs.df)

# Plot mean shrub height by year
emm_df <- as.data.frame(emm)
intercept <- fixef(model)["(Intercept)"]

ggplot(emm_df, aes(x = Year, y = emmean)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = upper.CL, ymax = lower.CL), width = 0.2) +
  geom_hline(yintercept = intercept, linetype = "dashed", color = "red") +
  labs(title = "Estimated Shrub Cover by Year",
       subtitle = "Dashed red line = grand mean with shaded 95% CI",
       x = "Year",
       y = "Estimated Shrub Cover") +
  theme_minimal()

# Adjust by the below amount all 2022 data
((emm_df$emmean[emm_df$Year == "2021"] + emm_df$emmean[emm_df$Year == "2023"]) / 2) /
    emm_df$emmean[emm_df$Year == "2022"]

# 2022 is consistently different # Adjust by 0.481

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check canopy height estimation over time for FR grids ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Filter out invalid canopy heights
can.ht.check <- calibrate.check %>%
  filter(!o_mean_height < 3) # remove no canopy cover sites

# Examine raw distributions of canopy height
can.ht.yr.dist <- can.ht.check %>%
  group_by(Year) %>%
  summarise(mean.can.ht = mean(o_mean_height, na.rm=T), sd = sd(o_mean_height, na.rm=T))

ggplot(can.ht.yr.dist, aes(x = Year, y = mean.can.ht)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean.can.ht - sd, ymax = mean.can.ht + sd), 
                width = 0.2) +
  labs(title = "Mean Canopy Height by Year (Raw Averages)",
       x = "Year",
       y = "Mean Canopy Height ± SD") +
  theme_minimal()

### Upon visual examination of mean canopy height, 2019 is a little high ###

# Make year a sum-to-zero factor categorical covariate
contrasts(can.ht.check$Year) <- contr.sum

# Use GLMM to estimate categorical effects of year
model <- lmer(o_mean_height ~ Year + (1 | site), data = can.ht.check)
summary(model)

# Residual diagnostics
plot(fitted(model), resid(model))      # Homoscedasticity check
qqnorm(resid(model)); qqline(resid(model))  # Residual normality

# Random effects normality
qqnorm(ranef(model)$site[,1]); qqline(ranef(model)$site[,1])

# Calculates year effects and 95% CIs
emm <- emmeans(model, ~ Year)
plot(emm, comparisons = T)
pairs.df <- as.data.frame(pairs(emm, adjust = "tukey"))
print(pairs.df)

#year.diffs <- assess_year_differences(pairs.df)
#print(year.diffs)

flag_anomalous_years(pairs.df)

# Plot mean canopy height by year
emm_df <- as.data.frame(emm)
intercept <- fixef(model)["(Intercept)"]

ggplot(emm_df, aes(x = Year, y = emmean)) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
  geom_hline(yintercept = intercept, linetype = "dashed", color = "red") +
  labs(title = "Estimated Canopy Height by Year",
       subtitle = "Dashed red line = grand mean with shaded 95% CI",
       x = "Year",
       y = "Estimated Canopy Height") +
  theme_minimal()

intercept/emm_df$emmean[emm_df$Year == "2019"] 
intercept/emm_df$emmean[emm_df$Year == "2020"] 

### 2019 and 2020 are slightly anomalous but both overlap with other points ###
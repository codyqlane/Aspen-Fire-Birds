# Check relationships between riparian cover and habitat covariates. 
# Cody Lane

# Based on this preliminary analysis, we did not find a point at which a certain 
# amount of percent riparian cover led to significant effect on percent aspen 
# shrub cover, percent aspen canopy cover, shrub volume, or canopy cover. 
# Correlations were always weak. However, we did see a relationship to shrub volume.
# Upon excluding sites with more than 60% riparian cover, the relationship became weak 
# not statistically significant. When excluding points with more than 50% riparian cover,
# the relationship became trivial and very non significant. We used 50% as a
# cutoff for our models. 

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(ggplot2)
library(lme4)
library(emmeans)
library(broom)
library(lmerTest)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Function for rounding values to 1, 5, 10, and beyond
cover_round <- function(x) {
  ifelse (x == 0, 0, # keep all zeros as zeros
          ifelse (x < 1, 1, # keep all 1's as 1's,
                  ifelse (x < 6, 5, # keep all 5s as 5s
                          ifelse (x < 11, 10, #all 20's become 10's
                                  ifelse (x < 21, 20, # all 30's and 40's become 20's
                                          ifelse (x < 31, 30, # all 50's and 60's become 30's
                                                  40)))))) # all 70's become 40's
}

height_round <- function(x) round(x / 0.25) * 0.25

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in veg data files ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# 2018 - 2023 data
veg <- read_csv("prepped data/MR veg data thru 23 with edits.csv")
canopy <- read.csv("prepped data/MR overstory data thru 23 with edits.csv")
shrub <- read.csv("prepped data/MR shrub data thru 23 with edits.csv")
riparian <- read.csv("GIS data/riparian_percent.csv")

# Separate 2024 data
veg.24 <- read.csv("raw data/BCR_raw_24/RCF-2024-raw-veg.csv")
shrub.24 <- read.csv("prepped data/RCF_shrub_data_2024.csv")
canopy.24 <- read.csv("prepped data/RCF_canopy_data_2024.csv")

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

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Combine veg, shrub species, and riparian data frames ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Filter veg df 
veg.FR <- veg %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  unite(site, TransectNum, Point, sep="-", remove =F) %>%
  select(c(survey, Year, TransectNum, site, shrub_cover, shrub_mean_height, o_canopy_percent)) %>%
  filter(str_detect(survey, "MONUMENT")) %>% # FILTER TO ONLY MONUMENT SURVEYS
  filter(str_detect(survey, "FR")) %>% 
  mutate(calibrated = case_when(Year == 2022 ~ "NOT_calibrated",
                                Year %in% c(2019, 2020, 2021, 2023, 2024) ~ "calibrated"),
         calibrated = as.factor(calibrated)) %>%
  filter(!survey %in% "WY-MONUMENT-FR11-3-2020") # Remove point missing shrub species info

# Edit shrub species data frame
shrub.FR <- shrub %>%
  filter(grepl('FR', TransectNum)) %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  select(c(2,6,7)) %>%
  pivot_wider(names_from = ShrubLayerSpecies, 
              values_from = ShrubLayerSpeciesAbundance, values_fill = 0) %>%
  mutate(conifer.sapling = rowSums(select(., c("DF","LP","CJ","SU","ES","BS","UC"))), # Not in FR shrubs: JU
         decid.shrub = rowSums(select(., c("SY","WI","SA","SC","BF","SB","CR","WR","CC", # Common
                                           "CA","NC","EB","GB","TW","UD","SP", # Uncommon. Not in FR Shrubs: OG
                                           "BB","MO","RA","MA", # Rare. 
                                           "MM","RO","SL","WN")))) # erroneous deciduous shrub species that should be included
                                           #Not in FR Shrubs: HB,SK,AB,BG,BI,BU,FB,LU,NB,RD,RS,SS,SW,WB,WG

# Create wide format canopy species df
canopy.FR <- canopy %>%
  filter(grepl('FR', TransectNum)) %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  unite(trans.pt, TransectNum, Point, sep="-", remove=F) %>%
  select(c(2:8)) %>%
  pivot_wider(names_from = OverstorySpecies, 
              values_from = OverstorySpeciesAbundance, values_fill = 0) %>%
  filter(!survey %in% "WY-MONUMENT-FR11-3-2020") %>% # Remove pt missing shrub info
  
  # Total combined conifer, aspen, and deciduous cover (live + dead)
  # Sum BC, DF, LP, SU, ES, BS, DC, and LM to get total conifer canopy cover
  mutate(conifer.canopy = rowSums(across(c(DF,LP,SU,ES,BS,LM,BC,DC))),
         
         # Sum AS, DA, to get total aspen canopy cover
         aspen.canopy = rowSums(across(c(DA,AS))),
         
         # Sum DA, AS, WI, NC, DD, and BD to gt total deciduous cover
         decid.canopy = rowSums(across(c(DA,AS,WI,NC,DD,BD))),
         
         # Live and dead deciduous and conifer
         # Sum DF, LP, SU, ES, BS, and LM to get live conifer canopy cover
         live.conifer.canopy = rowSums(across(c(DF,LP,SU,ES,BS,LM))),
         
         # Sum BC, DC to get dead conifer canopy cover
         dead.conifer.canopy = rowSums(across(c(BC,DC))),
         
         # Sum BD, DA, and DD to get dead deciduous canopy cover
         dead.decid.canopy = rowSums(across(c(DA,BD,DD))),
         
         # Sum AS, WI, and NC to get live deciduous cover
         live.decid.canopy = rowSums(across(c(WI,AS,NC))),
         
         # Total live, dead, and burned canopy cover
         # Sum all tree species to get total live canopy cover
         live.canopy = rowSums(across(c(DF,LP,SU,ES,BS,LM,WI,AS,NC))),
         
         # Sum all dead to get total dead canopy cover
         dead.canopy = rowSums(across(c(DA,DD,BD,DC,BC))),
         
         # Sum burned decid and conifer
         burn.canopy = rowSums(across(c(BD,BC)))) %>%
  
  select(survey, AS, conifer.canopy, aspen.canopy, decid.canopy,
         live.conifer.canopy, dead.conifer.canopy, dead.decid.canopy, 
         live.decid.canopy, live.canopy, dead.canopy, burn.canopy) %>%
  rename(live.aspen.canopy = AS)

# Combine shrub species with general veg data frames
veg.shrub.FR <- left_join(veg.FR, shrub.FR, by = "survey")  
all.veg.FR <- left_join(veg.shrub.FR, canopy.FR, by = "survey")

# Modify shrub cover and height
all.veg.FR.mod <- all.veg.FR %>%
  mutate(shr.cov.adj = ifelse(Year == 2022, cover_round(shrub_cover*0.481), shrub_cover),
         shr.ht.adj = ifelse(Year == 2019, height_round(shrub_mean_height*0.724), shrub_mean_height),
         can.cov.adj = ifelse(Year == 2022, cover_round(o_canopy_percent*0.508), o_canopy_percent)) %>%
  select(survey, site, shrub_cover, shr.cov.adj, shrub_mean_height, shr.ht.adj, 
         o_canopy_percent, can.cov.adj, AS, live.aspen.canopy, dead.decid.canopy)

# Modify riparian df
rip <- riparian %>% rename(site = Name) %>% select(site, Riparian_percent)

# Combine veg and riparian data frames
veg.rip.FR <- left_join(all.veg.FR.mod, rip, by = "site") %>%
  mutate(Riparian_percent, replace(., is.na(.), 0)) %>%
  rename(rip.perc = Riparian_percent) %>%
  mutate(shrub.vol = shr.ht.adj * (shr.cov.adj/100) * 50 * 50 * pi) %>%
  mutate(site = factor(site)) %>%
  
  # logit aspen shrub
  mutate(AS = AS/100) %>%
  mutate(AS = ifelse(AS == 0, 0.001, ifelse(AS == 1, 0.999, AS))) %>%
  mutate(logit.aspen.shrub = log(AS / (1 - AS))) %>%
  
  # logit canopy cover
  mutate(can.cov = can.cov.adj/100,
         can.cov = ifelse(can.cov == 0, 0.001, ifelse(can.cov == 1, 0.999, can.cov)),
         logit.can.cov = log(can.cov / (1 - can.cov))) %>%
  
  # logit live aspen canopy
  mutate(live.aspen.canopy = live.aspen.canopy/100,
         live.aspen.canopy = ifelse(live.aspen.canopy == 0, 0.001, ifelse(live.aspen.canopy == 1, 0.999, live.aspen.canopy)),
         logit.live.aspen.canopy = log(live.aspen.canopy / (1 - live.aspen.canopy))) %>%
  
  # logit dead deciduous canopy
  mutate(dead.decid.canopy = dead.decid.canopy/100,
         dead.decid.canopy = ifelse(dead.decid.canopy == 0, 0.001, ifelse(dead.decid.canopy == 1, 0.999, dead.decid.canopy)),
         logit.dead.decid.canopy = log(dead.decid.canopy / (1 - dead.decid.canopy)))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check relationship between riparian and shrub vol ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~  

# Create riparian percent cutoff vector
cutoffs <- seq(10, 100, by = 10)

# Function to test which cutoff reduces correlation with riparian cover
results.shrub.vol <- lapply(cutoffs, function(cut) {
  data_cut <- veg.rip.FR  %>% filter(rip.perc <= cut)
  
  # Check for enough data and variability
  if(nrow(data_cut) >= 30) {
    # Fit model with lmerTest 
    model <- lmer(shrub.vol ~ rip.perc + (1 | site), data = data_cut)
    
    # Extract summary with p-values
    summ <- summary(model)
    
    # Pull coefficient info for rip.perc
    est <- summ$coefficients["rip.perc", "Estimate"]
    se <- summ$coefficients["rip.perc", "Std. Error"]
    pval <- summ$coefficients["rip.perc", "Pr(>|t|)"]
    
    # Check basic correlation strength
    cor.val <- cor(data_cut$rip.perc, data_cut$shrub.vol, use = "complete.obs")
    
    return(data.frame(cutoff = cut, estimate = est, std.error = se, correlation = cor.val, 
                      p.value = pval, n = nrow(data_cut)))
  } else {
    return(NULL)
  }
})

# Combine results into a single data frame
results.shrub.vol <- do.call(rbind, results.shrub.vol)
print(results.shrub.vol)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check relationship between riparian and aspen shrub ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create riparian percent cutoff vector
cutoffs <- seq(10, 100, by = 10)

# Check relationship between % aspen shrub as logit and riparian area
results.aspen.shrub <- lapply(cutoffs, function(cut) {
  data_cut <- veg.rip.FR %>% filter(rip.perc <= cut)
  
  # Check for enough data 
  if(nrow(data_cut) >= 30) {
    # Fit model with lmerTest 
    model <- lmer(logit.aspen.shrub ~ rip.perc + (1 | site), data = data_cut)
    
    # Extract summary with p-values
    summ <- summary(model)
    
    # Pull coefficient info for rip.perc
    est <- summ$coefficients["rip.perc", "Estimate"]
    se <- summ$coefficients["rip.perc", "Std. Error"]
    pval <- summ$coefficients["rip.perc", "Pr(>|t|)"]
    
    cor.val <- cor(data_cut$rip.perc, data_cut$logit.aspen.shrub, use = "complete.obs")
    
    return(data.frame(cutoff = cut, estimate = est, std.error = se, correlation = cor.val, 
                      p.value = pval, n = nrow(data_cut)))
  } else {
    return(NULL)
  }
})

# Combine results into a single data frame
results.aspen.shrub <- do.call(rbind, results.aspen.shrub)
print(results.aspen.shrub)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check relationship between riparian and aspen canopy ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create riparian percent cutoff vector
cutoffs <- seq(10, 100, by = 10)

# Function to test which cutoff reduces correlation with riparian cover
results.aspen.canopy <- lapply(cutoffs, function(cut) {
  data_cut <- veg.rip.FR  %>% filter(rip.perc <= cut)
  
  # Check for enough data and variability
  if(nrow(data_cut) >= 30) {
    # Fit model with lmerTest 
    model <- lmer(logit.live.aspen.canopy ~ rip.perc + (1 | site), data = data_cut)
    
    # Extract summary with p-values
    summ <- summary(model)
    
    # Pull coefficient info for rip.perc
    est <- summ$coefficients["rip.perc", "Estimate"]
    se <- summ$coefficients["rip.perc", "Std. Error"]
    pval <- summ$coefficients["rip.perc", "Pr(>|t|)"]
    
    # Check basic correlation strength
    cor.val <- cor(data_cut$rip.perc, data_cut$logit.live.aspen.canopy, use = "complete.obs")
    
    return(data.frame(cutoff = cut, estimate = est, std.error = se, correlation = cor.val, 
                      p.value = pval, n = nrow(data_cut)))
  } else {
    return(NULL)
  }
})

# Combine results into a single data frame
results.aspen.canopy <- do.call(rbind, results.aspen.canopy)
print(results.aspen.canopy)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check relationship between riparian and canopy cover ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Create riparian percent cutoff vector
cutoffs <- seq(10, 100, by = 10)

# Function to test which cutoff reduces correlation with riparian cover
results.canopy.cov <- lapply(cutoffs, function(cut) {
  data_cut <- veg.rip.FR  %>% filter(rip.perc <= cut)
  
  # Check for enough data and variability
  if(nrow(data_cut) >= 30) {
    # Fit model with lmerTest 
    model <- lmer(logit.can.cov ~ rip.perc + (1 | site), data = data_cut)
    
    # Extract summary with p-values
    summ <- summary(model)
    
    # Pull coefficient info for rip.perc
    est <- summ$coefficients["rip.perc", "Estimate"]
    se <- summ$coefficients["rip.perc", "Std. Error"]
    pval <- summ$coefficients["rip.perc", "Pr(>|t|)"]
    
    # Check basic correlation strength
    cor.val <- cor(data_cut$rip.perc, data_cut$logit.can.cov, use = "complete.obs")
    
    return(data.frame(cutoff = cut, estimate = est, std.error = se, correlation = cor.val, 
                      p.value = pval, n = nrow(data_cut)))
  } else {
    return(NULL)
  }
})

# Combine results into a single data frame
results.canopy.cov <- do.call(rbind, results.canopy.cov)
print(results.canopy.cov)

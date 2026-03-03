# Edit raw 2024 RCF shrub and canopy data to correspond to 2018-23 data
# Save the modified data in 'prepped data'
# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

raw.shrub <- read.csv("raw data/BCR_raw_24/RCF-2024-raw-shrub.csv")
raw.canopy <- read.csv("raw data/BCR_raw_24/RCF-2024-raw-canopy.csv")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Edit shrub percent cover data
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Convert to long format
shrub.long <- pivot_longer(raw.shrub, cols = 3:215,
                           names_to = "ShrubLayerSpecies",
                           values_to = "ShrubLayerSpeciesAbundance")

# modify long form data frame
shrub.long <- shrub.long %>% filter(ShrubLayerSpeciesAbundance != 0) %>% # remove zero rows
  unite(survey, TransectNum, Point, sep="-", remove=F) # create survey column

# Test for under or over estimation of shrub cover
shrub.cov.total <- shrub.long %>%
  group_by(survey) %>%
  summarise(total = sum(ShrubLayerSpeciesAbundance)) # Calculated total percent - should add to 100%

### No impacts to aspen percent shrub cover estimation were found on any FR shrub cover percentages ###

# Label points with "unusable" if not adding up to zero
shrub.long <- left_join(shrub.long, shrub.cov.total, by = "survey") # join test df with long form df

shrub.long <- shrub.long %>% mutate(UnusableDataShrubSpecies = ifelse(total != 100, 1, 0)) %>%
  select(c("TransectNum", "Point", "ShrubLayerSpecies", "ShrubLayerSpeciesAbundance", "UnusableDataShrubSpecies")) %>%
  mutate(Year = 2024) %>%
  mutate(edits = NA)

write.csv(shrub.long, "prepped data/RCF_shrub_data_2024.csv")

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Edit percent canopy cover data
#
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

canopy.long <- pivot_longer(raw.canopy, cols = 3:215,
                           names_to = "OverstorySpecies",
                           values_to = "OverstorySpeciesAbundance")

canopy.long <- canopy.long %>% filter(OverstorySpeciesAbundance != 0) %>% # remove zero rows
  unite(survey, TransectNum, Point, sep="-", remove=F)

# Test for under or over estimation of canopy cover
canopy.cov.total <- canopy.long %>%
  group_by(survey) %>%
  summarise(total = sum(OverstorySpeciesAbundance)) # Calculated total percent - should add to 100%

### Need to adjust FR1-10 to make it add to 100 since it include Aspens in the overstory ###
### This change is done in the below saved .csv note made in the edits column ###

# Label points with "unusable" if not adding up to zero
canopy.long <- left_join(canopy.long, canopy.cov.total, by = "survey")

canopy.long <- canopy.long %>% mutate(UnusableDataOverstorySpecies = ifelse(total != 100, 1, 0)) %>%
  select(c("TransectNum", "Point", "OverstorySpecies", "OverstorySpeciesAbundance", "UnusableDataOverstorySpecies")) %>%
  mutate(Year = 2024) %>%
  mutate(edits = NA)

# REMEMBER TO ADJUST WY-MONUMENT FR1-10 aspen estimate from 88 to 78
write.csv(canopy.long, "prepped data/RCF_canopy_data_2024.csv")

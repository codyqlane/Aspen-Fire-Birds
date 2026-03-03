# Combine 2018-2023 with 2024 data, compute covariate values for IMBCR points
# Create covaraite csv file for analyses
# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Install packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(ggplot2)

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

NVC <- read.csv("GIS data/aspen_percent.csv")
riparian <- read.csv("GIS data/riparian_percent.csv")
severity <- read.csv("GIS data/mean_RdNBR.csv")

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

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Compute mean fire severity ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

mean.sev <- severity %>% filter(grepl('FR', Name)) #eliminate non-FR points

# Filter out un-survey-able and beyond fire perimeter points
mean.sev <- mean.sev %>%
  filter(!Name %in% c("WY-MONUMENT-FR11-1", #private land
                      "WY-MONUMENT-FR11-9","WY-MONUMENT-FR11-13", #river crossing
                      "WY-MONUMENT-FR11-5")) %>% #outside fire perimeter
  rename("trans.pt" = "Name") %>%
  rename("fire.severity" = "MEAN") %>%
  select("trans.pt", "fire.severity")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Compute pre-fire aspen percent ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

NVC.aspen <- NVC %>%
  select(c(2,5)) %>%
  filter(!Name %in% c("WY-MONUMENT-FR11-1", # Filter out point on private land
                      "WY-MONUMENT-FR11-9", "WY-MONUMENT-FR11-13", # Filter out un-surveyable points with high water crossing
                      "WY-MONUMENT-FR11-5")) %>% # Filter point outside fire perimeter
  rename("aspen.perc.NVC" = "Aspen_percent") %>%
  rename("trans.pt" = "Name")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Compute riparian percent for all surveyed FR points ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

rip.FR <- riparian %>%
  rename("trans.pt"="Name") %>%
  rename("rip.perc"="Riparian_percent") %>%
  select(c(trans.pt, rip.perc))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Compute canopy composition covariates ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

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
  
  # Non aspen decid cover
    nonAS.decid.canopy = rowSums(across(c(WI,NC))),
  
  # Live and dead deciduous and conifer
  # Sum DF, LP, SU, ES, BS, and LM to get live conifer canopy cover
    live.conifer.canopy = rowSums(across(c(DF,LP,SU,ES,BS,LM))),
  
  # Sum BC, DC to get dead conifer canopy cover
    dead.conifer.canopy = rowSums(across(c(BC,DC))),
  
  # Sum BD, DA, and DD to get dead deciduous canopy cover
    dead.decid.canopy = rowSums(across(c(DA,DD,BD))),
  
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
         live.conifer.canopy, dead.conifer.canopy, dead.decid.canopy, nonAS.decid.canopy,
         live.decid.canopy, live.canopy, dead.canopy, burn.canopy) %>%
  rename(live.aspen.canopy = AS)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Compute snag density ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

FR.snag <- veg %>%
  filter(grepl('FR', TransectNum)) %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019", #Remove pts missing overstory spp. data
                        "WY-MONUMENT-FR11-3-2020")) %>% # Remove pt missing shurb info
  mutate(snag.adj = ifelse(Year == 2020, round(NumSnags*1.514), 
                           ifelse(Year == 2022, round(NumSnags*0.648),
                             NumSnags))) %>%
  select(c(3,"snag.adj"))
           
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Compute Aspen, Conifer Sapling, and Non-aspen, deciduous Shrub Cover ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

shrub.FR <- shrub %>%
  filter(grepl('FR', TransectNum)) %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  select(c(2,6,7)) %>%
  pivot_wider(names_from = ShrubLayerSpecies, 
              values_from = ShrubLayerSpeciesAbundance, values_fill = 0) %>%
  mutate(conifer.sapling = rowSums(select(., c("DF","LP","CJ","SU","ES","BS","UC"))), # Not in FR shrubs: JU
         nonAS.decid.shrub = rowSums(select(., c("SY","WI","SA","SC","BF","SB","CR","WR","CC", # Common
                                           "CA","NC","EB","GB","TW","UD","SP", # Uncommon. Not in FR Shrubs: OG
                                           "BB","MO","RA","MA", # Rare. 
                                           "MM","RO","SL","WN")))) %>% # erroneous deciduous shrub species that should be included
                                           #Not in FR Shrubs: HB,SK,AB,BG,BI,BU,FB,LU,NB,RD,RS,SS,SW,WB,WG
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019")) %>% #Remove pts missing overstory data
  select(survey, AS, conifer.sapling, nonAS.decid.shrub) %>%
  rename(AS.shrub = AS)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Compute adjusted shrub height ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

FR.ht.shrub <- veg %>%
  filter(grepl('FR', TransectNum)) %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  unite(trans.pt, TransectNum, Point, sep="-", remove=F) %>%
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019", #Remove pts missing overstory spp. data
                        "WY-MONUMENT-FR11-3-2020")) %>% #Remove pt missing shrub spp. data
  mutate(shr.ht.adj = ifelse(Year == 2019, height_round(shrub_mean_height*0.724), 
                                          shrub_mean_height)) %>%
  select(survey, trans.pt, Year, shr.ht.adj)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Adjusted Canopy Cover ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

can <- veg %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  select(c(3,4,6,"o_canopy_percent")) %>%
  filter(grepl('FR', TransectNum))

# Calculate total adjust canopy cover
can.cov.adj <- can %>%
  mutate(can.cov.adj = ifelse(Year == 2022, cover_round(o_canopy_percent*0.508),
                                           o_canopy_percent)) %>%
  select(c(survey, can.cov.adj)) %>%
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019", #Remove pts missing overstory spp. data
                        "WY-MONUMENT-FR11-3-2020")) # Remove pt missing shrub info

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Adjusted shrub cover ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

shr <- veg %>%
  unite(grid.yr, Year, TransectNum, sep="-", remove=F) %>%
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>%
  select(c(3,4,5,7,"shrub_cover")) %>%
  filter(grepl('FR', TransectNum))

shr.cov.adj <- shr %>%
  mutate(shr.cov.adj = ifelse(Year == 2022, cover_round(shrub_cover*0.481), 
                              shrub_cover)) %>%
  select(c(survey, shr.cov.adj)) %>%
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019", #Remove pts missing overstory spp. data
                        "WY-MONUMENT-FR11-3-2020")) # Remove pt missing shrub info

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Collate variables ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

covariates <- FR.ht.shrub
covariates <- covariates %>%
  mutate(Year = as.numeric(as.character(Year))) %>% 
  mutate(YSF = Year-2018) %>% # create YSF variable
  
  # join GIS 125-m data data to covariates df
  left_join(NVC.aspen, by="trans.pt") %>% 
  left_join(mean.sev, by="trans.pt") %>%
  left_join(rip.FR, by="trans.pt") %>%
  
  # join IMBCR veg data to covariates df
  left_join(FR.snag, by="survey") %>%
  left_join(shrub.FR, by="survey") %>%
  left_join(shr.cov.adj, by="survey") %>%
  left_join(can.cov.adj, by="survey") %>%
  left_join(canopy.FR, by = "survey") %>%
  
  # rename covariate columns
  rename("shrub.ht" = "shr.ht.adj") %>%
  rename("aspen.NVC" = "aspen.perc.NVC") %>%
  rename("snag" = "snag.adj") %>%
  rename("shrub.cover" = "shr.cov.adj") %>%
  rename("canopy.cover" = "can.cov.adj") %>%
  rename("riparian" = "rip.perc") %>%
  
  # Remove pts missing snag and bird distances
  filter(!survey %in% c("WY-MONUMENT-FR5-15-2021", "WY-MONUMENT-FR11-15-2022")) %>% 
  
  # Create shrub volume covariates
  mutate(shrub.vol = 7854 * (shrub.cover/100) * shrub.ht) %>%  
  
  # Filter out un-surveyable points
  filter(!trans.pt %in% c("WY-MONUMENT-FR11-1", # private
                          "WY-MONUMENT-FR11-9", "WY-MONUMENT-FR11-13", # river limits access
                          "WY-MONUMENT-FR11-5")) %>% # outside fire perimeter
  
  # remove NAs from riparian and aspen NVC
  mutate(riparian = replace_na(riparian, 0),
         aspen.NVC = replace_na(aspen.NVC, 0)) %>%
  
  # Remove sites with >50% riparian (when relationship becomes significant and moderate)
  filter(!riparian > 50) %>%
  
  # Change species columns from integer to numeric
  mutate(live.aspen.canopy = as.numeric(live.aspen.canopy),
         AS.shrub = as.numeric(AS.shrub)) %>%  
  
  # Create grid column from trans.pt column
  mutate(grid = str_remove(trans.pt, "-[^-]*$")) %>% 
  
  # Create year and point ID columns from Year column
  mutate(Year.ID = dense_rank(Year)) %>%
  mutate(point.ID = dense_rank(trans.pt)) %>%
  mutate(survey.ID = dense_rank(survey))
  
write.csv(covariates, "analysis data/cov.csv")

# Convert bird data to a list of species, a .csv file of all data used in the analysis,
# detection matrix, time-removal matrix, a number of detections per species .csv, and
# detection covariates.

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(lubridate)
library(suncalc)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Function to replace values greater than 0 with 1
replace_greater_than_0 <- function(x) {
  ifelse(is.na(x), NA, ifelse(x > 0, 1, x))
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

aou <- read_csv("raw data/NACC_list_species.csv") # Species taxon numbers
bird <- read_csv("raw data/BCR_raw_18-23/MR bird data thru 23.csv") # Import 18-23 bird data from IMBCR
ebird <- read_csv("prepped data/ebird-list-species-inclusion-status.csv") # Wyoming species list
alpha.codes <- read_csv("raw data/alpha-codes.csv") # 4-letter bird codes

bird.24 <- read_csv("raw data/BCR_raw_24/RCF-2024-raw-birds.csv") # Import 2024 bird data

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Combine 2024 bird data with 2018 - 2023 bird data 
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

bird.24.improved <- bird.24 %>%
  rename("Year" = "year", "Stratum" = "stratum", "TransectVisitObserver" = "Observer",
         "PointVisitStartTime" = "StartTime", "Species" = "Common Name", 
         "Zone" = "PtVisitZone", "Easting" = "PtVisitEasting", 
         "Northing" = "PtVisitNorthing", "eightyeight" = "88") %>%
  select(-c(date, visual, BearingtoBird, MgmtForest,primaryHabitat, StartSky,
         EndSky, StartWind, EndWind, StartTemp, EndTemp, TownUse)) %>%
  mutate("PointLatitude"= NA, "PointLongitude" = NA, "X" = row_number() + 32585)

bird <- rbind(bird, bird.24.improved)

bird <- bird %>%
  filter(State == "WY")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create proper taxon rank, edit bird codes and names, create taxa excl list
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Remove unnecessary columns from AOU NACC list
taxon_rank <- seq(nrow(aou))

aou <- aou %>%
  select(c("id","common_name")) 

aou$taxon_rank <- taxon_rank

# Change Northern Goshawk to American Goshawk and Cordilleran Flycatcher to Western Flycatcher #MF name changes...
bird <- bird %>%
  mutate(Species = if_else(Species == "Northern Goshawk", "American Goshawk", Species)) %>%
  mutate(Species = if_else(Species == "Cordilleran Flycatcher", "Western Flycatcher", Species)) %>%
  mutate(Species = if_else(Species == "House Wren", "Northern House Wren", Species)) %>%
  mutate(BirdCode = if_else(BirdCode == "HOWR", "NHWR", BirdCode)) %>%
  mutate(BirdCode = if_else(BirdCode == "NOGO", "AGOS", BirdCode)) %>%
  mutate(BirdCode = if_else(BirdCode == "COFL", "WEFL", BirdCode)) %>%
  mutate(BirdCode = if_else(BirdCode == "AMGO", "AGOL", BirdCode)) %>% # Change 4-letter code for American Goldfinch
  mutate(Species = if_else(Species == "Green-throated Carib", "Gray Catbird", Species)) %>%
  mutate(BirdCode = if_else(BirdCode == "GTCA", "GRCA", BirdCode)) %>%
  mutate(Species = if_else(Species == "Spotted Towhee", "Green-tailed Towhee", Species)) %>% # Remove erroneous towhee ID's
  mutate(BirdCode = if_else(BirdCode == "SPTO", "GTTO", BirdCode))

# Condense subspecies into species 
bird <- bird %>%
  mutate(BirdCode = ifelse(BirdCode == "AUWA", "YRWA", BirdCode)) %>%
  mutate(Species = ifelse(Species == "Yellow-rumped Warbler (Audubon's)", "Yellow-rumped Warbler", Species)) %>%
  mutate(BirdCode = ifelse(BirdCode == "PSJU", "DEJU", BirdCode)) %>%
  mutate(Species = ifelse(Species == "Dark-eyed Junco (Pink-sided)", "Dark-eyed Junco", Species)) %>%
  filter(Species != "No Birds")

# Use this to count number of observations of taxonomically excluded species in the FR Data within 125 meters
amke <- bird %>% 
  filter(BirdCode %in% "AMKE" & bird$Stratum %in% "WY-MONUMENT-FR" & bird$radialDistance < 126)

# Create vector of species to exclude from the species pool ####
taxa_excl <- c("Common Merganser", "Canada Goose", "Mallard", # remove waterfowl
                "Great Blue Heron", "Double-crested Cormorant", # remove herons and cormorants
                "Ruffed Grouse", "Dusky Grouse", # remove grouse
                "Great Horned Owl", "Great Gray Owl", # remove owls
                "Red-tailed Hawk", "American Kestrel", "American Goshawk", "Turkey Vulture", # Remove raptors
                "Sharp-shinned Hawk", "Cooper's Hawk", "Swainson's Hawk", "Osprey", # remove raptors
                "Sora", "Sandhill Crane", # remove rails and cranes
                "Common Nighthawk", "Common Poorwill") # remove goatsuckers

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create full bird list from all MR surveys 
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

MR.spp <- bird %>%
  filter(State == "WY") %>%
  distinct(Species, BirdCode) %>% # 128 unique taxa (105 bird spp, 22 Unknown spp, Red Squirrel)
  rename(common_name = Species)

# Create inclusion status vector  and add to MR.spp
inclusion.status <- rep("incl", nrow(MR.spp))
MR.spp <- data.frame(MR.spp, inclusion.status=inclusion.status) 

# Change aou and ebird house wren to northern house wren
ebird <- ebird %>% 
  mutate(common_name = ifelse(common_name == "House Wren", "Northern House Wren", common_name))

aou <- aou %>% 
  mutate(common_name = ifelse(common_name == "House Wren", "Northern House Wren", common_name))

MR.spp <- merge(aou, MR.spp, by="common_name") # removes 23 NA, unknown, and resq taxa (listed above)

MR.spp<- MR.spp %>%
  mutate(inclusion.status = ifelse(common_name %in% taxa_excl,"excl_taxa", "incl"))

# Determine list of FR stratum detected species # 83 species from 2019 to 2024
FR.unique <- bird %>% # Filter data down to FR only 125m for 84 points
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>% # Create independent survey column
  unite(trans.pt, TransectNum, Point, sep="-", remove=F) %>% # Create independent point column
  filter(grepl('FR', TransectNum)) %>% 
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019", #Remove pts missing overstory spp. data
                        "WY-MONUMENT-FR11-3-2020",  #Remove pt missing shrub spp. data
                        "WY-MONUMENT-FR5-15-2021", #Remove pt missing snag data
                        "WY-MONUMENT-FR11-15-2022")) %>% # Remove pt missing bird distances
  filter(!trans.pt %in% c(# filter FOUR points with >50% riparian cover
                          "WY-MONUMENT-FR5-5", "WY-MONUMENT-FR5-9",
                          "WY-MONUMENT-FR5-14", "WY-MONUMENT-FR5-15",
                          "WY-MONUMENT-FR11-5")) %>% # filter an additional point outside of the fire perimeter
  filter(radialDistance < 126) %>%
  filter(eightyeight == 0)

FR.spp <- sort(unique(FR.unique$Species)) # create list of FR detected species 

non.FR.det.spp <- setdiff(MR.spp$common_name, FR.spp) # create list of species not detected in FR's 125 m bin

FR.det <- rep("Y", length(FR.spp)) # Create dummy vector of Y's to append to FR.spp

FR.spp <- data.frame(common_name = FR.spp, FR.detected = FR.det) # Create data frame of detected species

FR.spp <- merge(aou, FR.spp, by="common_name") # Add taxonomic order rank to detected species
                                                 # Also removes 11 unknown species and red squirrel

MR.spp <- merge(MR.spp, FR.spp, by=c("common_name", "id", "taxon_rank"), all.x=T) # Merge all bird species with FR only species data frames

MR.spp$FR.detected[is.na(MR.spp$FR.detected)] <- "N" # make all non-FR detected species N's

MR.spp <- MR.spp %>%
  mutate(analysis.inclusion = ifelse(FR.detected == "Y" & 
                                       inclusion.status == "incl", "Y", "N"))

# Change House Wren to Northern House Wren for alpha.codes
alpha.codes <- alpha.codes %>% 
  mutate(code = ifelse(code == "HOWR", "NHWR", code),
         common_name = ifelse(common_name == "House Wren", "Northern House Wren", common_name))

# Merge all bird species with ebird list to create full MR species list with augmented species list
bird.aug <- ebird %>%
  rename(ebird_status = status) %>%
  mutate(common_name = str_trim(common_name, side = "right")) %>% # remove garbage spaces or text at end of string
  left_join(aou, by = "common_name") %>%
  left_join(MR.spp, by=c("common_name", "id", "taxon_rank")) %>% 
  left_join(alpha.codes, by = "common_name") %>%
  filter((ebird_status == "INCLUDE") |
           (inclusion.status == "excl_taxa") |
           (common_name == "Rufous Hummingbird") | 
           (common_name == "Say's Phoebe") |
           (common_name == "Bullock's Oriole") |
           (common_name == "Common Grackle") |
           (common_name == "Least Flycatcher")) %>%
  select(c("common_name", "ebird_status", "taxon_rank","inclusion.status", 
           "FR.detected", "code")) %>%
  mutate(FR.detected = if_else(FR.detected == "N", "Never_in_FR", "Y")) %>%
  mutate(FR.detected = if_else(is.na(FR.detected), "Never_on_MR", FR.detected)) %>% # add N in place of NAs
  mutate(code = str_replace(code, "\\*$", "")) %>% # remove asterisk
  mutate(inclusion.status = if_else(ebird_status == "excl_range", "excl_range", inclusion.status)) %>%
  mutate(inclusion.status = if_else(FR.detected == "Never_in_FR" & ebird_status == "INCLUDE", "aug",
                                    if_else(FR.detected == "Never_on_MR" & ebird_status == "INCLUDE", "aug", 
                                            inclusion.status)))

# The full bird list .csv created after adjoining survey counts. See "Calculate total 
# number of survey detections by species" section below. 

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Filter FR data to only species that will be included in the analysis
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

bird.FR <- bird %>% 
  unite(survey, TransectNum, Point, Year, sep="-", remove=F) %>% # Create independent survey column
  unite(trans.pt, TransectNum, Point, sep="-", remove=F) %>% # Create independent point column
  filter(grepl('FR', TransectNum)) %>% # filter down to only FR points
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019", #Remove pts missing overstory spp. data
                        "WY-MONUMENT-FR11-3-2020",  #Remove pt missing shrub spp. data
                        "WY-MONUMENT-FR5-15-2021", #Remove pt missing snag data
                        "WY-MONUMENT-FR11-15-2022")) %>% # Remove pt missing bird distances
  filter(!trans.pt %in% c(# filter points with >50% riparian cover
                          "WY-MONUMENT-FR5-5", "WY-MONUMENT-FR5-9",
                          "WY-MONUMENT-FR5-14", "WY-MONUMENT-FR5-15",
                          "WY-MONUMENT-FR11-5")) %>% # filter point outside fire perimeter
  filter(radialDistance < 126) %>% # truncate obs below 126 meters 
  filter(eightyeight == 0) %>%
  select(c("survey","trans.pt","TransectNum","Year","PointVisitStartTime",
           "TimePeriod","BirdCode","radialDistance","Species"))

FR.analysis <- bird.FR %>%
  filter(Species %in% bird.aug$common_name[bird.aug$ebird_status == "INCLUDE"])

unique(FR.analysis$Species)

write.csv(FR.analysis, "analysis data/FR_bird_data_for_analysis.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create empty data frame of augmented species to append to Y.FR and TR.FR data frame 
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

aug.spp <- bird.aug %>%
  filter(FR.detected %in% c("Never_in_FR", "Never_on_MR")) %>%
  filter(!ebird_status %in% c("excl_taxa", "excl_range"))

column.names <- aug.spp$code

aug.zero.dets <- data.frame(matrix(NA, ncol=length(column.names), nrow=length(unique(FR.unique$survey))))
colnames(aug.zero.dets) <- column.names

aug.zero.dets <- aug.zero.dets %>%
  mutate(across(everything(), as.numeric)) %>%
  mutate_all(~replace_na(.,0))

aug.zero.TR <- aug.zero.dets %>%
  mutate(across(everything(), ~ifelse(. == 0, 3, .)))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create Y and TR matrices for all FR stratum detected species
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Detection matrix
Y.FR <- FR.analysis %>%
  group_by(survey, BirdCode) %>%
  summarise(count = n()) %>%
  pivot_wider(names_from=BirdCode, values_from=count) %>%
  bind_cols(aug.zero.dets) %>%
  mutate_all(~replace_na(., 0)) %>%
  mutate_at(vars(-survey), replace_greater_than_0) 

Y.matrix <- as.matrix(Y.FR)
rownames(Y.matrix) <- Y.FR$survey
Y.matrix <- Y.matrix[,-1]

write.csv(Y.FR, "analysis data/Y.FR.csv")

# Time removal matrix 
TR.FR <- FR.analysis %>%
  select(-c(8,9)) %>%
  group_by(survey, BirdCode) %>%
  slice_min(TimePeriod) %>%
  distinct() %>%
  pivot_wider(names_from=BirdCode, values_from=TimePeriod) %>%
  select(-c(2,3,4,5)) %>%
  mutate_all(~replace_na(., 6)) %>%
  mutate_all(~replace(., . == 2, 1)) %>%
  mutate_all(~replace(., . == 3, 2)) %>%
  mutate_all(~replace(., . == 4, 2)) %>%
  mutate_all(~replace(., . == 5, 3)) %>%
  mutate_all(~replace(., . == 6, 3)) %>%
  bind_cols(aug.zero.TR)

TR.matrix <- as.matrix(TR.FR)
rownames(TR.matrix) <- TR.FR$survey
TR.matrix <- TR.matrix[,-1]
  
write.csv(TR.FR, "analysis data/TR.FR.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Calculate total number of survey detections by species ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# sum number of survey detections 
Y.mat.num <- matrix(as.numeric(Y.matrix), nrow = nrow(Y.matrix), ncol = ncol(Y.matrix))
colnames(Y.mat.num) <- colnames(Y.matrix)
survey.dets <- colSums(Y.mat.num)
survey.dets.df <- data.frame(Name = names(survey.dets), Value = as.numeric(survey.dets))
survey.dets.df <- survey.dets.df %>% rename(code = Name) 

# Create species list with inclusion and detections
bird.aug <- left_join(bird.aug, survey.dets.df, by = "code")  %>%
  rename(FR.survey.dets.for.included.spp = Value)

write.csv(bird.aug, "analysis data/augmented_MR_spp_list.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create table of time since sunrise and day of year effects for detection model ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create list of times 
veg <- read.csv(file = "prepped data/MR veg data thru 23 with edits.csv") 

# Create survey data df for 2024 FR points
survey.date.24 <- bird.24 %>%
  filter(stratum %in% "WY-MONUMENT-FR") %>% # remove non FR data
  unite(trans.pt, TransectNum, Point, sep = "-", remove = F) %>%
  unite(survey, TransectNum, Point, year, sep="-") %>%
  filter(!trans.pt %in% c(# filter points with >30% riparian cover
                          "WY-MONUMENT-FR5-5", "WY-MONUMENT-FR5-9",
                          "WY-MONUMENT-FR5-14", "WY-MONUMENT-FR5-15",
                          "WY-MONUMENT-FR11-5")) %>% # filter point outside fire perimeter
  select(c(survey, date)) %>% # Remove pt missing bird distances
  distinct(survey, .keep_all = T) %>%
  rename(Date = date)

# Create survey date df for FR points
survey.date <- veg %>%
  filter(Stratum %in% "WY-MONUMENT-FR") %>% # remove non FR data
  unite(trans.pt, TransectNum, Point, sep = "-", remove = F) %>%
  unite(survey, TransectNum, Point, Year, sep="-") %>%
  filter(!survey %in% c("WY-MONUMENT-FR2-15-2022", "WY-MONUMENT-FR4-10-2019", #Remove pts missing overstory spp. data
                        "WY-MONUMENT-FR11-3-2020",  #Remove pt missing shrub spp. data
                        "WY-MONUMENT-FR5-15-2021", #Remove pt missing snag data
                        "WY-MONUMENT-FR11-15-2022")) %>%
  filter(!trans.pt %in% c(# filter points with >50% riparian cover
                          "WY-MONUMENT-FR5-5", "WY-MONUMENT-FR5-9",
                          "WY-MONUMENT-FR5-14", "WY-MONUMENT-FR5-15",
                          "WY-MONUMENT-FR11-5")) %>% # FILTER POINT OUTSIDE FIRE PERIMETER
  select(c(survey, Date)) # Remove pt missing bird distances

survey.date <- rbind(survey.date, survey.date.24)

# Create survey time df for FR points
survey.time <- FR.analysis %>%
  distinct(survey, .keep_all=T) %>% # Keep only distinct surveys
  select(c(1,5)) 

# Create detection covariate df
detection.covs <- survey.date %>%
  mutate(date = as.Date(Date, format = "%m/%d/%Y"), # Create date column in date format
         jday = yday(date)) %>% # extract julian date
  select(c(1,3,4)) %>% # remove unnecessary columns
  right_join(survey.time, by = "survey") %>% # add survey time df to current df
  mutate(getSunlightTimes(date = date, lat = 43.1622, lon = -110.4485, keep= "sunrise", tz = "America/Denver"), # extract sunrise times column
         hours = PointVisitStartTime %/% 100,# Create hours column for survey time
         minutes = PointVisitStartTime %% 100, # Create minutes column for survey time
         survey.date = as.Date(date), # create date column in as.posixct formate 
         survey.date.time = as.POSIXct(paste(survey.date, sprintf("%02d:%02d:00", hours, minutes)), 
                                       tz = "America/Denver")) %>% # create date.time column
  mutate(tssr = difftime(survey.date.time, sunrise, units = "mins")) %>% # create difftime column for difference from sunrise 
  mutate(time.since.sunrise = as.numeric(tssr)) %>% # transfomr difftime column into minutes
  select(c("survey","sunrise", "survey.date.time", "jday", "time.since.sunrise"))

write.csv(detection.covs, "analysis data/detection_covariates.csv")
  

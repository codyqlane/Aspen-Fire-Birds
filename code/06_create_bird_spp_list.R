# Clean up messy ebird data to make a neater list of csv species
# This new list was left in raw data because we then modified it to add categories
# to the species list based on whether species are possible in our study area. 
# Last edited: June 2025

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

remove_after_parentheses <- function(input_string) {
  result <- str_extract(input_string, "^[^(]*")
  return(result)
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

ebird <- read.csv("raw data/eBird_list_WY_MT_ID/MT-WY-ID-bird-list.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

ebird.sp <- ebird %>%
  mutate(common_name = remove_after_parentheses(common_name)) %>% # Remove extraneous text 
  filter(!grepl("\\sx\\s", common_name)) %>% # Remove hybrid species # removes 71 taxa
  filter(!grepl("/", common_name)) %>% # Remove "either or" taxa # 93 taxa
  filter(!grepl("\\ssp.\\s", common_name)) # Remove "sp." taxa # 113 taxa

write.csv(ebird.sp, "raw data/eBird_list_WY_MT_ID/ebird-list-only-species.csv")

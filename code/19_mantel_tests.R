# Assess geographic structure of dissimilarity using a mantel test

# Cody Lane

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Bring in packages 
library(tidyverse)
library(sf)
library(vegan)
library(patchwork)
library(ggplot2)
library(betapart)
library(loo)
library(patchwork)
library(geosphere)
library(adespatial)
library(ecodist)
library(spdep)
library(igraph)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in Data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

year.dist.final <- readRDS("derived data/intersite_dissim.rds")
cov <- read.csv("analysis data/cov.csv")
Y.FR <- read.csv("analysis data/Y.FR.csv")
site.coords <- read.csv("GIS data/2019_transect_locations.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Functions ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Generate pairwise combinations
generate_pairwise_combinations <- function(surveys) {
  combn(surveys, 2, FUN = paste, collapse = "_") # Generate all pairwise combinations
}

# Removes everything after the last hyphen
extract_prefix <- function(x) {
  sub("-[^-]+$", "", x)  
}

# EXtract everything after last hyphen
extract_suffix <- function(x) {
  as.numeric(sub(".*-(\\d+)$", "\\1", x)) 
}

# Calculate mean, median, sd, 90% and 95% quantiles of distance for each survey-survey pair
dist.stat <- function(mat) {
  mean.dis <- apply(mat, 2, mean)
  sd.dis <- apply(mat, 2, sd)
  median.dis <- apply(mat, 2, median)
  quantile.dis <- apply(mat, 2, quantile, probs = c(0.05, 0.95))
  
  quantile.dis <- t(quantile.dis)
  
  summ.dist <- data.frame(
    mean = mean.dis,
    sd = sd.dis,
    median = median.dis,
    perc5 = quantile.dis[,1],
    perc95 = quantile.dis[,2]
  ) 
  return(summ.dist)
}

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prepare environmental data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Create site NVC data frame
cov.dissim <- cov %>% 
  arrange(survey) %>%
  select(c(survey, aspen.NVC, trans.pt, Year)) %>%
  rename(site = trans.pt, year = Year) %>%
  distinct(site, .keep_all = T) %>%
  select(-c(survey, year))

# Create site coordinate data frame
survey.site.coords <- site.coords %>% # Filter site coordinates list to sites that are in the analysis
  filter(TransectNum %in% cov.dissim$site) %>%
  rename(site = TransectNum)

cov.dissim <- merge(cov.dissim, survey.site.coords, by = "site") # Merge site coordinate with covariate data frame

site.pairs <- apply(combn(cov.dissim$site, 2), 2, paste, collapse = "_") # Create site-pair list

split.pairs <- strsplit(site.pairs, "_") # Create list of split site pairs

# Extract the first and second elements of above list into separate vectors
site1 <- sapply(split.pairs, `[`, 1)
site2 <- sapply(split.pairs, `[`, 2) 

# Downsize site ID data frame
site.df <- cov %>%
  arrange(survey) %>%
  select(trans.pt, point.ID) %>%
  rename(sites = trans.pt, site.ids = point.ID) %>%
  distinct(sites, .keep_all = T)

# Create data frames of site and site IDs for each pair of sites
site1.df <- data.frame(site1.name = site1) %>%
  rename(sites = site1.name) %>%
  left_join(site.df, by ="sites")

site2.df <- data.frame(site2.name = site2) %>%
  rename(sites = site2.name) %>%
  left_join(site.df, by = "sites")

# Calculate UTM coords for all 87 sites
coords <- cov.dissim[, c("site", "Lat", "Long")]
coords.sf <- st_as_sf(coords, coords = c("Long", "Lat"), crs = 4326)
coords.utm <- st_transform(coords.sf, crs = 32612) 
coords.utm <- st_coordinates(coords.utm)

# Calculate distances objects for geographic and aspen difference
geo.dist <- dist(coords.utm)
geo.mat <- as.matrix(geo.dist)
rownames(geo.mat) <- coords$site
colnames(geo.mat) <- coords$site
geo.dist <- as.dist(geo.mat)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Prep dissim data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Split each metric element into a separate data frame for each year
year.dist.list <- lapply(year.dist.final, function (df) split(df, df$year))

# Create dist objects of mean dissimilarity values
year.dist <- lapply(year.dist.list, function(metric) {
  lapply(metric, function(year) {
    sites <- sort(unique(c(year$site1, year$site2)))
    mat <- matrix(NA, nrow = length(sites), ncol = length(sites),
                  dimnames = list(sites, sites))
    for (i in seq_len(nrow(year))) {
      s1 <- year$site1[i]
      s2 <- year$site2[i]
      v <- year$mean[i]
      mat[s1, s2] <- v
      mat[s2, s1] <- v
    }
    
    dist <- as.dist(mat)
    return(dist)
  })
})

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Mantel test ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

run_mantel_tests <- function(dist_list, geo_dist) {
  results <- lapply(dist_list, function(dist_obj) {
    # Get site IDs from the current distance object
    site_ids <- attr(dist_obj, "Labels")
    
    # Filter geographic distance to match current site IDs
    geo_dist_subset <- as.dist(as.matrix(geo_dist)[site_ids, site_ids])
    
    # Run Mantel test
    mantel_result <- vegan::mantel(dist_obj, geo_dist_subset, method = "pearson", 
                            permutations = 1000)
    
    # Extract results (correlation and p-value)
    list(r = mantel_result$statistic, p = mantel_result$signif)
  })
  
  # Convert results to a data frame
  results_df <- do.call(rbind, lapply(results, as.data.frame))
  names(results_df) <- c("Correlation", "P_Value")
  return(results_df)
}

# Run the function
mantel.jacc <- run_mantel_tests(year.dist[[1]], geo.dist)
mantel.turn <- run_mantel_tests(year.dist[[2]], geo.dist)
mantel.nest <- run_mantel_tests(year.dist[[3]], geo.dist)

mantel.jacc <- mantel.jacc %>% mutate(metric = "jaccard")
mantel.turn <- mantel.turn %>% mutate(metric = "turnover")
mantel.nest <- mantel.nest %>% mutate(metric = "nestedness")

mantel.test <- rbind(mantel.jacc, mantel.turn)
mantel.test <- rbind(mantel.test, mantel.nest)

write.csv(mantel.test, "model runs/intersite_mantel_test.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Create mantel correlogram ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

# Function to match distance objects and run Mantel test
mantel.corr <- function(dist_list, geo_dist, breaks) {
  results <- lapply(dist_list, function(dist_obj) {
    # Get site IDs from the current distance object
    site_ids <- attr(dist_obj, "Labels")
    
    # Filter geographic distance to match current site IDs
    geo_dist_subset <- as.dist(as.matrix(geo_dist)[site_ids, site_ids])
    
    # Run Mantel test
    man.corr.result <- mantel.correlog(D.eco = dist_obj, D.geo = geo_dist_subset, 
                                       break.pts = breaks, r.type = "pearson", 
                                       nperm = 1000, cutoff = F)
    
    data.frame(
      dist.class = man.corr.result[[1]][,1],
      corr = man.corr.result[[1]][,3],
      p.val = man.corr.result[[1]][,5]
    )
  })
  
  # Combine results for all distance objects
  results_df <- do.call(rbind, results)
}

# Make breaks based on distance of 1 point away, 2 points away, 3 points away
geo.vec <- as.vector(geo.dist)
sort(unique(round(geo.vec, digits = 0)))
breaks <- seq(from = 0, to = 4320, by = 720)

mantel.corr.jacc <- mantel.corr(year.dist[[1]], geo.dist, breaks)
mantel.corr.turn <- mantel.corr(year.dist[[2]], geo.dist, breaks)
mantel.corr.nest <- mantel.corr(year.dist[[3]], geo.dist, breaks)

mantel.corr.jacc$Year <- substr(rownames(mantel.corr.jacc), 1, 4)
mantel.corr.turn$Year <- substr(rownames(mantel.corr.turn), 1, 4)
mantel.corr.nest$Year <- substr(rownames(mantel.corr.nest), 1, 4)

dark2_six <- c(
  "2019" = "#7570B3",  # purple
  "2020" = "#E6AB02",  # yellow-orange
  "2021" = "#E7298A",  # magenta
  "2022" = "#A6761D",  # brown
  "2023" = "#66A61E",  # olive green
  "2024" = "#666666"   # gray
)

# Jaccard Correlogram
correlo.jacc <- ggplot(mantel.corr.jacc, aes(x = dist.class, y = corr)) +
  geom_point(aes(size = p.val < 0.05, color = Year)) +  # Color by significance and shape by group
  scale_color_manual(values = dark2_six) +  # Black for non-significant, red for significant
  scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 5)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.75) +  # Horizontal reference line at 0
  geom_smooth(method = "loess",  color = "black", se = T) +  # Add polynomial smooth line formula = y ~ poly(x, 2),
  labs(x = "Distance", y = "Mantel r") +
  theme_classic() + 
  scale_x_continuous(breaks = seq(0, 4000, by = 1000)) + 
  scale_y_continuous(breaks = seq(-0.1, 0.15, by = 0.05), limits = c(-0.1, 0.15)) +  
  theme(
    axis.text.x = element_text(color = "black", size = 8),
    axis.text.y = element_text(color = "black", size = 8),
    axis.ticks.x = element_line(color = "black"),
    axis.ticks.y = element_line(color = "black"),
    axis.title.y = element_blank(), 
    axis.title.x = element_blank(),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 10),
    legend.position = "none") +
  guides(color = "none", size = "none") +
  annotate("text", x = max(mantel.corr.jacc$dist.class), y = 0.15, label = "(a)",
           hjust = 1, vjust = 1, color = "black", size = 20/.pt) 

# Turnover Correlogram
correlo.turn <- ggplot(mantel.corr.turn, aes(x = dist.class, y = corr)) +
  geom_point(aes(size = p.val < 0.05, color = Year)) +  # Color by significance and shape by group
  scale_color_manual(values = dark2_six) +  # Black for non-significant, red for significant
  scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 5)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.75) +  # Horizontal reference line at 0
  geom_smooth(method = "loess",  color = "black", se = T) +  # Add polynomial smooth line formula = y ~ poly(x, 2),
  labs(x = "Distance", y = "Mantel r") +
  theme_classic() + 
  scale_x_continuous(breaks = seq(0, 4000, by = 1000)) + 
  scale_y_continuous(breaks = seq(-0.1, 0.15, by = 0.05), limits = c(-0.1, 0.15)) +
  guides(
    size = "none",
    color = guide_legend(override.aes = list(size = 4))) +
  theme(
    axis.text.x = element_text(color = "black", size = 8),
    axis.text.y = element_text(color = "black", size = 8),
    axis.ticks.x = element_line(color = "black"),
    axis.ticks.y = element_line(color = "black"),
    axis.title.y = element_text(size = 10), 
    axis.title.x = element_blank(),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 10)) +
  annotate("text", x = max(mantel.corr.turn$dist.class), y = 0.15, label = "(b)",
           hjust = 1, vjust = 1, color = "black", size = 20/.pt) 

# Nestedness Correlogram
correlo.nest <- ggplot(mantel.corr.nest, aes(x = dist.class, y = corr)) +
  geom_point(aes(size = p.val < 0.05, color = Year)) +  # Color by significance and shape by group
  scale_color_manual(values = dark2_six) +  # Black for non-significant, red for significant
  scale_size_manual(values = c(`FALSE` = 2, `TRUE` = 5)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.75) +  # Horizontal reference line at 0
  geom_smooth(method = "loess",  color = "black", se = T) +  # Add polynomial smooth line formula = y ~ poly(x, 2),
  labs(x = "Distance (m)", y = "Mantel r") +
  theme_classic() + 
  scale_x_continuous(breaks = seq(0, 4000, by = 1000)) + 
  scale_y_continuous(breaks = seq(-0.1, 0.15, by = 0.05), limits = c(-0.1, 0.15)) +  
  theme(
    axis.text.x = element_text(color = "black", size = 8),
    axis.text.y = element_text(color = "black", size = 8),
    axis.ticks.x = element_line(color = "black"),
    axis.ticks.y = element_line(color = "black"),
    axis.title.y = element_blank(), 
    axis.title.x = element_text(size = 10),
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 10),
    legend.position = "none") +
  guides(color = "none", size = "none") +
  annotate("text", x = max(mantel.corr.nest$dist.class), y = 0.15, label = "(c)",
           hjust = 1, vjust = 1, color = "black", size = 20/.pt) 

print(correlo.jacc)
print(correlo.turn)
print(correlo.nest)

combined_plot <- correlo.jacc / correlo.turn / correlo.nest +
  plot_layout(guides = "collect") &  # collect legends
  theme(legend.position = "right") 

print(combined_plot)

ggsave("draft figures/mantel_correlogram.png", combined_plot, width = 12, height = 24,
       units = "cm", dpi = 600)

# Check correlations between and distributions of environmental covariates
# Cody Lane

# Too many zeros in aspen shrub and aspen canopy - convert to presence/absence
# Shrub Volume quite skewed - square root transform

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Install packages ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

library(tidyverse)
library(ggplot2)
library(moments)

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Bring in data ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov <- read_csv("analysis data/cov.csv")

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check distributions of covariates ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov.c <- cov %>% 
  select(c(YSF, aspen.NVC, fire.severity, AS.shrub, shrub.vol, live.aspen.canopy,
           canopy.cover, AS.shrub))

# Check percentage of covariates that are zeros in each covariate
zero.count <- numeric(ncol(cov.c))
names(zero.count) <- names(cov.c)

for (col in names(cov.c)) {
  zero.count[col] <- sum(cov.c[[col]] == 0, na.rm = TRUE) / (nrow(cov.c))
}

print(zero.count)

# ASPEN SHRUB AND ASPEN CANOPY OVER 50% ZEROS - CHANGE TO CATEGORICAL PRESENCE/ABSENCE

# Check skewness
skew <- numeric(ncol(cov.c))
names(skew) <- names(cov.c)

for (col in names(cov.c)) {
  skew[col] <- skewness(cov.c[[col]], na.rm = TRUE) 
}

print(skew)

# Check raw distributions

par(mfrow = c(2, 4)) # Arrange plots

for (col in names(cov.c)) {
  hist(cov.c[[col]], main = col, xlab = "Value", col = "skyblue", 
       border = "black", breaks = 20)
}

# Covariates assessment
# YSF and fire.severity are normal and not zero-inflated. All good.
# Aspen.NVC is fine on zeros (~15%) and slightly right skewed. Transformation not needed.
# Canopy cover fine on zeros but slightly skewed (1.32). Transformation not needed.
# Shrub volume fine on zeros but very skewed (2.84). Needs transformation.
# AS.shrub, Live aspen canopy have too many zeros. Categorize. 

# Compare transformations
hist(cov.c$shrub.vol)
skewness(cov.c$shrub.vol)

hist(sqrt(cov.c$shrub.vol))
skewness(sqrt(cov.c$shrub.vol))

#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#
# Check correlations ####
#
#~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

cov.occ <- cov.c %>% 
  mutate(aspen.canopy.presence = ifelse(live.aspen.canopy > 0, 1, 0),
         aspen.shrub.presence = ifelse(AS.shrub > 0, 1, 0),
         shrub.vol.sqrt = sqrt(shrub.vol)) %>%
  select(c(YSF, aspen.NVC, fire.severity, AS.shrub, shrub.vol.sqrt, aspen.canopy.presence,
           canopy.cover, aspen.shrub.presence))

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
cov.corr$p_adj <- p.adjust(cov.corr$p.val, method = "bonferroni")  # "BH" = Benjamini-Hochberg

print(cov.corr)

# ALL CORRELATIONS BELOW |0.55|

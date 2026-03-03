# Aspen Bird Occupancy & Community Analysis

This repository contains all data and R code used in the manuscript:

**“Aspen stands enrich bird communities following a wildfire in a mixed-conifer forest.”**

We use multi-species occupancy models (MSOMs) implemented in JAGS and generalized linear mixed models (GLMMs) implemented in Stan to evaluate disturbance and habitat effects on bird occupancy, species richness, and community dissimilarity following the 2018 Roosevelt Fire in western Wyoming.

**Author:** Cody Lane  
**Date:** 2026-03  

---

## Workflow

1. Run scripts 01–07 to prepare data.
2. Run scripts 08–09 to fit occupancy models.
3. Run scripts 10–13 to visualize occupancy model results.
4. Run scripts 14–16 to fit richness models and visualize results.
5. Run script 17 to visualize covariate correlations.
6. Run script 18 to calculate temporal dissimilarity and fit models.
7. Run scripts 20–21 to fit spatial dissimilarity models.
8. Run script 19 to conduct the Mantel test (requires `intersite_dissim.rds` from Script 20).

---

## Repository Structure

### `code/` 
All R scripts used in analyses and data visualization. 

- `01_prep_raw_2024_data.R` - Edit data from 2024 RCF shrub and canopy data to correspond to 2018-2023 data.
- `02_check_veg_estimation.R` - Check for inconsistent estimation of vegetation covariates.
- `03_riparian_shrub_relationship.R` - Determine threshold for site exclusion based on riparian cover.
- `04_prep-environ_covs.R` - Combine 2018-2023 with 2024 data and compute environmental covariate values.
- `05_check_covariate_corr_and_dist.R` - Check covariate correlations and distributions.
- `06_create_bird_spp_list.R` - Remove unnecessary columns from eBird data.
- `07_prep_det_occ_data.R` - Prepares detection and occupancy input data, including species list, detection matrix (Y), time-removal matrix (TR), detection covariates, and summary detection counts per species.
- `08_run_disturbance_AL_model.R` - Fits disturbance MSOM with auto-logistic temporal structure in JAGS. Saves model output and diagnostics.
- `09_run_habitat_AL_model.R` - Fits habitat MSOM with auto-logistic temporal structure in JAGS. Saves model output and diagnostics.
- `10_occ_beta_coeff_plots.R` - Generate beta coefficient plots for two occupancy models.
- `11_occ_marginal_effects_plots.R` - Generate marginal effects plots for two occupancy models.
- `12_hyper_posterior_summary.R` - Generate table of hyper-parameter posterior distributions.
- `13_occ_det_summaries.R` - Generate summary tables for occupancy and detection coefficients.
- `14_model_species_richness.R` - Compute species and guild richness from occupancy model. Fit species and guild richness models using brms.
- `15_rich_coeff_plots_summary_table.R` - Make richness coefficients summary tables. Make richness beta coefficient plots.
- `16_plot_rich_marginals.R` - Plot species and guild richness marginal effects.
- `17_covariate_summarization.R` - Create covariate correlation and summary tables for Appendix S1.
- `18_dissim_calc_temp_model.R` - Calculates Jaccard dissimilarities for all within-year, between-site pairs and within-site, temporal comparisons (2019 - 2024). Fit temporal dissimilarity model. Plot temporal dissimilarity marginal effects. 
- `19_mantel_tests.R` - Run mantel test for geographic distance and dissimilarity. Plot mantel correlogram. 
- `20_dissim_spatial_stan.R` - Create between site, within-year dissimilarity .rds file. Fit spatial dissimilarity models.
- `21_dissim_spatial_summary_plots.R` - Plot spatial dissimilarity marginal effects. Create beta coefficient plot and posterior distribution summary table. 
	
---

### `models/`
Stan spatial dissimilarity model and location where JAGS models are written. 

- `spatial_dissim_FINAL.stan`

---

### `draft figures/`
Location where figures and tables are saved from scripts. 

---

### `model_runs/`
Model outputs.

- `intersite_jaccard_stan.rds` - Spatial dissimilarity model output.
- `intersite_mantel_test.csv` - Mantel test results.
- `intersite_nestedness_stan.rds` - Spatial nestedness model output.
- `intersite_turnover_stan.rds` - Spatial turnover model output.
- `intrasite_dissim_models.Rdata` - Temporal dissimilarity, turnover, and nestedness model outputs. 
- `MR_JAGS_20250701_disturb_autolog.csv` - Disturbance occupancy model parameter posteriors, Rhats, and ESS.
- `MR_JAGS_20250701_disturb_autolog.rds` - Disturbance occupancy model output. 
- `MR_JAGS_20250725_habitat_autolog.csv` - Habitat occupancy model parameter posteriors, Rhats, and ESS.
- `MR_JAGS_20250725_habitat_autolog.rds` - Habitat occupancy model output.
- `richness_models_disturb.RData` - Disturbance richness models output.
- `richness_models_habitat.RData` - Habitat richness models output.

---
  
### `raw data/`
Raw IMBCR point count data. Bird species list and alpha codes.

- `alpha-codes.csv` - List of species 4-letter alpha codes. 
- `NACC_list_species.csv` - Taxonomically ordered list of bird species.

#### `BCR_raw_18-23/` - 2018-2023 data provided by Bird Conservancy of the Rockies. 
- `MR bird data thru 23.csv` - Bird point count data.
- `MR overstory data thru 23.csv` - Canopy species data.
- `MR shrub data thru 23.csv` - Shrub species data.
- `MR veg data thru 23.csv` - Overall vegetation data.
- `Updated metadata 10-2022.xlsx` - Metadata explaining bird and vegetation data fields.

#### `BCR_raw_24/` - 2024 data provided by Bird Conservancy of the Rockies.
- `RCF-2024-raw-birds.csv` - Bird point count data.
- `RCF-2024-raw-canopy.csv` - Canopy species data.
- `RCF-2024-raw-shrub.csv` - Shrub species data.
- `RCF-2024-raw-veg.csv` - Overall vegetation data.

#### `eBird_list_WY_MT_ID/` - EBird species list.
- `MT-WY-ID-bird-list.csv` - EBird list of all species ever detected in MT, WY, and ID.
- `ebird-list-only-species.csv` - Simplified version of MT-WY-ID-bird-list.csv from code: 06_create_bird_spp_list.R. 

---
  
### `prepped data/`
Modified data based on erroneous vegetation cover estimation, 2024 data formatted to align with older data, and bird species inclusion file. 

- `ebird-list-species-inclusion-status.csv` - Modified version of ebird-list-only-species.csv with species categorized by whether they are included in the model. 
- `MR overstory data thru 23 with edits.csv` - Edited from raw data with notes for specific edits. 
- `MR shrub data thru 23 with edits.csv` - Edited from raw data with notes for specific edits.
- `MR veg data thru 23 with edits.csv` - Edited from raw data with notes for specific edits. 
- `RCF_canopy_data_2024.csv` - 2024 data modified to match 2018-2023 data column headers.
- `RCF_shrub_data_2024.csv` - 2024 data modified to match 2018-2023 data column headers.

---
  
### `GIS data/`
Covariate files for analyses and GIS layers for creation of point-level covariates. 

- `2019_transect_locations.csv` - Coordinates of 2019 points used for extracting pre-fire aspen, riparian percent, and fire severity.
- `aspen_percent.csv` - Percent pre-fire aspen cover in each point's 125-m radius.
- `mean_RdNBR.csv` - Mean fire severity in each point's 125-m radius.
- `riparian_percent.csv` - Riparian percent in each point's 125-m radius. 

#### `LF2016_NVC_200_CONUS/` - Folder with LANDFIRE NVC Existing Vegetation Type raster data for calculating pre-fire aspen percent. (USGS and USDA 2016) 

#### `RiparianAreas/` - Geodatabase folder with 50-year flood zone raster layer (Abood et al. 2022)

#### `Roosevelt Fire RdNBR/` - Folder with raster layer of RdNBR for the Roosevelt Fire (MTBS 2019)

---
  
### `analysis data/`
Clean data ready for use in analyses. 

- `augmented_MR_spp_guilds.csv` - List of species included in the analysis and their foraging and nesting guilds for modelling guild richness. 
- `augmented_MR_spp_list.csv` - List of all species detected on Monument Ridge surveys (105) plus five species that were never detected but used to augment the dataset. Mainly for the number of detections per species. 
- `FR_bird_data_for_analysis.csv` - Simply the bird data used to generate the detection and time-removal matrices for occupancy modelling. 
- `cov.csv` - Environmental covariate data frame for use in models. 
- `detection_covariates.csv` - Detection covariate data frame. 
- `TR.FR.csv` - Time removal matrix for occupancy modelling. 
- `Y.FR.csv` - Detection matrix for occupancy modelling. 

---
  
### `derived data/`
Derived parameters from occupancy models. 

- `derived_rich_disturb.csv` - Species and guild richness calculated from latent occupancy matrices of the disturbance occupancy model. 
- `derived_rich_habitat.csv` - Species and guild richness calculated from latent occupancy matrices of the habitat occupancy model.
- `dissim_intrayear_and_intrasite2019to24.RData` - Spatial and temporal dissimilarity calculated from latent occupancy matrices of the disturbance occupancy model. 
- `intersite_dissim.rds` - Spatial dissimilarity calculated from latent occupancy matrices of the disturbance occupancy model. 
- `temp_dissim_2019to24.RData` - Temporal dissimilarity calculated from latent occupancy matrices of the disturbance occupancy model. 
    
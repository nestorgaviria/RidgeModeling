# ==============================================================================
# 1. SETUP & LIBRARIES
# ==============================================================================
# if (!require("pacman")) install.packages("pacman")
# pacman::p_load(readxl, dplyr, tidyr, glmnet, caret, DALEX, ggplot2, ggrepel, tibble)

library(vip)
library(readxl)
library(dplyr)
library(tidyr)
library(purrr)
library(glmnet)
library(caret)
library(ggplot2)
library(DALEX)
library(ggrepel)
library(tibble)
library(parallel)
library(doParallel)
library(patchwork)


#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#*************  2. Load functions necessary for the analysis *******************
#*******************************************************************************
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
source("/Users/nestormac/Documents/Research/Berillyium/forR/Scripts/LastScripts_2025/RidgeMdls/functions_RidgeMdls.R")

#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈
#*******************************************************************************
#************  3.  Define the pool of predictors that will *********************
#***************     be used to generate the models    *************************
#*******************************************************************************
#≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈≈

pool <- list(
  # 1. Topography: Terrain elevation & Stability
  Topography = c("Slope", "Ksn", "LocalRelief", "ElevationRange", 
                  "fr_Slope_<_2deg", "fr_Slope_>_20deg", 
                  "LandSl_Hazard_Very_High"), 
  
  # 2. Seismotectonic: Endogenic forces (Uplift & Shaking)
  Seismotectonic = c("PGA50pc50yr", "Seis_Freq_Mean", "Seis_Energy_Mean",
                     "SlabDepth", "SlabDip"),
  
  # 3. Land_Cover: The surface interface (Bio, Ice, or Barren)
  Land_Cover  = c("NPP_kgC_m2", "Barren_Vegetated",
                  "glacier_fr", "SnowCover_MeanAnnualfr"),
  
  # 4. Surface_Materials: Material resistance & production
  Surface_Materials   = c("Erodibility_lithological", "Prop_Granitic", 
                          "Prop_UnconsolidatedDeposits", 
                           "SoilThickness_m"),
  
  # 5. Climate: Atmospheric forcing
  Climate     = c("MAP", "AnnualMax_daily_pr",
                  "Freq_FreezeThawDays", 
                  "MAT_K", "Precip_Seasonality")
)



pool <- list(
  # 1. Topography: Terrain elevation & Stability
  Topography = c("Slope", "Ksn", "LocalRelief", 
                 "fr_Slope_<_2deg", "fr_Slope_>_20deg"
                 ), 
  
  # 2. Seismotectonic: Endogenic forces (Uplift & Shaking)
  Seismotectonic = c("PGA50pc50yr", "Seis_Freq_Mean", "Seis_Energy_Mean",
                     "SlabDepth", "SlabDip"),
  
  # 3. Land_Cover: The surface interface (Bio, Ice, or Barren)
  Land_Cover  = c("NPP_kgC_m2", "Barren_Vegetated",
                  "glacier_fr"),
  
  # 4. Surface_Materials: Material resistance & production
  Surface_Materials   = c("Erodibility_lithological", "Prop_Granitic", 
                          "Prop_UnconsolidatedDeposits", 
                          "SoilThickness_m"),
  
  # 5. Climate: Atmospheric forcing
  Climate     = c("MAP", "AnnualMax_daily_pr",
                  "Freq_FreezeThawDays", "AridityIndex",
                  "MAT_K")
)








# ==============================================================================
#*******************************************************************************
#************  4.  CONFIGURATION (The "Control Panel") *********************
#*******************************************************************************
# ==============================================================================
config <- list(
  master_seed        = 444,
  response_var       = "DR_tkm2y",
  response_transform = "log",       # Options: "log", "none", "sqrt"
  n_random_models    = 50,          # How many random variations of the predictors to test?
  
  # UNIFORM CV SETTINGS (Applied to all datasets)
  # Multiple folds are tried
  cv_folds           = c(4, 5, 6),            
  cv_repeats         = 20,        # 10 for testing, but high repeats for stability (ideally >100)
  
  # Permutation Settings
  n_permutations     = 10,       # 10 for testing, above 50 for statistical stability
  
  
  # Define nature of predictors that will be used in the models for their transformation
  # predictors that are strictly Positive 
  Positive_to_Log<- c(
    "Slope", "Ksn", "LocalRelief", "ElevationRange", 
    "PGA50pc50yr", "Seis_Freq_Mean", "Seis_Energy_Mean",
    "SlabDepth", "SlabDip",
    "NPP_kgC_m2","Barren_Vegetated",
    "Erodibility_lithological","SoilThickness_m",
    "MAP", "AnnualMax_daily_pr", "Freq_FreezeThawDays",
    "MAT_K", "Precip_Seasonality"
  ),
  
  # Predictors that are proportions (0 to 1) -> Logit(x)
  Proportions_to_Logit <- c(
    "fr_Slope_<_2deg", "fr_Slope_>_20deg",
    "LandSl_Hazard_Very_High",
    "glacier_fr",  "SnowCover_MeanAnnualfr", 
    "Prop_Granitic", "Prop_UnconsolidatedDeposits"
    )
  )

# ==============================================================================
#*******************************************************************************
#************  5.  Generate models ensemble      *******************************
#*******************************************************************************
# ==============================================================================
Mdls_ensemble <- generate_models_ensemble(pool, n_random_models = 90, n_subsets = 2, seed = 44)

# ==============================================================================
#*******************************************************************************
#**********  6.  Load datasets containing Denudation rate  *********************
#**********                  and the predictors             ********************
#*******************************************************************************
# ==============================================================================
df_meteoric             <- read_excel("/Users/nestormac/Documents/Research/Berillyium/DataforPaper/XXX_Data_XXX/Data_for_Models/df_DR/df_DRMeteoric_Model.xlsx")
df_insitu               <- read_excel("/Users/nestormac/Documents/Research/Berillyium/DataforPaper/XXX_Data_XXX/Data_for_Models/df_DR/df_DRInSitu_Model.xlsx")
df_Gauging              <- read_excel("/Users/nestormac/Documents/Research/Berillyium/DataforPaper/XXX_Data_XXX/Data_for_Models/df_DR/df_DR_gauging_Model.xlsx")
df_meteoric_Flux10Be_pr <- read_excel("/Users/nestormac/Documents/Research/Berillyium/DataforPaper/XXX_Data_XXX/Data_for_Models/df_DR/df_DRMeteoric_pr_Model.xlsx")


# Run the checks on datasets to see if they are ready to be run
check_dataset_completeness(df_meteoric, pool, "df_meteoric (Meteoric_10Be)")
check_dataset_completeness(df_insitu, pool, "df_insitu (Insitu_10Be)")
check_dataset_completeness(df_Gauging, pool, "df_Gauging (Gauging)")
check_dataset_completeness(df_meteoric_Flux10Be_pr, pool, "df_meteoric_Flux10Be_pr (Meteoric_10Be pre 10Beflux )")

# ==============================================================================
#*******************************************************************************
#********************  7.  Run the models       *******************************
#*******************************************************************************
# ==============================================================================
res_met_500sim    <- run_analysis_engine(df_meteoric, Mdls_ensemble, "Meteoric_10Be", config)
res_met_500sim_pr <- run_analysis_engine(df_meteoric_Flux10Be_pr, Mdls_ensemble, "Meteoric_10Be", config)

res_met     <- run_analysis_engine(df_meteoric, Mdls_ensemble, "Meteoric_10Be", config)
res_ins     <- run_analysis_engine(df_insitu, Mdls_ensemble, "Insitu_10Be", config)
res_gauging <- run_analysis_engine(df_Gauging, Mdls_ensemble, "Gauging", config)
res_met_pr  <- run_analysis_engine(df_meteoric_Flux10Be_pr, Mdls_ensemble, "Meteoric_10Be", config)


# ==============================================================================
load("/Users/nestormac/Documents/Research/Berillyium/DataforPaper/XXX_Data_XXX/Data_for_Models/df_DR/res_ins10Be_500sim.RData")
load("/Users/nestormac/Documents/Research/Berillyium/DataforPaper/XXX_Data_XXX/Data_for_Models/df_DR/res_met10Be_500sim.RData")
load("/Users/nestormac/Documents/Research/Berillyium/DataforPaper/XXX_Data_XXX/Data_for_Models/df_DR/res_gauging_500sim.RData")

# ==============================================================================


Models_Meteoric <- res_met$models
Models_Insitu <- res_ins$models
Models_Gauging <- res_gauging$models

Met_Res <- res_met$predictors %>%
  group_by(variable, Dataset) %>%
  summarise(
    MRR_Global = mean(Recip_Rank),
    Mean_LnRMSE_increase = mean(LnRMSE_increase),
    Mean_Coefficient = mean(Coefficient), 
    # Sign Stability: Calculates the % of models where the coefficient direction matches the consensus mean.
    # Interpretation: 
    # >0.8 - 1.0 = Consistent physical signal; 
    # <0.7 = Sign flips (unstable due to noise/collinearity).
    Sign_Stability = mean(sign(Coefficient) == sign(mean(Coefficient))),
    
    Selection_Count = n()
  )


Gauging_Res <- res_gauging$predictors %>%
  group_by(variable, Dataset) %>%
  summarise(
    MRR_Global = mean(Recip_Rank),
    Mean_LnRMSE_increase = mean(LnRMSE_increase),
    Mean_Coefficient = mean(Coefficient), 
    # Sign Stability: Calculates the % of models where the coefficient direction matches the consensus mean.
    # Interpretation: 
    # >0.8 - 1.0 = Consistent physical signal; 
    # <0.7 = Sign flips (unstable due to noise/collinearity).
    Sign_Stability = mean(sign(Coefficient) == sign(mean(Coefficient))),
    
    Selection_Count = n()
  )


Ins_Res <- res_ins$predictors %>%
  group_by(variable, Dataset) %>%
  summarise(
    MRR_Global = mean(Recip_Rank),
    Mean_LnRMSE_increase = mean(LnRMSE_increase),
    Mean_Coefficient = mean(Coefficient), 
    # Sign Stability: Calculates the % of models where the coefficient direction matches the consensus mean.
    # Interpretation: 
    # >0.8 - 1.0 = Consistent physical signal; 
    # <0.7 = Sign flips (unstable due to noise/collinearity).
    Sign_Stability = mean(sign(Coefficient) == sign(mean(Coefficient))),
    
    Selection_Count = n()
  )









# ------------------------------------------------------------------------------
# Model Parameters
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.


# Define parameters ------------------------------------------------------------

# Where possible, parameters are taken from Truelove et al. CID 2019
# Updated values are found in this yaml: https://github.com/HopkinsIVAC/diphtheria_outbreakvacc/blob/main/configs/diphtheria_nigeria_v2.yml

params <- list(
  
  # Clearance
  # Bacterial clearance distributions are estimated separately
  # using Bayesian Weibull models in 01b_refit_clearance_curves.R.
  # Baseline treatment assumes pooled erythromycin clearance.
  
  # Incubation period
  incubation_meanlog = log(1.4), # 50% by 1.4 days (95% CrI: 1.0-1.9)
  incubation_sdlog = 0.815, # estimated SD on the log scale from the reported IQR
  
  # Transmission
  R0 = 2.5, # 1.7-4.3
  relative_infectiousness_asym = 0.24,# asymptomatic carriers cause 76% (95% CrI: 59%-87%) fewer infections than symptomatic carriers
  
  # Probability asymptomatic by vaccination status
  prop_asym_none = 0.31,  # 31% (95% CrI: 18%-55%)
  prop_asym_partial = 0.80, # corrected value from HopkinsIVAC model
  prop_asym_full = 0.91,    # corrected values from HopkinsIVAC model
  prop_asym_boosted = 0.97, # corrected values from HopkinsIVAC model
  
  # Treatment
  treatment_delay = 2, # range 1-2?
  abx_duration = 7, # or standard = 14 days
  
  # Diphtheria antitoxin
  prop_DAT = 0.45, # Proportion of severe cases receiving timely DAT (SAGE assumption). 
                   # Other 55% receives no DAT.
  
  # Vaccination - District 01 (sent by LK)
  prop_vax_none = 0.8583,
  prop_vax_partial = 0.0174,
  prop_vax_full = 0.1062,
  prop_vax_boosted = 0.0181,
  
  # Severe disease progression
  prop_severe_none = 0.80,     # corrected value from HopkinsIVAC model
  prop_severe_partial = 0.424, # corrected value from HopkinsIVAC model
  prop_severe_full = 0.152,    # corrected value from HopkinsIVAC model
  prop_severe_boosted = 0.152, # corrected value from HopkinsIVAC model
  
  # Time to severe disease
  mean_time_to_severe = 2.5, #  Mean 2-3 days after symptom onset
  
  # Mortality among severe cases
  mortality_DAT = 0.081, # 95% CI: 4.8 - 12.4
  mortality_no_DAT_none = 0.3625,    # corrected value from HopkinsIVAC model
  mortality_no_DAT_partial = 0.2189, # corrected value from HopkinsIVAC model
  mortality_no_DAT_full = 0.1336,    # corrected value from HopkinsIVAC model
  mortality_no_DAT_boosted = 0.1336, # corrected value from HopkinsIVAC model
  
  # Time to death or recovery among severe cases
  mean_severe_duration = 14.9, # days, HopkinsIVAC model
  
  # Simulation
  max_days = 100,
  max_cases = 10000
)

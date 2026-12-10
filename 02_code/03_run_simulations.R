# ------------------------------------------------------------------------------
# Run diphteria branching process simulations
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Source parameters and functions
source("./02_code/00_parameters.R")
source("./02_code/02_model_functions.R")

# Load data

# Select clearance distributions
clearance_source <- "erythromycin"
# Options:
# "truelove"     = original published clearance curves
# "erythromycin" = refitted pooled erythromycin clearance curve

clearance_data <- readRDS(paste0("./01_data/clearance_data_", clearance_source, ".rds"))

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.


# Define simulation settings ---------------------------------------------------

set.seed(456)

n_sim <- 1000
abx_durations <- c(7, 14)


# Calculate daily transmission rate -------------------------------------------

# Mean untreated colonization duration
mean_untreated <- clearance_data |>
  arrange(q) |>
  mutate(
    dt = lead(q) - q,
    area = (untreated + lead(untreated)) / 2 * dt
  ) |>
  summarize(mean_duration = sum(area, na.rm = TRUE)) |>
  pull(mean_duration)

# Daily transmission rate
beta <- params$R0 / mean_untreated


# Run simulations --------------------------------------------------------------

# Store outbreak summaries
results_list <- list()

# Store individual infection data
cases_list <- list()

k <- 1

# Initialize progress bar
pb <- txtProgressBar(
  min = 0,
  max = length(abx_durations) * n_sim,
  style = 3
)

for (duration in abx_durations) {
  
  for (sim in 1:n_sim) {
    
    # Simulate one outbreak
    outbreak <- simulate_outbreak(
      abx_duration = duration,
      beta = beta,
      treatment_delay = params$treatment_delay,
      max_days = params$max_days,
      max_cases = params$max_cases,
      clearance_data = clearance_data,
      incubation_meanlog = params$incubation_meanlog,
      incubation_sdlog = params$incubation_sdlog,
      params = params
    )
    
    # Outbreak-level summaries
    results_list[[k]] <- tibble(
      treatment = paste0(duration, "-day"),
      simulation = sim,
      
      # Transmission
      total_cases = nrow(outbreak),
      first_generation = sum(outbreak$generation == 1),
      symptomatic_cases = sum(outbreak$symptomatic),
      asymptomatic_cases = sum(!outbreak$symptomatic),
      max_generation = max(outbreak$generation),
      last_infection_day = max(outbreak$infected_at),
      reached_case_limit = nrow(outbreak) >= params$max_cases,
      
      # Clinical outcomes - all infections
      severe_cases = sum(outbreak$severe),
      DAT_cases = sum(outbreak$DAT),
      deaths = sum(outbreak$died),
      
      # Clinical outcomes - index case
      index_severe = outbreak$severe[1],
      index_DAT = outbreak$DAT[1],
      index_died = outbreak$died[1],
      
      # Clinical outcomes - secondary and downstream infections
      secondary_severe = sum(outbreak$severe[outbreak$generation > 0]),
      secondary_DAT = sum(outbreak$DAT[outbreak$generation > 0]),
      secondary_deaths = sum(outbreak$died[outbreak$generation > 0]),
      
      # Clinical events occurring within 100 days
      severe_day100 = sum(
        outbreak$severe &
          !is.na(outbreak$severe_onset) &
          outbreak$severe_onset <= params$max_days
      ),
      deaths_day100 = sum(
        outbreak$died &
          !is.na(outbreak$death_time) &
          outbreak$death_time <= params$max_days
      ),
      
      # Incubation and treatment timing
      mean_incubation = mean(outbreak$incubation_period, na.rm = TRUE),
      median_incubation = median(outbreak$incubation_period, na.rm = TRUE),
      mean_time_to_treatment = mean(
        outbreak$treatment_start - outbreak$infected_at, na.rm = TRUE
      ),
      median_time_to_treatment = median(
        outbreak$treatment_start - outbreak$infected_at, na.rm = TRUE
      )
    )
    
    # Individual-level data
    cases_list[[k]] <- outbreak |>
      mutate(
        treatment = paste0(duration, "-day"),
        simulation = sim
      )
    
    k <- k + 1
    
    # Update progress bar
    setTxtProgressBar(pb, k - 1)
  }
}

# Close progress bar
close(pb)


# Combine simulation outputs ---------------------------------------------------

# Outbreak-level summaries
results <- bind_rows(results_list)

# Individual-level infection data
all_cases <- bind_rows(cases_list)


# Save simulation outputs ------------------------------------------------------

output_dir <- paste0("./01_data/simulation_outputs/", clearance_source)

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

saveRDS(results, file.path(output_dir, "results.rds"))
saveRDS(all_cases, file.path(output_dir, "all_cases.rds"))


# Model assumptions and limitations -------------------------------------------

# Treatment
# - All symptomatic individuals receive antibiotics 2 days after symptom onset.
# - No isolation or antibiotic nonadherence is modeled.
# - Antibiotics prevent severe progression if started before severe disease.
# - Antibiotic duration does not directly affect severe disease or mortality.

# Transmission
# - No susceptible depletion or explicit contact structure.
# - Constant daily infectiousness throughout colonization.
# - Asymptomatic individuals have reduced infectiousness.
# - Transmission ends at clearance, death, or simulation horizon.

# Clinical outcomes
# - Vaccination affects symptomatic status, severity, and mortality.
# - 45% of severe cases receive DAT.
# - Clinical outcomes may occur after the 100-day simulation horizon.

# Future analyses
# - Parameter uncertainty and sensitivity analyses.
# - Alternative treatment-seeking delays.
# - Antibiotic adherence.
# - Alternative infectiousness profiles.
# - Additional WHO clinical outcomes.
# - Time-varying infectiousness proportional to clearance probability.
# - Reassess transmission calibration under alternative infectiousness profiles.
# - Sensitivity to case-specific versus pooled erythromycin clearance.
# - Alternative post-treatment clearance and recurrence assumptions.

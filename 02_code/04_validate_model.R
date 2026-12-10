# ------------------------------------------------------------------------------
# Validate diphtheria branching process model
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Source parameters and functions
source("./02_code/00_parameters.R")
source("./02_code/02_model_functions.R")

# Load data

# Select clearance distributions for baseline analysis
clearance_source <- "erythromycin"

# Options:
# "truelove"     = original published clearance curves
# "erythromycin" = refitted pooled erythromycin clearance curve

clearance_data <- readRDS(paste0("./01_data/clearance_data_", clearance_source, ".rds"))
results <- readRDS(paste0("./01_data/simulation_outputs/", clearance_source, "/results.rds"))
all_cases <- readRDS(paste0("./01_data/simulation_outputs/", clearance_source, "/all_cases.rds"))


# Validation settings ----------------------------------------------------------

set.seed(123)
n_validation <- 10000


# Validate bacterial clearance -------------------------------------------------

# Simulate clearance times for untreated individuals
clearance_untreated <- replicate(
  n_validation,
  simulate_clearance(
    abx_duration = 0,
    treatment_delay = 0,
    clearance_data = clearance_data
  )
)

# Simulate clearance times for continuously treated individuals
clearance_treated <- replicate(
  n_validation,
  simulate_clearance(
    abx_duration = 100,
    treatment_delay = 0,
    clearance_data = clearance_data
  )
)

# Simulate clearance times for 7-day antibiotics
clearance_7 <- replicate(
  n_validation,
  simulate_clearance(
    abx_duration = 7,
    treatment_delay = 0,
    clearance_data = clearance_data
  )
)

# Simulate clearance times for 14-day antibiotics
clearance_14 <- replicate(
  n_validation,
  simulate_clearance(
    abx_duration = 14,
    treatment_delay = 0,
    clearance_data = clearance_data
  )
)

# Combine simulated clearance times
clearance_sim <- tibble(
  treatment = rep(
    c("Untreated", "Treated", "7-day", "14-day"),
    each = n_validation),
  clearance_time = c(
    clearance_untreated,
    clearance_treated,
    clearance_7,
    clearance_14
  )
)

# Calculate proportion remaining colonized at each time point
clearance_sim_summary <- clearance_sim |>
  group_by(treatment) |>
  reframe(
    q = clearance_data$q,
    prop_colonized = sapply(
      clearance_data$q,
      function(t) {
        # proportion of simulated individuals who remain colonized
        mean(is.na(clearance_time) | clearance_time > t)
      }
    )
  )

# Prepare original clearance curves
clearance_original <- clearance_data |>
  select(q, treated, untreated, course_7, course_14) |>
  pivot_longer(
    cols = -q,
    names_to = "treatment",
    values_to = "prop_colonized"
  ) |>
  mutate(
    treatment = recode(
      treatment,
      "treated" = "Treated",
      "untreated" = "Untreated",
      "course_7" = "7-day",
      "course_14" = "14-day"
    )
  )

# Combine expected and simulated curves
clearance_plotdat <- bind_rows(
  clearance_original |>
    mutate(source = "Expected"),
  clearance_sim_summary |>
    mutate(source = "Simulated")
)

# Plot simulated versus expected clearance
ggplot(clearance_plotdat,
       aes(x = q, y = prop_colonized * 100,
           color = treatment, linetype = source)) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(
    values = c(
      "Untreated" = "steelblue4",
      "Treated" = "darkorange",
      "7-day" = "firebrick",
      "14-day" = "darkgreen"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Expected" = "solid",
      "Simulated" = "dashed"
    )
  ) +
  labs(
    x = "Days since infection or antibiotic initiation",
    y = "Remaining colonized (%)",
    color = "Treatment",
    linetype = "Source"
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank()
  )

# Compare simulated and expected clearance probabilities
clearance_validation <- clearance_sim_summary |>
  left_join(
    clearance_original,
    by = c("treatment", "q"),
    suffix = c("_sim", "_expected")
  ) |>
  group_by(treatment) |>
  summarize(
    max_abs_difference = max(
      abs(prop_colonized_sim - prop_colonized_expected)
    ),
    mean_abs_difference = mean(
      abs(prop_colonized_sim - prop_colonized_expected)
    ),
    .groups = "drop"
  )

clearance_validation # check that differences are small


# Validate vaccination status --------------------------------------------------

# Simulate vaccination status for 10,000 individuals
vaccination_sim <- replicate(
  n_validation,
  simulate_vaccination(params)
)

# Calculate observed vaccination proportions
vaccination_summary <- tibble(
  vaccination = vaccination_sim
) |>
  group_by(vaccination) |>
  summarize(
    n = n(),
    prop_simulated = n() / n_validation,
    .groups = "drop"
  )

# Expected vaccination distribution
vaccination_expected <- tibble(
  vaccination = c("none", "partial", "full", "boosted"),
  prop_expected = c(
    params$prop_vax_none,
    params$prop_vax_partial,
    params$prop_vax_full,
    params$prop_vax_boosted
  )
)

# Compare simulated and expected
vaccination_validation <- vaccination_summary |>
  left_join(vaccination_expected, by = "vaccination") |>
  mutate(
    difference = prop_simulated - prop_expected
  )

vaccination_validation # check for small differences

# Plot vaccination validation
vaccination_plotdat <- vaccination_validation |>
  select(vaccination, prop_simulated, prop_expected) |>
  pivot_longer(
    cols = starts_with("prop_"),
    names_to = "source",
    values_to = "proportion"
  ) |>
  mutate(
    source = recode(
      source,
      "prop_simulated" = "Simulated",
      "prop_expected" = "Expected"
    )
  )

ggplot(vaccination_plotdat,
       aes(x = vaccination, y = proportion,
           fill = source)) +
  geom_col(position = "dodge", width = 0.7) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    x = "Vaccination status",
    y = "Proportion of individuals",
    fill = "Source"
  ) +
  theme_bw() +
  theme(
  )


# Validate vaccination among symptomatic index cases ---------------------------

index_vaccination_expected <- vaccination_expected |>
  mutate(
    prop_symptomatic = 1 - c(
      params$prop_asym_none,
      params$prop_asym_partial,
      params$prop_asym_full,
      params$prop_asym_boosted),
    weight = prop_expected * prop_symptomatic,
    prop_expected = weight / sum(weight)
  ) |>
  select(vaccination, prop_expected)

index_vaccination_validation <- all_cases |>
  filter(generation == 0) |>
  count(treatment, vaccination) |>
  complete(
    treatment,
    vaccination = index_vaccination_expected$vaccination,
    fill = list(n = 0)
  ) |>
  group_by(treatment) |>
  mutate(prop_simulated = n / sum(n)) |>
  ungroup() |>
  left_join(index_vaccination_expected,
            by = "vaccination") |>
  mutate(difference = prop_simulated - prop_expected)

index_vaccination_validation


# Validate symptomatic status --------------------------------------------------

# Expected probabilities of symptomatic infection
symptomatic_expected <- tibble(
  vaccination = c("none", "partial", "full", "boosted"),
  prop_expected = 1 - c(
    params$prop_asym_none,
    params$prop_asym_partial,
    params$prop_asym_full,
    params$prop_asym_boosted
  )
)

# Simulate symptomatic status for each vaccination category
symptomatic_sim <- map_dfr(
  symptomatic_expected$vaccination,
  function(vax) {
    
    tibble(
      vaccination = vax,
      symptomatic = replicate(
        n_validation,
        simulate_symptomatic(vax, params)
      )
    )
    
  }
)

# Compare simulated and expected proportions
symptomatic_validation <- symptomatic_sim |>
  group_by(vaccination) |>
  summarize(
    n = n(),
    prop_simulated = mean(symptomatic),
    .groups = "drop"
  ) |>
  left_join(symptomatic_expected, by = "vaccination") |>
  mutate(
    difference = prop_simulated - prop_expected
  )

symptomatic_validation # check for small differences


# Validate severe disease progression -----------------------------------------

# Expected severe disease probabilities
severe_expected <- tibble(
  vaccination = c("none", "partial", "full", "boosted"),
  prop_severe = c(
    params$prop_severe_none,
    params$prop_severe_partial,
    params$prop_severe_full,
    params$prop_severe_boosted
  )
) |>
  mutate(
    prop_expected = prop_severe *
      (1 - exp(-params$treatment_delay /
                 params$mean_time_to_severe))
  )

# Simulate clinical outcomes for each vaccination category
severe_sim <- map_dfr(
  severe_expected$vaccination,
  function(vax) {
    
    map_dfr(
      1:n_validation,
      function(i) {
        
        simulate_clinical(
          vaccination = vax,
          symptomatic = TRUE,
          treatment_delay = params$treatment_delay,
          symptom_onset = 2,
          params = params
        ) |>
          mutate(vaccination = vax)
        
      }
    )
    
  }
)

# Compare simulated and expected severe disease
severe_validation <- severe_sim |>
  group_by(vaccination) |>
  summarize(
    n = n(),
    prop_simulated = mean(severe),
    .groups = "drop"
  ) |>
  left_join(severe_expected, by = "vaccination") |>
  mutate(
    difference = prop_simulated - prop_expected
  )

severe_validation # check for small differences


# Validate DAT and mortality ---------------------------------------------------

# Expected mortality probabilities
mortality_expected <- tibble(
  vaccination = c("none", "partial", "full", "boosted"),
  mortality_no_DAT_expected = c(
    params$mortality_no_DAT_none,
    params$mortality_no_DAT_partial,
    params$mortality_no_DAT_full,
    params$mortality_no_DAT_boosted
  )
)

# Summarize simulated DAT and mortality
mortality_validation <- severe_sim |>
  filter(severe) |>
  group_by(vaccination) |>
  summarize(
    n_severe = n(),
    prop_DAT = mean(DAT),
    mortality_DAT = mean(died[DAT]),
    mortality_no_DAT = mean(died[!DAT]),
    .groups = "drop"
  ) |>
  left_join(mortality_expected, by = "vaccination") |>
  mutate(
    DAT_difference = prop_DAT - params$prop_DAT,
    mortality_DAT_difference = mortality_DAT - params$mortality_DAT,
    mortality_no_DAT_difference = mortality_no_DAT -
      mortality_no_DAT_expected
  )

mortality_validation # check for small differences


# Validate clinical timing -----------------------------------------------------

clinical_timing_validation <- severe_sim |>
  filter(severe) |>
  summarize(
    n_severe = n(),
    mean_time_to_severe = mean(time_to_severe),
    median_time_to_severe = median(time_to_severe),
    mean_severe_duration = mean(severe_duration),
    median_severe_duration = median(severe_duration),
    n_deaths = sum(died),
    mean_death_time = mean(death_time, na.rm = TRUE),
    .groups = "drop"
  )

clinical_timing_validation

# Expect to see: 
# mean time to severe progression 0.87 days
# median time to severe progression 0.80 days
# mean severe duration 14.9 days
# median severe duration 10.3 days
# mean death time 17.8 days


# Validate transmission truncation --------------------------------------------

transmission_validation <- all_cases |>
  filter(!is.na(parent_id)) |>
  left_join(
    all_cases |>
      select(
        treatment, simulation,
        parent_id = case_id,
        parent_infected_at = infected_at,
        parent_clearance_time = clearance_time,
        parent_death_time = death_time
      ),
    by = c("treatment", "simulation", "parent_id")
  ) |>
  mutate(
    generation_interval = infected_at - parent_infected_at,
    parent_clearance_day = parent_infected_at + parent_clearance_time,
    transmission_after_clearance = !is.na(parent_clearance_day) &
      infected_at > parent_clearance_day,
    transmission_after_death = !is.na(parent_death_time) &
      infected_at > parent_death_time
  )

transmission_validation |>
  group_by(treatment) |>
  summarize(
    n_transmissions = n(),
    n_after_clearance = sum(transmission_after_clearance),
    n_after_death = sum(transmission_after_death),
    n_negative_intervals = sum(generation_interval < 0),
    .groups = "drop"
  )


# Validate reproduction numbers ------------------------------------------------

# Calculate simulated R for symptomatic index cases
R_validation <- results |>
  group_by(treatment) |>
  summarize(
    n_simulations = n(),
    R_simulated = mean(first_generation),
    se = sd(first_generation) / sqrt(n()),
    lower_95 = R_simulated - 1.96 * se,
    upper_95 = R_simulated + 1.96 * se,
    .groups = "drop"
  )

R_validation

# This represents the mean number of direct secondary
# infections generated by a symptomatic, treated index case.
# It is not the basic reproduction number (R0).


# Validate transmission calibration -------------------------------------------

mean_untreated <- sum(
  diff(clearance_data$q) *
    (head(clearance_data$untreated, -1) +
       tail(clearance_data$untreated, -1)) / 2
)

beta <- params$R0 / mean_untreated

prop_symptomatic <- sum(
  vaccination_expected$prop_expected *
    symptomatic_expected$prop_expected
)

prop_asymptomatic <- 1 - prop_symptomatic

calibration_validation <- tibble(
  mean_untreated = mean_untreated,
  beta = beta,
  R_untreated_symptomatic = beta * mean_untreated,
  R_untreated_asymptomatic = beta * mean_untreated *
    params$relative_infectiousness_asym,
  R_population_untreated = beta * mean_untreated *
    (prop_symptomatic + prop_asymptomatic *
       params$relative_infectiousness_asym)
)

calibration_validation


# Validate generation intervals ------------------------------------------------

generation_validation <- transmission_validation |>
  group_by(treatment) |>
  summarize(
    n_transmissions = n(),
    mean_interval = mean(generation_interval),
    median_interval = median(generation_interval),
    lower_95 = quantile(generation_interval, 0.025),
    upper_95 = quantile(generation_interval, 0.975),
    prop_over_21 = mean(generation_interval > 21),
    .groups = "drop"
  )

generation_validation

# Expect to see:
# Truelove et al. mean serial interval of ~7.8 days
# 5% of intervals exceeding 21 days
# We are comparing our generation intervals with published serial intervals
# These are related but not interchangeable
# Our simulations assume no isolation and simplified treatment 
# Truelove et al. estimates reflect historical transmission conditions
# Revisit this heavy right tail in sensitivity analyses


# Validate serial intervals ----------------------------------------------------

serial_validation <- all_cases |>
  filter(!is.na(parent_id), symptomatic) |>
  left_join(
    all_cases |>
      select(treatment, simulation,
             parent_id = case_id,
             parent_symptomatic = symptomatic,
             parent_symptom_onset = symptom_onset),
    by = c("treatment", "simulation", "parent_id")
  ) |>
  filter(parent_symptomatic) |>
  mutate(
    serial_interval = symptom_onset - parent_symptom_onset
  ) |>
  group_by(treatment) |>
  summarize(
    n_pairs = n(),
    mean_interval = mean(serial_interval),
    median_interval = median(serial_interval),
    prop_over_21 = mean(serial_interval > 21),
    .groups = "drop"
  )

serial_validation

# Expect to see:
# Truelove et al. mean serial interval of ~7.8 days
# 5% of intervals exceeding 21 days
# Our simulations assume no isolation and simplified treatment 
# Truelove et al. estimates reflect historical transmission conditions
# Revisit this heavy right tail in sensitivity analyses


# Validate integrated clinical outcomes ---------------------------------------

# Expected severe disease probabilities
severe_expected <- tibble(
  vaccination = c("none", "partial", "full", "boosted"),
  prop_severe = c(
    params$prop_severe_none,
    params$prop_severe_partial,
    params$prop_severe_full,
    params$prop_severe_boosted
  )
) |>
  mutate(
    prop_expected = prop_severe *
      (1 - exp(-params$treatment_delay /
                 params$mean_time_to_severe))
  )

# Calculate simulated severe disease probabilities
clinical_validation <- all_cases |>
  filter(symptomatic) |>
  group_by(treatment, vaccination) |>
  summarize(
    n_symptomatic = n(),
    prop_severe_simulated = mean(severe),
    .groups = "drop"
  ) |>
  left_join(severe_expected, by = "vaccination") |>
  mutate(
    difference = prop_severe_simulated - prop_expected
  )

clinical_validation # check for small differences


# Validate integrated DAT and mortality ---------------------------------------

# Expected mortality probabilities
mortality_expected <- tibble(
  vaccination = c("none", "partial", "full", "boosted"),
  mortality_no_DAT_expected = c(
    params$mortality_no_DAT_none,
    params$mortality_no_DAT_partial,
    params$mortality_no_DAT_full,
    params$mortality_no_DAT_boosted
  )
)

# Calculate simulated probabilities
mortality_integrated <- all_cases |>
  filter(severe) |>
  group_by(treatment, vaccination) |>
  summarize(
    n_severe = n(),
    prop_DAT = mean(DAT),
    mortality_DAT = if (sum(DAT) > 0) mean(died[DAT]) else NA_real_,
    mortality_no_DAT = if (sum(!DAT) > 0) mean(died[!DAT]) else NA_real_,
    .groups = "drop"
  ) |>
  left_join(mortality_expected, by = "vaccination") |>
  mutate(
    DAT_difference = prop_DAT - params$prop_DAT,
    mortality_DAT_difference = mortality_DAT - params$mortality_DAT,
    mortality_no_DAT_difference = mortality_no_DAT -
      mortality_no_DAT_expected
  )

mortality_integrated # check for small differences


# Validate index case clinical outcomes ---------------------------------------

index_validation <- all_cases |>
  filter(generation == 0) |>
  group_by(treatment) |>
  summarize(
    n_index = n(),
    prop_severe = mean(severe),
    prop_DAT = mean(DAT[severe]),
    prop_died = mean(died),
    .groups = "drop"
  )

index_validation # values should be similar between treatment groups


# Compare integrated clinical outcomes ----------------------------------------

clinical_outcomes <- results |>
  group_by(treatment) |>
  summarize(
    mean_symptomatic = mean(symptomatic_cases),
    mean_severe = mean(severe_cases),
    mean_DAT = mean(DAT_cases),
    mean_deaths = mean(deaths),
    mean_secondary_severe = mean(secondary_severe),
    mean_secondary_deaths = mean(secondary_deaths),
    .groups = "drop"
  )

clinical_outcomes # here, there should be differences


# Check for impossible clinical outcomes --------------------------------------

all_cases |>
  summarize(
    n_asymptomatic_severe = sum(!symptomatic & severe),
    n_nonsevere_DAT = sum(!severe & DAT),
    n_nonsevere_deaths = sum(!severe & died),
    n_deaths_without_time = sum(died & is.na(death_time)),
    n_severe_without_onset = sum(severe & is.na(severe_onset))
  ) # should be 0s


# Check severity across treatment groups --------------------------------------

all_cases |>
  filter(symptomatic) |>
  group_by(vaccination) |>
  summarize(
    n_symptomatic = n(),
    n_severe = sum(severe),
    prop_severe = mean(severe),
    .groups = "drop"
  )

# partial estimates should be close to 23.3%
# re-check using a different set.seed()

set.seed(456)

partial_check <- map_dfr(
  1:10000,
  function(i) {
    simulate_clinical(
      vaccination = "partial",
      symptomatic = TRUE,
      treatment_delay = params$treatment_delay,
      symptom_onset = 2,
      params = params
    )
  }
)

partial_check |>
  summarize(
    n = n(),
    prop_severe = mean(severe)
  )

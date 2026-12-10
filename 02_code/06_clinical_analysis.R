# ------------------------------------------------------------------------------
# Clinical Outcomes Analysis
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Source parameters
source("./02_code/00_parameters.R")

# Load simulation outputs
clearance_source <- "erythromycin"
results <- readRDS(paste0("./01_data/simulation_outputs/", clearance_source, "/results.rds"))
all_cases <- readRDS(paste0("./01_data/simulation_outputs/", clearance_source, "/all_cases.rds"))

# Define figure output directory
figure_dir <- file.path("./03_figures/clinical", clearance_source)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.

# Primary clinical outcomes are severe disease and deaths occurring
# within 100 days of the index infection.
# Eventual outcomes among infections acquired within 100 days
# will be retained for secondary analyses.


# Calculate downstream clinical outcomes by day 100 ----------------------------

downstream_day100 <- all_cases |>
  filter(generation > 0) |>
  group_by(treatment, simulation) |>
  summarize(
    secondary_severe_day100 = sum(
      severe & !is.na(severe_onset) &
        severe_onset <= params$max_days
    ),
    secondary_deaths_day100 = sum(
      died & !is.na(death_time) &
        death_time <= params$max_days
    ),
    .groups = "drop"
  )

results <- results |>
  left_join(
    downstream_day100,
    by = c("treatment", "simulation")
  ) |>
  mutate(
    secondary_severe_day100 = replace_na(secondary_severe_day100, 0),
    secondary_deaths_day100 = replace_na(secondary_deaths_day100, 0)
  )

# Summarize clinical outcomes --------------------------------------------------

clinical_summary <- results |>
  group_by(treatment) |>
  summarize(
    n_simulations = n(),
    
    # Symptomatic and severe infections
    mean_symptomatic = mean(symptomatic_cases),
    mean_severe = mean(severe_day100),
    median_severe = median(severe_day100),
    lower_95_severe = quantile(severe_day100, 0.025),
    upper_95_severe = quantile(severe_day100, 0.975),
    
    # DAT receipt
    mean_DAT = mean(DAT_cases),
    
    # Mortality
    mean_deaths = mean(deaths_day100),
    median_deaths = median(deaths_day100),
    lower_95_deaths = quantile(deaths_day100, 0.025),
    upper_95_deaths = quantile(deaths_day100, 0.975),
    
    # Probability of clinical outcomes
    prob_severe = mean(severe_day100 > 0),
    prob_death = mean(deaths_day100 > 0),
    
    .groups = "drop"
  )

clinical_summary


# Compare index and downstream clinical outcomes -------------------------------

clinical_generation <- all_cases |>
  mutate(
    case_type = if_else(generation == 0, "Index", "Downstream"),
    
    severe_day100 = severe & !is.na(severe_onset) &
      severe_onset <= params$max_days,
    
    died_day100 = died & !is.na(death_time) &
      death_time <= params$max_days
  ) |>
  group_by(treatment, simulation, case_type) |>
  summarize(
    severe_cases = sum(severe_day100),
    deaths = sum(died_day100),
    .groups = "drop"
  ) |>
  
  # Include outbreaks with no downstream infections
  # Assign 0 downstream cases and deaths for those outbreaks
  complete(
    nesting(treatment, simulation),
    case_type = c("Index", "Downstream"),
    fill = list(severe_cases = 0, deaths = 0)
  ) |>
  
  group_by(treatment, case_type) |>
  summarize(
    mean_severe = mean(severe_cases),
    mean_deaths = mean(deaths),
    .groups = "drop"
  ) |>
  pivot_wider(
    names_from = case_type,
    values_from = c(mean_severe, mean_deaths)
  ) |>
  rename(
    mean_index_severe = mean_severe_Index,
    mean_downstream_severe = mean_severe_Downstream,
    mean_index_deaths = mean_deaths_Index,
    mean_downstream_deaths = mean_deaths_Downstream
  )

clinical_generation

# Check that index and downstream outcomes sum to total outcomes
clinical_generation |>
  mutate(
    total_severe = mean_index_severe + mean_downstream_severe,
    total_deaths = mean_index_deaths + mean_downstream_deaths
  ) |>
  select(treatment, total_severe, total_deaths)

# Rearrange data for plotting
clinical_plotdat <- clinical_generation |>
  pivot_longer(
    cols = -treatment,
    names_to = "outcome",
    values_to = "mean_cases"
  ) |>
  mutate(
    case_type = if_else(
      str_detect(outcome, "index"),
      "Index case",
      "Downstream infections"
    ),
    outcome = if_else(
      str_detect(outcome, "severe"),
      "Severe disease",
      "Deaths"
    )
  )

ggplot(clinical_plotdat,
       aes(x = treatment, y = mean_cases, fill = case_type)) +
  geom_col(width = 0.6) +
  facet_wrap(~ outcome, scales = "free_x") +
  coord_flip() +
  labs(x = "Antibiotic course",
       y = "Mean clinical outcomes per introduction",
       fill = "Case type") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom")

ggsave(file.path(figure_dir, "direct_downstream_clinical_outcomes.png"), width = 6, height = 4)


# Bootstrap clinical outcome differences --------------------------------------

set.seed(123)

n_boot <- 2000

bootstrap_clinical <- map_dfr(
  1:n_boot,
  function(i) {
    
    # Resample outbreaks within each treatment strategy
    boot <- results |>
      group_by(treatment) |>
      slice_sample(prop = 1, replace = TRUE) |>
      ungroup()
    
    # Calculate outcomes for each strategy
    boot_summary <- boot |>
      group_by(treatment) |>
      summarize(
        mean_severe = mean(severe_day100),
        mean_secondary_severe = mean(secondary_severe_day100),
        mean_deaths = mean(deaths_day100),
        mean_secondary_deaths = mean(secondary_deaths_day100),
        .groups = "drop"
      )
    
    # Calculate differences: 7-day minus 14-day
    tibble(
      bootstrap = i,
      difference_severe = boot_summary$mean_severe[boot_summary$treatment == "7-day"] -
        boot_summary$mean_severe[boot_summary$treatment == "14-day"],
      difference_secondary_severe = boot_summary$mean_secondary_severe[boot_summary$treatment == "7-day"] -
        boot_summary$mean_secondary_severe[boot_summary$treatment == "14-day"],
      difference_deaths = boot_summary$mean_deaths[boot_summary$treatment == "7-day"] -
        boot_summary$mean_deaths[boot_summary$treatment == "14-day"],
      difference_secondary_deaths = boot_summary$mean_secondary_deaths[boot_summary$treatment == "7-day"] -
        boot_summary$mean_secondary_deaths[boot_summary$treatment == "14-day"]
    )
    
  }
)

# Point estimates from original simulations
clinical_comparison <- results |>
  group_by(treatment) |>
  summarize(
    difference_severe = mean(severe_day100),
    difference_secondary_severe = mean(secondary_severe_day100),
    difference_deaths = mean(deaths_day100),
    difference_secondary_deaths = mean(secondary_deaths_day100),
    .groups = "drop"
  ) |>
  pivot_longer(
    cols = -treatment,
    names_to = "outcome",
    values_to = "estimate"
  ) |>
  pivot_wider(
    names_from = treatment,
    values_from = estimate
  ) |>
  mutate(
    difference = `7-day` - `14-day`
  )

# Bootstrap confidence intervals
clinical_bootstrap_summary <- bootstrap_clinical |>
  select(-bootstrap) |>
  pivot_longer(
    cols = everything(),
    names_to = "outcome",
    values_to = "difference"
  ) |>
  group_by(outcome) |>
  summarize(
    lower_95 = quantile(difference, 0.025),
    upper_95 = quantile(difference, 0.975),
    .groups = "drop"
  ) |>
  left_join(
    clinical_comparison |>
      select(outcome, mean_difference = difference),
    by = "outcome"
  )

clinical_bootstrap_summary


## Plot absolute differences in clinical outcomes ----

clinical_bootstrap_plotdat <- clinical_bootstrap_summary |>
  mutate(
    outcome = recode(
      outcome,
      difference_severe = "All severe cases",
      difference_secondary_severe = "Downstream severe cases",
      difference_deaths = "All deaths",
      difference_secondary_deaths = "Downstream deaths"
    ),
    category = if_else(
      outcome %in% c("All severe cases", "Downstream severe cases"),
      "Severe disease",
      "Mortality"
    )
  )

ggplot(clinical_bootstrap_plotdat,
       aes(x = mean_difference, y = outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(
    aes(xmin = lower_95, xmax = upper_95),
    orientation = "y",
    width = 0.15
  ) +
  geom_point(size = 3, color = "steelblue4") +
  facet_wrap(~ category, scales = "free") +
  labs(
    x = "Additional clinical outcomes per introduction\n(7-day minus 14-day)",
    y = NULL
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(file.path(figure_dir, "additional_clinical_outcomes_per_introduction.png"), width = 8, height = 4)


# Cumulative clinical outcomes -------------------------------------------------

# Daily outcomes

# Severe disease onset
daily_severe <- all_cases |>
  filter(severe, !is.na(severe_onset),
         severe_onset <= params$max_days) |>
  mutate(day = ceiling(severe_onset)) |>
  count(treatment, simulation, day, name = "severe_cases")

# Deaths
daily_deaths <- all_cases |>
  filter(died, !is.na(death_time),
         death_time <= params$max_days) |>
  mutate(day = floor(death_time)) |>
  count(treatment, simulation, day, name = "deaths")

# Create a complete daily dataset for every simulated outbreak
daily_clinical <- results |>
  select(treatment, simulation) |>
  tidyr::crossing(day = 0:params$max_days) |>
  left_join(
    daily_severe,
    by = c("treatment", "simulation", "day")
  ) |>
  left_join(
    daily_deaths,
    by = c("treatment", "simulation", "day")
  ) |>
  mutate(
    severe_cases = replace_na(severe_cases, 0),
    deaths = replace_na(deaths, 0)
  ) |>
  arrange(treatment, simulation, day) |>
  group_by(treatment, simulation) |>
  mutate(
    cumulative_severe = cumsum(severe_cases),
    cumulative_deaths = cumsum(deaths)
  ) |>
  ungroup()

# Summarize cumulative clinical outcomes 
clinical_cumulative_summary <- daily_clinical |>
  group_by(treatment, day) |>
  summarize(
    mean_severe = mean(cumulative_severe),
    var_severe = var(cumulative_severe),
    mean_deaths = mean(cumulative_deaths),
    var_deaths = var(cumulative_deaths),
    n_sim = n(),
    .groups = "drop"
  ) |>
  mutate(
    se_severe = sqrt(var_severe / n_sim),
    lower_95_severe = pmax(0, mean_severe - 1.96 * se_severe),
    upper_95_severe = mean_severe + 1.96 * se_severe,
    
    se_deaths = sqrt(var_deaths / n_sim),
    lower_95_deaths = pmax(0, mean_deaths - 1.96 * se_deaths),
    upper_95_deaths = mean_deaths + 1.96 * se_deaths
  )

# Prepare cumulative clinical plot data 

clinical_cumulative_plotdat <- clinical_cumulative_summary |>
  select(treatment, day,
         mean_severe, lower_95_severe, upper_95_severe,
         mean_deaths, lower_95_deaths, upper_95_deaths) |>
  pivot_longer(
    cols = -c(treatment, day),
    names_to = c(".value", "outcome"),
    names_pattern = "(mean|lower_95|upper_95)_(severe|deaths)"
  ) |>
  mutate(
    outcome = recode(
      outcome,
      severe = "Severe disease",
      deaths = "Deaths"
    )
  )

# Plot cumulative clinical outcomes
ggplot(clinical_cumulative_plotdat,
       aes(x = day, y = mean,
           color = treatment, fill = treatment)) +
  geom_ribbon(
    aes(ymin = lower_95, ymax = upper_95),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(linewidth = 1) +
  facet_wrap(~ outcome, scales = "free_y") +
  labs(
    x = "Days since index infection",
    y = "Mean cumulative clinical outcomes",
    color = "Antibiotic course",
    fill = "Antibiotic course"
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "bottom"
  )

ggsave(file.path(figure_dir, "cumulative_clinical_outcomes.png"), width = 6, height = 4)

# Validate day-100 clinical outcomes 

clinical_day100 <- clinical_cumulative_summary |>
  filter(day == params$max_days) |>
  select(treatment, mean_severe, mean_deaths)

clinical_day100

# Compare to (should be an exact match):
results |>
  group_by(treatment) |>
  summarize(
    mean_severe = mean(severe_day100),
    mean_deaths = mean(deaths_day100),
    .groups = "drop"
  )


# Calculate cumulative differences in clinical outcomes -----------------------

clinical_difference <- clinical_cumulative_summary |>
  select(treatment, day, mean_severe, var_severe,
         mean_deaths, var_deaths, n_sim) |>
  pivot_wider(
    names_from = treatment,
    values_from = c(mean_severe, var_severe,
                    mean_deaths, var_deaths, n_sim)
  ) |>
  mutate(
    difference_severe = `mean_severe_7-day` - `mean_severe_14-day`,
    difference_deaths = `mean_deaths_7-day` - `mean_deaths_14-day`,
    
    se_severe = sqrt(
      `var_severe_7-day` / `n_sim_7-day` +
        `var_severe_14-day` / `n_sim_14-day`
    ),
    se_deaths = sqrt(
      `var_deaths_7-day` / `n_sim_7-day` +
        `var_deaths_14-day` / `n_sim_14-day`
    )
  ) |>
  mutate(
    lower_95_severe = difference_severe - 1.96 * se_severe,
    upper_95_severe = difference_severe + 1.96 * se_severe,
    lower_95_deaths = difference_deaths - 1.96 * se_deaths,
    upper_95_deaths = difference_deaths + 1.96 * se_deaths
  )

# Prepare cumulative clinical differences for plotting
clinical_difference_plotdat <- clinical_difference |>
  select(day,
         difference_severe, lower_95_severe, upper_95_severe,
         difference_deaths, lower_95_deaths, upper_95_deaths) |>
  pivot_longer(
    cols = -day,
    names_to = c(".value", "outcome"),
    names_pattern = "(difference|lower_95|upper_95)_(severe|deaths)"
  ) |>
  mutate(
    outcome = recode(
      outcome,
      severe = "Severe disease",
      deaths = "Deaths"
    )
  )

# Plot cumulative clinical differences

ggplot(clinical_difference_plotdat,
       aes(x = day, y = difference)) +
  geom_ribbon(
    aes(ymin = lower_95, ymax = upper_95),
    fill = "steelblue",
    alpha = 0.2
  ) +
  geom_line(color = "steelblue4", linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  facet_wrap(~ outcome, scales = "free_y") +
  labs(
    x = "Days since index infection",
    y = "Additional cumulative clinical outcomes\n(7-day minus 14-day)"
  ) +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(file.path(figure_dir, "cumulative_clinical_differences.png"), width = 6, height = 4)

# Summarize day-100 clinical differences 

clinical_difference |>
  filter(day == params$max_days) |>
  select(day, difference_severe, lower_95_severe, upper_95_severe,
         difference_deaths, lower_95_deaths, upper_95_deaths)


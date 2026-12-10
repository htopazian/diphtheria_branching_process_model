# ------------------------------------------------------------------------------
# Transmission Analysis
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(patchwork)
library(igraph)

# Source parameters
source("./02_code/00_parameters.R")

# Load simulation outputs
clearance_source <- "erythromycin"
results <- readRDS(paste0("./01_data/simulation_outputs/", clearance_source, "/results.rds"))
all_cases <- readRDS(paste0("./01_data/simulation_outputs/", clearance_source, "/all_cases.rds"))

# Define figure output directory
figure_dir <- file.path("./03_figures/transmission", clearance_source)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.


# Summarize transmission outcomes ---------------------------------------------

transmission_summary <- results |>
  group_by(treatment) |>
  summarize(
    n_simulations = n(),
    mean_total_cases = mean(total_cases),
    median_total_cases = median(total_cases),
    lower_95 = quantile(total_cases, 0.025),
    upper_95 = quantile(total_cases, 0.975),
    mean_secondary_cases = mean(total_cases - 1), # all downstream generations
    mean_first_generation = mean(first_generation), # direct secondary infections from index case
    prob_no_transmission = mean(first_generation == 0),
    prob_over_10 = mean(total_cases > 10),
    prob_over_50 = mean(total_cases > 50),
    prop_case_limit = mean(reached_case_limit),
    .groups = "drop"
  )

transmission_summary


# Compare antibiotic strategies -----------------------------------------------

transmission_comparison <- transmission_summary |>
  select(treatment, mean_total_cases, mean_first_generation,
         prob_over_10, prob_over_50) |>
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

transmission_comparison


# Plot outbreak size distributions --------------------------------------------

ggplot(data = results,
       aes(x = total_cases, fill = treatment)) +
  geom_histogram(breaks = c(1, 2, 3, 5, 10, 20, 50, 100),
                 alpha = 0.7,
                 color = "white") +
  facet_wrap(~ treatment) +
  scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50, 100)) +
  labs(x = "Total infections per simulated outbreak (log scale)",
       y = "Number of simulations",
       fill = "Antibiotic course") +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid.minor = element_blank())

ggsave(file.path(figure_dir, "outbreak_size_distribution.png"), width = 6, height = 4)


# Compare outbreak size distributions -----------------------------------------

ggplot(data = results,
       aes(x = treatment, y = total_cases, fill = treatment)) +
  geom_boxplot(alpha = 0.7, outlier.alpha = 0.3) +
  scale_y_log10() +
  labs(x = "Antibiotic course",
       y = "Total infections per outbreak (log scale)") +
  theme_bw() +
  theme(legend.position = "none",
        panel.grid.minor = element_blank())

ggsave(file.path(figure_dir, "infections_per_outbreak.png"), width = 4, height = 4)


# Probability of exceeding outbreak size --------------------------------------

outbreak_thresholds <- results |>
  group_by(treatment) |>
  reframe(
    threshold = 1:200,
    n_sim = n(),
    n_exceed = sapply(
      1:200,
      function(x) sum(total_cases > x))
  ) |>
  mutate(
    probability = n_exceed / n_sim,
    
    # Wilson 95% Monte Carlo confidence intervals
    # Perform better than normal approximation for rare events
    z = qnorm(0.975),
    denominator = 1 + z^2 / n_sim,
    center = (probability + z^2 / (2 * n_sim)) / denominator,
    half_width = z * sqrt(
      probability * (1 - probability) / n_sim +
        z^2 / (4 * n_sim^2)
    ) / denominator,
    
    lower_95 = pmax(0, center - half_width),
    upper_95 = pmin(1, center + half_width)
  )

ggplot(data = outbreak_thresholds,
       aes(x = threshold, y = probability,
           color = treatment, fill = treatment)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  scale_y_continuous(labels = scales::percent) +
  coord_cartesian(xlim = c(0, 50)) +
  labs(x = "Outbreak size threshold",
       y = "Probability of exceeding threshold",
       color = "Antibiotic course",
       fill = "Antibiotic course") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(figure_dir, "prob_exceed_threshold_outbreak_size.png"), width = 6, height = 4)


# Bootstrap transmission differences ------------------------------------------

set.seed(123)

n_boot <- 2000

bootstrap_results <- map_dfr(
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
        mean_cases = mean(total_cases),
        mean_first_generation = mean(first_generation),
        prob_over_10 = mean(total_cases > 10),
        prob_over_50 = mean(total_cases > 50),
        .groups = "drop"
      )
    
    # Calculate differences: 7-day minus 14-day
    tibble(
      bootstrap = i,
      difference_cases = boot_summary$mean_cases[boot_summary$treatment == "7-day"] -
        boot_summary$mean_cases[boot_summary$treatment == "14-day"],
      difference_first_generation = boot_summary$mean_first_generation[boot_summary$treatment == "7-day"] -
        boot_summary$mean_first_generation[boot_summary$treatment == "14-day"],
      difference_prob_over_10 = boot_summary$prob_over_10[boot_summary$treatment == "7-day"] -
        boot_summary$prob_over_10[boot_summary$treatment == "14-day"],
      difference_prob_over_50 = boot_summary$prob_over_50[boot_summary$treatment == "7-day"] -
        boot_summary$prob_over_50[boot_summary$treatment == "14-day"]
    )
    
  }
)

# Summarize bootstrap confidence intervals
bootstrap_summary <- bootstrap_results |>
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
    transmission_comparison |>
      mutate(
        outcome = recode(
          outcome,
          mean_total_cases = "difference_cases",
          mean_first_generation = "difference_first_generation",
          prob_over_10 = "difference_prob_over_10",
          prob_over_50 = "difference_prob_over_50"
        )
      ) |>
      select(outcome, mean_difference = difference),
    by = "outcome"
  )

bootstrap_summary

# Wilson-based confidence intervals for probability differences
probability_ci <- outbreak_thresholds |>
  filter(threshold %in% c(10, 50)) |>
  select(treatment, threshold, probability, lower_95, upper_95) |>
  pivot_wider(
    names_from = treatment,
    values_from = c(probability, lower_95, upper_95)
  ) |>
  mutate(
    difference = `probability_7-day` - `probability_14-day`,
    
    lower_95 = difference - sqrt(
      (`probability_7-day` - `lower_95_7-day`)^2 +
        (`upper_95_14-day` - `probability_14-day`)^2
    ),
    
    upper_95 = difference + sqrt(
      (`upper_95_7-day` - `probability_7-day`)^2 +
        (`probability_14-day` - `lower_95_14-day`)^2
    ),
    
    outcome = paste0("difference_prob_over_", threshold)
  ) |>
  select(outcome, lower_95, upper_95,
         mean_difference = difference)

# Replace bootstrap intervals for probability differences
# Retain boostrap intervals for mean infection counts
bootstrap_summary <- bootstrap_summary |>
  filter(!outcome %in% probability_ci$outcome) |>
  bind_rows(probability_ci)

# Prepare plot data
bootstrap_plotdat <- bootstrap_summary |>
  mutate(
    outcome = recode(
      outcome,
      difference_cases = "Total infections",
      difference_first_generation = "Direct secondary infections",
      difference_prob_over_10 = "Outbreak >10 infections",
      difference_prob_over_50 = "Outbreak >50 infections"
    ),
    category = if_else(
      outcome %in% c("Total infections", "Direct secondary infections"),
      "Additional infections",
      "Outbreak probability"
    )
  )

# Plot differences in infection counts
p1 <- bootstrap_plotdat |>
  filter(category == "Additional infections") |>
  ggplot(aes(x = mean_difference, y = outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(
    aes(xmin = lower_95, xmax = upper_95),
    orientation = "y",
    width = 0.15) +
  geom_point(size = 3, color = "steelblue4") +
  labs(x = "Additional infections per introduction",
       y = NULL) +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

# Plot differences in outbreak probabilities
p2 <- bootstrap_plotdat |>
  filter(category == "Outbreak probability") |>
  mutate(
    mean_difference = mean_difference * 100,
    lower_95 = lower_95 * 100,
    upper_95 = upper_95 * 100) |>
  ggplot(aes(x = mean_difference, y = outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
  geom_errorbar(aes(xmin = lower_95, xmax = upper_95),
                orientation = "y",width = 0.15) +
  geom_point(size = 3, color = "steelblue4") +
  labs(x = "Difference in probability (percentage points)",
       y = NULL) +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

# Combine plots
p1 + p2 +
  plot_annotation(title = "Transmission outcomes: 7-day versus 14-day antibiotics",
                  subtitle = "Absolute differences with 95% Monte Carlo confidence intervals")

ggsave(file.path(figure_dir, "abs_differences_transmission_outcomes.png"), width = 9, height = 4)


# Calculate daily incidence ----------------------------------------------------

daily_incidence <- all_cases |>
  mutate(day = ceiling(infected_at)) |>
  count(treatment, simulation, day, name = "new_cases") |>
  complete(
    nesting(treatment, simulation),
    day = 0:params$max_days,
    fill = list(new_cases = 0)
  ) |>
  arrange(treatment, simulation, day) |>
  group_by(treatment, simulation) |>
  mutate(
    cumulative_cases = cumsum(new_cases)
  ) |>
  ungroup()

cumulative_summary <- daily_incidence |>
  group_by(treatment, day) |>
  summarize(
    mean_cases = mean(cumulative_cases),
    variance = var(cumulative_cases),
    n_sim = n(),
    se = sqrt(variance / n_sim),
    lower_95 = mean_cases - 1.96 * se,
    upper_95 = mean_cases + 1.96 * se,
    .groups = "drop"
  )

ggplot(cumulative_summary,
       aes(x = day, y = mean_cases,
           color = treatment, fill = treatment)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  labs(x = "Days since index infection",
       y = "Mean cumulative infections",
       color = "Antibiotic course",
       fill = "Antibiotic course") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(figure_dir, "cumulative_infections.png"), width = 6, height = 4)


# Calculate cumulative differences in infections -------------------------------

# Summarize mean cumulative infections by treatment and day
cumulative_difference <- cumulative_summary |>
  select(treatment, day, mean_cases, variance, n_sim) |>
  pivot_wider(
    names_from = treatment,
    values_from = c(mean_cases, variance, n_sim)
  ) |>
  mutate(
    difference = `mean_cases_7-day` - `mean_cases_14-day`,
    se = sqrt(
      `variance_7-day` / `n_sim_7-day` +
        `variance_14-day` / `n_sim_14-day`
    ),
    lower_95 = difference - 1.96 * se,
    upper_95 = difference + 1.96 * se
  )

ggplot(cumulative_difference,
       aes(x = day, y = difference)) +
  geom_ribbon(aes(ymin = lower_95, ymax = upper_95),
              fill = "steelblue", alpha = 0.2) +
  geom_line(color = "steelblue4", linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  labs(x = "Days since index infection",
       y = "Additional cumulative infections\n(7-day minus 14-day)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(figure_dir, "cumulative_difference_in_infections.png"), width = 6, height = 4)

# Summarize cumulative differences at selected days
cumulative_difference |>
  filter(day %in% c(14, 30, 60, 100)) |>
  select(day, difference, lower_95, upper_95)


# Transmission diagrams --------------------------------------------------------

# Select illustrative outbreaks
set.seed(123)

selected <- results |>
  filter(total_cases >= 5,
         total_cases <= 15) |>
  # filter(total_cases >= 20,
  #        total_cases <= 50) |>
  group_by(treatment) |>
  slice_sample(n = 1) |>
  ungroup()

# Extract individual cases
tree <- all_cases |>
  semi_join(selected, by = c("treatment", "simulation"))

# Function to plot one transmission tree 
plot_transmission_tree <- function(tree_data) {
  
  # Create directed graph of transmission relationships
  graph <- graph_from_data_frame(
    d = tree_data |>
      filter(!is.na(parent_id)) |>
      mutate(
        from = as.character(parent_id),
        to = as.character(case_id)
      ) |>
      select(from, to),
    
    vertices = tree_data |>
      mutate(name = as.character(case_id)) |>
      select(name),
    
    directed = TRUE
  )
  
  # Calculate hierarchical tree layout
  layout <- layout_as_tree(
    graph,
    root = which(V(graph)$name == "1"),
    circular = FALSE
  )
  
  # Assign vertical positions
  tree_data <- tree_data |>
    mutate(
      y = layout[match(as.character(case_id), V(graph)$name), 1],
      clinical_status = if_else(symptomatic, "Symptomatic", "Asymptomatic"),
      severity = if_else(severe, "Severe", "Non-severe")
    )
  
  # Create transmission links
  edges <- tree_data |>
    filter(!is.na(parent_id)) |>
    left_join(
      tree_data |>
        select(
          parent_id = case_id,
          parent_x = infected_at,
          parent_y = y
        ),
      by = "parent_id"
    )
  
  # Plot transmission tree
  ggplot() +
    geom_segment(data = edges, aes(x = parent_x, xend = infected_at,
                                   y = parent_y, yend = y), 
                 color = "grey65", linewidth = 0.5) +
    geom_point(data = tree_data, aes(x = infected_at, y = y,
                                     color = clinical_status, shape = severity),
               show.legend = TRUE,
               size = 2.5) +
    geom_point(data = tree_data |> filter(generation == 0),
               aes(x = infected_at, y = y), shape = 21, fill = NA,
               color = "black", stroke = 1, size = 4, show.legend = FALSE) +
    scale_color_manual(values = c("Symptomatic" = "salmon", "Asymptomatic" = "darkcyan"),
                       limits = c("Symptomatic", "Asymptomatic"),
                       breaks = c("Symptomatic", "Asymptomatic"), drop = FALSE) +
    scale_shape_manual(values = c("Non-severe" = 16, "Severe" = 17),
                       limits = c("Non-severe", "Severe"),
                       breaks = c("Non-severe", "Severe"), drop = FALSE) +
    labs(x = "Days since index infection",
         y = NULL,
         color = "Clinical status",
         shape = "Disease severity") +
    scale_x_continuous(limits = c(0, params$max_days),
                       breaks = seq(0, params$max_days, 25)) +
    scale_y_continuous(breaks = NULL) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.y = element_blank(),
          legend.position = "bottom")
}

# Plot both treatment strategies
tree_7 <- tree |>
  filter(treatment == "7-day")

tree_14 <- tree |>
  filter(treatment == "14-day")

p1 <- plot_transmission_tree(tree_14) +
  ggtitle("14-day antibiotics")

p2 <- plot_transmission_tree(tree_7) +
  ggtitle("7-day antibiotics")

# Combine plots and collect legends
transmission_plot <- p1 + p2 +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

transmission_plot

# Save transmission diagrams 
ggsave(file.path(figure_dir, "transmission_trees_comparison.png"),
  plot = transmission_plot,
  width = 8, height = 4)

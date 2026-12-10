# ------------------------------------------------------------------------------
# Colonization clearance curves
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(cowplot)

# Select clearance distributions for baseline analysis
clearance_source <- "erythromycin"

# Options:
# "truelove"     = original published clearance curves
# "erythromycin" = refitted pooled erythromycin clearance curve

# Load data

# Truelove et al. 2019 Figure 2A data
clearance_curve_shared <- read.csv(
  file = "./01_data/Truelove et al. 2019/clearance_curve_shared.csv", 
  header = TRUE) |> mutate(type = "Untreated")
clearance_curve_treated <- read.csv(
  file = "./01_data/Truelove et al. 2019/clearance_curve_treated.csv",
  header = TRUE) |> mutate(type = "Treated")

# Truelove et al. 2019 underlying study data
dc.data <- read.csv("./01_data/Truelove et al. 2019/duration_clearance_modified.csv")

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.


# Clearance curves for bacterial colonization ----------------------------------
# Modifying clearance curves to incorporate
# 14-day and 7-day antibiotic treatment regimens

if (clearance_source == "truelove") {
  
  clearance_plot <- clearance_curve_treated |>
    select(q, treated = vcpmid) |>
    left_join(
      clearance_curve_shared |>
        select(q, untreated = vcpmid),
      by = "q"
    ) |>
    arrange(q)
  
} else if (clearance_source == "erythromycin") {
  
  clearance_plot <- readRDS(
    "./01_data/clearance_models/clearance_data_erythromycin.rds"
  ) |>
    arrange(q)
  
} else {
  
  stop("Invalid clearance source")
  
}

# Find survival probabilities (for colonization) at treatment discontinuation
# Calculate the distance of each time point from day 7, take the smallest distance
S_treated_7 <- clearance_plot$treated[which.min(abs(clearance_plot$q - 7))]

S_treated_14 <- clearance_plot$treated[which.min(abs(clearance_plot$q - 14))]

S_untreated_7 <- clearance_plot$untreated[which.min(abs(clearance_plot$q - 7))]

S_untreated_14 <- clearance_plot$untreated[which.min(abs(clearance_plot$q - 14))]

# Construct treatment-specific clearance curves
clearance_plot <- clearance_plot |>
  # Defining two treatment strategies
  # If before treatment end, follow curve for treated
  # If after treatment end, follow curve for untreated, but scaled to match the 
  # proportion colonized at treatment discontinuation
  mutate(course_7 = if_else(q <= 7, treated, S_treated_7 * untreated / S_untreated_7),
         course_14 = if_else(q <= 14, treated, S_treated_14 * untreated / S_untreated_14))

# Save data
saveRDS(clearance_plot, paste0("./01_data/clearance_data_", clearance_source, ".rds"))

# Reshape for plotting
plotdat <- clearance_plot |>
  select(q, untreated, treated, course_7, course_14) |>
  pivot_longer(cols = -q,
               names_to = "strategy",
               values_to = "colonized")

# Plot
p <- ggplot(data = plotdat,
       aes(x = q, y = colonized * 100, color = strategy)) +
  geom_line(linewidth = 1) +
  geom_vline(xintercept = c(7, 14),
             linetype = "dashed", color = "grey60") +
  scale_color_manual(values = c("untreated" = "steelblue4", 
                                "treated" = "darkorange",
                                "course_7" = "firebrick",
                                "course_14" = "darkgreen"),
                     breaks = c("untreated",
                                "course_7",
                                "course_14",
                                "treated"),
                     labels = c("course_7" = "7-day antibiotics",
                                "course_14" = "14-day antibiotics",
                                "treated" = "Continuous antibiotics",
                                "untreated" = "No antibiotics")) +
  labs(x = "Days since antibiotic initiation",
       y = "Remaining colonized (%)",
       color = "Treatment strategy") +
  coord_cartesian(xlim = c(0, 50)) +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

p

# Save plot
ggsave(p, paste0("./03_figures/clearance_curves_", clearance_source, ".png"), 
       width = 5, height = 3)

# Plot tail to see erythromycin curve on log scale
p + coord_cartesian(xlim = c(0, 30)) + scale_y_log10()


# Summarize clearance by treatment strategy ------------------------------------

clearance_summary <- plotdat |>
  group_by(strategy) |>
  summarize(
    
    # Restricted mean colonization duration through day 100
    # Area under the clearance curve; trapezoidal integration
    mean_duration = sum(
      diff(q) *
        (head(colonized, -1) + tail(colonized, -1)) / 2
    ),
    
    # Probability of remaining colonized
    prop_day7 = colonized[which.min(abs(q - 7))],
    prop_day14 = colonized[which.min(abs(q - 14))],
    prop_day21 = colonized[which.min(abs(q - 21))],
    prop_day28 = colonized[which.min(abs(q - 28))],
    
    .groups = "drop"
  )

print(clearance_summary, width = Inf)


# Clearance data points for bacterial colonization by treatment group ----------

plot_data <- dc.data |>
  mutate(carr.min = as.numeric(carr.min), # lower time bound for carriage or clearance obs (days)
         carr.max = as.numeric(carr.max), # upper time bound for carriage or clearance obs (days)
         Num.start = as.numeric(Num.start), # the n of individuals still culture-positive at the beginning of observation interval
         Treatment = case_when(
           str_to_lower(Treatment) == "none" ~ "No antibiotic",
           TRUE ~ str_to_title(str_to_lower(Treatment))),
         Treatment = fct_relevel(Treatment,
                                 "No antibiotic", "Penicillin", "Erythromycin")) |>
  filter(!is.na(carr.min),
         !is.na(Num.start),
         !is.na(Case),
         !is.na(Treatment)) |>
group_by(Study, Treatment, Case, Antitoxin,
         Dose, TotalDose, DurationTreatment) |>
arrange(carr.min, carr.max, .by_group = TRUE) |>
  mutate(initial_positive = first(Num.start[order(carr.min)]), # n individuals culture positive at the earliest observation within each subgroup
         percent_still_positive = 100 * Num.start / initial_positive) |> # % of remaining culture positive relative to the initial count
ungroup()

# Plot
ggplot(plot_data, aes(x = carr.min, y = percent_still_positive)) +
  geom_segment(
    aes(xend = carr.max, yend = percent_still_positive),
    linewidth = 0.5,
    na.rm = TRUE) +
  geom_point(
    aes(color = factor(New)),
    size = 2.5,
    alpha = 0.55) +
  ggh4x::facet_grid2(
    rows = vars(Case),
    cols = vars(Treatment),
    axes = "all",
    remove_labels = "none") +
  scale_x_continuous(
    name = "Days since detection / treatment start",
    breaks = seq(0, 100, 10)) +
  scale_y_continuous(
    name = "Still culture-positive (%)",
    limits = c(0, 100),
    breaks = seq(0, 100, 20)) +
  scale_color_manual(
    values = c("0" = "grey50", "1" = "firebrick"),
    labels = c("0" = "Original data", "1" = "New data"),
    name = "Data source") +
  labs(
    title = "Culture positivity over time",) +
  theme_cowplot() +
  theme(
    strip.background = element_rect(fill = "grey92", colour = NA),
    strip.text = element_text(face = "bold"))

# *** cohorts within Karelitz and Weinstein studies not subdivided here, 
# leading to percent_still_positive values > 100
# Interpret with caution! 
# This issue does not affect the Bayesian models
test <- plot_data |> filter(percent_still_positive > 100)

# Save plot
ggsave("./03_figures/clearance_raw_data_plot.png", width = 5, height = 4)

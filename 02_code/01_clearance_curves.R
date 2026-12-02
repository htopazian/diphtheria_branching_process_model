# ------------------------------------------------------------------------------
# Colonization clearance curves
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
clearance_curve_shared <- read.csv(
  file = "./01_data/Truelove et al. 2019/clearance_curve_shared.csv", 
  header = TRUE) |> mutate(type = "Untreated")
clearance_curve_treated <- read.csv(
  file = "./01_data/Truelove et al. 2019/clearance_curve_treated.csv",
  header = TRUE) |> mutate(type = "Treated")

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.


# Clearance curves for bacterial colonization ----------------------------------
# Modifying clearance curves from Truelove et al. 2019 Figure 2A to incorporate
# 14-day and 7-day antibiotic treatment regimens

# Combine original clearance curves
clearance_plot <- clearance_curve_treated |>
  select(q, treated = vcpmid) |>
  left_join(clearance_curve_shared |>
              select(q, untreated = vcpmid), by = "q") |>
  arrange(q)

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
saveRDS(clearance_plot, "./01_data/clearance_data.rds")

# Reshape for plotting
plotdat <- clearance_plot |>
  select(q, untreated, treated, course_7, course_14) |>
  pivot_longer(cols = -q,
               names_to = "strategy",
               values_to = "colonized")

# Plot
ggplot(data = plotdat,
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

# Save plot
ggsave("./03_figures/clearance_curves.png", width = 5, height = 3)

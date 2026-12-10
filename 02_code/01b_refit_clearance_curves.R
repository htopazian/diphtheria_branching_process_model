# ------------------------------------------------------------------------------
# Refit bacterial clearance distributions
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(rjags)
library(coda)

# Load data - using modified doc with additional studies
dc.data <- read.csv("./01_data/Truelove et al. 2019/duration_clearance_modified.csv")

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.


# Prepare clearance data -------------------------------------------------------

clearance_dat <- dc.data |>
  mutate(
    Treatment = str_to_lower(Treatment),
    Treatment = case_when(
      is.na(Treatment) ~ "No antibiotic",
      Treatment == "none" ~ "No antibiotic",
      TRUE ~ str_to_title(Treatment)),
    carr.min = as.numeric(carr.min),
    carr.max = as.numeric(carr.max),
    Num.convert = as.numeric(Num.convert))

# Reconstruct individual-level observations
clearance_individual <- clearance_dat |>
  filter(Num.convert > 0) |>
  uncount(weights = Num.convert) |> # expands aggregates into individual level records
  mutate(
    individual_id = row_number(),
    right_censored = is.na(carr.max))

# Summarize reconstructed observations
clearance_individual |>
  group_by(Treatment, Case) |>
  summarize(
    n_studies = n_distinct(Study),
    n_individuals = n(),
    n_interval_censored = sum(!right_censored & carr.min < carr.max),
    n_exact = sum(!right_censored & carr.min == carr.max),
    n_right_censored = sum(right_censored),
    .groups = "drop")

# Most studies report interval-censored data
# Not very many observations under penicillin carriers


# Define Bayesian Weibull model ------------------------------------------------
weibull_model <- "
model {

  for (i in 1:N) {

    # Individual clearance time
    clearance_time[i] ~ dweib(shape, lambda)

    # Observed censoring interval
    censored[i] ~ dinterval(clearance_time[i], bounds[i, 1:2])

  }

  # Prior distributions
  shape ~ dgamma(1, 1)
  scale ~ dunif(0, 100)

  # Convert Weibull scale to JAGS parameterization
  lambda <- (1 / scale)^shape

}
"

# Function to fit bacterial clearance distributions ----------------------------

# Based on these pieces from Truelove et al. 2019
# https://github.com/shauntruelove/Diphtheria/blob/master/source/colonization_duration_shared.R
# https://github.com/shauntruelove/Diphtheria/blob/master/source/colonization_duration_treated.R
# https://github.com/shauntruelove/Diphtheria/blob/master/source/DistributionFitCarriage.jags

fit_clearance <- function(data,
                          n_chains = 3,
                          n_adapt = 10000,
                          n_burnin = 10000,
                          n_iter = 50000,
                          thin = 10) {
  
  # Prepare censoring bounds - possible clearance times for each person
  lower <- pmax(data$carr.min, 1e-9)
  upper <- data$carr.max + 0.1 # per Truelove et. al to manage exact intervals
  
  # Identify right-censored observations
  right_censored <- is.na(upper)
  
  # Censoring categories
  # 1 = between lower and upper bounds
  # 2 = beyond upper bound
  censored <- if_else(right_censored, 2L, 1L)
  
  # For right-censored observations, the last positive
  # observation becomes the upper censoring bound
  upper[right_censored] <- lower[right_censored]
  lower[right_censored] <- 0
  
  # Prepare data for JAGS
  jags_data <- list(
    N = nrow(data),
    censored = censored,
    bounds = cbind(lower, upper)
  )
  
  # Initial values for latent clearance times
  initial_times <- (lower + upper) / 2
  
  initial_times[right_censored] <-
    upper[right_censored] + 1
  
  # Initialize MCMC chains
  jags_inits <- lapply(
    seq_len(n_chains),
    function(i) {
      list(
        shape = runif(1, 0.5, 2),
        scale = runif(1, 5, 20),
        clearance_time = initial_times,
        .RNG.name = "base::Mersenne-Twister",
        .RNG.seed = 123 + i
      )
    }
  )
  
  # Initialize JAGS model
  model <- jags.model(
    file = textConnection(weibull_model),
    data = jags_data,
    inits = jags_inits,
    n.chains = n_chains,
    n.adapt = n_adapt
  )
  
  # Burn-in period
  update(model, n.iter = n_burnin)
  
  # Sample posterior distributions
  posterior <- coda.samples(
    model = model,
    variable.names = c("shape", "scale"),
    n.iter = n_iter,
    thin = thin
  )
  
  return(posterior)
  
}


# Fit pooled clearance distributions ------------------------------------------
set.seed(123)

# Untreated individuals
fit_untreated <- fit_clearance(data = clearance_individual |>
                                 filter(Treatment == "No antibiotic"))

# Antibiotic-treated individuals
fit_treated <- fit_clearance(data = clearance_individual |>
                               filter(Treatment != "No antibiotic"))


# Examine posterior parameter estimates
summary(fit_untreated)
summary(fit_treated)

# Assess MCMC convergence
gelman.diag(fit_untreated)
gelman.diag(fit_treated)

# Effective sample sizes
effectiveSize(fit_untreated)
effectiveSize(fit_treated)

# Trace plots and posterior densities
plot(fit_untreated)
plot(fit_treated)


# Save fitted clearance models
dir.create("./01_data/clearance_models",
           showWarnings = FALSE,
           recursive = TRUE)

saveRDS(fit_untreated,
        "./01_data/clearance_models/fit_untreated.rds")

saveRDS(fit_treated,
        "./01_data/clearance_models/fit_treated.rds")

# fit_untreated <- readRDS("./01_data/clearance_models/fit_untreated.rds")
# fit_treated <- readRDS("./01_data/clearance_models/fit_treated.rds")


# Summarize posterior clearance durations --------------------------------------

clearance_duration_summary <- function(fit) {
  
  as_tibble(as.matrix(fit)) |>
    mutate(
      mean_duration = scale * gamma(1 + 1 / shape),
      median_duration = scale * log(2)^(1 / shape)
    ) |>
    summarize(
      across(
        c(mean_duration, median_duration),
        list(
          median = ~ median(.x),
          lower_95 = ~ quantile(.x, 0.025),
          upper_95 = ~ quantile(.x, 0.975)
        )
      )
    )
}

clearance_duration <- bind_rows(
  clearance_duration_summary(fit_untreated) |>
    mutate(treatment = "Untreated"),
  clearance_duration_summary(fit_treated) |>
    mutate(treatment = "Treated")) |>
  relocate(treatment) # move treatment column to first position

View(clearance_duration)


# Construct posterior clearance curves -----------------------------------------

get_clearance_curve <- function(fit,
                                times = seq(0, 100, by = 0.1)) {
  
  # Extract joint posterior draws
  posterior <- as_tibble(as.matrix(fit))
  
  # Calculate survival probabilities at each time point
  map_dfr(
    times,
    function(t) {
      
      survival <- pweibull(
        q = t,
        shape = posterior$shape,
        scale = posterior$scale,
        lower.tail = FALSE
      )
      
      tibble(
        q = t,
        vcpmid = median(survival),
        vcplow = quantile(survival, 0.025),
        vcphigh = quantile(survival, 0.975)
      )
    }
  )
}

# Run function
curve_untreated <- get_clearance_curve(fit_untreated)
curve_treated <- get_clearance_curve(fit_treated)

# Combine curves for plotting
clearance_curves <- bind_rows(
  curve_untreated |> mutate(treatment = "Untreated"),
  curve_treated |> mutate(treatment = "Treated"))

saveRDS(clearance_curves,
        "./01_data/clearance_models/clearance_curves_pooled.rds")

# Plot fitted clearance distributions
ggplot(clearance_curves,
       aes(x = q, y = vcpmid * 100,
           color = treatment, fill = treatment)) +
  geom_ribbon(
    aes(ymin = vcplow * 100,
        ymax = vcphigh * 100),
    alpha = 0.15,
    color = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c("Untreated" = "steelblue4",
               "Treated" = "darkorange")) +
  scale_fill_manual(
    values = c("Untreated" = "steelblue4",
               "Treated" = "darkorange")) +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  coord_cartesian(xlim = c(0, 60)) +
  labs(
    x = "Days since detection / treatment initiation",
    y = "Remaining colonized (%)",
    color = "Treatment",
    fill = "Treatment") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())


# Compare to Truelove et al. 2019
original_untreated <- read.csv("./01_data/Truelove et al. 2019/clearance_curve_shared.csv")

original_treated <- read.csv("./01_data/Truelove et al. 2019/clearance_curve_treated.csv")

# Combine original and refitted curves
clearance_comparison <- bind_rows(
  original_untreated |> mutate(treatment = "Untreated", source = "Truelove et al."),
  original_treated |> mutate(treatment = "Treated", source = "Truelove et al."),
  clearance_curves |> mutate(source = "Refitted"))

ggplot(clearance_comparison,
       aes(x = q, y = vcpmid * 100,
           color = treatment,
           fill = treatment,
           linetype = source,
           group = interaction(treatment, source))) +
  geom_ribbon(
    aes(ymin = vcplow * 100,
        ymax = vcphigh * 100),
    alpha = 0.10,
    color = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c("Untreated" = "steelblue4",
               "Treated" = "darkorange")) +
  scale_fill_manual(
    values = c("Untreated" = "steelblue4",
               "Treated" = "darkorange")) +
  scale_linetype_manual(
    values = c("Truelove et al." = "dashed",
               "Refitted" = "solid")) +
  scale_x_continuous(breaks = seq(0, 100, 10)) +
  coord_cartesian(xlim = c(0, 60)) +
  labs(
    x = "Days since detection / treatment initiation",
    y = "Remaining colonized (%)",
    color = "Treatment",
    fill = "Treatment",
    linetype = "Source") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

# Save plot
ggsave("./03_figures/clearance_curves_comparison.png", width = 5, height = 3)

# Quantify differences
clearance_comparison |>
  filter(q %in% c(3, 7, 14, 21, 28)) |>
  select(treatment, source, q, vcpmid) |>
  pivot_wider(
    names_from = source,
    values_from = vcpmid) |>
  mutate(difference = Refitted - `Truelove et al.`) |>
  arrange(treatment, q)


# Fit antibiotic-specific clearance distributions ------------------------------
set.seed(123)

# Erythromycin
fit_erythromycin <- fit_clearance(
  data = clearance_individual |>
    filter(Treatment == "Erythromycin"))

# Penicillin
fit_penicillin <- fit_clearance(
  data = clearance_individual |>
    filter(Treatment == "Penicillin"))

# Save posterior draws
saveRDS(fit_erythromycin, "./01_data/clearance_models/fit_erythromycin.rds")
saveRDS(fit_penicillin, "./01_data/clearance_models/fit_penicillin.rds")

# fit_erythromycin <- readRDS("./01_data/clearance_models/fit_erythromycin.rds")
# fit_penicillin <- readRDS("./01_data/clearance_models/fit_penicillin.rds")

# Check convergence
summary(fit_erythromycin)
summary(fit_penicillin)

gelman.diag(fit_erythromycin)
gelman.diag(fit_penicillin)

effectiveSize(fit_erythromycin)
effectiveSize(fit_penicillin)

plot(fit_erythromycin)
plot(fit_penicillin)


# Construct antibiotic-specific clearance curves -------------------------------
curve_erythromycin <- get_clearance_curve(fit_erythromycin)
curve_penicillin <- get_clearance_curve(fit_penicillin)

clearance_curves_abx <- bind_rows(
  curve_untreated |> mutate(treatment = "No antibiotic"),
  curve_treated |> mutate(treatment = "All antibiotics"),
  curve_penicillin |> mutate(treatment = "Penicillin"),
  curve_erythromycin |> mutate(treatment = "Erythromycin")
) |>
  mutate(
    treatment = factor(
      treatment,
      levels = c("No antibiotic", "All antibiotics",
                 "Penicillin", "Erythromycin")
    )
  )

saveRDS(clearance_curves_abx,
        "./01_data/clearance_models/clearance_curves_abx.rds")

# Summarize clearance duration
clearance_duration_abx <- bind_rows(
  clearance_duration_summary(fit_untreated) |>
    mutate(treatment = "No antibiotic"),
  clearance_duration_summary(fit_treated) |>
    mutate(treatment = "All antibiotics"),
  clearance_duration_summary(fit_penicillin) |>
    mutate(treatment = "Penicillin"),
  clearance_duration_summary(fit_erythromycin) |>
    mutate(treatment = "Erythromycin")
) |>
  relocate(treatment)

View(clearance_duration_abx)

# Plot
ggplot(clearance_curves_abx,
       aes(x = q, y = vcpmid * 100,
           color = treatment, fill = treatment)) +
  geom_ribbon(
    aes(ymin = vcplow * 100,
        ymax = vcphigh * 100),
    alpha = 0.15,
    color = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c(
      "No antibiotic" = "steelblue4",
      "All antibiotics" = "darkorange",
      "Penicillin" = "firebrick",
      "Erythromycin" = "darkgreen"
    )) +
  scale_fill_manual(
    values = c(
      "No antibiotic" = "steelblue4",
      "All antibiotics" = "darkorange",
      "Penicillin" = "firebrick",
      "Erythromycin" = "darkgreen"
    )) +
  geom_vline(
    xintercept = c(7, 14),
    linetype = "dashed",
    color = "grey60") +
  scale_x_continuous(breaks = seq(0, 60, 10)) +
  coord_cartesian(xlim = c(0, 60)) +
  labs(
    x = "Days since detection / treatment initiation",
    y = "Remaining colonized (%)",
    color = "Treatment",
    fill = "Treatment") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

# Save plot
ggsave("./03_figures/clearance_curves_abx_compare.png", width = 5, height = 3)

# Calculate the probability of remaining colonized at selected time points
clearance_abx_summary <- clearance_curves_abx |>
  filter(q %in% c(1, 2, 3, 5, 7, 14)) |>
  select(treatment, q, vcpmid, vcplow, vcphigh) |>
  mutate(across(c(vcpmid, vcplow, vcphigh), ~ .x * 100))

View(clearance_abx_summary)


# Construct updated baseline clearance inputs ---------------------------------

clearance_data_erythromycin <- curve_untreated |>
  select(q, untreated = vcpmid) |>
  left_join(
    curve_erythromycin |>
      select(q, treated = vcpmid),
    by = "q")

saveRDS(clearance_data_erythromycin,
        "./01_data/clearance_models/clearance_data_erythromycin.rds")


# Fit clearance distributions by clinical status -------------------------------

set.seed(123)

fit_erythromycin_case <- fit_clearance(
  clearance_individual |>
    filter(Treatment == "Erythromycin", Case == "Case"))

fit_erythromycin_carrier <- fit_clearance(
  clearance_individual |>
    filter(Treatment == "Erythromycin", Case == "Carrier"))

# Check convergence
summary(fit_erythromycin_case)
summary(fit_erythromycin_carrier)

gelman.diag(fit_erythromycin_case)
gelman.diag(fit_erythromycin_carrier)

effectiveSize(fit_erythromycin_case)
effectiveSize(fit_erythromycin_carrier)

plot(fit_erythromycin_case)
plot(fit_erythromycin_carrier)

# Save posterior draws
saveRDS(fit_erythromycin_case,
        "./01_data/clearance_models/fit_erythromycin_case.rds")

saveRDS(fit_erythromycin_carrier,
        "./01_data/clearance_models/fit_erythromycin_carrier.rds")

# fit_erythromycin_case <- readRDS("./01_data/clearance_models/fit_erythromycin_case.rds")
# fit_erythromycin_carrier <- readRDS("./01_data/clearance_models/fit_erythromycin_carrier.rds")

# Summarize erythromycin clearance durations 
clearance_duration_erythromycin <- bind_rows(
  clearance_duration_summary(fit_erythromycin) |>
    mutate(group = "Pooled"),
  clearance_duration_summary(fit_erythromycin_case) |>
    mutate(group = "Case"),
  clearance_duration_summary(fit_erythromycin_carrier) |>
    mutate(group = "Carrier")) |>
  relocate(group)

View(clearance_duration_erythromycin)

# Construct erythromycin clearance curves 
curve_erythromycin_case <- get_clearance_curve(fit_erythromycin_case)
curve_erythromycin_carrier <- get_clearance_curve(fit_erythromycin_carrier)

clearance_curves_erythromycin <- bind_rows(
  curve_erythromycin |> mutate(group = "Pooled"),
  curve_erythromycin_case |> mutate(group = "Case"),
  curve_erythromycin_carrier |> mutate(group = "Carrier"))

saveRDS(clearance_curves_erythromycin,
        "./01_data/clearance_models/clearance_curves_erythromycin.rds")

# Plot
ggplot(clearance_curves_erythromycin,
       aes(x = q, y = vcpmid * 100,
           color = group, fill = group)) +
  geom_ribbon(
    aes(ymin = vcplow * 100, ymax = vcphigh * 100),
    alpha = 0.15,
    color = NA) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c(
      "Pooled" = "grey40",
      "Case" = "salmon",
      "Carrier" = "darkcyan"
    )) +
  scale_fill_manual(
    values = c(
      "Pooled" = "grey40",
      "Case" = "salmon",
      "Carrier" = "darkcyan"
    )) +
  geom_vline(
    xintercept = c(7, 14),
    linetype = "dashed",
    color = "grey60") +
  scale_x_continuous(breaks = seq(0, 14, 2)) +
  coord_cartesian(xlim = c(0, 15)) +
  labs(
    x = "Days since antibiotic initiation",
    y = "Remaining colonized (%)",
    color = "Clinical status",
    fill = "Clinical status") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())

# Save plot
ggsave("./03_figures/clearance_curves_erythro_compare.png", width = 5, height = 3)

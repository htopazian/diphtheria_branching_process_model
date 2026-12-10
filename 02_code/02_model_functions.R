# ------------------------------------------------------------------------------
# Model functions
# WHO Guideline Development - PICO 4
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# AI assistance:
# OpenAI ChatGPT (GPT-6), accessed November 2026, was used to assist with
# R code development, debugging, model structure, and visualization.
# All model assumptions, parameters, code, and outputs were reviewed
# and validated by the study investigators.


# Simulate clearance -----------------------------------------------------------

# Model individual colonization
# This function will return the number of days it takes to clear an infection

# Clearance assumptions:
# - Before antibiotics: untreated hazard by time since infection
# - During antibiotics: treated hazard by time since treatment initiation
# - After antibiotics: untreated hazard by time since infection
# - Accumulated hazard is preserved across treatment transitions

simulate_clearance <- function(abx_duration,    # n days receiving antibiotics
                               treatment_delay, # days between infection and antibiotic initiation
                               clearance_data   # data behind 01_clearance_curves.R
                               ) {
  
  # Time grid
  times <- clearance_data$q
  
  # Survival curves from Truelove et al. Figure 2B
  S_treated <- clearance_data$treated
  S_untreated <- clearance_data$untreated
  
  # Convert curves into cumulative hazards
  H_treated <- -log(pmax(S_treated, 1e-10))
  H_untreated <- -log(pmax(S_untreated, 1e-10))
  
  # Calculate the additional cumulative hazard between each time point
  # How quickly colonized individuals are clearing
  dH_treated <- diff(H_treated)
  dH_untreated <- diff(H_untreated)
  
  # Check that clearance hazards are nonnegative
  if (any(dH_treated < -1e-10) || any(dH_untreated < -1e-10)) {
    stop("Clearance curves must be non-increasing")
  }
  
  # Initialize cumulative hazard
  H <- 0
  
  # Assign an individual clearance threshold
  # When H reaches this threshold, the individual clears
  threshold <- rexp(1, rate = 1)
  
  # Loop through time intervals
  for (i in seq_along(dH_treated)) {
    
    t_start <- times[i]
    t_end <- times[i + 1]
    
    # Determine whether antibiotics are being administered
    on_abx <- (t_start >= treatment_delay && t_start < treatment_delay + abx_duration)
    
    # Select clearance hazard
    if (on_abx) {
      
      # Time since antibiotic initiation
      t_abx <- t_start - treatment_delay
      
      j <- which.min(abs(times - t_abx)) # find position in curve corresponding to X days of treatment
      
      dH <- dH_treated[j] # use this treated hazard
      
    } else {
      
      # Untreated hazard based on time since infection
      # When not receiving antibiotics
      dH <- dH_untreated[i]
    }
    
    # Accumulate hazard
    H <- H + dH
    
    # Check whether clearance occurs
    if (H >= threshold) {
      return(t_end)
    }
  }
  
  return(NA_real_)
  
}


# Simulate vaccination ---------------------------------------------------------

# Model diphtheria vaccination using set parameters
# Vacciantion does not affecta  person's probabilyt of becoming infected

simulate_vaccination <- function(params,
                                 # condition vaccination status on syptomatic infection
                                 symptomatic_only = FALSE ) { 
                                
  # Population vaccination probabilities
  probs <- c(
    params$prop_vax_none,
    params$prop_vax_partial,
    params$prop_vax_full,
    params$prop_vax_boosted)
  
  # Condition vaccination status on symptomatic infection
  if (symptomatic_only) {
    
    prop_symptomatic <- 1 - c(
      params$prop_asym_none,
      params$prop_asym_partial,
      params$prop_asym_full,
      params$prop_asym_boosted)
    
    probs <- probs * prop_symptomatic
    probs <- probs / sum(probs)
  }
  
  sample(
    x = c("none", "partial", "full", "boosted"),
    size = 1,
    prob = probs)
}

# Simulate symptomatic status --------------------------------------------------

# Model symptomatic status of infected individuals
# This is based on their vaccination status

simulate_symptomatic <- function(vaccination, params) {
  
  # Probability asymptomatic by vaccination status
  # Select a value based on character string in "vaccination"
  prop_asymptomatic <- switch(
    vaccination,
    "none" = params$prop_asym_none,
    "partial" = params$prop_asym_partial,
    "full" = params$prop_asym_full,
    "boosted" = params$prop_asym_boosted
  )
  
  # Determine symptomatic status (randomly)
  symptomatic <- rbinom(
    1, # one random outcome
    size = 1, # one Bernoulli trial
    prob = 1 - prop_asymptomatic
  ) == 1 # convert to logical value
  
  return(symptomatic)
}


# Simulate secondary infections ------------------------------------------------

# Generate the number and timing of secondary infections for one individual
# Assumes a constant daily transmission rate throughout the infections period

simulate_secondary <- function(clearance_time,
                               beta,
                               relative_infectiousness = 1) {
  
  # Daily transmission rate for an individual
  beta_individual <- beta * relative_infectiousness # adjust baseline according to symptomatic status
  
  # Number of secondary infections
  n_secondary <- rpois(
    1, # generate one random number
    lambda = beta_individual * clearance_time # expected number of secondary infections
  )
  
  # Check for zero secondary infections
  # If an individual generates no secondary infections, return an empty vector
  if (n_secondary == 0) {
    return(numeric(0))
  }
  
  # Assign the timing of secondary infections from a uniform distribution
  runif(
    n_secondary,
    min = 0,
    max = clearance_time
  )
}


# Simulate clinical outcomes ---------------------------------------------------

# Determine whether an infected individual develops severe diphtheria, 
# receives DAT, dies, and when those events occur

# Clinical assumptions:
# - Antibiotics before severe disease completely prevents progression
# - DAT affects mortality but not severe disease progression or transmission

simulate_clinical <- function(vaccination,
                              symptomatic,
                              treatment_delay,
                              symptom_onset,
                              params) {
  
  # Asymptomatic individuals do not develop severe disease
  if (!symptomatic) {
    return(tibble(
      severe = FALSE,
      time_to_severe = NA_real_,
      severe_onset = NA_real_,
      DAT = FALSE,
      died = FALSE,
      severe_duration = NA_real_,
      death_time = NA_real_
    ))
  }
  
  # Select the probability of severe disease by vaccination status
  # Potential progression without antibiotics
  prop_severe <- switch(
    vaccination,
    "none" = params$prop_severe_none,
    "partial" = params$prop_severe_partial,
    "full" = params$prop_severe_full,
    "boosted" = params$prop_severe_boosted
  )
  
  # Determine whether individual would develop severe disease without antibiotics
  potential_severe <- rbinom(
    1,
    size = 1,
    prob = prop_severe
  ) == 1
  
  # Sample time to severe disease for those who would progress
  time_to_severe <- if (potential_severe) {
    rexp(1, rate = 1 / params$mean_time_to_severe)
  } else {
    NA_real_ # if an individual does not have the potential for severe disease
  }
  
  # Antibiotics prevent progression if administered before severe disease
  severe <- potential_severe &         # individual would develop severe disease
    !is.na(time_to_severe) &           # they have a potential progression time
    time_to_severe <= treatment_delay  # severe progression happens before antibioitics start
  
  # Assign DAT among severe cases
  DAT <- if (severe) {
    rbinom(1, size = 1, prob = params$prop_DAT) == 1
  } else {
    FALSE
  }
  
  # Assign mortality among severe cases based on DAT and vaccination status
  if (severe) {
    
    if (DAT) { # assign mortality probability based on DAT
      
      p_death <- params$mortality_DAT 
      
    } else { # assign mortality probability based on vaccination status and no DAT
      
      p_death <- switch(
        vaccination,
        "none" = params$mortality_no_DAT_none,
        "partial" = params$mortality_no_DAT_partial,
        "full" = params$mortality_no_DAT_full,
        "boosted" = params$mortality_no_DAT_boosted
      )
      
    }
    
    died <- rbinom(1, size = 1, prob = p_death) == 1 # randomly determine death
    
  } else {
    
    died <- FALSE
    
  }
  
  # Time of severe disease onset
  # Converts time from symptom onset to severe progression into calendar days
  severe_onset <- if (severe) {
    symptom_onset + time_to_severe
  } else {
    NA_real_
  }
  
  # Duration of severe disease
  # Time from severe disease to death or recovery
  severe_duration <- if (severe) {
    rexp(1, rate = 1 / params$mean_severe_duration)
  } else {
    NA_real_
  }
  
  # Time of death
  # If a person dies, calculate when that death occurred
  death_time <- if (died) {
    severe_onset + severe_duration
  } else {
    NA_real_
  }
  
  # Return clinical outcomes
  tibble(
    severe = severe,
    time_to_severe = time_to_severe,
    severe_onset = severe_onset,
    DAT = DAT,
    died = died,
    severe_duration = severe_duration,
    death_time = death_time
  )
}


# Branching process model ------------------------------------------------------

# Simulate an entire diphtheria transmission chain
# Starts with one symptomatic index case 
# Continues until there are no more individuals to process or a limit is reached

# Considerations:
# - The index case is always symptomatic
# - Transmission begins immediately after infection
# - Death truncates transmission
# Antibiotics do not directly reduce infectiousness (only colonization, dauily transmisssion remains constant until clearance)

simulate_outbreak <- function(
    abx_duration,
    beta,
    treatment_delay,
    max_days,
    max_cases,
    clearance_data,
    incubation_meanlog,
    incubation_sdlog,
    params
) {
  
  # Start with one symptomatic index case
  # symptomatic_only = TRUE -> vaccination distribution will look like 
  # the population of symptomatic cases, not the general population
  index_vaccination <- simulate_vaccination(params, symptomatic_only = TRUE)
  
  # Assign an incubation period to the index case
  index_incubation <- rlnorm(
    1,
    meanlog = incubation_meanlog,
    sdlog = incubation_sdlog
  )
  
  # Assign clinical outcomes to the index case
  # Severe disease, DAT, mortality
  index_clinical <- simulate_clinical(
    vaccination = index_vaccination,
    symptomatic = TRUE,
    treatment_delay = treatment_delay,
    symptom_onset = index_incubation,
    params = params
  )
  
  # Create initial dataset
  # One row for index case
  cases <- tibble(
    case_id = 1,
    parent_id = NA_integer_,
    infected_at = 0,
    generation = 0,
    vaccination = index_vaccination,
    symptomatic = TRUE,
    incubation_period = index_incubation,
    clearance_time = NA_real_,
    symptom_onset = index_incubation,
    treatment_start = index_incubation + treatment_delay
  ) |>
    bind_cols(index_clinical)
  
  
  # Process individuals one at a time
  i <- 1
  
  while (i <= nrow(cases)) { # continue until every individual is processed
    
    # Stop if maximum cases reached
    if (nrow(cases) >= max_cases) break
    
    # Select current individual
    current <- cases[i, ]
    
    
    ## Simulate bacterial clearance ----
    if (current$symptomatic) {
      
      # Time from infection to antibiotic initiation
      time_to_treatment <- current$incubation_period +
        treatment_delay
      
      # Simulate colonization duration
      clearance_time <- simulate_clearance(
        abx_duration = abx_duration,
        treatment_delay = time_to_treatment,
        clearance_data = clearance_data
      )
      
      # Symptomatic individuals transmit at the baseline rate
      relative_infectiousness <- 1
      
    } else {
      
      # Asymptomatic individuals are not treated
      # Convert untreated survival curve into probabilities of clearning during each interval
      p_clear <- -diff(clearance_data$untreated)
      
      # Sample a clearancde time from the untreated distribution
      clearance_time <- sample(
        x = c(clearance_data$q[-1], NA_real_),
        size = 1,
        prob = c(
          p_clear,
          tail(clearance_data$untreated, 1)
        )
      )
      
      # Asymptomatic individuals have reduced transmission potential
      relative_infectiousness <- params$relative_infectiousness_asym
      
    }
    
    # Record individual colonization duration in the dataset
    cases$clearance_time[i] <- clearance_time
    
    
    ## Simulate secondary infections ----
    # Calculate the maximum transmission time before the simulation ends
    transmission_time <- max(
      0,
      max_days - current$infected_at
    )
    
    # Stop transmission at bacterial clearance if the individual clears before the sim ends
    if (!is.na(clearance_time)) {
      transmission_time <- min(
        transmission_time,
        clearance_time
      )
    }
    
    # Stop transmission at death if the individual dies before the sim ends
    if (current$died && !is.na(current$death_time)) {
      
      # Convert calendar death time to time since infection
      time_to_death <- current$death_time -
        current$infected_at
      
      transmission_time <- min(
        transmission_time,
        max(0, time_to_death)
      )
    }
    
    # Simulate the number and timing of secondary infections
    secondary_times <- simulate_secondary(
      clearance_time = transmission_time,
      beta = beta,
      relative_infectiousness = relative_infectiousness
    )
    
    # Convert to outbreak calendar time
    infection_times <- current$infected_at + secondary_times
    
    # Keep infections within simulation horizon
    infection_times <- infection_times[
      infection_times <= max_days
    ]
    
    # Determine number of new infections which can be added without exceeding max_cases
    n_new <- min(
      length(infection_times),
      max_cases - nrow(cases)
    )
    
    
    ## Create new infections ----
    if (n_new > 0) { # only run if there are new infections to add
      
      # Assign vaccination status for each new infection
      new_vaccination <- replicate(
        n_new,
        simulate_vaccination(params)
      )
      
      # Assign symptomatic status based on vaccination
      new_symptomatic <- map_lgl(
        new_vaccination,
        function(vax) {
          simulate_symptomatic(vax, params)
        }
      )
      
      # Assign incubation periods to symptomatic infections
      new_incubation <- rep(NA_real_, n_new)
      
      new_incubation[new_symptomatic] <- rlnorm(
        sum(new_symptomatic),
        meanlog = incubation_meanlog,
        sdlog = incubation_sdlog
      )
      
      # Create new cases
      new_cases <- tibble(
        case_id = seq(
          nrow(cases) + 1,
          length.out = n_new
        ),
        parent_id = rep(current$case_id, n_new),
        infected_at = infection_times[seq_len(n_new)],
        generation = current$generation + 1,
        vaccination = new_vaccination,
        symptomatic = new_symptomatic,
        incubation_period = new_incubation,
        clearance_time = NA_real_
      ) |>
        mutate(
          symptom_onset = infected_at + incubation_period,
          treatment_start = symptom_onset + treatment_delay
        )
      
      # Assign clinical outcomes to each new infection
      new_clinical <- map_dfr(
        seq_len(n_new),
        function(j) {
          
          simulate_clinical(
            vaccination = new_cases$vaccination[j],
            symptomatic = new_cases$symptomatic[j],
            treatment_delay = treatment_delay,
            symptom_onset = new_cases$symptom_onset[j],
            params = params
          )
          
        }
      )
      
      # Add clinical outcomes to new cases
      new_cases <- bind_cols(
        new_cases,
        new_clinical
      )
      
      # Append new cases
      cases <- bind_rows(cases, new_cases)
      
    }
    
    # Move to the next individual
    i <- i + 1
    
  }
  
  return(cases)
}

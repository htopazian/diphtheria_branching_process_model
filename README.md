# Diphtheria Antibiotic Treatment Duration Modeling

## Project overview

This project uses a stochastic, individual-based branching process model to evaluate the potential transmission and clinical consequences of shortening antibiotic treatment for respiratory diphtheria from 14 days to 7 days. 

The primary objective is to quantify how differences in antibiotic treatment duration affect bacterial clearance, onward transmission, and subsequent clinical outcomes.

**Project status**: Preliminary baseline model developed and internally validated. Parameter uncertainty and sensitivity analyses are ongoing areas of development.

## Model framework

Each simulation begins with one symptomatic index case and follows transmission over a 100-day period. Individual infections are characterized by vaccination status, symptomatic status, incubation period, bacterial clearance duration, and clinical outcomes.

Bacterial clearance distributions are derived from Truelove et al. (2019). Treatment-specific clearance distributions are constructed by transitioning between treated and untreated clearance hazards according to the timing and duration of antibiotic administration.

Secondary infections are generated through a stochastic Poisson process, with transmission determined by individual infectiousness and duration of colonization. Clinical progression and mortality depend on vaccination status, antibiotic initiation, and receipt of diphtheria antitoxin (DAT).

The baseline analysis consists of 1,000 independent simulated outbreaks per antibiotic treatment strategy.

## Model outcomes

### Transmission outcomes

-   Total infections per simulated introduction
-   Direct secondary infections from the index case
-   Probability of onward transmission
-   Outbreak size distributions
-   Probability of exceeding specified outbreak sizes
-   Cumulative infections over time
-   Generation and serial intervals
-   Duration of bacterial colonization

### Clinical outcomes

-   Symptomatic infections
-   Progression to severe disease
-   DAT receipt
-   Mortality
-   Direct versus downstream clinical outcomes
-   Cumulative severe cases and deaths over time

Primary severe disease and mortality outcomes are evaluated within 100 days of the index infection.

## Directory

```         
.
├── 01_data
├── 02_code
├── 03_figures
|   ├── clinical
|   ├── transmission
|   └── validation
├── gitignore.txt
├── LICENSE.txt
└── README.md                   
```

## References

Truelove SA, Keegan LT, Moss WJ, et al. Clinical and epidemiological aspects of diphtheria: a systematic review and pooled analysis. Clinical Infectious Diseases. 2020;71(1):89–97. <https://doi.org/10.1093/cid/ciz808>

Truelove et al. 2019 data and code: <https://github.com/shauntruelove/Diphtheria/tree/master>

Additional clinical and epidemiologic parameters were informed by the Hopkins International Vaccine Access Center diphtheria outbreak vaccination model.

## AI assistance

OpenAI ChatGPT was used to assist with R code development, debugging, model structure, visualization, and documentation. Responsibility for model assumptions, parameter selection, implementation, validation, and interpretation remains with the study investigators.

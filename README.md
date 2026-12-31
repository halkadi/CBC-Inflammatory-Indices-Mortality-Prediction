# CBC-derived inflammatory indices and mortality prediction

R analysis for the study *Incremental Prognostic Value and Stability of Complete Blood Count-Derived Inflammatory Indices for Mortality Prediction in Emergency Department Patients*.

The study is a secondary analysis of a publicly available emergency department cohort. The analysis evaluates 13 conventional CBC parameters and 18 derived inflammatory indices, followed by a comparative assessment of incremental mortality prediction at 30, 90 and 180 days.

## Data

The original de-identified dataset is available from Dryad:

- Fumagalli et al. (2023): https://doi.org/10.5061/dryad.dncjsxm5g

Download the original CSV file and place it in the repository under:

```
data_raw/DryadDB_bmjopen_2023_071937_R1_csv.csv
```

The code does not redistribute the dataset. It retains patients with complete required CBC and demographic measurements. The expected analytical cohort consists of 11,051 patients, 1,597 recorded deaths and 40,225 intervals after splitting follow-up. Zero-day follow-up is set to 0.5 days.

An alternative local file path can be specified through the environment variable `CBC_DATA_FILE`.

## Software

The original analyses were performed using R 4.3.1, with the following package versions:

| Package | Version |
|---|---|
| survival | 3.5-5 |
| ggplot2 | 3.5.2 |
| dplyr | 1.1.4 |
| tidyr | 1.3.1 |
| purrr | 1.0.2 |
| tibble | 3.2.1 |
| readr | 2.1.5 |

The `splines` package is included with R.

Install the required packages if not already available:

```r
install.packages(c("survival", "ggplot2", "dplyr", "tidyr", "purrr", "tibble", "readr"))
```

Using the original package versions is recommended for numerical comparability. The script saves the actual session information with the results.

## Analysis scripts

| Script | Description |
|---|---|
| `run_analysis.R` | Loads packages and executes the analysis scripts in order. |
| `R/01_data_preparation.R` | Prepares the analytical cohort, calculates inflammatory indices, checks data quality and summarises the cohort. |
| `R/02_association_analysis.R` | Fits preliminary Cox models, assesses proportional hazards and nonlinearity, compares candidate functional forms and produces adjusted hazard ratio curves. |
| `R/03_prediction_functions.R` | Defines the preprocessing, resampling, absolute risk prediction, IPCW, performance and stability functions. |
| `R/04_internal_validation.R` | Fits the nine mortality prediction specifications; compares alternative NLR, ELR and NPR forms; performs paired bootstrap validation and optimism correction. |
| `R/05_calibration_and_stability.R` | Evaluates apparent calibration, calibration smoother sensitivity, numerical stability and individual prediction variability, including biomarker and predicted-risk subgroups. |

Model A is linear and time-constant; Model B uses a time-constant natural cubic spline; Model C uses interval-specific spline coefficients; Model D uses interval-specific linear coefficients. The original A–C selection is retained, and the expanded A–D comparison is reported separately.

The prediction models use a common baseline containing age (time-dependent natural cubic spline), sex and COVID-19 calendar-period strata. NLR, ELR and NPR are assessed using the original and additional specifications. Natural cubic splines have three degrees of freedom, with parameters estimated from the relevant patient-level sample. The two-part ELR specification distinguishes zero values from log-transformed positive values. NPR is evaluated on the log2 scale.

## Running the analysis

Open R or RStudio with the working directory set to the repository root and run:

```r
source("run_analysis.R")
```

Alternatively, run from the command line:

```bash
Rscript run_analysis.R
```

The default is 500 stratified patient-level bootstrap resamples. All nine models use the same resample within each iteration (seed = 2025 + iteration), with preprocessing and Cox model parameters estimated anew. Optimism is calculated as bootstrap training performance minus testing performance on the original cohort; the corrected estimate is apparent performance minus mean optimism.

For a short workflow check before the full run:

```r
Sys.setenv(BOOTSTRAP_ITERATIONS = "2")
source("run_analysis.R")
```

Then continue to the complete analysis:

```r
Sys.setenv(BOOTSTRAP_ITERATIONS = "500")
source("run_analysis.R")
```

A two-iteration run is only a smoke test and should not be used to report results. The full analysis can take several hours, depending on hardware. Bootstrap checkpoints are saved periodically; rerunning the script with the same dataset and software configuration resumes from the latest checkpoint. Only the most recent checkpoints are retained. A new analysis with modified input data, code or configuration should use a fresh results directory.

## Outputs

Unrounded analytical results are saved in `results/`, including:

- Cohort characteristics, index quality and Spearman correlations.
- Hazard ratios, proportional hazards diagnostics and functional-form comparisons.
- Apparent and optimism-corrected predictive performance (AUC, Brier score, incremental measures and global calibration).
- Bootstrap optimism, Monte Carlo standard errors and convergence.
- Continuous and grouped calibration, including smoother sensitivity.
- Horizon-specific coefficient diagnostics and individual prediction stability.
- Stability across biomarker percentiles and predicted mortality categories.

Basic plots are saved in `results/figures/`. The full run also exports a reproduction check against the rounded corrected performance estimates. The workflow is consolidated from the original and follow-up analyses; the five original and four additional prediction specifications are evaluated together rather than through separate bootstrap output files. The model-selection procedure is not repeated within each bootstrap sample. Comparisons of predictive performance are descriptive, and MCSE measures simulation precision rather than sampling uncertainty.

The journal-specific table formatting, figure layout refinements, manuscript preparation and superseded exploratory outputs are not included. The underlying analytical calculations and numerical outputs are retained.

## Data and study citation

Fumagalli et al. Blood cell differential count discretisation modelling to predict survival in adults reporting to the emergency room: a retrospective cohort study. *BMJ Open*. 2023;13:e071937. https://doi.org/10.1136/bmjopen-2023-071937.

Data repository: https://doi.org/10.5061/dryad.dncjsxm5g.

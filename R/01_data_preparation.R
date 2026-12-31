# 1. Import the original Dryad dataset and define the analytical cohort

raw <- read_csv(data_file, show_col_types = FALSE)
cbc_vars <- c("Hb", "RBC", "MCV", "RDW", "WBC", "Neu", "Lym", "Mon",
              "Eos", "Bas", "PLT", "PCT", "PDW")
primary_indices <- c("NLR", "PLR", "MLR", "SII", "SIRI", "PIV")
exploratory_indices <- c("dNLR", "NMLR", "NPR", "MPR", "PWR", "NLPR",
                         "RLR", "RPR", "HRR", "IIC", "ELR", "BLR")
all_indices <- c(primary_indices, exploratory_indices)
all_predictors <- c(cbc_vars, all_indices)
required_vars <- c("Num", "Age", "Sex", "Wave_I_II_off", "ddFUp",
                   "alive0_dead1", cbc_vars)
stopifnot(all(required_vars %in% names(raw)), nrow(raw) == 11052L,
          !anyDuplicated(raw$Num))

# Assess completeness before exclusions.
completeness <- tibble(Variable = required_vars,
                       N = nrow(raw),
                       Missing = colSums(is.na(raw[required_vars]))) %>%
  mutate(Available = N - Missing, Completeness_pct = 100 * Available / N)
write_csv(completeness, "results/source_variable_completeness.csv")

# Retain the recorded event, including events occurring on the day of presentation.
analysis_data <- raw %>%
  select(all_of(required_vars)) %>%
  mutate(patient_id = Num, age = Age, sex = factor(Sex),
         covid_wave = factor(Wave_I_II_off, levels = c("off_waves", "Wave_I", "Wave_II")),
         event = as.integer(alive0_dead1),
         survival_time = if_else(ddFUp == 0, 0.5, as.numeric(ddFUp)),
         complete_CBC = if_all(all_of(cbc_vars), ~ !is.na(.x)))

# Check differential counts without excluding additional outliers.
wbc_qc <- analysis_data %>%
  summarise(N_neutrophils_above_WBC = sum(Neu > WBC, na.rm = TRUE),
            N_invalid_dNLR_denominator = sum(WBC - Neu <= 0, na.rm = TRUE),
            N_WBC_difference_above_10pct = sum(abs(WBC - Neu - Lym - Mon - Eos - Bas) /
                                                WBC > 0.10, na.rm = TRUE))
write_csv(wbc_qc, "results/wbc_consistency.csv")

# Calculate the 18 predefined indices. A zero numerator is valid.
safe_divide <- function(numerator, denominator) {
  if_else(!is.na(denominator) & denominator > 0, numerator / denominator, NA_real_)
}

analysis_data <- analysis_data %>%
  mutate(NLR = safe_divide(Neu, Lym),
         PLR = safe_divide(PLT, Lym),
         MLR = safe_divide(Mon, Lym),
         SII = safe_divide(Neu * PLT, Lym),
         SIRI = safe_divide(Neu * Mon, Lym),
         PIV = safe_divide(Neu * Mon * PLT, Lym),
         dNLR = safe_divide(Neu, WBC - Neu),
         NMLR = safe_divide(Neu + Mon, Lym),
         NPR = safe_divide(Neu, PLT),
         MPR = safe_divide(Mon, PLT),
         PWR = safe_divide(PLT, WBC),
         NLPR = safe_divide(Neu * 100, Lym * PLT),
         RLR = safe_divide(RDW, Lym),
         RPR = safe_divide(RDW, PLT),
         HRR = safe_divide(Hb * 10, RDW),
         IIC = safe_divide(MCV * RDW * Neu, Lym * 1000),
         ELR = safe_divide(Eos, Lym),
         BLR = safe_divide(Bas, Lym))

adjusted_data <- analysis_data %>%
  filter(complete_CBC) %>%
  mutate(across(all_of(all_predictors), ~ as.numeric(scale(.x)), .names = "{.col}_z")) %>%
  filter(if_all(c(age, sex, covid_wave), ~ !is.na(.x)))

stopifnot(nrow(adjusted_data) == 11051L, sum(adjusted_data$event) == 1597L,
          all(adjusted_data$event %in% c(0L, 1L)),
          all(is.finite(adjusted_data$survival_time)), all(adjusted_data$survival_time > 0),
          all(is.finite(as.matrix(adjusted_data[all_predictors]))),
          all(as.matrix(adjusted_data[all_indices]) >= 0),
          all(adjusted_data$NLR > 0), all(adjusted_data$NPR > 0))

# Descriptive results on the common analytical population.
category <- function(v) {
  case_when(v %in% cbc_vars ~ "Conventional CBC",
            v %in% primary_indices ~ "Primary index",
            TRUE ~ "Exploratory index")
}
index_qc <- adjusted_data %>%
  select(all_of(all_indices)) %>%
  pivot_longer(everything(), names_to = "Index", values_to = "Value") %>%
  group_by(Index) %>%
  summarise(N = n(), Missing = sum(is.na(Value)), Nonfinite = sum(!is.finite(Value)),
            Negative = sum(Value < 0), Zero = sum(Value == 0),
            Zero_pct = 100 * mean(Value == 0), .groups = "drop")
write_csv(index_qc, "results/inflammatory_index_quality.csv")

descriptive <- bind_rows(
  adjusted_data %>% mutate(Group = "Overall"),
  adjusted_data %>% mutate(Group = if_else(event == 1L, "Recorded death", "No recorded death"))
) %>%
  select(Group, age, survival_time, all_of(all_predictors)) %>%
  pivot_longer(-Group, names_to = "Parameter", values_to = "Value") %>%
  group_by(Group, Parameter) %>%
  summarise(N = n(), Median = median(Value), Q1 = quantile(Value, 0.25),
            Q3 = quantile(Value, 0.75), Minimum = min(Value), Maximum = max(Value),
            .groups = "drop")
write_csv(descriptive, "results/cohort_descriptive_statistics.csv")
write_csv(count(adjusted_data, event, sex), "results/sex_by_mortality.csv")
write_csv(count(adjusted_data, event, covid_wave), "results/wave_by_mortality.csv")
write_csv(as.data.frame(cor(adjusted_data[all_indices], method = "spearman")) %>%
            rownames_to_column("Index"), "results/inflammatory_index_correlations.csv")

# Split at the three prediction horizons. Each patient retains the original ID.
age_basis <- ns(adjusted_data$age, df = 3)
time_data <- adjusted_data %>%
  mutate(patient_id_surv = row_number(), age_s1 = age_basis[, 1],
         age_s2 = age_basis[, 2], age_s3 = age_basis[, 3])
split_data <- survSplit(Surv(survival_time, event) ~ ., data = time_data,
                        cut = c(30, 90, 180), start = "tstart", end = "tstop",
                        episode = "time_period") %>%
  mutate(time_period = factor(time_period, levels = 1:4,
                             labels = c("0-30 days", "31-90 days", "91-180 days", ">180 days")))
stopifnot(nrow(split_data) == 40225L, sum(split_data$event) == 1597L,
          all(split_data$tstop > split_data$tstart))
write_csv(split_data %>%
            group_by(covid_wave, time_period) %>%
            summarise(Patients = n_distinct(patient_id_surv), Events = sum(event),
                      .groups = "drop"), "results/events_by_wave_and_period.csv")

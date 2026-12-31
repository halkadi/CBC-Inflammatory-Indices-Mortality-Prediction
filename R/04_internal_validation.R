# 4. Fit the nine prediction models and perform paired internal validation

prediction_periods <- tibble(Time_period = c("0-30 days", "31-90 days", "91-180 days"),
                             Start = c(0, 30, 90), Stop = c(30, 90, 180))
revision_boot_patients <- split_data %>%
  group_by(patient_id_surv, covid_wave) %>%
  summarise(Followup = max(tstop), Death = sum(event), N_intervals = n(), .groups = "drop") %>%
  arrange(patient_id_surv)
revision_boot_raw <- split_data %>%
  select(patient_id_surv, tstart, tstop, event, time_period, age, sex, covid_wave, NLR, ELR, NPR)
revision_model_order <- names(revision_model_terms)

# Use the observed population to estimate the original model parameters.
revision_original_data <- revision_boot_raw %>% mutate(bootstrap_id = patient_id_surv)
revision_original_prep <- revision_fit_preprocessing(revision_original_data)
revision_original_prepared <- revision_apply_preprocessing(revision_original_data, revision_original_prep)
revision_original_grid <- create_prediction_grid(revision_original_prepared, "patient_id_surv")
revision_reference_key <- revision_original_grid %>% select(patient_id_surv, Horizon)
original_outcomes <- create_evaluation_outcomes(revision_boot_raw, "patient_id_surv")
revision_original_weights <- calculate_bootstrap_weights(
  original_outcomes, fit_bootstrap_censoring(original_outcomes), "Testing"
) %>% arrange(Prediction_ID, Horizon)
stopifnot(all(revision_original_weights$patient_id_surv == revision_reference_key$patient_id_surv),
          all(revision_original_weights$Horizon == revision_reference_key$Horizon),
          all(is.finite(revision_original_weights$IPCW)))
write_csv(count(revision_original_weights, Horizon, Outcome_status),
          "results/outcome_availability.csv")

# Original-cohort predictions, with diagnostic information retained for model comparison.
revision_reference_matrix <- matrix(NA_real_, nrow = nrow(revision_reference_key),
                                    ncol = length(revision_model_order),
                                    dimnames = list(NULL, revision_model_order))
fit_information <- function(fit, m) {
  tibble(Model = m, Intervals = fit$n, Events = fit$nevent,
         Coefficients = length(coef(fit)), Log_likelihood = as.numeric(logLik(fit)),
         AIC = AIC(fit), Max_absolute_coefficient = max(abs(coef(fit))),
         Max_SE = max(sqrt(diag(vcov(fit)))))
}
original_fits <- list()
for (m in revision_model_order) {
  fit <- revision_fit_one(revision_original_prepared, m)
  stopifnot(fit$n == 40225L, fit$nevent == 1597L, all(is.finite(coef(fit))))
  revision_reference_matrix[, m] <- revision_fast_predict(fit, revision_original_grid)
  original_fits[[m]] <- fit
}
original_fit_summary <- imap_dfr(original_fits, fit_information)
write_csv(original_fit_summary, "results/prediction_model_fit.csv")

# Additional ELR forms tested during specification assessment, but not carried into validation.
positive <- revision_original_prepared$ELR > 0
revision_original_prepared$ELR_positive_log2 <- 0
revision_original_prepared$ELR_positive_log2[positive] <-
  log2(revision_original_prepared$ELR[positive]) - revision_original_prep$ELR_positive_reference
revision_model_terms <- c(revision_model_terms,
  ELR_CZ = paste(revision_model_terms[["ELR_C"]], "ELR_zero:time_period", sep = " + "),
  ELR_ZL = "ELR_zero:time_period + ELR_positive_log2:time_period")
original_fits$ELR_CZ <- revision_fit_one(revision_original_prepared, "ELR_CZ")
original_fits$ELR_ZL <- revision_fit_one(revision_original_prepared, "ELR_ZL")
revision_model_terms <- revision_model_terms[revision_model_order]
alternatives <- imap_dfr(original_fits, fit_information) %>%
  mutate(Biomarker = case_when(grepl("^NLR", Model) ~ "NLR",
                              grepl("^ELR", Model) ~ "ELR",
                              grepl("^NPR", Model) ~ "NPR", TRUE ~ "Baseline")) %>%
  group_by(Biomarker) %>% mutate(Delta_AIC = AIC - min(AIC)) %>% ungroup()
write_csv(alternatives, "results/alternative_specification_comparison.csv")
write_csv(bind_rows(
  mutate(lrt(original_fits$NLR_L, original_fits$NLR_LS), Comparison = "NLR_L vs NLR_LS"),
  mutate(lrt(original_fits$ELR_C, original_fits$ELR_CZ), Comparison = "ELR_C vs ELR_CZ"),
  mutate(lrt(original_fits$ELR_ZL, original_fits$ELR_ZS), Comparison = "ELR_ZL vs ELR_ZS"),
  mutate(lrt(original_fits$NPR_D, original_fits$NPR_C), Comparison = "NPR_D vs NPR_C")
), "results/alternative_nested_model_tests.csv")
rm(original_fits, fit, revision_original_data, revision_original_prepared,
   revision_original_grid, revision_original_prep)
invisible(gc())

# Calculate all nine apparent performance metrics against the common baseline.
add_incremental <- function(dat) {
  dat %>% group_by(Horizon) %>%
    mutate(Delta_AUC = AUC - AUC[Model == "Baseline"],
           Brier_reduction = Brier_score[Model == "Baseline"] - Brier_score,
           Relative_Brier_improvement_pct = 100 * Brier_reduction / Brier_score[Model == "Baseline"]) %>%
    ungroup()
}
revision_apparent_performance <- map_dfr(revision_model_order, function(m) {
  revision_evaluate_metrics(revision_reference_matrix[, m], revision_original_weights, m, "Apparent")
}) %>% add_incremental()
stopifnot(nrow(revision_apparent_performance) == 27L, all(revision_apparent_performance$QC_pass))
write_csv(revision_apparent_performance, "results/apparent_performance.csv")

# Each iteration uses the same stratified resample for all nine models.
# Store only the running moments and extrema of predictions, not the complete prediction array.
revision_run_iteration <- function(
    iteration
) {

  start_time <- Sys.time()

  seed <- 2025L + iteration

  sampled <- sample_bootstrap_patients(
    patient_data = revision_boot_patients,
    seed = seed
  )

  sampled_data <- construct_bootstrap_data(
    sampled_patients = sampled,
    original_split_data = revision_boot_raw
  )

  prep <- revision_fit_preprocessing(
    sampled_data
  )

  train_data <- revision_apply_preprocessing(
    sampled_data,
    prep
  )

  test_data <- revision_apply_preprocessing(
    revision_boot_raw,
    prep
  )

  train_grid <- create_prediction_grid(
    train_data,
    "bootstrap_id"
  )

  test_grid <- create_prediction_grid(
    test_data,
    "patient_id_surv"
  )

  stopifnot(

    n_distinct(train_data$bootstrap_id) == 11051,

    all(
      test_grid$patient_id_surv ==
        revision_reference_key$patient_id_surv
    ),

    all(
      test_grid$Horizon ==
        revision_reference_key$Horizon
    )
  )

  train_outcomes <- create_evaluation_outcomes(
    train_data,
    "bootstrap_id"
  )

  train_weights <- calculate_bootstrap_weights(
    outcomes = train_outcomes,
    censoring_fits =
      fit_bootstrap_censoring(train_outcomes),
    population = "Training"
  ) %>%
    arrange(Prediction_ID, Horizon)

  stopifnot(

    all(
      train_weights$Prediction_ID ==
        train_grid$bootstrap_id
    ),

    all(
      train_weights$Horizon ==
        train_grid$Horizon
    )
  )

  rm(sampled_data, test_data)

  test_predictions <- matrix(

    NA_real_,

    nrow = 33153,

    ncol = length(revision_model_terms),

    dimnames = list(
      NULL,
      names(revision_model_terms)
    )
  )

  new_performance <- list()
  horizon_diagnostics <- list()
  timing <- list()
  warning_records <- list()


  for (model_name in names(revision_model_terms)) {

    model_start <- Sys.time()

    fit <- withCallingHandlers(

      revision_fit_one(
        train_data,
        model_name
      ),

      warning = function(w) {

        warning_records[[
          length(warning_records) + 1
        ]] <<- tibble(
          Model = model_name,
          Warning = conditionMessage(w)
        )

        invokeRestart("muffleWarning")
      }
    )

    stopifnot(
      fit$n == nrow(train_data),
      fit$nevent == sum(train_data$event),
      all(is.finite(coef(fit)))
    )

    test_risk <- revision_fast_predict(
      fit,
      test_grid
    )

    test_predictions[, model_name] <- test_risk

    horizon_diagnostics[[model_name]] <-
      revision_horizon_diagnostics(
        fit,
        model_name,
        iteration
      )

    if (model_name %in% revision_model_order) {

      train_risk <- revision_fast_predict(
        fit,
        train_grid
      )

      new_performance[[model_name]] <- bind_rows(

        revision_evaluate_metrics(
          train_risk,
          train_weights,
          model_name,
          "Training"
        ),

        revision_evaluate_metrics(
          test_risk,
          revision_original_weights,
          model_name,
          "Testing"
        )
      )
    }

    timing[[model_name]] <- tibble(

      Model = model_name,

      Runtime_seconds = as.numeric(
        difftime(
          Sys.time(),
          model_start,
          units = "secs"
        )
      )
    )

    rm(fit)
  }

  new_performance <- bind_rows(new_performance)

  stopifnot(
    nrow(new_performance) == 54,
    all(new_performance$QC_pass),
    all(is.finite(test_predictions))
  )

  list(

    Bootstrap_iteration = iteration,

    Seed = seed,

    Test_predictions = test_predictions,

    New_performance = new_performance,

    Horizon_diagnostics =
      bind_rows(horizon_diagnostics),

    Timing = bind_rows(timing),

    Warnings = bind_rows(

      tibble(
        Model = character(),
        Warning = character()
      ),

      bind_rows(warning_records)
    ),

    Runtime_seconds = as.numeric(
      difftime(
        Sys.time(),
        start_time,
        units = "secs"
      )
    )
  )
}

# Checkpoints permit continuation without re-fitting completed iterations.
# The checksum prevents resuming with a different input file, analysis script or R session.
revision_state_dir <- "results/checkpoints"
revision_reference_checksum <- paste(
  c(unname(tools::md5sum(c(data_file, "run_analysis.R", sort(list.files("R", full.names = TRUE))))),
    R.version.string, RNGkind(),
    vapply(packages, function(p) as.character(packageVersion(p)), character(1))), collapse = ";")

revision_make_matrix <- function(value) {

  matrix(
    value,
    nrow = nrow(revision_reference_matrix),
    ncol = ncol(revision_reference_matrix),
    dimnames = dimnames(revision_reference_matrix)
  )
}

revision_initialize_state <- function() {

  list(

    Reference_checksum =
      revision_reference_checksum,

    Completed = integer(),

    Mean = revision_make_matrix(0),

    M2 = revision_make_matrix(0),

    Minimum = revision_make_matrix(Inf),

    Maximum = revision_make_matrix(-Inf),

    Performance = tibble(),

    Diagnostics = tibble(),

    Warnings = tibble(),

    Status = tibble()
  )
}

revision_update_state <- function(state, result) {

  iteration <- result$Bootstrap_iteration

  x <- result$Test_predictions

  stopifnot(

    !iteration %in% state$Completed,

    iteration == length(state$Completed) + 1L,

    result$Seed == 2025L + iteration,

    identical(
      dim(x),
      dim(revision_reference_matrix)
    ),

    identical(
      colnames(x),
      colnames(revision_reference_matrix)
    ),

    all(is.finite(x)),

    all(x >= 0 & x <= 1),

    nrow(result$New_performance) == 54,

    nrow(result$Horizon_diagnostics) == 36,

    all(result$New_performance$QC_pass),

    all(is.finite(
      as.matrix(
        result$New_performance %>%
          select(where(is.numeric))
      )
    ))
  )

  n <- length(state$Completed) + 1L

  delta <- x - state$Mean

  state$Mean <- state$Mean + delta / n

  state$M2 <-
    state$M2 + delta * (x - state$Mean)

  state$Minimum <- pmin(state$Minimum, x)

  state$Maximum <- pmax(state$Maximum, x)

  state$Completed <- c(
    state$Completed,
    iteration
  )

  state$Performance <- bind_rows(

    state$Performance,

    result$New_performance %>%
      mutate(
        Bootstrap_iteration = iteration,
        Seed = result$Seed,
        .before = 1
      )
  )

  state$Diagnostics <- bind_rows(
    state$Diagnostics,
    result$Horizon_diagnostics
  )

  state$Warnings <- bind_rows(

    state$Warnings,

    result$Warnings %>%
      mutate(
        Bootstrap_iteration = iteration,
        .before = 1
      )
  )

  state$Status <- bind_rows(

    state$Status,

    tibble(
      Bootstrap_iteration = iteration,
      Seed = result$Seed,
      Runtime_seconds = result$Runtime_seconds,
      N_warnings = nrow(result$Warnings),
      QC_pass = TRUE
    )
  )

  state
}

revision_save_state <- function(state) {

  n <- length(state$Completed)

  destination <- file.path(
    revision_state_dir,
    sprintf("Revision_State_%03d.rds", n)
  )

  if (file.exists(destination)) {

    return(invisible(destination))
  }

  temporary <- tempfile(
    tmpdir = revision_state_dir,
    fileext = ".tmp"
  )

  saveRDS(
    state,
    temporary,
    compress = FALSE
  )

  verification <- readRDS(temporary)

  stopifnot(

    identical(
      verification$Completed,
      state$Completed
    ),

    identical(
      verification$Reference_checksum,
      revision_reference_checksum
    )
  )

  rm(verification)

  stopifnot(
    file.rename(temporary, destination)
  )

  checkpoints <- sort(

    list.files(
      revision_state_dir,
      pattern = "^Revision_State_[0-9]{3}\\.rds$",
      full.names = TRUE
    )
  )

  if (length(checkpoints) > 2) {

    unlink(
      head(checkpoints, -2)
    )
  }

  invisible(destination)
}

revision_load_state <- function() {

  checkpoints <- sort(

    list.files(
      revision_state_dir,
      pattern = "^Revision_State_[0-9]{3}\\.rds$",
      full.names = TRUE
    )
  )

  if (length(checkpoints) == 0) {

    return(revision_initialize_state())
  }

  state <- readRDS(
    tail(checkpoints, 1)
  )

  stopifnot(

    identical(
      state$Reference_checksum,
      revision_reference_checksum
    ),

    identical(
      as.integer(state$Completed),
      seq_len(length(state$Completed))
    )
  )

  state
}

revision_run_to <- function(
    target = 500L,
    checkpoint_every = 10L
) {

  stopifnot(
    target >= 1,
    target <= 500
  )

  state <- revision_load_state()

  already_completed <- length(state$Completed)
  stopifnot(already_completed <= target)

  if (already_completed < target) {

    for (i in seq.int(
      already_completed + 1L,
      target
    )) {

      next_state <- tryCatch({

        result <- revision_run_iteration(
          iteration = i
        )

        revision_update_state(
          state,
          result
        )

      }, error = function(e) {

        e
      })

      if (inherits(next_state, "error")) {

        if (length(state$Completed) > 0) revision_save_state(state)

        writeLines(

          paste(
            "Iteration:", i,
            "\nError:", conditionMessage(next_state)
          ),

          file.path(
            revision_state_dir,
            "Latest_Error.txt"
          )
        )

        stop(
          "Bootstrap stopped at iteration ",
          i,
          ": ",
          conditionMessage(next_state)
        )
      }

      state <- next_state

      rm(next_state, result)

      if (
        i %% checkpoint_every == 0 ||
        i == target
      ) {

        revision_save_state(state)

        gc()

        average_runtime <- mean(
          state$Status$Runtime_seconds
        )

        cat(
          "\nCompleted:", i, "/", target,
          "| Mean runtime:",
          round(average_runtime, 2), "sec",
          "| Remaining hours:",
          round(
            (target - i) * average_runtime / 3600,
            2
          ),
          "| Warnings:",
          sum(state$Status$N_warnings),
          "\n"
        )

        flush.console()
      }
    }
  }

  tibble(
    Completed = length(state$Completed),
    Remaining = target - length(state$Completed),
    Mean_runtime_seconds =
      mean(state$Status$Runtime_seconds),
    Total_warnings =
      sum(state$Status$N_warnings)
  )
}

# For the published analyses B = 500. A smaller value is for a local smoke test only.
print(revision_run_to(target = B, checkpoint_every = 10L))
revision_final_state <- revision_load_state()
stopifnot(length(revision_final_state$Completed) == B)
write_csv(revision_final_state$Warnings, "results/bootstrap_warnings.csv")
write_csv(revision_final_state$Diagnostics, "results/bootstrap_coefficient_diagnostics.csv")
write_csv(revision_final_state$Performance, "results/bootstrap_performance.csv")

# Paired optimism is training minus testing for all metrics.
# Subtract mean optimism from the apparent estimate; this increases the Brier score
# when the Brier optimism is negative.
revision_all_bootstrap_performance <- revision_final_state$Performance %>%
  group_by(Bootstrap_iteration, Population) %>% group_modify(~ add_incremental(.x)) %>%
  ungroup() %>% mutate(Log_OE = log(OE_ratio))
stopifnot(nrow(revision_all_bootstrap_performance) == B * 9L * 3L * 2L,
          !anyDuplicated(revision_all_bootstrap_performance[c("Bootstrap_iteration",
                            "Population", "Model", "Horizon")]))
revision_metric_names <- c(
  "AUC",
  "Brier_score",
  "Log_OE",
  "Calibration_difference_pp",
  "Calibration_intercept",
  "Calibration_slope",
  "Delta_AUC",
  "Brier_reduction",
  "Relative_Brier_improvement_pct"
)

revision_paired_performance <-
  revision_all_bootstrap_performance %>%
  select(
    Bootstrap_iteration,
    Model,
    Horizon,
    Population,
    all_of(revision_metric_names)
  ) %>%
  pivot_wider(
    names_from = Population,
    values_from = all_of(revision_metric_names)
  )

revision_optimism_summary <- bind_rows(

  lapply(

    revision_metric_names,

    function(metric) {

      tibble(

        Model = revision_paired_performance$Model,

        Horizon = revision_paired_performance$Horizon,

        Metric = metric,

        Optimism =

          revision_paired_performance[[
            paste0(metric, "_Training")
          ]] -

          revision_paired_performance[[
            paste0(metric, "_Testing")
          ]]

      ) %>%
        group_by(Model, Horizon, Metric) %>%
        summarise(

          N_bootstrap = n(),

          Mean_optimism = mean(Optimism),

          MCSE =
            sd(Optimism) / sqrt(n()),

          .groups = "drop"
        )
    }
  )
)

stopifnot(
  nrow(revision_optimism_summary) == 243,
  all(revision_optimism_summary$N_bootstrap == B),
  all(is.finite(revision_optimism_summary$Mean_optimism))
)




revision_corrected_metrics <-
  revision_apparent_performance %>%
  mutate(
    Log_OE = log(OE_ratio)
  ) %>%
  select(
    Model,
    Horizon,
    all_of(revision_metric_names)
  ) %>%
  pivot_longer(

    cols = all_of(revision_metric_names),

    names_to = "Metric",

    values_to = "Apparent"

  ) %>%
  left_join(

    revision_optimism_summary,

    by = c("Model", "Horizon", "Metric")

  ) %>%
  mutate(

    Corrected = Apparent - Mean_optimism
  )

stopifnot(
  nrow(revision_corrected_metrics) == 243,
  all(is.finite(revision_corrected_metrics$Corrected))
)



revision_corrected_performance <-
  revision_corrected_metrics %>%
  select(
    Model,
    Horizon,
    Metric,
    Corrected
  ) %>%
  pivot_wider(
    names_from = Metric,
    values_from = Corrected
  ) %>%
  mutate(
    OE_ratio = exp(Log_OE)
  ) %>%
  arrange(
    Horizon,
    desc(AUC)
  )

write_csv(revision_corrected_metrics, "results/optimism_and_corrected_metrics.csv")
write_csv(revision_corrected_performance, "results/corrected_performance.csv")

# Cumulative optimism and simulation precision (not sampling confidence intervals).
optimism_long <- map_dfr(revision_metric_names, function(metric) {
  tibble(Bootstrap_iteration = revision_paired_performance$Bootstrap_iteration,
         Model = revision_paired_performance$Model, Horizon = revision_paired_performance$Horizon,
         Metric = metric,
         Optimism = revision_paired_performance[[paste0(metric, "_Training")]] -
                    revision_paired_performance[[paste0(metric, "_Testing")]])
})
checkpoints <- sort(unique(c(c(50, 100, 200, 300, 400, 500)[c(50, 100, 200, 300, 400, 500) <= B], B)))
revision_cumulative_optimism <- map_dfr(checkpoints, function(n_iter) {
  optimism_long %>% filter(Bootstrap_iteration <= n_iter) %>%
    group_by(Model, Horizon, Metric) %>%
    summarise(N_iterations = n(), Mean_optimism = mean(Optimism), SD_optimism = sd(Optimism),
              MCSE = SD_optimism / sqrt(N_iterations), Bootstrap_iterations = n_iter, .groups = "drop")
})
write_csv(revision_cumulative_optimism, "results/cumulative_optimism.csv")
if (B == 500L) {
  # Sensitivity of optimism to the original NPR warning at iteration 255.
  warning_sensitivity <- optimism_long %>%
    group_by(Model, Horizon, Metric) %>%
    summarise(Mean_optimism_500 = mean(Optimism),
              Mean_optimism_499 = mean(Optimism[Bootstrap_iteration != 255L]),
              Difference = Mean_optimism_500 - Mean_optimism_499,
              MCSE_500 = sd(Optimism) / sqrt(n()), .groups = "drop")
  write_csv(warning_sensitivity, "results/optimism_sensitivity_iteration_255.csv")
}

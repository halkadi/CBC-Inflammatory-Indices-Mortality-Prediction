# 5. Local calibration, numerical and individual prediction stability

# Apparent calibration: primary 3 df spline, 2 df spline and linear sensitivity.
revision_calibration_one <- function(
    model_name,
    horizon,
    specification
) {

  rows <- which(
    revision_reference_key$Horizon == horizon
  )

  dat <- tibble(
    patient_id_surv =
      revision_reference_key$patient_id_surv[rows],

    Original_risk =
      revision_reference_matrix[rows, model_name],

    Outcome_status =
      revision_original_weights$Outcome_status[rows],

    IPCW =
      revision_original_weights$IPCW[rows]
  ) %>%
    mutate(
      Observed_outcome = case_when(
        Outcome_status == "Case" ~ 1,
        Outcome_status == "Control" ~ 0,
        TRUE ~ NA_real_
      ),
      Logit_risk = qlogis(
        pmin(pmax(Original_risk, 1e-8), 1 - 1e-8)
      )
    )

  fit_data <- dat %>%
    filter(
      IPCW > 0,
      !is.na(Observed_outcome)
    )

  boundaries <- quantile(
    fit_data$Logit_risk,
    c(0.01, 0.99),
    names = FALSE
  )

  spline_df <- switch(
    specification,
    "Restricted_df2" = 2L,
    "Restricted_df3" = 3L,
    "Linear" = 1L
  )

  calibration_formula <- if (
    specification == "Linear"
  ) {
    Observed_outcome ~ Logit_risk
  } else {
    Observed_outcome ~ splines::ns(
      Logit_risk,
      df = spline_df,
      Boundary.knots = boundaries
    )
  }

  warning_messages <- character()

  fit <- withCallingHandlers(
    glm(
      calibration_formula,
      data = fit_data,
      weights = IPCW,
      family = quasibinomial(link = "logit"),
      control = glm.control(maxit = 100)
    ),
    warning = function(w) {
      warning_messages <<- c(
        warning_messages,
        conditionMessage(w)
      )
      invokeRestart("muffleWarning")
    }
  )

  estimated <- as.numeric(
    predict(fit, newdata = dat, type = "response")
  )

  error_pp <- 100 * abs(
    estimated - dat$Original_risk
  )

  region <- case_when(
    dat$Logit_risk < boundaries[1] ~ "Lower tail",
    dat$Logit_risk > boundaries[2] ~ "Upper tail",
    TRUE ~ "Central range"
  )

  central <- region == "Central range"

  metrics <- tibble(
    Model = model_name,
    Horizon = horizon,
    Specification = specification,
    N_patients = nrow(dat),
    N_central = sum(central),

    ICI_pp = mean(error_pp),
    E50_pp = median(error_pp),
    E90_pp = quantile(error_pp, 0.90, names = FALSE),
    Emax_pp = max(error_pp),

    Central_ICI_pp = mean(error_pp[central]),
    Central_Emax_pp = max(error_pp[central]),

    Emax_region = region[which.max(error_pp)],

    Emax_predicted_risk_pct =
      100 * dat$Original_risk[which.max(error_pp)],

    N_risk_above_60_pct =
      sum(dat$Original_risk > 0.60),

    Converged = isTRUE(fit$converged),

    N_warnings = length(warning_messages),

    Warning_messages = paste(
      warning_messages,
      collapse = "; "
    ),

    QC_pass =
      nrow(dat) == 11051 &&
      isTRUE(fit$converged) &&
      all(is.finite(coef(fit))) &&
      length(coef(fit)) == spline_df + 1L &&
      all(is.finite(estimated)) &&
      all(estimated >= 0 & estimated <= 1) &&
      length(warning_messages) == 0
  )

  curve <- NULL
  deciles <- NULL

  if (specification == "Restricted_df3") {

    risk_grid <- sort(unique(c(
      seq(
        min(dat$Original_risk),
        max(dat$Original_risk),
        length.out = 500
      ),
      plogis(boundaries)
    )))

    curve <- tibble(
      Model = model_name,
      Horizon = horizon,
      Predicted_risk = risk_grid,
      Logit_risk = qlogis(
        pmin(pmax(risk_grid, 1e-8), 1 - 1e-8)
      )
    ) %>%
      mutate(
        Smoothed_observed_risk = as.numeric(
          predict(fit, newdata = ., type = "response")
        ),
        Prediction_region = case_when(
          Logit_risk < boundaries[1] ~ "Lower tail",
          Logit_risk > boundaries[2] ~ "Upper tail",
          TRUE ~ "Central range"
        )
      )

    deciles <- dat %>%
      arrange(Original_risk, patient_id_surv) %>%
      mutate(
        Risk_decile = ntile(Original_risk, 10)
      ) %>%
      group_by(Risk_decile) %>%
      summarise(
        Model = model_name,
        Horizon = horizon,
        N_patients = n(),
        N_cases = sum(Outcome_status == "Case"),
        N_controls = sum(Outcome_status == "Control"),
        N_censored = sum(Outcome_status == "Censored"),

        Mean_predicted_risk = mean(Original_risk),

        Observed_risk_IPCW =
          sum(IPCW * coalesce(Observed_outcome, 0)) /
          sum(IPCW),

        .groups = "drop"
      ) %>%
      mutate(
        Error_pp = 100 * (
          Observed_risk_IPCW - Mean_predicted_risk
        ),
        Absolute_error_pp = abs(Error_pp)
      )
  }

  list(
    Metrics = metrics,
    Curve = curve,
    Deciles = deciles
  )
}

revision_calibration_results <- list()

for (m in colnames(revision_reference_matrix)) {

  for (h in c(30, 90, 180)) {

    for (s in c(
      "Linear",
      "Restricted_df2",
      "Restricted_df3"
    )) {

      key <- paste(m, h, s, sep = "_")

      revision_calibration_results[[key]] <-
        revision_calibration_one(m, h, s)

    }

  }

  message("Calibration completed: ", m)
}

revision_calibration_metrics <- bind_rows(
  lapply(revision_calibration_results, `[[`, "Metrics")
)

revision_calibration_curves <- bind_rows(
  lapply(revision_calibration_results, `[[`, "Curve")
)

revision_calibration_deciles <- bind_rows(
  lapply(revision_calibration_results, `[[`, "Deciles")
)

# Remove temporary list to conserve memory

rm(revision_calibration_results)

invisible(gc())

revision_calibration_primary <-
  revision_calibration_metrics %>%
  filter(Specification == "Restricted_df3")

revision_calibration_decile_summary <-
  revision_calibration_deciles %>%
  group_by(Model, Horizon) %>%
  summarise(
    Weighted_absolute_error_pp =
      weighted.mean(Absolute_error_pp, N_patients),

    Weighted_RMSE_pp =
      sqrt(weighted.mean(Error_pp^2, N_patients)),

    Maximum_absolute_error_pp =
      max(Absolute_error_pp),

    .groups = "drop"
  ) %>%
  group_by(Horizon) %>%
  mutate(
    Calibration_rank =
      min_rank(Weighted_absolute_error_pp)
  ) %>%
  ungroup()

stopifnot(nrow(revision_calibration_metrics) == 81L,
          nrow(revision_calibration_primary) == 27L,
          nrow(revision_calibration_deciles) == 270L,
          all(revision_calibration_metrics$QC_pass),
          all(is.finite(revision_calibration_deciles$Observed_risk_IPCW)))
write_csv(revision_calibration_primary, "results/continuous_calibration.csv")
write_csv(revision_calibration_metrics, "results/calibration_smoother_sensitivity.csv")
write_csv(revision_calibration_curves, "results/calibration_curves.csv")
write_csv(revision_calibration_deciles, "results/decile_calibration.csv")
write_csv(revision_calibration_decile_summary, "results/decile_calibration_summary.csv")

# Summarise coefficient diagnostics for each horizon and full follow-up.
revision_final_coefficient_stability <-
  revision_final_state$Diagnostics %>%
  mutate(

    Horizon = factor(
      Horizon,
      levels = c(
        "30 days",
        "90 days",
        "180 days",
        "Full follow-up"
      )
    )

  ) %>%
  group_by(Model, Horizon) %>%
  summarise(

    N_bootstrap = n(),

    N_coefficients = first(N_coefficients),

    Large_coefficient_n =
      sum(Large_coefficient),

    Large_coefficient_pct =
      100 * mean(Large_coefficient),

    Large_SE_n =
      sum(Large_SE),

    Large_SE_pct =
      100 * mean(Large_SE),

    Median_max_coefficient =
      median(Maximum_absolute_coefficient),

    P95_max_coefficient =
      quantile(
        Maximum_absolute_coefficient,
        0.95,
        names = FALSE
      ),

    Largest_coefficient =
      max(Maximum_absolute_coefficient),

    Median_max_SE =
      median(Maximum_SE),

    P95_max_SE =
      quantile(
        Maximum_SE,
        0.95,
        names = FALSE
      ),

    Largest_SE = max(Maximum_SE),

    .groups = "drop"
  )

stopifnot(
  nrow(revision_final_coefficient_stability) == 36,
  all(revision_final_coefficient_stability$N_bootstrap == B)
)
write_csv(revision_final_coefficient_stability, "results/coefficient_stability.csv")

# Calculate patient-level prediction variability using the running moments.
revision_summarize_prediction_stability <- function(
    model_name,
    rows
) {

  n_bootstrap <- length(
    revision_final_state$Completed
  )

  reference <-
    revision_reference_matrix[
      rows, model_name
    ]

  minimum <-
    revision_final_state$Minimum[
      rows, model_name
    ]

  maximum <-
    revision_final_state$Maximum[
      rows, model_name
    ]

  prediction_SD_pp <-

    100 * sqrt(

      pmax(
        revision_final_state$M2[
          rows, model_name
        ],
        0
      ) / (n_bootstrap - 1)
    )

  prediction_range_pp <-
    100 * (maximum - minimum)

  maximum_discrepancy_pp <-

    100 * pmax(
      abs(minimum - reference),
      abs(maximum - reference)
    )

  stopifnot(

    length(rows) > 0,

    all(is.finite(prediction_SD_pp)),

    all(prediction_range_pp >= 0),

    all(maximum_discrepancy_pp >= 0),

    all(maximum_discrepancy_pp <= 100 + 1e-10)
  )

  tibble(

    N_patients = length(rows),

    N_bootstrap = n_bootstrap,

    Median_SD_pp =
      median(prediction_SD_pp),

    P95_SD_pp =
      quantile(prediction_SD_pp, 0.95, names = FALSE),

    P99_SD_pp =
      quantile(prediction_SD_pp, 0.99, names = FALSE),

    Median_range_pp =
      median(prediction_range_pp),

    P95_range_pp =
      quantile(prediction_range_pp, 0.95, names = FALSE),

    N_discrepancy_ge_5pp =
      sum(maximum_discrepancy_pp >= 5),

    Pct_discrepancy_ge_5pp =
      100 * mean(maximum_discrepancy_pp >= 5),

    N_discrepancy_ge_10pp =
      sum(maximum_discrepancy_pp >= 10),

    Pct_discrepancy_ge_10pp =
      100 * mean(maximum_discrepancy_pp >= 10),

    N_discrepancy_ge_20pp =
      sum(maximum_discrepancy_pp >= 20),

    Pct_discrepancy_ge_20pp =
      100 * mean(maximum_discrepancy_pp >= 20),

    Maximum_discrepancy_pp =
      max(maximum_discrepancy_pp)
  )
}
revision_final_prediction_stability <- bind_rows(

  lapply(

    colnames(revision_reference_matrix),

    function(model_name) {

      bind_rows(

        lapply(c(30, 90, 180), function(h) {

          rows <- which(
            revision_reference_key$Horizon == h
          )

          revision_summarize_prediction_stability(
            model_name,
            rows
          ) %>%
            mutate(
              Model = model_name,
              Horizon = h,
              .before = 1
            )
        })
      )
    }
  )
)

stopifnot(nrow(revision_final_prediction_stability) == 27L,
          all(revision_final_prediction_stability$N_patients == 11051L))
write_csv(revision_final_prediction_stability, "results/individual_prediction_stability.csv")

# Assess individual prediction stability by biomarker percentile and original predicted risk.
revision_patient_biomarkers <-
  revision_boot_raw %>%
  distinct(
    patient_id_surv,
    NLR,
    ELR,
    NPR
  )

stopifnot(
  nrow(revision_patient_biomarkers) == 11051,
  n_distinct(
    revision_patient_biomarkers$patient_id_surv
  ) == 11051
)

revision_biomarker_match <- match(

  revision_reference_key$patient_id_surv,

  revision_patient_biomarkers$patient_id_surv
)

stopifnot(
  !anyNA(revision_biomarker_match)
)

revision_model_biomarkers <- c(
  NLR_A = "NLR",
  NLR_B = "NLR",
  NLR_L = "NLR",
  NLR_LS = "NLR",
  ELR_C = "ELR",
  ELR_ZS = "ELR",
  NPR_C = "NPR",
  NPR_D = "NPR"
)



revision_biomarker_groups <- c(
  "Below P1",
  "P1-P5",
  "P5-P95",
  "P95-P99",
  "Above P99"
)

revision_biomarker_group_results <- list()

counter <- 0L

for (m in names(revision_model_biomarkers)) {

  biomarker <- revision_model_biomarkers[[m]]

  for (h in c(30, 90, 180)) {

    rows <- which(
      revision_reference_key$Horizon == h
    )

    values <-
      revision_patient_biomarkers[[biomarker]][
        revision_biomarker_match[rows]
      ]

    limits <- quantile(
      values,
      probs = c(0.01, 0.05, 0.95, 0.99),
      names = FALSE
    )

    groups <- case_when(

      values < limits[1] ~ "Below P1",

      values < limits[2] ~ "P1-P5",

      values <= limits[3] ~ "P5-P95",

      values <= limits[4] ~ "P95-P99",

      TRUE ~ "Above P99"
    )

    for (g in revision_biomarker_groups) {

      selected_rows <- rows[groups == g]

      if (length(selected_rows) == 0) next

      counter <- counter + 1L

      revision_biomarker_group_results[[counter]] <-
        bind_cols(

          tibble(
            Model = m,
            Horizon = h,
            Biomarker = biomarker,
            Biomarker_range = g,

            Median_original_risk_pct =
              100 * median(
                revision_reference_matrix[
                  selected_rows, m
                ]
              )
          ),

          revision_summarize_prediction_stability(
            m,
            selected_rows
          )
        )
    }
  }
}

revision_full_biomarker_stability <-
  bind_rows(revision_biomarker_group_results)

rm(revision_biomarker_group_results)

invisible(gc())

revision_risk_group_labels <- c(
  "<5%",
  "5-<10%",
  "10-<20%",
  "20-<40%",
  "40-<60%",
  "60-<80%",
  "80-100%"
)

revision_risk_group_results <- list()

counter <- 0L

for (m in revision_model_order) {

  for (h in c(30, 90, 180)) {

    rows <- which(
      revision_reference_key$Horizon == h
    )

    risks <- revision_reference_matrix[
      rows, m
    ]

    groups <- cut(

      risks,

      breaks = c(
        0, 0.05, 0.10, 0.20,
        0.40, 0.60, 0.80, 1
      ),

      labels = revision_risk_group_labels,

      right = FALSE,

      include.lowest = TRUE
    )

    stopifnot(!anyNA(groups))

    for (g in revision_risk_group_labels) {

      selected_rows <- rows[groups == g]

      if (length(selected_rows) == 0) next

      counter <- counter + 1L

      revision_risk_group_results[[counter]] <-
        bind_cols(

          tibble(
            Model = m,
            Horizon = h,
            Risk_category = g,

            Median_original_risk_pct =
              100 * median(
                revision_reference_matrix[
                  selected_rows, m
                ]
              )
          ),

          revision_summarize_prediction_stability(
            m,
            selected_rows
          )
        )
    }
  }
}

revision_full_risk_stability <-
  bind_rows(revision_risk_group_results)

rm(revision_risk_group_results)

invisible(gc())

write_csv(revision_full_biomarker_stability, "results/biomarker_percentile_stability.csv")
write_csv(revision_full_risk_stability, "results/predicted_risk_stability.csv")

# Fixed-risk grouped calibration and comparison with decile calibration.
revision_fixed_risk_calibration <- bind_rows(

  lapply(

    revision_model_order,

    function(m) {

      tibble(

        Model = m,

        Horizon =
          revision_reference_key$Horizon,

        Original_risk =
          revision_reference_matrix[, m],

        Outcome_status =
          revision_original_weights$Outcome_status,

        IPCW =
          revision_original_weights$IPCW

      ) %>%

        mutate(

          Risk_category = cut(

            Original_risk,

            breaks = c(
              0, 0.05, 0.10, 0.20,
              0.40, 0.60, 0.80, 1
            ),

            labels = revision_risk_group_labels,

            right = FALSE,

            include.lowest = TRUE
          )
        ) %>%

        group_by(
          Model,
          Horizon,
          Risk_category
        ) %>%

        summarise(

          N_patients = n(),

          N_cases =
            sum(Outcome_status == "Case"),

          N_controls =
            sum(Outcome_status == "Control"),

          N_censored =
            sum(Outcome_status == "Censored"),

          Mean_predicted_risk =
            mean(Original_risk),

          Sum_weights =
            sum(IPCW),

          Weighted_deaths =
            sum(
              IPCW *
                (Outcome_status == "Case")
            ),

          .groups = "drop"
        ) %>%

        mutate(

          Observed_risk_IPCW =
            if_else(
              Sum_weights > 0,
              Weighted_deaths / Sum_weights,
              NA_real_
            ),

          Error_pp =
            100 * (
              Observed_risk_IPCW -
              Mean_predicted_risk
            ),

          Absolute_error_pp =
            abs(Error_pp)
        )
    }
  )
)

stopifnot(
  all(
    is.finite(
      revision_fixed_risk_calibration$Observed_risk_IPCW
    )
  )
)


revision_grouped_calibration_summary <-
  bind_rows(

    revision_calibration_deciles %>%
      mutate(Grouping = "Deciles"),

    revision_fixed_risk_calibration %>%
      mutate(Grouping = "Fixed risk")

  ) %>%

  mutate(

    Sparse_group =
      N_patients < 100 |
      N_cases < 10 |
      N_controls < 10
  ) %>%

  group_by(
    Grouping,
    Model,
    Horizon
  ) %>%

  summarise(

    N_groups = n(),

    Total_patients =
      sum(N_patients),

    Mean_absolute_error_pp =
      mean(Absolute_error_pp),

    Weighted_absolute_error_pp =
      weighted.mean(
        Absolute_error_pp,
        N_patients
      ),

    Weighted_RMSE_pp =
      sqrt(
        weighted.mean(
          Error_pp^2,
          N_patients
        )
      ),

    Maximum_absolute_error_pp =
      max(Absolute_error_pp),

    Maximum_non_sparse_error_pp =
      if (any(!Sparse_group)) {

        max(
          Absolute_error_pp[!Sparse_group]
        )

      } else {

        NA_real_
      },

    N_sparse_groups =
      sum(Sparse_group),

    .groups = "drop"
  )

write_csv(revision_fixed_risk_calibration, "results/fixed_risk_calibration.csv")
write_csv(revision_grouped_calibration_summary, "results/grouped_calibration_summary.csv")

# Check that model and horizon groupings retain the entire analytical population.
stopifnot(all((revision_full_biomarker_stability %>% group_by(Model, Horizon) %>%
                 summarise(N = sum(N_patients), .groups = "drop"))$N == 11051L),
          all((revision_full_risk_stability %>% group_by(Model, Horizon) %>%
                 summarise(N = sum(N_patients), .groups = "drop"))$N == 11051L),
          all(revision_grouped_calibration_summary$Total_patients == 11051L))

# Basic figures of the analytical results (not the manuscript layout).
dir.create("results/figures", showWarnings = FALSE)
model_labels <- c(Baseline = "Baseline", NLR_A = "Linear NLR", NLR_B = "Nonlinear NLR",
                  NLR_L = "Log-linear NLR", NLR_LS = "Log-spline NLR",
                  ELR_C = "Original ELR", ELR_ZS = "Zero-aware ELR",
                  NPR_C = "Original NPR", NPR_D = "Time-dependent linear NPR")
performance_plot <- revision_corrected_performance %>%
  filter(Model != "Baseline") %>%
  select(Model, Horizon, Delta_AUC, Relative_Brier_improvement_pct) %>%
  pivot_longer(c(Delta_AUC, Relative_Brier_improvement_pct),
               names_to = "Measure", values_to = "Value") %>%
  mutate(Model = factor(Model, levels = rev(revision_model_order))) %>%
  ggplot(aes(Value, Model, colour = factor(Horizon), shape = factor(Horizon))) +
  geom_point(size = 2.5) + facet_wrap(~ Measure, scales = "free_x") +
  scale_y_discrete(labels = model_labels) +
  labs(x = NULL, y = NULL, colour = "Days", shape = "Days") + theme_bw()
ggsave("results/figures/incremental_performance.pdf", performance_plot, width = 9, height = 5)

calibration_plot <- ggplot(revision_calibration_curves,
                           aes(Predicted_risk, Smoothed_observed_risk, colour = Model,
                               linetype = Prediction_region, group = interaction(Model, Prediction_region))) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.6) + facet_wrap(~ Horizon) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_colour_discrete(breaks = names(model_labels), labels = model_labels) +
  labs(x = "Predicted mortality", y = "Estimated observed mortality", colour = "Model",
       linetype = "Risk region") + theme_bw()
ggsave("results/figures/smooth_calibration.pdf", calibration_plot, width = 10, height = 4.5)

stability_plot <- ggplot(revision_full_biomarker_stability,
                         aes(factor(Biomarker_range,
                                    levels = revision_biomarker_groups),
                             Pct_discrepancy_ge_10pp, colour = Model)) +
  geom_point(position = position_dodge(width = 0.6)) + facet_wrap(~ Horizon) +
  scale_colour_discrete(breaks = names(model_labels), labels = model_labels) +
  labs(x = "Biomarker percentile range", y = "Discrepancy >=10 pp (%)", colour = "Model") +
  theme_bw() + theme(axis.text.x = element_text(angle = 35, hjust = 1))
ggsave("results/figures/biomarker_prediction_stability.pdf", stability_plot, width = 10, height = 5)

# Check the full run against the rounded corrected AUC and Brier scores reported in the analysis.
# These reference values are used only for verification, not to calculate predictions.
if (B == 500L) {
  reported <- tibble(
    Model = rep(revision_model_order, each = 3),
    Horizon = rep(c(30, 90, 180), times = 9),
    Reported_AUC = c(.822, .810, .809, .831, .819, .818, .840, .829, .827,
                     .843, .831, .829, .848, .835, .832, .855, .837, .830,
                     .855, .837, .830, .836, .820, .820, .836, .820, .819),
    Reported_Brier = c(.0567, .0788, .0900, .0561, .0778, .0889, .0553, .0766, .0876,
                       .0551, .0763, .0872, .0547, .0758, .0867, .0531, .0748, .0864,
                       .0531, .0748, .0865, .0557, .0776, .0885, .0556, .0776, .0885))
  reproduction_check <- revision_corrected_performance %>%
    select(Model, Horizon, AUC, Brier_score) %>% left_join(reported, by = c("Model", "Horizon")) %>%
    mutate(AUC_difference = AUC - Reported_AUC,
           Brier_difference = Brier_score - Reported_Brier,
           QC_pass = abs(AUC_difference) <= .00051 & abs(Brier_difference) <= .000051)
  write_csv(reproduction_check, "results/reproduction_check.csv")
  if (!all(reproduction_check$QC_pass)) {
    warning("Some corrected performance estimates differ from the reported rounding; see reproduction_check.csv.")
  }
}

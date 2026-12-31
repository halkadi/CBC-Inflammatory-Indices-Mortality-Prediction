# 3. Patient-level resampling, prediction and performance functions

# Stratified resampling with replacement. Repeated selections receive separate bootstrap IDs.
sample_bootstrap_patients <- function(
    patient_data,
    seed
) {

  set.seed(seed)

  sampled_patients <- patient_data %>%
    group_by(covid_wave) %>%
    slice_sample(
      prop = 1,
      replace = TRUE
    ) %>%
    ungroup() %>%
    mutate(
      bootstrap_id = row_number()
    )

  return(sampled_patients)
}

construct_bootstrap_data <- function(
    sampled_patients,
    original_split_data
) {

  bootstrap_data <- sampled_patients %>%
    select(
      bootstrap_id,
      patient_id_surv
    ) %>%
    inner_join(
      original_split_data,
      by = "patient_id_surv",
      relationship = "many-to-many"
    ) %>%
    arrange(
      bootstrap_id,
      tstart,
      tstop
    )

  return(bootstrap_data)
}

# Estimate preprocessing from one row per sampled patient, and apply the same parameters to both populations.
fit_bootstrap_preprocessing <- function(dat) {

  patient_data <- dat %>%
    distinct(bootstrap_id, .keep_all = TRUE)

  stopifnot(
    all(is.finite(patient_data$age)),
    all(is.finite(patient_data$NLR)),
    all(is.finite(patient_data$ELR)),
    all(is.finite(patient_data$NPR)),
    all(patient_data$NPR > 0),
    sd(patient_data$NLR) > 0
  )

  list(

    # Nonlinear age
    age_basis = ns(
      patient_data$age,
      df = 3
    ),

    # Linear standardized NLR
    NLR_mean = mean(patient_data$NLR),

    NLR_sd = sd(patient_data$NLR),

    # Nonlinear NLR
    NLR_basis = ns(
      patient_data$NLR,
      df = 3
    ),

    # Nonlinear ELR
    ELR_basis = ns(
      patient_data$ELR,
      df = 3
    ),

    # Nonlinear log-transformed NPR
    NPR_basis = ns(
      log2(patient_data$NPR),
      df = 3
    ),

    N_patients = nrow(patient_data)
  )
}

apply_bootstrap_preprocessing <- function(
    dat,
    prep
) {

  age_matrix <- predict(
    prep$age_basis,
    newx = dat$age
  )

  NLR_matrix <- predict(
    prep$NLR_basis,
    newx = dat$NLR
  )

  ELR_matrix <- predict(
    prep$ELR_basis,
    newx = dat$ELR
  )

  NPR_matrix <- predict(
    prep$NPR_basis,
    newx = log2(dat$NPR)
  )

  dat %>%
    mutate(

      # Age
      age_s1 = age_matrix[, 1],
      age_s2 = age_matrix[, 2],
      age_s3 = age_matrix[, 3],

      # Standardized linear NLR
      NLR_linear =
        (NLR - prep$NLR_mean) /
        prep$NLR_sd,

      # Nonlinear NLR
      NLR_s1 = NLR_matrix[, 1],
      NLR_s2 = NLR_matrix[, 2],
      NLR_s3 = NLR_matrix[, 3],

      # Nonlinear ELR
      ELR_s1 = ELR_matrix[, 1],
      ELR_s2 = ELR_matrix[, 2],
      ELR_s3 = ELR_matrix[, 3],

      # Nonlinear log2 NPR
      NPR_log2 = log2(NPR),

      NPR_log_s1 = NPR_matrix[, 1],
      NPR_log_s2 = NPR_matrix[, 2],
      NPR_log_s3 = NPR_matrix[, 3]
    )
}

revision_fit_preprocessing <- function(dat) {

  prep <- fit_bootstrap_preprocessing(dat)

  patients <- dat %>%
    distinct(bootstrap_id, .keep_all = TRUE)

  prep$NLR_log_basis <- ns(
    log2(patients$NLR),
    df = 3
  )

  positive_ELR <- log2(
    patients$ELR[patients$ELR > 0]
  )

  prep$ELR_positive_basis <- ns(
    positive_ELR,
    df = 3
  )

  prep$ELR_positive_reference <-
    median(positive_ELR)

  prep
}

revision_apply_preprocessing <- function(dat, prep) {

  dat <- apply_bootstrap_preprocessing(
    dat,
    prep
  )

  dat$NLR_log2 <- log2(dat$NLR)

  nlr_matrix <- predict(
    prep$NLR_log_basis,
    newx = dat$NLR_log2
  )

  for (j in seq_len(3)) {

    dat[[paste0("NLR_log_s", j)]] <-
      nlr_matrix[, j]
  }

  dat$ELR_zero <- as.integer(dat$ELR == 0)

  positive <- dat$ELR > 0

  elr_matrix <- predict(
    prep$ELR_positive_basis,
    newx = log2(dat$ELR[positive])
  )

  reference <- predict(
    prep$ELR_positive_basis,
    newx = prep$ELR_positive_reference
  )

  elr_matrix <- sweep(
    elr_matrix,
    2,
    as.numeric(reference),
    "-"
  )

  for (j in seq_len(3)) {

    variable <- paste0("ELR_pos_s", j)

    dat[[variable]] <- 0

    dat[[variable]][positive] <-
      elr_matrix[, j]
  }

  dat
}

# Prediction grid and centred linear predictors.
create_prediction_grid <- function(dat, id_variable) {

  patient_data <- dat %>%
    distinct(.data[[id_variable]], .keep_all = TRUE) %>%
    select(
      -any_of(c(
        "tstart",
        "tstop",
        "event",
        "time_period"
      ))
    )

  period_levels <- levels(dat$time_period)

  prediction_grid <- tidyr::crossing(
    patient_data,
    prediction_periods
  ) %>%
    mutate(
      time_period = factor(
        Time_period,
        levels = period_levels
      ),
      tstart = Start,
      tstop = Stop,
      event = 0L,
      Horizon = Stop
    ) %>%
    arrange(
      .data[[id_variable]],
      Horizon
    )

  return(prediction_grid)
}

calculate_model_LP <- function(
    fit,
    newdata
) {

  beta <- coef(fit)

  X <- model.matrix(
    fit,
    data = as.data.frame(newdata)
  )

  missing_columns <- setdiff(
    names(beta),
    colnames(X)
  )

  if (length(missing_columns) > 0) {

    stop(
      paste(
        "Missing model matrix columns:",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }

  X <- X[
    ,
    names(beta),
    drop = FALSE
  ]

  model_means <- fit$means[
    names(beta)
  ]

  stopifnot(
    !anyNA(beta),
    !anyNA(model_means),
    all(is.finite(X))
  )

  LP_uncentered <- as.numeric(
    X %*% beta
  )

  centering_constant <- sum(
    model_means * beta
  )

  LP_centered <-
    LP_uncentered -
    centering_constant

  tibble(
    LP_uncentered = LP_uncentered,
    LP_centered = LP_centered
  )
}

# Efron cumulative baseline hazard increments and absolute mortality risks.
revision_fast_period_hazards <- function(fit) {

  start <- as.numeric(fit$y[, 1])
  end <- as.numeric(fit$y[, 2])
  event <- fit$y[, 3] == 1

  stratum <- as.character(fit$strata)
  risk <- exp(fit$linear.predictors)

  stopifnot(
    fit$method == "efron",
    is.null(fit$weights),
    is.null(fit$offset),
    all(is.finite(risk)),
    all(risk > 0)
  )

  bind_rows(

    lapply(unique(stratum), function(wave) {

      idx <- stratum == wave

      s <- start[idx]
      e <- end[idx]
      d <- event[idx]
      r <- risk[idx]

      event_times <- sort(
        unique(e[d & e <= 180])
      )

      increments <- vapply(

        event_times,

        function(t) {

          at_risk <- s < t & e >= t
          deaths <- e == t & d

          number_deaths <- sum(deaths)

          risk_sum <- sum(r[at_risk])
          death_risk <- sum(r[deaths])

          denominators <-
            risk_sum -
            ((seq_len(number_deaths) - 1) /
               number_deaths) * death_risk

          stopifnot(
            all(denominators > 0),
            all(is.finite(denominators))
          )

          sum(1 / denominators)
        },

        numeric(1)
      )

      tibble(

        Stratum = wave,

        Horizon = c(30, 90, 180),

        Period_hazard = c(

          sum(increments[event_times <= 30]),

          sum(
            increments[
              event_times > 30 &
                event_times <= 90
            ]
          ),

          sum(
            increments[
              event_times > 90 &
                event_times <= 180
            ]
          )
        )
      )
    })
  )
}

revision_fast_predict <- function(fit, grid) {

  hazards <- revision_fast_period_hazards(fit)

  index <- match(

    paste(grid$covid_wave, grid$Horizon),

    paste(hazards$Stratum, hazards$Horizon)
  )

  stopifnot(!anyNA(index))

  lp <- calculate_model_LP(
    fit,
    newdata = grid
  )$LP_centered

  individual_hazard <-
    hazards$Period_hazard[index] * exp(lp)

  stopifnot(
    all(is.finite(individual_hazard)),
    all(individual_hazard >= 0),
    nrow(grid) == 33153,

    all(
      grid$Horizon ==
        rep(c(30, 90, 180), times = 11051)
    )
  )

  cumulative <- matrix(
    individual_hazard,
    ncol = 3,
    byrow = TRUE
  )

  cumulative[, 2] <-
    cumulative[, 1] + cumulative[, 2]

  cumulative[, 3] <-
    cumulative[, 2] + cumulative[, 3]

  risk <- as.vector(
    t(-expm1(-cumulative))
  )

  stopifnot(
    all(is.finite(risk)),
    all(risk >= 0 & risk <= 1)
  )

  risk
}

# Censoring weights: cases use the left limit of the censoring distribution.
create_evaluation_outcomes <- function(
    dat,
    id_variable
) {

  dat %>%
    group_by(
      Prediction_ID = .data[[id_variable]]
    ) %>%
    summarise(
      patient_id_surv = first(patient_id_surv),
      covid_wave = first(covid_wave),
      Followup = max(tstop),
      Death = sum(event),
      N_intervals = n(),
      .groups = "drop"
    )
}

fit_bootstrap_censoring <- function(dat) {

  split(dat, dat$covid_wave) %>%
    purrr::map(
      function(wave_data) {

        survfit(
          Surv(Followup, 1 - Death) ~ 1,
          data = wave_data
        )
      }
    )
}

get_censoring_probability <- function(
    fit,
    times,
    left_limit = FALSE
) {

  index <- findInterval(
    times,
    fit$time,
    left.open = left_limit
  )

  c(1, fit$surv)[index + 1L]
}

calculate_bootstrap_weights <- function(
    outcomes,
    censoring_fits,
    population
) {

  tidyr::crossing(
    outcomes,
    Horizon = c(30, 90, 180)
  ) %>%
    mutate(

      Outcome_status = case_when(

        Death == 1 & Followup <= Horizon ~
          "Case",

        Followup > Horizon ~
          "Control",

        TRUE ~ "Censored"
      )

    ) %>%
    group_by(covid_wave) %>%
    group_modify(
      function(dat, key) {

        fit <- censoring_fits[[
          as.character(key$covid_wave)
        ]]

        dat %>%
          mutate(

            G_event = get_censoring_probability(
              fit,
              Followup,
              left_limit = TRUE
            ),

            G_horizon = get_censoring_probability(
              fit,
              Horizon
            ),

            IPCW = case_when(

              Outcome_status == "Case" ~
                1 / G_event,

              Outcome_status == "Control" ~
                1 / G_horizon,

              TRUE ~ 0
            )
          )
      }
    ) %>%
    ungroup() %>%
    mutate(
      Population = population
    )
}

# Weighted AUC with ties, Brier score and global calibration.
calculate_calibration_parameters <- function(dat) {

  dat <- dat %>%
    filter(IPCW > 0)

  intercept_model <- glm(
    Observed_binary ~ 1 +
      offset(Predicted_logit),

    data = dat,
    weights = IPCW,
    family = quasibinomial()
  )

  slope_model <- glm(
    Observed_binary ~ Predicted_logit,

    data = dat,
    weights = IPCW,
    family = quasibinomial()
  )

  tibble(
    Calibration_intercept =
      unname(coef(intercept_model)[1]),

    Calibration_slope =
      unname(coef(slope_model)[2]),

    Recalibration_intercept =
      unname(coef(slope_model)[1]),

    Intercept_converged =
      intercept_model$converged,

    Slope_converged =
      slope_model$converged
  )
}

revision_fast_auc <- function(risk, status, weight) {

  retained <-
    status %in% c("Case", "Control") &
    weight > 0

  risk <- risk[retained]
  status <- status[retained]
  weight <- weight[retained]

  order_index <- order(risk)

  risk <- risk[order_index]
  status <- status[order_index]
  weight <- weight[order_index]

  tie_group <- cumsum(
    c(TRUE, diff(risk) != 0)
  )

  grouped_weights <- rowsum(

    cbind(
      Case = weight * (status == "Case"),
      Control = weight * (status == "Control")
    ),

    group = tie_group,
    reorder = FALSE
  )

  cases <- grouped_weights[, "Case"]
  controls <- grouped_weights[, "Control"]

  stopifnot(
    sum(cases) > 0,
    sum(controls) > 0
  )

  lower_controls <- cumsum(controls) - controls

  sum(
    cases * (lower_controls + 0.5 * controls)
  ) / (sum(cases) * sum(controls))
}

revision_evaluate_metrics <- function(
    risk,
    weights,
    model_name,
    population
) {

  stopifnot(
    length(risk) == nrow(weights),
    all(is.finite(risk)),
    all(risk >= 0 & risk <= 1)
  )

  bind_rows(

    lapply(c(30, 90, 180), function(h) {

      index <- weights$Horizon == h

      dat <- tibble(
        Predicted_mortality = risk[index],
        Outcome_status = weights$Outcome_status[index],
        IPCW = weights$IPCW[index]
      ) %>%
        mutate(
          Observed_binary =
            as.numeric(Outcome_status == "Case"),

          Predicted_logit = qlogis(
            pmin(
              pmax(Predicted_mortality, 1e-8),
              1 - 1e-8
            )
          )
        )

      stopifnot(
        nrow(dat) == 11051
      )

      calibration <-
        calculate_calibration_parameters(dat)

      observed_risk <- mean(
        dat$IPCW * dat$Observed_binary
      )

      expected_risk <- mean(
        dat$Predicted_mortality
      )

      tibble(

        Population = population,
        Model = model_name,
        Horizon = h,

        AUC = revision_fast_auc(
          dat$Predicted_mortality,
          dat$Outcome_status,
          dat$IPCW
        ),

        Brier_score = mean(
          dat$IPCW *
            (
              dat$Observed_binary -
                dat$Predicted_mortality
            )^2
        ),

        OE_ratio = observed_risk / expected_risk,

        Calibration_difference_pp =
          100 * (observed_risk - expected_risk),

        Calibration_intercept =
          calibration$Calibration_intercept,

        Calibration_slope =
          calibration$Calibration_slope,

        QC_pass =
          calibration$Intercept_converged &&
          calibration$Slope_converged
      )
    })
  )
}

# Numerical diagnostics for each prediction horizon and full follow-up.
revision_horizon_diagnostics <- function(
    fit,
    model_name,
    iteration
) {

  beta <- coef(fit)
  SE <- sqrt(diag(vcov(fit)))

  periods <- c(
    "0-30 days",
    "31-90 days",
    "91-180 days",
    ">180 days"
  )

  horizons <- c(
    "30 days",
    "90 days",
    "180 days",
    "Full follow-up"
  )

  coefficient_period <- rep(
    "Shared",
    length(beta)
  )

  for (period in periods) {

    coefficient_period[
      grepl(
        period,
        names(beta),
        fixed = TRUE
      )
    ] <- period
  }

  stopifnot(
    all(
      !grepl(
        "time_period",
        names(beta),
        fixed = TRUE
      ) |
        coefficient_period != "Shared"
    ),
    all(is.finite(beta)),
    all(is.finite(SE))
  )

  bind_rows(

    lapply(seq_along(horizons), function(h) {

      retained <-
        coefficient_period == "Shared" |
        coefficient_period %in%
          periods[seq_len(h)]

      tibble(
        Bootstrap_iteration = iteration,
        Model = model_name,
        Horizon = horizons[h],
        N_coefficients = sum(retained),

        Maximum_absolute_coefficient =
          max(abs(beta[retained])),

        Maximum_SE =
          max(SE[retained]),

        Large_coefficient =
          any(abs(beta[retained]) > 50),

        Large_SE =
          any(SE[retained] > 20)
      )
    })
  )
}

# Fixed candidate specifications for the prediction analysis.
revision_model_terms <- c(

  Baseline = "",

  NLR_A = "NLR_linear",

  NLR_B = "NLR_s1 + NLR_s2 + NLR_s3",

  NLR_L = "NLR_log2",

  NLR_LS =
    "NLR_log_s1 + NLR_log_s2 + NLR_log_s3",

  ELR_C =
    paste(
      "ELR_s1:time_period",
      "ELR_s2:time_period",
      "ELR_s3:time_period",
      sep = " + "
    ),

  ELR_ZS =
    paste(
      "ELR_zero:time_period",
      "ELR_pos_s1:time_period",
      "ELR_pos_s2:time_period",
      "ELR_pos_s3:time_period",
      sep = " + "
    ),

  NPR_C =
    paste(
      "NPR_log_s1:time_period",
      "NPR_log_s2:time_period",
      "NPR_log_s3:time_period",
      sep = " + "
    ),

  NPR_D = "NPR_log2:time_period"
)

revision_fit_one <- function(dat, model_name) {

  base_formula <- paste(
    "Surv(tstart, tstop, event) ~",
    "sex + strata(covid_wave) +",
    "age_s1:time_period +",
    "age_s2:time_period +",
    "age_s3:time_period"
  )

  extra <- revision_model_terms[[model_name]]

  model_formula <- as.formula(
    if (nzchar(extra)) {
      paste(base_formula, extra, sep = " + ")
    } else {
      base_formula
    }
  )

  coxph(
    model_formula,
    data = dat,
    ties = "efron",
    control = coxph.control(
      iter.max = 100,
      eps = 1e-9
    ),
    x = TRUE,
    y = TRUE,
    model = FALSE
  )
}

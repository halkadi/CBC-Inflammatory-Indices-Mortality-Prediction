# 2. Preliminary associations, proportional hazards and functional forms

# Initial Cox models use hazard ratios per standard deviation of the original predictor.
adjustment_models <- list(M0 = character(0),
                          M1 = c("ns(age, df = 3)", "sex"),
                          M2 = c("ns(age, df = 3)", "sex", "covid_wave"))
lrt <- function(smaller, larger) {
  df <- attr(logLik(larger), "df") - attr(logLik(smaller), "df")
  statistic <- 2 * (as.numeric(logLik(larger)) - as.numeric(logLik(smaller)))
  tibble(LR = statistic, df = df, P = pchisq(max(0, statistic), df, lower.tail = FALSE))
}
preliminary <- lapply(all_predictors, function(v) {
  predictor <- paste0(v, "_z")
  fits <- lapply(adjustment_models, function(terms) {
    coxph(reformulate(c(predictor, terms), response = "Surv(survival_time, event)"),
          data = adjusted_data, x = TRUE)
  })
  estimates <- imap_dfr(fits, function(fit, m) {
    beta <- coef(fit)[[predictor]]
    se <- sqrt(vcov(fit)[predictor, predictor])
    tibble(Parameter = v, Category = category(v), Model = m, N = fit$n,
           Events = fit$nevent, HR = exp(beta), Lower_CI = exp(beta - qnorm(.975) * se),
           Upper_CI = exp(beta + qnorm(.975) * se),
           P_value = 2 * pnorm(abs(beta / se), lower.tail = FALSE),
           C_index = unname(summary(fit)$concordance[1]), AIC = AIC(fit))
  })
  spline_term <- paste0("ns(", predictor, ", df = 3)")
  spline_fit <- coxph(reformulate(c(spline_term, adjustment_models$M2),
                                  response = "Surv(survival_time, event)"),
                      data = adjusted_data, x = TRUE)
  ph <- tibble(Parameter = v,
               Linear_PH_unadjusted_P = cox.zph(fits$M0)$table[predictor, "p"],
               Linear_PH_adjusted_P = cox.zph(fits$M2)$table[predictor, "p"],
               Spline_PH_adjusted_P = cox.zph(spline_fit, terms = TRUE)$table[spline_term, "p"],
               Nonlinearity_P = lrt(fits$M2, spline_fit)$P,
               Delta_AIC = AIC(spline_fit) - AIC(fits$M2))
  list(estimates = estimates, ph = ph)
})
linear_associations <- bind_rows(lapply(preliminary, `[[`, "estimates")) %>%
  group_by(Model) %>% mutate(Adjusted_P = p.adjust(P_value, "BH")) %>% ungroup()
ph_assessment <- bind_rows(lapply(preliminary, `[[`, "ph")) %>%
  mutate(across(ends_with("_P"), ~ p.adjust(.x, "BH"), .names = "{.col}_BH"))
write_csv(linear_associations, "results/linear_cox_associations.csv")
write_csv(ph_assessment, "results/nonlinearity_and_PH.csv")
rm(preliminary)

# Baseline Cox model with wave-specific hazards and interval-specific age effects.
baseline_formula <- Surv(tstart, tstop, event) ~ age_s1:time_period +
  age_s2:time_period + age_s3:time_period + sex + strata(covid_wave)
baseline_M3b <- coxph(baseline_formula, data = split_data, x = TRUE, y = TRUE)
stopifnot(length(coef(baseline_M3b)) == 13L)
baseline_M3a <- coxph(Surv(tstart, tstop, event) ~ age_s1 + age_s2 + age_s3 +
                       sex + strata(covid_wave), data = split_data, x = TRUE, y = TRUE)
write_csv(lrt(baseline_M3a, baseline_M3b), "results/age_time_dependence.csv")
rm(baseline_M3a)

# Compare four candidate forms for each parameter using the same patient population.
# The NPR screen uses log2 NPR, as in the final corrected original analysis.
screen_one <- function(v) {
  dat <- split_data
  values <- adjusted_data[[v]]
  if (v == "NPR") {
    basis <- ns(log2(values), df = 3)
    dat$NPR_log2 <- log2(dat$NPR)
    mat <- predict(basis, newx = dat$NPR_log2)
    linear <- "NPR_log2"
    spline <- paste0("NPR_log_s", 1:3)
    tr <- "Log2"
    base <- Surv(tstart, tstop, event) ~ sex + strata(covid_wave) +
      age_s1:time_period + age_s2:time_period + age_s3:time_period
    control <- coxph.control(iter.max = 100, eps = 1e-9)
  } else {
    basis <- ns(values, df = 3)
    dat$marker_linear <- (dat[[v]] - mean(values)) / sd(values)
    mat <- predict(basis, newx = dat[[v]])
    linear <- "marker_linear"
    spline <- paste0("marker_s", 1:3)
    tr <- "Standardised original scale"
    base <- baseline_formula
    control <- coxph.control()
  }
  for (i in 1:3) dat[[spline[i]]] <- mat[, i]
  forms <- list(A = linear, B = paste(spline, collapse = " + "),
                C = paste(paste0(spline, ":time_period"), collapse = " + "),
                D = paste0(linear, ":time_period"))
  fits <- imap(forms, function(terms, name) {
    f <- update(base, paste(". ~ . +", terms))
    coxph(f, data = dat, x = TRUE, y = TRUE, ties = "efron",
          control = if (name == "D") coxph.control(iter.max = 100, eps = 1e-9) else control)
  })
  stopifnot(all(vapply(fits, function(f) f$n == 40225L && f$nevent == 1597L &&
                           all(is.finite(coef(f))), logical(1))))
  ll <- vapply(fits, function(f) as.numeric(logLik(f)), numeric(1))
  aic <- vapply(fits, AIC, numeric(1))
  tests <- tibble(Parameter = v, Category = category(v), Transformation = tr,
                  LL_A = ll["A"], LL_B = ll["B"], LL_C = ll["C"], LL_D = ll["D"],
                  AIC_A = aic["A"], AIC_B = aic["B"], AIC_C = aic["C"], AIC_D = aic["D"],
                  P_AB = lrt(fits$A, fits$B)$P, P_AD = lrt(fits$A, fits$D)$P,
                  P_BC = lrt(fits$B, fits$C)$P, P_DC = lrt(fits$D, fits$C)$P,
                  QC_pass = TRUE)
  # Only coefficients, covariance and spline basis are required for HR contrasts.
  compact <- lapply(fits[c("A", "B", "C")], function(f) {
    f$x <- NULL; f$y <- NULL; f
  })
  list(tests = tests, models = c(compact, list(basis = basis)))
}

screen <- lapply(all_predictors, screen_one)
names(screen) <- all_predictors
time_models_final <- lapply(screen, `[[`, "models")
final_model_comparison <- bind_rows(lapply(screen, `[[`, "tests")) %>%
  mutate(across(c(P_AB, P_AD, P_BC, P_DC), ~ p.adjust(.x, "BH"),
                .names = "Adjusted_{.col}"),
         Selected_model = case_when(
           Adjusted_P_BC < .05 & AIC_C < AIC_B & AIC_C < AIC_A ~ "C",
           Adjusted_P_AB < .05 & AIC_B < AIC_A ~ "B",
           TRUE ~ "A"),
         Selected_AIC = case_when(Selected_model == "C" ~ AIC_C,
                                  Selected_model == "B" ~ AIC_B, TRUE ~ AIC_A),
         AIC_improvement_vs_baseline = AIC(baseline_M3b) - Selected_AIC)
write_csv(final_model_comparison, "results/functional_form_assessment.csv")
aic_comparison <- final_model_comparison %>%
  select(Parameter, AIC_A, AIC_B, AIC_C, AIC_D) %>%
  pivot_longer(-Parameter, names_to = "Model", names_prefix = "AIC_", values_to = "AIC") %>%
  group_by(Parameter) %>%
  mutate(Minimum_AIC = min(AIC), Delta_AIC = AIC - Minimum_AIC,
         Within_2_AIC = Delta_AIC <= 2) %>% ungroup()
write_csv(aic_comparison, "results/four_model_AIC_comparison.csv")
print(count(filter(aic_comparison, Delta_AIC == 0), Model))
rm(screen)

# Plotting ranges are defined at the patient level; the median is the HR reference.
marker_plot_ranges <- map_dfr(all_predictors, function(v) {
  values <- adjusted_data[[v]]
  tibble(Parameter = v, P01 = quantile(values, .01, names = FALSE),
         Median = median(values), P99 = quantile(values, .99, names = FALSE))
})

predict_selected_marker <- function(
    parameter,
    n_points = 200
) {

  # 1. Identify selected model

  info <- final_model_comparison %>%
    filter(Parameter == parameter)

  stopifnot(nrow(info) == 1)

  selected <- as.character(info$Selected_model)

  transformation <- as.character(
    info$Transformation
  )

  stopifnot(selected %in% c("B", "C"))

  obj <- time_models_final[[parameter]]

  fit <- obj[[selected]]

  basis <- obj$basis

  # 2. Obtain plotting range

  ranges <- marker_plot_ranges %>%
    filter(Parameter == parameter)

  reference <- ranges$Median

  x_values <- sort(unique(c(
    seq(
      ranges$P01,
      ranges$P99,
      length.out = n_points
    ),
    reference
  )))

  # 3. Apply the original transformation

  if (transformation == "Log2") {

    stopifnot(
      all(x_values > 0),
      reference > 0
    )

    x_model <- log2(x_values)

    ref_model <- log2(reference)

  } else {

    x_model <- x_values

    ref_model <- reference
  }

  # 4. Reconstruct the original spline basis

  B_x <- predict(
    basis,
    newx = x_model
  )

  B_ref <- predict(
    basis,
    newx = ref_model
  )

  # 5. Calculate spline contrasts

  D <- sweep(
    B_x,
    MARGIN = 2,
    STATS = as.numeric(B_ref),
    FUN = "-"
  )

  # 6. Identify follow-up periods

  periods <- if (selected == "B") {

    "All follow-up"

  } else {

    levels(split_data$time_period)
  }

  # 7. Extract model coefficients

  beta <- coef(fit)

  V <- vcov(fit)

  coef_names <- names(beta)

  prefix <- if (parameter == "NPR") {

    "NPR_log_s"

  } else {

    "marker_s"
  }

  spline_names <- paste0(
    prefix,
    seq_len(ncol(D))
  )

  # 8. Generate period-specific estimates

  purrr::map_dfr(periods, function(period) {

    if (selected == "B") {

      required_names <- spline_names

    } else {

      required_names <- vapply(
        spline_names,
        function(s) {

          candidates <- c(
            paste0(
              "time_period",
              period,
              ":",
              s
            ),
            paste0(
              s,
              ":time_period",
              period
            )
          )

          matched <- intersect(
            candidates,
            coef_names
          )

          if (length(matched) != 1) {

            stop(
              paste(
                "Coefficient matching failed:",
                parameter,
                period,
                s
              )
            )
          }

          matched
        },
        character(1)
      )
    }

    # 9. Verify coefficient matching

    stopifnot(
      all(required_names %in% coef_names)
    )

    beta_marker <- beta[required_names]

    V_marker <- V[
      required_names,
      required_names,
      drop = FALSE
    ]

    stopifnot(
      all(is.finite(beta_marker)),
      all(is.finite(V_marker))
    )

    # 10. Calculate log hazard ratios

    log_HR <- as.vector(
      D %*% beta_marker
    )

    # 11. Calculate standard errors

    variance <- rowSums(
      (D %*% V_marker) * D
    )

    if (any(variance < -1e-8)) {

      stop(
        paste(
          "Invalid contrast variance:",
          parameter,
          period
        )
      )
    }

    SE <- sqrt(pmax(variance, 0))

    # 12. Calculate HR and 95% CI

    tibble(
      Parameter = parameter,
      Selected_model = selected,
      Transformation = transformation,
      Time_period = period,
      Value = x_values,
      Reference = reference,
      Log_HR = log_HR,
      SE = SE,
      HR = exp(log_HR),
      Lower_CI = exp(log_HR - 1.96 * SE),
      Upper_CI = exp(log_HR + 1.96 * SE)
    )
  })
}

# Hazard ratios and pointwise confidence intervals for selected models.
# In the original analysis all 31 selected specifications were B or C.
stopifnot(all(final_model_comparison$Selected_model %in% c("B", "C")))
association_curves <- map_dfr(all_predictors, predict_selected_marker)
write_csv(association_curves, "results/adjusted_hazard_ratio_curves.csv")

# Release association model objects before resampling.
rm(time_models_final, baseline_M3b)
invisible(gc())

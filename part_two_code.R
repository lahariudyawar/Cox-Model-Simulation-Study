required_packages <- c(
  "survival",
  "randomForestSRC",
  "pec"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    paste0(
      "Install the following missing package(s) first: ",
      paste(missing_packages, collapse = ", ")
    )
  )
}

library(survival)
library(randomForestSRC)
library(pec)

# Limit RSF/OpenMP execution to one thread for reproducibility.
Sys.setenv(OMP_NUM_THREADS = "1")
options(stringsAsFactors = FALSE, scipen = 999)

package_information <- data.frame(
  Package = required_packages,
  Version = vapply(
    required_packages,
    function(package_name) {
      as.character(packageVersion(package_name))
    },
    character(1)
  )
)

cat("\nPACKAGE VERSIONS\n")
print(package_information, row.names = FALSE)



#Reproducibility and simulation setting 
RNGkind(
  kind = "Mersenne-Twister",
  normal.kind = "Inversion",
  sample.kind = "Rejection"
)

scenario1_seed <- 20260926
scenario2_seed <- 20260927

n_train <- 500
n_test <- 500
n_iterations <- 100
censoring_targets <- c(0.20, 0.30)
number_of_trees <- 500
evaluation_times <- c(1, 3, 5)

# Brier-score curves are evaluated every 0.25 years from 0 to 5.
brier_grid <- seq(
  from = 0,
  to = 5,
  by = 0.25
)

simulation_settings <- data.frame(
  Setting = c(
    "Scenario 1 seed",
    "Scenario 2 seed",
    "Training sample size per iteration",
    "Test sample size per iteration",
    "Iterations per scenario/censoring condition",
    "Total iterations",
    "Censoring targets",
    "RSF trees",
    "Brier-score horizons",
    "IBS interval"
  ),
  Value = c(
    scenario1_seed,
    scenario2_seed,
    n_train,
    n_test,
    n_iterations,
    2 * length(censoring_targets) * n_iterations,
    "20% and 30%",
    number_of_trees,
    "1, 3 and 5 years",
    "0 to 5 years"
  )
)

cat("\nSIMULATION SETTINGS\n")
print(simulation_settings, row.names = FALSE)


#Calibrate the exponential censoring distribution

find_censoring_rate <- function(
    true_event_time,
    censoring_target
) {
  objective_function <- function(lambda) {
    mean(
      1 - exp(-lambda * true_event_time)
    ) - censoring_target
  }

  lower_limit <- 0
  upper_limit <- 1 / median(true_event_time)

  while (objective_function(upper_limit) < 0) {
    upper_limit <- upper_limit * 2
  }

  uniroot(
    objective_function,
    interval = c(lower_limit, upper_limit)
  )$root
}


#Generate one simulated data set 
simulate_dataset <- function(
    n,
    censoring_target,
    scenario
) {
  # Predictor distributions used in both scenarios.
  age <- rnorm(n, mean = 50, sd = 10)
  bili <- rlnorm(n, meanlog = 1, sdlog = 0.5)
  albumin <- rnorm(n, mean = 3.5, sd = 0.5)
  protime <- rnorm(n, mean = 11, sd = 1)

  edema_numeric <- sample(
    c(0, 1),
    size = n,
    replace = TRUE,
    prob = c(0.80, 0.20)
  )

  if (scenario == 1) {
    # Scenario 1: linear, additive proportional-hazards effects.
    linear_predictor <- (
      0.03 * (age - 50) +
        0.50 * (bili - exp(1)) -
        0.80 * (albumin - 3.5) +
        0.40 * edema_numeric +
        0.20 * (protime - 11)
    )

  } else if (scenario == 2) {
    # Scenario 2: nonlinear effects and interactions.
    age_z <- (age - 50) / 10
    log_bili_z <- (log(bili) - 1) / 0.5
    albumin_c <- albumin - 3.5
    protime_c <- protime - 11

    linear_predictor <- (
      0.25 * age_z +
        0.25 * (age_z^2 - 1) +
        0.45 * log_bili_z +
        0.30 * (log_bili_z^2 - 1) -
        0.80 * albumin_c +
        0.40 * edema_numeric +
        0.18 * protime_c +
        0.55 * edema_numeric * log_bili_z +
        0.25 * age_z * protime_c
    )

  } else {
    stop("scenario must be 1 or 2")
  }

  # Weibull proportional-hazards event-time mechanism.
  weibull_shape <- 1.5
  baseline_scale <- 5

  true_event_time <- baseline_scale * (
    -log(runif(n)) / exp(linear_predictor)
  )^(1 / weibull_shape)

  # Independent exponential censoring.
  censoring_rate <- find_censoring_rate(
    true_event_time = true_event_time,
    censoring_target = censoring_target
  )

  censoring_time <- rexp(
    n,
    rate = censoring_rate
  )

  status <- as.integer(
    true_event_time <= censoring_time
  )

  observed_time <- pmin(
    true_event_time,
    censoring_time
  )

  data.frame(
    time = observed_time,
    status = status,
    age = age,
    bili = bili,
    albumin = albumin,
    edema = factor(
      edema_numeric,
      levels = c(0, 1),
      labels = c("No", "Yes")
    ),
    protime = protime
  )
}


#performance measure helpers

calculate_test_cindex <- function(
    test_data,
    predicted_risk
) {
  result <- survival::concordance(
    Surv(time, status) ~ predicted_risk,
    data = test_data,
    reverse = TRUE
  )

  as.numeric(result$concordance)
}


extract_pec_curve <- function(
    pec_object,
    model_name
) {
  prediction_error <- pec_object$AppErr

  if (is.list(prediction_error)) {
    return(
      as.numeric(prediction_error[[model_name]])
    )
  }

  if (
    is.matrix(prediction_error) ||
      is.data.frame(prediction_error)
  ) {
    if (model_name %in% rownames(prediction_error)) {
      return(
        as.numeric(prediction_error[model_name, ])
      )
    }

    if (model_name %in% colnames(prediction_error)) {
      return(
        as.numeric(prediction_error[, model_name])
      )
    }
  }

  stop(
    paste("Could not extract Brier scores for", model_name)
  )
}


extract_value_at_time <- function(
    times,
    values,
    target_time
) {
  time_index <- which.min(
    abs(times - target_time)
  )

  as.numeric(values[time_index])
}


calculate_ibs <- function(
    times,
    brier_values,
    maximum_time = 5
) {
  use_rows <- (
    times >= 0 &
      times <= maximum_time &
      is.finite(times) &
      is.finite(brier_values)
  )

  integration_times <- times[use_rows]
  integration_values <- brier_values[use_rows]

  ordering <- order(integration_times)
  integration_times <- integration_times[ordering]
  integration_values <- integration_values[ordering]

  if (length(integration_times) < 2) {
    return(NA_real_)
  }

  integral <- sum(
    diff(integration_times) *
      (
        head(integration_values, -1) +
          tail(integration_values, -1)
      ) / 2
  )

  integral / maximum_time
}


#run one complete scenario 
run_one_scenario <- function(
    scenario_number,
    scenario_name,
    scenario_seed
) {
  set.seed(scenario_seed)

  total_runs <- length(censoring_targets) * n_iterations

  scenario_results <- data.frame(
    Scenario = rep(scenario_name, total_runs),
    Target_censoring = numeric(total_runs),
    Iteration = integer(total_runs),
    Training_censoring = numeric(total_runs),
    Test_censoring = numeric(total_runs),
    Cox_C_index = numeric(total_runs),
    RSF_C_index = numeric(total_runs),
    Cox_Brier_1_year = numeric(total_runs),
    RSF_Brier_1_year = numeric(total_runs),
    Cox_Brier_3_years = numeric(total_runs),
    RSF_Brier_3_years = numeric(total_runs),
    Cox_Brier_5_years = numeric(total_runs),
    RSF_Brier_5_years = numeric(total_runs),
    Cox_IBS_0_to_5_years = numeric(total_runs),
    RSF_IBS_0_to_5_years = numeric(total_runs)
  )

  result_row <- 0

  cat(
    "\nStarting ",
    scenario_name,
    "\n",
    sep = ""
  )

  progress_bar <- txtProgressBar(
    min = 0,
    max = total_runs,
    style = 3
  )

  for (censoring_target in censoring_targets) {
    for (iteration_number in seq_len(n_iterations)) {
      result_row <- result_row + 1

      # Independent training and test samples.
      training_data <- simulate_dataset(
        n = n_train,
        censoring_target = censoring_target,
        scenario = scenario_number
      )

      test_data <- simulate_dataset(
        n = n_test,
        censoring_target = censoring_target,
        scenario = scenario_number
      )

      # The same linear-main-effects Cox specification is used
      # in both scenarios. It is deliberately misspecified in
      # Scenario 2 because nonlinear and interaction terms are
      # omitted from the fitted model.
      cox_fit <- coxph(
        Surv(time, status) ~
          age +
          bili +
          albumin +
          edema +
          protime,
        data = training_data,
        x = TRUE,
        y = TRUE,
        model = TRUE
      )

      rsf_fit <- rfsrc(
        Surv(time, status) ~
          age +
          bili +
          albumin +
          edema +
          protime,
        data = training_data,
        ntree = number_of_trees,
        splitrule = "logrank",
        importance = "none",
        forest = TRUE,
        na.action = "na.omit",
        nthread = 1
      )

      # Test-set risk scores and C-indices.
      cox_test_risk <- as.numeric(
        predict(
          cox_fit,
          newdata = test_data,
          type = "lp"
        )
      )

      rsf_test_prediction <- predict(
        rsf_fit,
        newdata = test_data,
        na.action = "na.omit"
      )

      rsf_test_risk <- as.numeric(
        rsf_test_prediction$predicted
      )

      cox_test_cindex <- calculate_test_cindex(
        test_data = test_data,
        predicted_risk = cox_test_risk
      )

      rsf_test_cindex <- calculate_test_cindex(
        test_data = test_data,
        predicted_risk = rsf_test_risk
      )

      # IPCW Brier-score curves in the independent test sample.
      prediction_error <- pec::pec(
        object = list(
          Cox = cox_fit,
          RSF = rsf_fit
        ),
        formula = Surv(time, status) ~ 1,
        data = test_data,
        times = brier_grid,
        exact = FALSE,
        cens.model = "marginal",
        splitMethod = "none",
        verbose = FALSE
      )

      pec_times <- prediction_error$time

      cox_brier_curve <- extract_pec_curve(
        pec_object = prediction_error,
        model_name = "Cox"
      )

      rsf_brier_curve <- extract_pec_curve(
        pec_object = prediction_error,
        model_name = "RSF"
      )

      scenario_results[result_row, ] <- data.frame(
        Scenario = scenario_name,
        Target_censoring = censoring_target,
        Iteration = iteration_number,
        Training_censoring = mean(training_data$status == 0),
        Test_censoring = mean(test_data$status == 0),
        Cox_C_index = cox_test_cindex,
        RSF_C_index = rsf_test_cindex,
        Cox_Brier_1_year = extract_value_at_time(
          pec_times,
          cox_brier_curve,
          1
        ),
        RSF_Brier_1_year = extract_value_at_time(
          pec_times,
          rsf_brier_curve,
          1
        ),
        Cox_Brier_3_years = extract_value_at_time(
          pec_times,
          cox_brier_curve,
          3
        ),
        RSF_Brier_3_years = extract_value_at_time(
          pec_times,
          rsf_brier_curve,
          3
        ),
        Cox_Brier_5_years = extract_value_at_time(
          pec_times,
          cox_brier_curve,
          5
        ),
        RSF_Brier_5_years = extract_value_at_time(
          pec_times,
          rsf_brier_curve,
          5
        ),
        Cox_IBS_0_to_5_years = calculate_ibs(
          pec_times,
          cox_brier_curve,
          maximum_time = 5
        ),
        RSF_IBS_0_to_5_years = calculate_ibs(
          pec_times,
          rsf_brier_curve,
          maximum_time = 5
        )
      )

      setTxtProgressBar(
        progress_bar,
        result_row
      )
    }
  }

  close(progress_bar)
  cat("\n", scenario_name, " completed.\n", sep = "")

  scenario_results
}

#run both scenarios 
scenario1_results <- run_one_scenario(
  scenario_number = 1,
  scenario_name = "Scenario 1: Linear PH",
  scenario_seed = scenario1_seed
)

scenario2_results <- run_one_scenario(
  scenario_number = 2,
  scenario_name = "Scenario 2: Nonlinear and interactions",
  scenario_seed = scenario2_seed
)

simulation_results <- rbind(
  scenario1_results,
  scenario2_results
)



#helper for means and Monte Carlo confidence interval
summarise_values <- function(values) {
  values <- values[is.finite(values)]
  number_available <- length(values)
  value_mean <- mean(values)
  value_sd <- sd(values)
  value_se <- value_sd / sqrt(number_available)
  critical_value <- qt(
    0.975,
    df = number_available - 1
  )

  c(
    Mean = value_mean,
    SD = value_sd,
    SE = value_se,
    Lower_95_CI = value_mean - critical_value * value_se,
    Upper_95_CI = value_mean + critical_value * value_se,
    Iterations = number_available
  )
}



#censoring summary 

scenario_names <- c(
  "Scenario 1: Linear PH",
  "Scenario 2: Nonlinear and interactions"
)

censoring_rows <- list()
censoring_index <- 0

for (scenario_name in scenario_names) {
  for (censoring_target in censoring_targets) {
    censoring_index <- censoring_index + 1

    selected_rows <- simulation_results[
      simulation_results$Scenario == scenario_name &
        simulation_results$Target_censoring == censoring_target,
      ,
      drop = FALSE
    ]

    censoring_rows[[censoring_index]] <- data.frame(
      Scenario = scenario_name,
      Target = paste0(censoring_target * 100, "%"),
      Mean_training_censoring = mean(
        selected_rows$Training_censoring
      ),
      SD_training_censoring = sd(
        selected_rows$Training_censoring
      ),
      Mean_test_censoring = mean(
        selected_rows$Test_censoring
      ),
      SD_test_censoring = sd(
        selected_rows$Test_censoring
      )
    )
  }
}

achieved_censoring_summary <- do.call(
  rbind,
  censoring_rows
)

numeric_censoring_columns <- setdiff(
  names(achieved_censoring_summary),
  c("Scenario", "Target")
)

achieved_censoring_summary[
  numeric_censoring_columns
] <- lapply(
  achieved_censoring_summary[numeric_censoring_columns],
  round,
  digits = 4
)

rownames(achieved_censoring_summary) <- NULL


# time specific brier score summary
# This table supports the Scenario 2 statement concerning
# prediction error at 1, 3 and 5 years.
brier_mapping <- data.frame(
  Horizon = c("1 year", "3 years", "5 years"),
  Cox_column = c(
    "Cox_Brier_1_year",
    "Cox_Brier_3_years",
    "Cox_Brier_5_years"
  ),
  RSF_column = c(
    "RSF_Brier_1_year",
    "RSF_Brier_3_years",
    "RSF_Brier_5_years"
  ),
  stringsAsFactors = FALSE
)

brier_rows <- list()
brier_index <- 0

for (scenario_name in scenario_names) {
  for (censoring_target in censoring_targets) {
    selected_rows <- simulation_results[
      simulation_results$Scenario == scenario_name &
        simulation_results$Target_censoring == censoring_target,
      ,
      drop = FALSE
    ]

    for (horizon_index in seq_len(nrow(brier_mapping))) {
      brier_index <- brier_index + 1

      cox_values <- selected_rows[[
        brier_mapping$Cox_column[horizon_index]
      ]]

      rsf_values <- selected_rows[[
        brier_mapping$RSF_column[horizon_index]
      ]]

      brier_rows[[brier_index]] <- data.frame(
        Scenario = scenario_name,
        Censoring = paste0(censoring_target * 100, "%"),
        Horizon = brier_mapping$Horizon[horizon_index],
        Cox_mean = mean(cox_values, na.rm = TRUE),
        RSF_mean = mean(rsf_values, na.rm = TRUE),
        Cox_minus_RSF = mean(
          cox_values - rsf_values,
          na.rm = TRUE
        )
      )
    }
  }
}

time_specific_brier_summary <- do.call(
  rbind,
  brier_rows
)

numeric_brier_columns <- c(
  "Cox_mean",
  "RSF_mean",
  "Cox_minus_RSF"
)

time_specific_brier_summary[
  numeric_brier_columns
] <- lapply(
  time_specific_brier_summary[numeric_brier_columns],
  round,
  digits = 4
)

rownames(time_specific_brier_summary) <- NULL



# Mean performance and paired Cox-minus-RSF differences.

table4_mapping <- data.frame(
  Metric = c("C-index", "IBS, 0-5 years"),
  Cox_column = c(
    "Cox_C_index",
    "Cox_IBS_0_to_5_years"
  ),
  RSF_column = c(
    "RSF_C_index",
    "RSF_IBS_0_to_5_years"
  ),
  stringsAsFactors = FALSE
)

table4_rows <- list()
table4_index <- 0

for (scenario_name in scenario_names) {
  for (censoring_target in censoring_targets) {
    selected_rows <- simulation_results[
      simulation_results$Scenario == scenario_name &
        simulation_results$Target_censoring == censoring_target,
      ,
      drop = FALSE
    ]

    for (metric_index in seq_len(nrow(table4_mapping))) {
      table4_index <- table4_index + 1

      cox_values <- selected_rows[[
        table4_mapping$Cox_column[metric_index]
      ]]

      rsf_values <- selected_rows[[
        table4_mapping$RSF_column[metric_index]
      ]]

      paired_difference <- cox_values - rsf_values
      difference_summary <- summarise_values(
        paired_difference
      )

      metric_name <- table4_mapping$Metric[metric_index]
      favoured_model <- if (metric_name == "C-index") {
        if (difference_summary["Mean"] > 0) "Cox" else "RSF"
      } else {
        if (difference_summary["Mean"] < 0) "Cox" else "RSF"
      }

      table4_rows[[table4_index]] <- data.frame(
        Scenario = if (
          scenario_name == scenario_names[1]
        ) {
          "Linear PH"
        } else {
          "Nonlinear and interaction"
        },
        Censoring = paste0(censoring_target * 100, "%"),
        Metric = metric_name,
        Cox_mean = mean(cox_values, na.rm = TRUE),
        RSF_mean = mean(rsf_values, na.rm = TRUE),
        Mean_Cox_minus_RSF = unname(
          difference_summary["Mean"]
        ),
        Lower_95_MC_CI = unname(
          difference_summary["Lower_95_CI"]
        ),
        Upper_95_MC_CI = unname(
          difference_summary["Upper_95_CI"]
        ),
        Favoured_model = favoured_model,
        stringsAsFactors = FALSE
      )
    }
  }
}

simulation_table4 <- do.call(
  rbind,
  table4_rows
)

table4_numeric_columns <- c(
  "Cox_mean",
  "RSF_mean",
  "Mean_Cox_minus_RSF",
  "Lower_95_MC_CI",
  "Upper_95_MC_CI"
)

simulation_table4[
  table4_numeric_columns
] <- lapply(
  simulation_table4[table4_numeric_columns],
  round,
  digits = 4
)

simulation_table4$Difference_with_95_MC_CI <- sprintf(
  "%.4f (%.4f to %.4f)",
  simulation_table4$Mean_Cox_minus_RSF,
  simulation_table4$Lower_95_MC_CI,
  simulation_table4$Upper_95_MC_CI
)

simulation_table4_display <- simulation_table4[
  ,
  c(
    "Scenario",
    "Censoring",
    "Metric",
    "Cox_mean",
    "RSF_mean",
    "Difference_with_95_MC_CI",
    "Favoured_model"
  )
]

names(simulation_table4_display) <- c(
  "Scenario",
  "Censoring",
  "Metric",
  "Cox_mean",
  "RSF_mean",
  "Cox_minus_RSF_difference_95_MC_CI",
  "Favoured_model"
)

rownames(simulation_table4_display) <- NULL



# final console tables


cat(
  "\n\n====================================================\n",
  "ACHIEVED CENSORING SUMMARY\n",
  "====================================================\n",
  sep = ""
)
print(achieved_censoring_summary, row.names = FALSE)

cat(
  "\n\n====================================================\n",
  "TIME-SPECIFIC BRIER-SCORE SUMMARY\n",
  "Lower values indicate better prediction.\n",
  "====================================================\n",
  sep = ""
)
print(time_specific_brier_summary, row.names = FALSE)

cat(
  "\n\n====================================================\n",
  "MANUSCRIPT TABLE 4\n",
  "C-index: a positive Cox-minus-RSF difference favours Cox.\n",
  "IBS: a negative Cox-minus-RSF difference favours Cox.\n",
  "====================================================\n",
  sep = ""
)
print(simulation_table4_display, row.names = FALSE)


#figure

figure_conditions <- data.frame(
  Scenario = rep(scenario_names, each = 2),
  Target_censoring = rep(censoring_targets, times = 2),
  Label = c(
    "S1\n20%",
    "S1\n30%",
    "S2\n20%",
    "S2\n30%"
  ),
  stringsAsFactors = FALSE
)

build_figure_summary <- function(
    cox_column,
    rsf_column
) {
  output_rows <- list()

  for (condition_index in seq_len(nrow(figure_conditions))) {
    condition <- figure_conditions[condition_index, ]

    selected_rows <- simulation_results[
      simulation_results$Scenario == condition$Scenario &
        simulation_results$Target_censoring ==
          condition$Target_censoring,
      ,
      drop = FALSE
    ]

    cox_summary <- summarise_values(
      selected_rows[[cox_column]]
    )

    rsf_summary <- summarise_values(
      selected_rows[[rsf_column]]
    )

    output_rows[[condition_index]] <- data.frame(
      Label = condition$Label,
      Cox_mean = unname(cox_summary["Mean"]),
      Cox_lower = unname(cox_summary["Lower_95_CI"]),
      Cox_upper = unname(cox_summary["Upper_95_CI"]),
      RSF_mean = unname(rsf_summary["Mean"]),
      RSF_lower = unname(rsf_summary["Lower_95_CI"]),
      RSF_upper = unname(rsf_summary["Upper_95_CI"])
    )
  }

  do.call(rbind, output_rows)
}

cindex_figure_data <- build_figure_summary(
  cox_column = "Cox_C_index",
  rsf_column = "RSF_C_index"
)

ibs_figure_data <- build_figure_summary(
  cox_column = "Cox_IBS_0_to_5_years",
  rsf_column = "RSF_IBS_0_to_5_years"
)

plot_colours <- c(
  Cox = "#0072B2",
  RSF = "#D55E00"
)

draw_grouped_panel <- function(
    figure_data,
    panel_title,
    y_axis_label,
    y_limits,
    legend_position = NULL
) {
  mean_matrix <- rbind(
    Cox = figure_data$Cox_mean,
    RSF = figure_data$RSF_mean
  )

  lower_matrix <- rbind(
    Cox = figure_data$Cox_lower,
    RSF = figure_data$RSF_lower
  )

  upper_matrix <- rbind(
    Cox = figure_data$Cox_upper,
    RSF = figure_data$RSF_upper
  )

  bar_positions <- barplot(
    mean_matrix,
    beside = TRUE,
    axisnames = FALSE,
    # Clip bars at the plotting region so they cannot cover labels.
    xpd = FALSE,
    col = plot_colours,
    border = NA,
    ylim = y_limits,
    ylab = y_axis_label,
    main = panel_title,
    cex.names = 0.9,
    cex.axis = 0.9,
    cex.lab = 0.9
  )

  # Place both lines of each group label in the bottom margin.
  mtext(
    text = figure_data$Label,
    side = 1,
    at = colMeans(bar_positions),
    line = 1.5,
    cex = 0.9
  )

  abline(
    h = pretty(y_limits),
    col = "grey90",
    lwd = 0.8
  )

  arrows(
    x0 = bar_positions,
    y0 = lower_matrix,
    x1 = bar_positions,
    y1 = upper_matrix,
    angle = 90,
    code = 3,
    length = 0.035,
    lwd = 0.8
  )

  text(
    x = bar_positions,
    y = upper_matrix + 0.015 * diff(y_limits),
    labels = formatC(
      mean_matrix,
      format = "f",
      digits = 4
    ),
    cex = 0.68
  )

  if (!is.null(legend_position)) {
    legend(
      legend_position,
      legend = c("Cox", "RSF"),
      fill = plot_colours,
      border = NA,
      bty = "n",
      cex = 0.85
    )
  }
}

old_graphical_parameters <- par(no.readonly = TRUE)

par(
  mfrow = c(1, 2),
  mar = c(4.6, 4.6, 3.2, 1.0),
  oma = c(0, 0, 0, 0)
)

draw_grouped_panel(
  figure_data = cindex_figure_data,
  panel_title = "Discrimination",
  y_axis_label = "Mean test-set C-index",
  y_limits = c(0.64, 0.75),
  legend_position = "topright"
)

draw_grouped_panel(
  figure_data = ibs_figure_data,
  panel_title = "Overall prediction error",
  y_axis_label = "Mean test-set IBS, 0-5 years",
  y_limits = c(0.14, 0.161),
  legend_position = "topright"
)

par(old_graphical_parameters)




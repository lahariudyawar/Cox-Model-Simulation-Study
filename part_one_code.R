library(survival)
library(randomForestSRC)
library(pec)

options(width = 120)
analysis_seed <- 20260925

#data preparation
data(pbc, package = "survival")
pbc_trial <- subset(pbc, !is.na(trt))
pbc_trial$status2 <- ifelse(pbc_trial$status == 2, 1, 0)
pbc_trial$edema <- factor(
  pbc_trial$edema,
  levels = c(0, 0.5, 1),
  labels = c("None", "Mild", "Severe")
)
pbc_trial$age10 <- pbc_trial$age / 10
pbc_trial$log2_bili <- log2(pbc_trial$bili)

required_variables <- c(
  "time", "status2", "age", "age10", "bili",
  "log2_bili", "albumin", "edema", "protime"
)

pbc_trial_clean <- pbc_trial[
  complete.cases(pbc_trial[, required_variables]),
  required_variables
]
pbc_trial_clean <- droplevels(pbc_trial_clean)

cat("Participants:", nrow(pbc_trial_clean), "\n")
cat("Deaths:", sum(pbc_trial_clean$status2 == 1), "\n")
cat("Censored:", sum(pbc_trial_clean$status2 == 0), "\n")


# table1. participants characteristics

median_iqr <- function(x, digits = 2, comma = FALSE) {
  z <- c(median(x), quantile(x, c(0.25, 0.75)))
  if (comma) {
    z <- formatC(z, format = "f", digits = digits, big.mark = ",")
  } else {
    z <- sprintf(paste0("%.", digits, "f"), z)
  }
  paste0(z[1], " (", z[2], "-", z[3], ")")
}

n_percent <- function(n, total) {
  sprintf("%d (%.1f%%)", n, 100 * n / total)
}

n <- nrow(pbc_trial_clean)

table1 <- data.frame(
  Characteristic = c(
    "Participants", "Deaths", "Alive at recorded follow-up",
    "Liver transplantation", "Observed time, days", "Age, years",
    "Bilirubin, mg/dL", "Albumin, g/dL",
    "Prothrombin time, seconds", "No edema", "Mild edema",
    "Severe edema"
  ),
  Summary = c(
    n,
    n_percent(sum(pbc_trial$status == 2), n),
    n_percent(sum(pbc_trial$status == 0), n),
    n_percent(sum(pbc_trial$status == 1), n),
    median_iqr(pbc_trial_clean$time, 0, TRUE),
    median_iqr(pbc_trial_clean$age, 2),
    median_iqr(pbc_trial_clean$bili, 2),
    median_iqr(pbc_trial_clean$albumin, 2),
    median_iqr(pbc_trial_clean$protime, 2),
    n_percent(sum(pbc_trial_clean$edema == "None"), n),
    n_percent(sum(pbc_trial_clean$edema == "Mild"), n),
    n_percent(sum(pbc_trial_clean$edema == "Severe"), n)
  ),
  row.names = NULL
)

cat("\nTABLE 1. CHARACTERISTICS OF THE PBC DATASET\n")
print(table1, row.names = FALSE)


#cox-proportional hazard model
# Raw bilirubin model used only for the specification check in Methods.
cox_raw_bili <- coxph(
  Surv(time, status2) ~ age10 + bili + albumin + edema + protime,
  data = pbc_trial_clean,
  x = TRUE, y = TRUE, model = TRUE
)
ph_raw_bili <- cox.zph(cox_raw_bili, transform = "km", terms = TRUE)

# Primary model reported in the Results.
cox_model <- coxph(
  Surv(time, status2) ~ age10 + log2_bili + albumin + edema + protime,
  data = pbc_trial_clean,
  x = TRUE, y = TRUE, model = TRUE
)
cox_summary <- summary(cox_model)

cat("\nPRIMARY COX MODEL\n")
print(cox_summary)

cat("\nAPPARENT HARRELL C-INDEX\n")
print(cox_summary$concordance)


#adjusted hazard ratios
hr <- cox_summary$conf.int
p_value <- cox_summary$coefficients[, "Pr(>|z|)"]

table2_numeric <- data.frame(
  Predictor = c(
    "Age, per 10-year increase", "Bilirubin, per doubling",
    "Albumin, per 1-g/dL increase", "Mild edema versus none",
    "Severe edema versus none",
    "Prothrombin time, per 1-second increase"
  ),
  HR = hr[, "exp(coef)"],
  Lower = hr[, "lower .95"],
  Upper = hr[, "upper .95"],
  P = p_value,
  row.names = NULL
)

table2 <- data.frame(
  Predictor = table2_numeric$Predictor,
  `Adjusted HR` = sprintf("%.3f", table2_numeric$HR),
  `95% CI` = paste0(
    sprintf("%.3f", table2_numeric$Lower), "-",
    sprintf("%.3f", table2_numeric$Upper)
  ),
  `p-value` = ifelse(
    table2_numeric$P < 0.001,
    "<0.001",
    sprintf("%.3f", table2_numeric$P)
  ),
  check.names = FALSE,
  row.names = NULL
)

cat("\nTABLE 2. MULTIVARIABLE COX MODEL FOR MORTALITY\n")
print(table2, row.names = FALSE)


#cox forest plot

old_par <- par(no.readonly = TRUE)
par(mar = c(5, 13, 4, 3), xpd = NA)

y <- 6:1
forest_names <- c(
  "Age (per 10 years)", "Bilirubin (per doubling)",
  "Albumin (per 1 g/dL)", "Mild edema vs none",
  "Severe edema vs none", "Prothrombin time (per second)"
)

plot(
  table2_numeric$HR, y,
  log = "x", xlim = c(0.20, 15), ylim = c(0.5, 6.5),
  pch = 19, col = "#2F73C4", xaxt = "n", yaxt = "n",
  xlab = "Hazard ratio (log scale)", ylab = "",
  main = "Primary Cox model: adjusted hazard ratios with 95% confidence intervals"
)
axis(1, at = c(0.25, 0.5, 1, 2, 4, 8))
axis(2, at = y, labels = forest_names, las = 1, tick = FALSE, cex.axis = 0.85)
segments(table2_numeric$Lower, y, table2_numeric$Upper, y,
         lwd = 2, col = "#2F73C4")
abline(v = 1, lty = 2, col = "grey45")
text(
  13.5, y,
  labels = sprintf(
    "%.2f (%.2f-%.2f)",
    table2_numeric$HR, table2_numeric$Lower, table2_numeric$Upper
  ),
  adj = 1, cex = 0.75
)
par(old_par)


#proprtional hazard assessment
ph_test <- cox.zph(
  cox_model,
  transform = "km",
  terms = TRUE,
  global = TRUE
)

ph_results <- data.frame(
  Term = rownames(ph_test$table),
  Chi_square = round(ph_test$table[, "chisq"], 3),
  df = ph_test$table[, "df"],
  P_value = signif(ph_test$table[, "p"], 3),
  row.names = NULL
)

cat("\nPROPORTIONAL-HAZARDS ASSESSMENT\n")
print(ph_results, row.names = FALSE)

# Stored only to reproduce the bilirubin specification statement in Methods.
bilirubin_check <- data.frame(
  Model = c("Raw bilirubin", "Log2 bilirubin"),
  AIC = c(AIC(cox_raw_bili), AIC(cox_model)),
  Bilirubin_PH_P = c(
    ph_raw_bili$table["bili", "p"],
    ph_test$table["log2_bili", "p"]
  ),
  Global_PH_P = c(
    ph_raw_bili$table["GLOBAL", "p"],
    ph_test$table["GLOBAL", "p"]
  )
)


#time varying prothrobine time model

pbc_trial_clean$protime_c <- pbc_trial_clean$protime -
  median(pbc_trial_clean$protime)

cox_tv_model <- coxph(
  Surv(time, status2) ~ age10 + log2_bili + albumin + edema +
    protime_c + tt(protime_c),
  data = pbc_trial_clean,
  x = TRUE,
  y = TRUE,
  tt = function(x, t, ...) x * log(pmax(t, 1) / 365)
)

cat("\nTIME-VARYING PROTHROMBIN-TIME MODEL\n")
print(summary(cox_tv_model))

loglik_primary <- logLik(cox_model)
loglik_tv <- logLik(cox_tv_model)
lr_chisq <- 2 * (as.numeric(loglik_tv) - as.numeric(loglik_primary))
lr_df <- attr(loglik_tv, "df") - attr(loglik_primary, "df")
lr_p <- pchisq(lr_chisq, df = lr_df, lower.tail = FALSE)


#supplymentary table S1
b <- coef(cox_tv_model)
v <- vcov(cox_tv_model)
i_main <- match("protime_c", names(b))
i_time <- match("tt(protime_c)", names(b))

days <- c(365, 1095, 1825, 3650)
labels <- c("1 year", "3 years", "5 years", "10 years")
lt <- log(days / 365)
beta_t <- b[i_main] + b[i_time] * lt
se_t <- sqrt(
  v[i_main, i_main] + 2 * lt * v[i_main, i_time] +
    lt^2 * v[i_time, i_time]
)

interaction_se <- sqrt(v[i_time, i_time])
interaction_p <- summary(cox_tv_model)$coefficients[
  "tt(protime_c)", "Pr(>|z|)"
]

supplementary_table_s1 <- data.frame(
  Quantity = c(
    paste("Prothrombin time HR at", labels),
    "Time interaction, exp(coef)",
    "Likelihood-ratio test vs. primary Cox model",
    "AIC (time-varying Cox model)",
    "AIC (primary Cox model)"
  ),
  Estimate = c(
    sprintf("%.3f", exp(beta_t)),
    sprintf("%.3f", exp(b[i_time])),
    "-", sprintf("%.2f", AIC(cox_tv_model)),
    sprintf("%.2f", AIC(cox_model))
  ),
  `95% CI / Test` = c(
    paste0(
      sprintf("%.3f", exp(beta_t - 1.96 * se_t)), "-",
      sprintf("%.3f", exp(beta_t + 1.96 * se_t))
    ),
    paste0(
      sprintf("%.3f", exp(b[i_time] - 1.96 * interaction_se)), "-",
      sprintf("%.3f", exp(b[i_time] + 1.96 * interaction_se)),
      "; p = ", sprintf("%.3f", interaction_p)
    ),
    paste0(
      "Chi-square = ", sprintf("%.3f", lr_chisq),
      "; df = ", lr_df, "; p = ", sprintf("%.3f", lr_p)
    ),
    "-", "-"
  ),
  check.names = FALSE,
  row.names = NULL
)

cat("\nSUPPLEMENTARY TABLE S1\n")
print(supplementary_table_s1, row.names = FALSE)


#random survival forest 

set.seed(analysis_seed)
rsf_model <- rfsrc(
  Surv(time, status2) ~ age10 + log2_bili + albumin + edema + protime,
  data = pbc_trial_clean,
  ntree = 500,
  mtry = 3,
  nodesize = 15,
  splitrule = "logrank",
  bootstrap = "by.root",
  samptype = "swor",
  importance = "permute",
  forest = TRUE,
  seed = analysis_seed
)

rsf_error <- as.numeric(tail(na.omit(rsf_model$err.rate), 1))
rsf_oob_results <- data.frame(
  OOB_error = round(rsf_error, 4),
  OOB_concordance = round(1 - rsf_error, 4)
)

vimp_object <- vimp(rsf_model, importance = "permute")
vimp_results <- data.frame(
  Variable = names(vimp_object$importance),
  VIMP = round(as.numeric(vimp_object$importance), 4)
)
vimp_results <- vimp_results[order(-vimp_results$VIMP), ]

set.seed(analysis_seed)
depth_object <- var.select(rsf_model, method = "md")
depth_results <- data.frame(
  Variable = rownames(depth_object$varselect),
  Minimal_depth = round(depth_object$varselect[, "depth"], 3)
)
depth_results <- depth_results[order(depth_results$Minimal_depth), ]

cat("\nRANDOM SURVIVAL FOREST RESULTS\n")
print(rsf_oob_results, row.names = FALSE)
cat("\nPermutation importance:\n")
print(vimp_results, row.names = FALSE)
cat("\nMinimal depth:\n")
print(depth_results, row.names = FALSE)


# boostrap cross validated c index

set.seed(analysis_seed)
validated_cindex <- pec::cindex(
  object = list(Cox = cox_model, RSF = rsf_model),
  formula = Surv(time, status2) ~ 1,
  data = pbc_trial_clean,
  eval.times = 1825,
  pred.times = 1825,
  cens.model = "marginal",
  ipcw.refit = FALSE,
  splitMethod = "BootCv",
  B = 100,
  verbose = TRUE
)

extract_series <- function(x, model) {
  if (is.list(x)) return(as.numeric(x[[model]]))
  if (model %in% rownames(x)) return(as.numeric(x[model, ]))
  if (model %in% colnames(x)) return(as.numeric(x[, model]))
  stop(paste("Could not extract", model))
}

cox_cindex <- tail(
  na.omit(extract_series(validated_cindex$BootCvCindex, "Cox")), 1
)
rsf_cindex <- tail(
  na.omit(extract_series(validated_cindex$BootCvCindex, "RSF")), 1
)


#bootstrap cross validated brier score and IBS 
brier_times <- sort(unique(c(seq(0, 1825, by = 30), 365, 1095, 1825)))

set.seed(analysis_seed)
brier_results <- pec::pec(
  object = list(Cox = cox_model, RSF = rsf_model),
  formula = Surv(time, status2) ~ 1,
  data = pbc_trial_clean,
  times = brier_times,
  start = 0,
  maxtime = 1825,
  exact = FALSE,
  cens.model = "marginal",
  ipcw.refit = FALSE,
  splitMethod = "BootCv",
  B = 100,
  verbose = TRUE
)

if (!is.null(brier_results$PredErr)) {
  error_component <- brier_results$PredErr
  error_name <- "PredErr"
} else {
  error_component <- brier_results$BootCvErr
  error_name <- "BootCvErr"
}

cox_brier <- extract_series(error_component, "Cox")
rsf_brier <- extract_series(error_component, "RSF")
target_days <- c(365, 1095, 1825)
target_index <- match(target_days, brier_results$time)

ibs_results <- pec::crps(
  brier_results,
  what = error_name,
  times = 1825,
  start = 0
)
ibs_matrix <- as.matrix(ibs_results)
cox_ibs <- as.numeric(ibs_matrix["Cox", ncol(ibs_matrix)])
rsf_ibs <- as.numeric(ibs_matrix["RSF", ncol(ibs_matrix)])


#internally validated performance

table3 <- data.frame(
  `Performance measure` = c(
    "Five-year C-index", "One-year Brier score",
    "Three-year Brier score", "Five-year Brier score",
    "IBS, 0-5 years"
  ),
  Cox = round(c(
    cox_cindex, cox_brier[target_index], cox_ibs
  ), 3),
  RSF = round(c(
    rsf_cindex, rsf_brier[target_index], rsf_ibs
  ), 3),
  `Preferred direction` = c("Higher", rep("Lower", 4)),
  check.names = FALSE,
  row.names = NULL
)

cat("\nTABLE 3. INTERNALLY VALIDATED PERFORMANCE\n")
print(table3, row.names = FALSE)


# 13.figure: brier score at 1, 3, 5 years 
old_par <- par(no.readonly = TRUE)
par(mar = c(5, 5, 2, 2))

plot(
  c(1, 3, 5), cox_brier[target_index],
  type = "n", xlim = c(0.8, 5.2), ylim = c(0.04, 0.20),
  xaxt = "n", yaxt = "n",
  xlab = "Prediction horizon (years)",
  ylab = "Bootstrap CV Brier score"
)
axis(1, at = c(1, 3, 5))
axis(2, at = seq(0.04, 0.20, 0.02), las = 1)
grid(nx = NA, ny = NULL, col = "grey88")
lines(c(1, 3, 5), cox_brier[target_index], type = "b",
      pch = 19, lwd = 2.2, col = "#2F73C4")
lines(c(1, 3, 5), rsf_brier[target_index], type = "b",
      pch = 19, lwd = 2.2, col = "#DE7854")
legend("topleft", c("Cox", "RSF"),
       col = c("#2F73C4", "#DE7854"), pch = 19,
       lwd = 2.2, bty = "n")
par(old_par)


#supplymentary figure s1 apparent calibration

calibration_time <- 1825
cox_survival <- as.numeric(
  predictSurvProb(cox_model, pbc_trial_clean, calibration_time)
)
rsf_survival <- as.numeric(
  predictSurvProb(rsf_model, pbc_trial_clean, calibration_time)
)

calibration_data <- function(prediction, model_name) {
  group <- cut(
    rank(prediction, ties.method = "first"),
    breaks = quantile(
      rank(prediction, ties.method = "first"),
      probs = seq(0, 1, length.out = 6)
    ),
    include.lowest = TRUE,
    labels = 1:5
  )
  
  rows <- lapply(levels(group), function(g) {
    index <- which(group == g)
    km <- survfit(Surv(time, status2) ~ 1, data = pbc_trial_clean[index, ])
    observed <- summary(km, times = calibration_time, extend = TRUE)$surv[1]
    data.frame(
      Model = model_name,
      Group = as.integer(g),
      Predicted = mean(prediction[index]),
      Observed = observed
    )
  })
  do.call(rbind, rows)
}

cox_calibration <- calibration_data(cox_survival, "Cox")
rsf_calibration <- calibration_data(rsf_survival, "RSF")
calibration_table <- rbind(cox_calibration, rsf_calibration)

cat("\nAPPARENT FIVE-YEAR CALIBRATION BY QUINTILE\n")
print(transform(
  calibration_table,
  Predicted = round(Predicted, 3),
  Observed = round(Observed, 3)
), row.names = FALSE)

old_par <- par(no.readonly = TRUE)
par(mfrow = c(1, 2), oma = c(0, 0, 3, 0), mar = c(5, 5, 4, 1))

calibration_panel <- function(d, title, colour, show_y = TRUE) {
  plot(
    d$Predicted, d$Observed,
    type = "n", xlim = c(0.05, 1.02), ylim = c(0.05, 1.02),
    xlab = "Mean predicted 5-year survival",
    ylab = if (show_y) "Kaplan-Meier observed 5-year survival" else "",
    main = title, col.main = "#173B57", font.main = 2,
    yaxt = if (show_y) "s" else "n"
  )
  grid(col = "grey90")
  abline(0, 1, lty = 2, lwd = 1.5, col = "#4A637D")
  lines(d$Predicted, d$Observed, type = "b",
        pch = 19, lwd = 2.5, col = colour)
  text(d$Predicted, d$Observed, labels = d$Group,
       pos = 4, offset = 0.35, cex = 0.8)
}

calibration_panel(cox_calibration, "Cox model", "#2F73C4", TRUE)
calibration_panel(
  rsf_calibration, "Random survival forest", "#F06449", FALSE
)
mtext(
  "Apparent five-year calibration by quintile",
  side = 3, outer = TRUE, line = 1, adj = 0,
  font = 2, cex = 1.2, col = "#173B57"
)
par(old_par)


cat("\nANALYSIS COMPLETED.\n")
cat("Tables are in the Console and figures are in the Plots pane.\n")

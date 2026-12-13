# Out-of-sample validation, transfer error intervals and stress test.
# Run after Regression_analysis.R

set.seed(42)

script_dir <- function() {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) dirname(normalizePath(sub("^--file=", "", arg))) else normalizePath(getwd())
}
ROOT    <- script_dir()
DATA    <- normalizePath(file.path(ROOT, "..", "..", "data", "recreation"), mustWork = FALSE)
OUT     <- file.path(ROOT, "..", "..", "data", "outputs", "recreation")
RESULTS <- file.path(OUT, "results")
TABLES  <- file.path(OUT, "tables")
FIGURES <- file.path(OUT, "figures")
for (folder in c(RESULTS, TABLES, FIGURES))
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)

library(ggplot2)

read_produced <- function(path) {
  if (!file.exists(path)) stop("Missing input: ", path, "\n  run Regression_analysis.R first")
  read.csv(path, stringsAsFactors = FALSE)
}

write_table <- function(x, name) write.csv(x, file.path(TABLES, name), row.names = FALSE, na = "")

analysis     <- read_produced(file.path(DATA, "analysis_ready_rp.csv"))
diva         <- read_produced(file.path(DATA, "diva_coastal_units.csv"))
predictions  <- read_produced(file.path(RESULTS, "diva_recreation_predictions.csv"))
coefficients <- read_produced(file.path(RESULTS, "diva_model_coefficients.csv"))

primary_formula <- ln_value_per_km2 ~ ln_pop_50km + ln_gdp_pc + expenditure_basis
b <- coef(lm(primary_formula, data = analysis))

#Guard
stopifnot(isTRUE(all.equal(unname(b[1:3]), coefficients$value[1:3], tolerance = 1e-8)))


# 1. Leave-one-continent-out

validate <- function(label, fit) {
  predicted <- rep(NA_real_, nrow(analysis))
  for (continent in unique(analysis$continent)) {
    held_out <- analysis$continent == continent
    predicted[held_out] <- predict(fit(analysis[!held_out, ]),
                                   newdata = analysis[held_out, ])
  }
  observed <- analysis$ln_value_per_km2
  error <- predicted - observed
  list(predicted = predicted, error = error, summary = data.frame(
    model = label,
    n = length(observed),
    rmse_log = sqrt(mean(error^2)),
    median_error_factor = exp(median(abs(error))),
    mean_log_bias = mean(error),
    predictive_r_squared = 1 - sum(error^2) / sum((observed - mean(observed))^2),
    calibration_slope = coef(lm(observed ~ predicted))[2],
    calibration_r_squared = cor(observed, predicted)^2))
}

# Income elasticity fixed as an offset and validated on the same folds (0.74: Drupp et al. 2025).
fit_fixed_income <- function(data, eta) {
  lm(as.formula(sprintf(
    "ln_value_per_km2 ~ ln_pop_50km + expenditure_basis + offset(%.8f * ln_gdp_pc)", eta)),
    data = data)
}

cv_primary    <- validate("Estimated income elasticity", function(d) lm(primary_formula, d))
cv_income_0   <- validate("Income elasticity fixed at 0", function(d) fit_fixed_income(d, 0))
cv_income_lit <- validate("Income elasticity fixed at 0.74", function(d) fit_fixed_income(d, 0.74))

validation <- rbind(cv_primary$summary, cv_income_0$summary, cv_income_lit$summary)

# The same restricted functions fitted on the full sample and applied to the DIVA units,
# to show how much the global 2020 total depends on the income elasticity.
income_refit <- function(label, fit, eta = NA) {
  cf <- coef(fit)
  elasticity <- if (is.na(eta)) unname(cf["ln_gdp_pc"]) else eta
  value <- exp(cf["(Intercept)"] + cf["ln_pop_50km"] * log1p(diva$pop_50km) +
                 elasticity * log(diva$gdp_pc))
  data.frame(model = label,
             intercept = unname(cf["(Intercept)"]),
             elasticity_population = unname(cf["ln_pop_50km"]),
             elasticity_gdp_per_capita = elasticity,
             expenditure_adjustment_training_only = unname(cf["expenditure_basis"]),
             global_total_2020_billion = sum(value * diva$wetland_km2) / 1e9)
}
income_refits <- rbind(
  income_refit("Estimated income elasticity", lm(primary_formula, analysis)),
  income_refit("Income elasticity fixed at 0", fit_fixed_income(analysis, 0), 0),
  income_refit("Income elasticity fixed at 0.74", fit_fixed_income(analysis, 0.74), 0.74))

validation_predictions <- data.frame(
  record_id = analysis$record_id,
  study_id = analysis$study_id,
  continent = analysis$continent,
  observed = analysis$ln_value_per_km2,
  predicted = cv_primary$predicted,
  error = cv_primary$error)


# 2. Transfer-error intervals (empirical quantiles of the held-out errors)

probs <- c(0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95)
error_intervals <- data.frame(
  quantile = probs,
  log_error = as.numeric(quantile(cv_primary$error, probs)),
  multiply_prediction_by = exp(-as.numeric(quantile(cv_primary$error, probs))))

lower_factor <- error_intervals$multiply_prediction_by[error_intervals$quantile == 0.90]
upper_factor <- error_intervals$multiply_prediction_by[error_intervals$quantile == 0.10]
predictions$value_per_km2_lower80 <- predictions$value_per_km2_yr * lower_factor
predictions$value_per_km2_upper80 <- predictions$value_per_km2_yr * upper_factor

# Summed per-unit bounds are an envelope, not a confidence interval.
predictions <- predictions[, c("fpid", "longitude", "latitude", "pop_50km", "gdp_pc",
                               "saltmarshes_area", "mangroves_area", "wetland_km2",
                               "value_per_km2_yr", "total_recreation_value_yr",
                               "value_per_km2_lower80", "value_per_km2_upper80",
                               "predictable", "in_support")]


# 3. Stress test: every DIVA unit far outside its scenario range

market_factors <- c(0.01, 0.1, 0.2, 0.5, 1, 2, 5, 6, 10)
area_factors   <- c(0, 0.01, 0.1, 0.2, 0.5, 1, 2, 5, 6, 10)
baseline_total <- sum(predictions$total_recreation_value_yr)

stress_rows <- list()
for (pop_factor in market_factors) {
  for (gdp_factor in market_factors) {
    stressed_value <- exp(b[1] + b[2] * log1p(diva$pop_50km * pop_factor) +
                            b[3] * log(diva$gdp_pc * gdp_factor))
    for (area_factor in area_factors) {
      stressed_total <- stressed_value * diva$wetland_km2 * area_factor
      stress_rows[[length(stress_rows) + 1L]] <- data.frame(
        population_factor = pop_factor,
        gdp_per_capita_factor = gdp_factor,
        wetland_area_factor = area_factor,
        minimum_value_per_km2 = min(stressed_value),
        minimum_value_fpid = diva$fpid[which.min(stressed_value)],
        maximum_value_per_km2 = max(stressed_value),
        maximum_value_fpid = diva$fpid[which.max(stressed_value)],
        maximum_unit_total = max(stressed_total),
        maximum_total_fpid = diva$fpid[which.max(stressed_total)],
        global_total_billion = sum(stressed_total) / 1e9,
        global_total_vs_baseline = sum(stressed_total) / baseline_total,
        non_finite_values = sum(!is.finite(stressed_value)) + sum(!is.finite(stressed_total)),
        negative_values = sum(stressed_value < 0) + sum(stressed_total < 0))
    }
  }
}
stress_test <- do.call(rbind, stress_rows)

if (any(stress_test$non_finite_values > 0)) stop("Stress test produced non-finite values")
if (any(stress_test$negative_values > 0)) stop("Stress test produced negative values")
if (any(stress_test$minimum_value_per_km2 <= 0)) stop("Value per km2 must stay positive")
if (any(stress_test$wetland_area_factor == 0 & stress_test$global_total_billion != 0))
  stop("Zero wetland area must produce zero total benefit")

extreme_scenarios <- stress_test[
  stress_test$population_factor     %in% c(0.01, 1, 5, 6, 10) &
  stress_test$gdp_per_capita_factor %in% c(0.01, 1, 5, 6, 10) &
  stress_test$wetland_area_factor   %in% c(0, 0.1, 1, 5, 6, 10), ]


# 4. Tables, exports and figures

write_table(validation, "table_S3_validation.csv")
write_table(income_refits, "table_S3b_income_elasticity_refits.csv")
write_table(error_intervals, "table_S5_transfer_intervals.csv")
write_table(stress_test, "table_S7_full_stress_test.csv")
write_table(extreme_scenarios, "table_S8_extreme_scenarios.csv")

write.csv(validation_predictions, file.path(RESULTS, "validation_predictions.csv"), row.names = FALSE)
write.csv(error_intervals, file.path(RESULTS, "diva_error_multipliers.csv"), row.names = FALSE)
write.csv(predictions, file.path(RESULTS, "diva_recreation_predictions.csv"), row.names = FALSE)

theme_set(theme_minimal(base_size = 11))

validation_plot <- ggplot(validation_predictions, aes(observed, predicted)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey50") +
  geom_point(aes(colour = continent), alpha = 0.8) +
  labs(x = "Observed log value per km2", y = "Held-out predicted log value per km2",
       colour = "Continent", title = "Leave-one-continent-out transfer")
ggsave(file.path(FIGURES, "figure_1_validation.png"), validation_plot,
       width = 6.5, height = 5, dpi = 300)
ggsave(file.path(FIGURES, "figure_1_validation.pdf"), validation_plot, width = 6.5, height = 5)

shown_markets <- data.frame(population_factor = c(0.1, 1, 1, 10, 10),
                            gdp_per_capita_factor = c(0.1, 1, 10, 1, 10))
stress_plot_data <- merge(stress_test, shown_markets,
                          by = c("population_factor", "gdp_per_capita_factor"))
stress_plot_data <- stress_plot_data[stress_plot_data$wetland_area_factor > 0, ]
stress_plot_data$market_scenario <- paste0("Pop x", stress_plot_data$population_factor,
                                           ", GDPpc x", stress_plot_data$gdp_per_capita_factor)
stress_plot <- ggplot(stress_plot_data, aes(wetland_area_factor, global_total_vs_baseline,
                                            colour = market_scenario)) +
  geom_line() + scale_y_log10() +
  labs(x = "Wetland-area factor", y = "Global value relative to baseline (log scale)",
       colour = "Market scenario", title = "Extreme DIVA recreation stress test")
ggsave(file.path(FIGURES, "figure_S3_stress_test.png"), stress_plot,
       width = 8, height = 5.5, dpi = 300)
ggsave(file.path(FIGURES, "figure_S3_stress_test.pdf"), stress_plot, width = 8, height = 5.5)


# 5. Run record

model_fit <- read_produced(file.path(TABLES, "table_S2_model_fit.csv"))
area_test <- read_produced(file.path(TABLES, "table_S4_area_test.csv"))

summary_lines <- c(
  sprintf("Primary sample: %d RP records, %d studies, %d continents.",
          nrow(analysis), length(unique(analysis$study_id)),
          length(unique(analysis$continent))),
  sprintf("Model: log(V/km2)=%.4f%+.4f log1p(pop)%+.4f log(GDPpc)%+.4f expenditure.",
          b[1], b[2], b[3], b[4]),
  sprintf("Adjusted R2: %.3f; predictive R2: %.3f; LOCO RMSE: %.3f.",
          model_fit$adjusted_r_squared[1], cv_primary$summary$predictive_r_squared,
          cv_primary$summary$rmse_log),
  sprintf("Area elasticity %.3f, 95%% CI [%.3f, %.3f]: %s.",
          area_test$estimate, area_test$ci_low, area_test$ci_high, area_test$conclusion),
  sprintf("DIVA: %d units; global median-basis value %.3f billion int$2020/year.",
          nrow(predictions), sum(predictions$total_recreation_value_yr) / 1e9),
  sprintf("Stress test: %d scenarios, factors 0.01-10 (area includes zero); no negative or non-finite values.",
          nrow(stress_test)))

writeLines(summary_lines, file.path(RESULTS, "RUN_SUMMARY.txt"))
writeLines(capture.output(sessionInfo()), file.path(RESULTS, "SESSION_INFO.txt"))
cat(paste(summary_lines, collapse = "\n"), "\n")

# Coastal wetland recreation benefit transfer: data, model, DIVA predictions
# Values are constant 2020 international dollars, PPP converted and GDP deflated where necessary

set.seed(42)

#paths resolve relative to this file, so the folder runs anywhere it is cloned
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

if (!requireNamespace("clubSandwich", quietly = TRUE)) stop("Install clubSandwich")
library(ggplot2)

read_frozen <- function(name) {
  path <- file.path(DATA, name)
  if (!file.exists(path)) stop("Missing input: ", path)
  read.csv(path, stringsAsFactors = FALSE)
}

write_table <- function(x, name) write.csv(x, file.path(TABLES, name), row.names = FALSE, na = "")


# 1. Inputs and the estimation sample

training <- read_frozen("esvd_recreation_coastal_wetlands.csv")
diva     <- read_frozen("diva_coastal_units.csv")

needed_training <- c("record_id", "study_id", "iso3", "continent", "lat", "lon",
                     "value_per_km2_yr", "ln_value_per_km2", "pop_50km", "ln_pop_50km",
                     "gdp_pc", "ln_gdp_pc", "site_area_km2", "method_family",
                     "preference_basis", "expenditure_basis", "is_mangrove", "in_analysis")
needed_diva <- c("fpid", "longitude", "latitude", "pop_50km", "ln_pop_50km", "gdp_pc",
                 "ln_gdp_pc", "saltmarshes_area", "mangroves_area", "wetland_km2", "predictable")
if (!all(needed_training %in% names(training))) stop("Unexpected training data schema")
if (!all(needed_diva %in% names(diva))) stop("Unexpected DIVA data schema")
if (anyDuplicated(training$record_id)) stop("record_id is not unique")
if (anyDuplicated(diva$fpid)) stop("fpid is not unique")

# ln_pop_50km is log1p(pop_50km), not log(pop_50km): many coastal units have no resident population within 50 km, and log(0) would drop them.
stopifnot(isTRUE(all.equal(training$ln_pop_50km, log1p(training$pop_50km))), isTRUE(all.equal(diva$ln_pop_50km, log1p(diva$pop_50km))))

analysis <- training[training$in_analysis & training$preference_basis == "revealed", ]
complete_in <- c("ln_value_per_km2", "ln_pop_50km", "ln_gdp_pc", "study_id", "continent", "expenditure_basis")
analysis <- analysis[complete.cases(analysis[, complete_in]), ]

analysis$total_value_yr  <- analysis$value_per_km2_yr * analysis$site_area_km2
analysis$ln_total_value  <- log(analysis$total_value_yr)
analysis$method_family   <- relevel(factor(analysis$method_family), ref = "TC only")

if (nrow(analysis) != 96) stop("Expected 96 admissible RP observations; found ", nrow(analysis))
if (length(unique(analysis$study_id)) != 49) stop("Expected 49 RP study clusters")
if (length(unique(analysis$continent)) != 6) stop("All six continents must remain")
if (any(analysis$value_per_km2_yr <= 0)) stop("All values must be positive")
if (any(diva$wetland_km2 < 0, na.rm = TRUE)) stop("DIVA wetland area cannot be negative")
if (!isTRUE(all.equal(diva$wetland_km2, diva$saltmarshes_area + diva$mangroves_area)))
  stop("DIVA wetland_km2 does not equal saltmarsh plus mangrove")

write.csv(analysis, file.path(DATA, "analysis_ready_rp.csv"), row.names = FALSE, na = "")

audit <- data.frame(
  item = c("source training records", "admissible RP records", "RP studies",
           "RP countries", "RP continents", "expenditure RP records",
           "non-expenditure RP records", "DIVA units", "predictable DIVA units"),
  value = c(nrow(training), nrow(analysis), length(unique(analysis$study_id)),
            length(unique(analysis$iso3)), length(unique(analysis$continent)),
            sum(analysis$expenditure_basis == 1), sum(analysis$expenditure_basis == 0),
            nrow(diva), sum(diva$predictable)))
write.csv(audit, file.path(RESULTS, "01_data_audit.csv"), row.names = FALSE)


# 2. Primary model
# Standard errors are clustered on study: one study contributes several sites that share an author, an instrument and often a survey year.

cr2_table <- function(model, data, model_name) {
  test <- clubSandwich::coef_test(model, vcov = "CR2", cluster = data$study_id, test = "Satterthwaite")
  ci <- clubSandwich::conf_int(model, vcov = "CR2", cluster = data$study_id, test = "Satterthwaite")
  data.frame(model = model_name, term = rownames(test), estimate = test$beta,
             cr2_se = test$SE, df = test$df_Satt, p_value = test$p_Satt,
             ci_low = ci$CI_L, ci_high = ci$CI_U, row.names = NULL)
}

primary_formula <- ln_value_per_km2 ~ ln_pop_50km + ln_gdp_pc + expenditure_basis
primary_model <- lm(primary_formula, data = analysis)
primary_coefficients <- cr2_table(primary_model, analysis, "Primary RP model")

# Expenditure studies measure a different quantity, so they get their own intercept. This tests whether they also need their own slopes.
interaction_model <- lm(ln_value_per_km2 ~ (ln_pop_50km + ln_gdp_pc) * expenditure_basis, data = analysis)
interaction_test <- clubSandwich::Wald_test(interaction_model,
  constraints = clubSandwich::constrain_zero(
    c("ln_pop_50km:expenditure_basis", "ln_gdp_pc:expenditure_basis"), reg_ex = FALSE),
  vcov = "CR2", cluster = analysis$study_id, test = "HTZ")


# 3. Constant returns to wetland area
# DIVA multiplies value per km2 by area, which is only valid if total value is proportional to area. Estimate that elasticity instead of assuming it.

area_data <- analysis[is.finite(analysis$site_area_km2) & analysis$site_area_km2 > 0, ]
area_model <- lm(ln_total_value ~ log(site_area_km2) + ln_pop_50km + ln_gdp_pc + expenditure_basis, data = area_data)
area_results <- cr2_table(area_model, area_data, "Area elasticity test")
area_row <- area_results[area_results$term == "log(site_area_km2)", ]

area_test_one <- data.frame(
  estimate = area_row$estimate, cr2_se = area_row$cr2_se,
  ci_low = area_row$ci_low, ci_high = area_row$ci_high, null = 1,
  t_statistic = (area_row$estimate - 1) / area_row$cr2_se,
  conclusion = if (area_row$ci_low <= 1 && area_row$ci_high >= 1)
    "Constant returns not rejected" else "Constant returns rejected")

# The restricted version, with the area elasticity held at one is what DIVA uses
offset_model <- lm(ln_total_value ~ ln_pop_50km + ln_gdp_pc + expenditure_basis + offset(log(site_area_km2)), data = area_data)


# 4. Method-family sensitivity
# Method effects are training controls, not DIVA drivers. What matters is whether coding them changes the population and income elasticities or only the level.

method_model <- lm(ln_value_per_km2 ~ ln_pop_50km + ln_gdp_pc + method_family, data = analysis)


# 5. Direct Cobb-Douglas estimator
# Same functional form fitted in dollars rather than logs. A sensitivity check only: in levels the few largest sites carry almost all the leverage.

start <- coef(primary_model)
direct_model <- nls(
  value_per_km2_yr ~ exp(a) * (1 + pop_50km)^b_pop * gdp_pc^b_gdp *
    exp(d_exp * expenditure_basis),
  data = analysis,
  start = list(a = start[1], b_pop = start[2], b_gdp = start[3], d_exp = start[4]),
  control = nls.control(maxiter = 1000, warnOnly = TRUE))

direct_prediction <- predict(direct_model)
log_prediction <- exp(predict(primary_model))
direct_comparison <- data.frame(
  estimator = c("Log OLS", "Direct nonlinear least squares"),
  population_elasticity = c(coef(primary_model)[2], coef(direct_model)["b_pop"]),
  income_elasticity = c(coef(primary_model)[3], coef(direct_model)["b_gdp"]),
  log_rmse = c(sqrt(mean((log(log_prediction) - analysis$ln_value_per_km2)^2)),
               sqrt(mean((log(direct_prediction) - analysis$ln_value_per_km2)^2))),
  level_rmse = c(sqrt(mean((log_prediction - analysis$value_per_km2_yr)^2)),
                 sqrt(mean((direct_prediction - analysis$value_per_km2_yr)^2))))


# 6. DIVA predictions
# Predicted at expenditure_basis = 0, so b[4] drops out: DIVA needs the non-expenditure reference, not the training sample average.

b <- coef(primary_model)
diva$value_per_km2_yr <- exp(b[1] + b[2] * diva$ln_pop_50km + b[3] * diva$ln_gdp_pc)
diva$total_recreation_value_yr <- diva$value_per_km2_yr * diva$wetland_km2

# Flag units whose drivers fall outside the range the model was fitted on.
pop_range <- range(analysis$ln_pop_50km)
gdp_range <- range(analysis$ln_gdp_pc)
diva$in_support <- diva$predictable &
  diva$ln_pop_50km >= pop_range[1] & diva$ln_pop_50km <= pop_range[2] &
  diva$ln_gdp_pc  >= gdp_range[1] & diva$ln_gdp_pc  <= gdp_range[2]

diva_output <- diva[, c("fpid", "longitude", "latitude", "pop_50km", "gdp_pc",
                        "saltmarshes_area", "mangroves_area", "wetland_km2",
                        "value_per_km2_yr", "total_recreation_value_yr",
                        "predictable", "in_support")]

model_export <- data.frame(
  parameter = c("intercept", "elasticity_population", "elasticity_gdp_per_capita",
                "expenditure_adjustment_training_only", "elasticity_area_total"),
  value = c(b[1], b[2], b[3], b[4], 1),
  diva_use = c("yes", "yes", "yes", "fixed at zero", "multiply by current area"))


# 7. Tables, exports and figures

all_coefficients <- rbind(primary_coefficients, area_results, cr2_table(method_model, analysis, "Method-family sensitivity"))

model_fit <- data.frame(
  model = c("Primary RP", "Area estimated", "Area fixed at one", "Method family"),
  n = c(nrow(analysis), nrow(area_data), nrow(area_data), nrow(analysis)),
  studies = c(length(unique(analysis$study_id)),
              rep(length(unique(area_data$study_id)), 2),
              length(unique(analysis$study_id))),
  r_squared = c(summary(primary_model)$r.squared, summary(area_model)$r.squared,
                summary(offset_model)$r.squared, summary(method_model)$r.squared),
  adjusted_r_squared = c(summary(primary_model)$adj.r.squared,
                         summary(area_model)$adj.r.squared,
                         summary(offset_model)$adj.r.squared,
                         summary(method_model)$adj.r.squared))

prediction_summary <- data.frame(
  quantity = c("DIVA units", "units in support", "wetland area km2",
               "median value per km2", "global annual value billion int$2020"),
  value = c(nrow(diva), sum(diva$in_support), sum(diva$wetland_km2),
            median(diva$value_per_km2_yr), sum(diva$total_recreation_value_yr) / 1e9))

write_table(all_coefficients, "table_S1_coefficients.csv")
write_table(model_fit, "table_S2_model_fit.csv")
write_table(area_test_one, "table_S4_area_test.csv")
write_table(direct_comparison, "table_S6_estimator_test.csv")
write_table(prediction_summary, "table_1_diva_summary.csv")

write.csv(diva_output, file.path(RESULTS, "diva_recreation_predictions.csv"), row.names = FALSE)
write.csv(model_export, file.path(RESULTS, "diva_model_coefficients.csv"), row.names = FALSE)
write.csv(diva_output[, c("fpid", "pop_50km", "gdp_pc")],
          file.path(RESULTS, "diva_recreation_covariates.csv"), row.names = FALSE)

theme_set(theme_minimal(base_size = 11))

land <- annotation_borders("world", fill = "grey88", colour = NA)

evidence_map <- ggplot(analysis, aes(lon, lat, colour = method_family,
                                     shape = factor(expenditure_basis))) +
  land + geom_point(size = 2.4, alpha = 0.8) + coord_quickmap() +
  labs(x = "Longitude", y = "Latitude", colour = "RP method",
       shape = "Expenditure basis", title = "Geographic coverage of RP evidence")
ggsave(file.path(FIGURES, "figure_S1_evidence_map.png"), evidence_map,
       width = 8, height = 4.6, dpi = 300)
ggsave(file.path(FIGURES, "figure_S1_evidence_map.pdf"), evidence_map, width = 8, height = 4.6)

value_map <- ggplot(diva_output, aes(longitude, latitude, colour = log10(value_per_km2_yr))) +
  land + geom_point(size = 0.35) + coord_quickmap() + scale_colour_viridis_c() +
  labs(x = "Longitude", y = "Latitude", colour = "log10 int$/km2/yr",
       title = "Transferred coastal-wetland recreation value")
ggsave(file.path(FIGURES, "figure_2_diva_value_map.png"), value_map,
       width = 9, height = 4.8, dpi = 300)
ggsave(file.path(FIGURES, "figure_2_diva_value_map.pdf"), value_map, width = 9, height = 4.8)

# Because the model is Cobb-Douglas, a scenario is just a product of growth factors and the response curve does not depend on the baseline.
scenario <- expand.grid(population_factor = seq(0.5, 2, length.out = 60), income_factor = c(1, 2, 4))
scenario$value_factor <- scenario$population_factor^b[2] * scenario$income_factor^b[3]
scenario_plot <- ggplot(scenario, aes(population_factor, value_factor,
                                      colour = factor(income_factor))) +
  geom_line(linewidth = 1) +
  labs(x = "Population factor", y = "Value-per-km2 factor",
       colour = "GDPpc factor", title = "DIVA scenario response")
ggsave(file.path(FIGURES, "figure_S2_scenario_response.png"), scenario_plot,
       width = 6.5, height = 4.5, dpi = 300)
ggsave(file.path(FIGURES, "figure_S2_scenario_response.pdf"), scenario_plot,
       width = 6.5, height = 4.5)

cat(sprintf("Sample: %d RP records, %d studies, %d continents.\n",
            nrow(analysis), length(unique(analysis$study_id)),
            length(unique(analysis$continent))))
cat(sprintf("Model: log(V/km2) = %.4f %+.4f log1p(pop) %+.4f log(GDPpc) %+.4f expenditure.\n",
            b[1], b[2], b[3], b[4]))
cat(sprintf("Slope equality across expenditure basis: p = %.3f.\n", interaction_test$p_val))
cat(sprintf("Area elasticity %.3f, 95%% CI [%.3f, %.3f]: %s.\n",
            area_row$estimate, area_row$ci_low, area_row$ci_high, area_test_one$conclusion))
cat(sprintf("DIVA: %d units, %.3f billion int$2020/year on the median basis.\n",
            nrow(diva), sum(diva$total_recreation_value_yr) / 1e9))

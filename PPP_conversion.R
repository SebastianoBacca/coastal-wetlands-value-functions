# Converts monetary columns from constant 2011 to constant 2020 international dollars (PPP).
# Fallback order: country factors, interpolation of the country's factors, UN subregion mean, NA.

library(GDPuc)
library(readr)
library(dplyr)
library(tidyr)
library(countrycode)

#Settings
script_dir <- function() {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(arg)) dirname(normalizePath(sub("^--file=", "", arg))) else normalizePath(getwd())
}
data_dir <- file.path(script_dir(), "..", "data", "model_output")

#File to convert, without ".csv" (default: country). Examples: country_additional, country_density, floodplain.
#The converted file gets "_2020PPP" after "country", "country_additional" or "floodplain".
args <- commandArgs(trailingOnly = TRUE)
input_name <- if (length(args) > 0) args[1] else "country"
output_name <- sub("^(country_additional|country|floodplain)", "\\1_2020PPP", input_name)

input_path <- file.path(data_dir, paste0(input_name, ".csv"))

output_path <- file.path(data_dir, paste0(output_name, ".csv"))

log_path <- file.path(data_dir, paste0(input_name, "_ppp_log.csv"))

unresolved_path <- file.path(data_dir, paste0(input_name, "_ppp_unresolved.csv"))

unit_in <- "constant 2011 Int$PPP"
unit_out <- "constant 2020 Int$PPP"

#PPP conversion factors are tied to linked GDP series
conversion_source <- "wb_wdi_linked"
verbose_conversion <- TRUE

#columns to convert
money_cols <- c(
  "RC_high", "RC_low", "RC_med",
  "assets_below_01p0", "assets_below_02p0", "assets_below_10p0",
  "assets_below_20p0", "assets_below_h100",
  "dike_cost_investment", "dike_cost_investment_initial",
  "dike_cost_investment_initial_rc_high",
  "dike_cost_investment_initial_rc_low",
  "dike_cost_investment_initial_rc_med",
  "dike_cost_investment_rc_high",
  "dike_cost_investment_rc_low",
  "dike_cost_investment_rc_med",
  "dike_cost_maintenance",
  "dike_cost_maintenance_rc_high",
  "dike_cost_maintenance_rc_low",
  "dike_cost_maintenance_rc_med",
  "expected_annual_damages",
  "expected_annual_damages_attenuated_high",
  "expected_annual_damages_attenuated_low",
  "expected_annual_damages_attenuated_med",
  "expected_annual_damages_avoided_high",
  "expected_annual_damages_avoided_low",
  "expected_annual_damages_avoided_med",
  "mangrove_expected_annual_damages_avoided_med",
  "saltmarsh_expected_annual_damages_avoided_med",
  "protected_expected_annual_damages_avoided_med",
  "migration_cost", "migration_cost_high",
  "migration_cost_low", "migration_cost_med"
)

#read and validate input

data <- read_csv(input_path, show_col_types = FALSE)

if (!"locationid" %in% names(data)) {
  stop(
    "The input file must contain a 'locationid' column with ISO3 codes."
  )
}

data <- data |> mutate(locationid = toupper(trimws(as.character(locationid))))

cols_to_convert <- intersect(money_cols, names(data))
missing_cols <- setdiff(money_cols, names(data))

message(
  "Countries: ",
  n_distinct(data$locationid, na.rm = TRUE)
)

message(
  "Monetary columns found: ",
  length(cols_to_convert)
)

if (length(missing_cols) > 0) {
  message(
    "Columns not found and skipped: ",
    paste(missing_cols, collapse = ", ")
  )
}

if (length(cols_to_convert) == 0) {
  stop("None of the requested monetary columns exists in the input file.")
}

non_numeric_cols <- cols_to_convert[
  !vapply(data[cols_to_convert], is.numeric, logical(1))
]

if (length(non_numeric_cols) > 0) {
  stop(
    "These monetary columns are not numeric: ",
    paste(non_numeric_cols, collapse = ", ")
  )
}

invalid_codes <- data |>
  filter(
    is.na(locationid) |
      locationid == "" |
      nchar(locationid) != 3
  ) |>
  distinct(locationid)

if (nrow(invalid_codes) > 0) {
  warning(
    "Some locationid values are missing or not valid three-character ",
    "ISO3 codes. They will remain unresolved."
  )
}

#stable row identifier preserves duplicate countries and original row order.
data_with_id <- data |> mutate(.row_id = row_number())

#build a country-neutral regional mapping
input_countries <- data_with_id |>
  distinct(locationid) |>
  filter(
    !is.na(locationid),
    locationid != "",
    nchar(locationid) == 3
  ) |>
  transmute(iso3c = locationid)

#use all country represented in GDPuc source, not only countries appearing in the input.
source_data <- get(
  conversion_source,
  envir = asNamespace("GDPuc")
)

source_countries <- source_data |>
  distinct(iso3c) |>
  filter(
    !is.na(iso3c),
    iso3c != "",
    nchar(iso3c) == 3
  )

region_mapping <- bind_rows(
  source_countries,
  input_countries
) |>
  distinct(iso3c) |>
  mutate(
    region = countrycode(
      sourcevar = iso3c,
      origin = "iso3c",
      destination = "un.regionsub.name",
      custom_match = c(
        TWN = "Eastern Asia"
      ),
      warn = TRUE
    )
  ) |>
  filter(!is.na(region), region != "") |>
  distinct(iso3c, region)

countries_without_region <- anti_join(
  input_countries,
  region_mapping,
  by = "iso3c"
)

if (nrow(countries_without_region) > 0) {
  warning(
    "No UN subregion could be assigned to: ",
    paste(countries_without_region$iso3c, collapse = ", "),
    ". These countries cannot use the regional-average fallback."
  )
}

#reshape monetary columns for GDPuc
money_long <- data_with_id |>
  select(.row_id, locationid, all_of(cols_to_convert)) |>
  pivot_longer(
    cols = all_of(cols_to_convert),
    names_to = "monetary_variable",
    values_to = "original_value"
  ) |>
  rename(iso3c = locationid)

to_convert <- money_long |>
  filter(!is.na(original_value)) |>
  transmute(
    .row_id,
    iso3c,
    monetary_variable,
    value = original_value
  )

originally_missing <- money_long |>
  filter(is.na(original_value)) |>
  transmute(
    .row_id,
    iso3c,
    monetary_variable,
    value = original_value,
    fallback_method = "input_NA"
  )

#helper for one GDPuc conversion stage
run_gdpuc_stage <- function(input, replacement, mapping = NULL, stage_name) {
  if (nrow(input) == 0) {
    return(list(
      result = input |>
        mutate(fallback_method = character()),
      cfs = tibble()
    ))
  }

  answer <- GDPuc::convertGDP(
    gdp = input,
    unit_in = unit_in,
    unit_out = unit_out,
    source = conversion_source,
    with_regions = mapping,
    replace_NAs = replacement,
    verbose = verbose_conversion,
    return_cfs = TRUE
  )

  list(
    result = answer$result |>
      mutate(fallback_method = stage_name),
    cfs = answer$cfs |>
      mutate(fallback_stage = stage_name)
  )
}

#stage 1: country-specific interpolation/extrapolation

stage1 <- run_gdpuc_stage(
  input = to_convert,
  replacement = "linear",
  mapping = NULL,
  stage_name = "exact_or_country_linear"
)

stage1_success <- stage1$result |>
  filter(!is.na(value))

stage1_failed_keys <- stage1$result |>
  filter(is.na(value)) |>
  select(.row_id, iso3c, monetary_variable)

#restore original values before trying a different conversion method.
stage2_input <- to_convert |>
  semi_join(
    stage1_failed_keys,
    by = c(".row_id", "iso3c", "monetary_variable")
  )

#stage 2: UN-subregional average
factor_probe <- region_mapping |>
  distinct(iso3c, region) |>
  mutate(value = 1)

factor_probe_result <- GDPuc::convertGDP(
  gdp = factor_probe,
  unit_in = unit_in,
  unit_out = unit_out,
  source = conversion_source,
  replace_NAs = "linear",
  verbose = FALSE,
  return_cfs = FALSE
) |>
  rename(conversion_factor = value) |>
  filter(
    is.finite(conversion_factor),
    conversion_factor > 0
  )

regional_factors <- factor_probe_result |>
  group_by(region) |>
  summarise(
    regional_factor = median(conversion_factor, na.rm = TRUE),
    contributing_countries = n(),
    .groups = "drop"
  ) |>
  filter(
    is.finite(regional_factor),
    regional_factor > 0
  )

stage2_result <- stage2_input |>
  left_join(region_mapping, by = "iso3c") |>
  left_join(regional_factors, by = "region") |>
  mutate(
    value = value * regional_factor,
    fallback_method = case_when(
      !is.na(regional_factor) ~ "UN_subregional_median",
      TRUE ~ "unresolved"
    )
  ) |>
  select(
    .row_id,
    iso3c,
    monetary_variable,
    value,
    fallback_method
  )

stage2_success <- stage2_result |>
  filter(fallback_method == "UN_subregional_median")

stage2_failed <- stage2_result |>
  filter(fallback_method == "unresolved") |>
  mutate(value = NA_real_)

# Regional-factor audit information.
stage2_cfs <- regional_factors |>
  mutate(
    fallback_stage = "UN_subregional_median",
    unit_in = unit_in,
    unit_out = unit_out,
    source = conversion_source
  )

#combine results

converted_long <- bind_rows(
  stage1_success,
  stage2_success,
  stage2_failed,
  originally_missing
) |>
  arrange(.row_id, monetary_variable)

#guard against accidental duplicates or dropped rows.
expected_rows <- nrow(money_long)
actual_rows <- nrow(converted_long)

if (actual_rows != expected_rows) {
  stop(
    "Internal conversion error: expected ",
    expected_rows,
    " long-format rows but obtained ",
    actual_rows,
    "."
  )
}

duplicate_keys <- converted_long |>
  count(.row_id, monetary_variable) |>
  filter(n != 1)

if (nrow(duplicate_keys) > 0) {
  stop("Internal conversion error: duplicate converted values detected.")
}

#conversion audit log
method_summary <- converted_long |>
  count(fallback_method, name = "converted_values") |>
  arrange(fallback_method)

country_method_summary <- converted_long |>
  filter(fallback_method != "input_NA") |>
  distinct(iso3c, fallback_method) |>
  count(fallback_method, name = "countries")

conversion_log <- bind_rows(
  stage1$cfs,
  stage2_cfs
) |>
  mutate(
    unit_in = unit_in,
    unit_out = unit_out,
    source = conversion_source
  )

summary_log <- method_summary |>
  left_join(country_method_summary, by = "fallback_method") |>
  mutate(
    unit_in = unit_in,
    unit_out = unit_out,
    source = conversion_source,
    record_type = "summary"
  )

if (nrow(conversion_log) > 0) {
  conversion_log <- conversion_log |>
    mutate(record_type = "conversion_factor")
}

#different GDPuc versions may return differently named factor columns
factor_log_path <- sub(
  "\\.csv$",
  "_factors.csv",
  log_path,
  ignore.case = TRUE
)

#Unresolved report
unresolved <- converted_long |>
  filter(fallback_method == "unresolved") |>
  select(
    .row_id,
    iso3c,
    monetary_variable,
    fallback_method
  ) |>
  left_join(
    money_long |>
      select(
        .row_id,
        iso3c,
        monetary_variable,
        original_value
      ),
    by = c(
      ".row_id",
      "iso3c",
      "monetary_variable"
    )
  ) |>
  select(
    iso3c,
    monetary_variable,
    original_value,
    fallback_method
  ) |>
  distinct() |>
  arrange(iso3c, monetary_variable)

if (nrow(unresolved) > 0) {
  warning(
    nrow(unresolved),
    " country-variable combinations remain unresolved after country-linear ",
    "and UN-subregional-median fallbacks. Their output values are NA."
  )
}

#restore original wide format
converted_money <- converted_long |>
  select(.row_id, monetary_variable, value) |>
  pivot_wider(
    names_from = monetary_variable,
    values_from = value
  )

converted_data <- data_with_id |>
  select(-all_of(cols_to_convert)) |>
  left_join(converted_money, by = ".row_id") |>
  arrange(.row_id) |>
  select(-.row_id) |>
  select(all_of(names(data)))

#Save outputs
write_csv(converted_data, output_path, na = "")
write_csv(summary_log, log_path, na = "")

if (nrow(conversion_log) > 0) {
  write_csv(conversion_log, factor_log_path, na = "")
}

write_csv(unresolved, unresolved_path, na = "")

message("Conversion complete.")
message("Input unit: ", unit_in)
message("Output unit: ", unit_out)
message("GDPuc source: ", conversion_source)
message("Fallback 1: country-specific linear interpolation/extrapolation")
message("Fallback 2: robust UN-subregional median factor")
message("Final fallback: NA")
message("Saved converted data: ", output_path)
message("Saved method summary: ", log_path)

if (nrow(conversion_log) > 0) {
  message("Saved conversion-factor details: ", factor_log_path)
}

message("Saved unresolved cases: ", unresolved_path)

GDPuc::print_source_info(conversion_source)

# Accommodation space shapes global coastal wetland benefits under sea level rise

Model code and analysis scripts for the paper. Methods and results are described in the manuscript and its Supplementary Information.

## Layout

| Path | Content |
| :--- | :--- |
| `RESTCOAST_*.jl`, `helper_hspf_profile_modification.jl`, `helpers.jl` | DIVACoast model (Julia): types, model construction, assessment functions, run script |
| `data_preprocessing/` | wetland areas per floodplain (`Global_wetland_assign.jl`), recreation covariates (`recreation_covariates.jl`) |
| `recreation_BT/` | recreation value function (R): `Regression_analysis.R`, `Validation.R` |
| `PPP_conversion.R` | converts model output from 2011 to 2020 international dollars (PPP) |
| `analysis_scripts/` | figures and tables of the paper (Julia); `run_all.jl` runs all of them |

No data is stored here. The scripts read and write `material/data/`, next to this folder:

```text
material/data/
├── model_output/      model output, from Zenodo
├── recreation/        recreation evidence and coastal units, from Zenodo
└── outputs/           written by the scripts: analysis/, recreation/, wetland_assignment/
```

## Data

Download the files from Zenodo, https://doi.org/10.5281/zenodo.25093602 (version 2), and place them as follows.

| File | Folder |
| :--- | :--- |
| `country_2020PPP.csv`, `country_additional_2020PPP.csv`, `country_2020PPP_density.csv`, `country_2020PPP_<case>.csv` (six files), `floodplain_2020PPP.csv` | `material/data/model_output/` |
| `esvd_recreation_coastal_wetlands.csv`, `diva_coastal_units.csv` | `material/data/recreation/` |

## Reproducing the paper

Requirements: R 4.5 or later with `clubSandwich`, `ggplot2` and `maps`; Julia 1.10 or later.

```bash
# 1. recreation value function
cd material/code/recreation_BT
Rscript Regression_analysis.R
Rscript Validation.R

# 2. figures and tables
cd ../analysis_scripts
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. run_all.jl
```

Outputs are written to `material/data/outputs/`.

| Script | Output |
| :--- | :--- |
| `01_present_day_table.jl` | present-day global account |
| `02_global_maps.jl`, `02b_global_maps_cumulative.jl` | country maps of annual and cumulative value |
| `04_country_rankings.jl` | country rankings, rank concordance, shift of country shares |
| `05_sensitivity_decomposition.jl` | spread of 2100 value across pathways, accommodation and bounds |
| `06_wetland_area_trajectory.jl` | wetland area trajectories |
| `07_dominant_service_map.jl`, `07b_dominant_service_cumulative.jl` | maps of the dominant service |
| `08_value_per_area_map.jl` | value per unit wetland area |
| `09_trajectory_envelopes.jl` | service trajectories |
| `11_lorenz_curves.jl` | Lorenz curves and Gini coefficients |
| `12_regional_stacked_bars.jl` | regional composition |
| `13_temporal_stacked_3x3.jl`, `14_grid_3x3_shaded.jl` | trajectory grids of the nine scenarios |
| `15_export_global_tables.jl` | global annual, cumulative and discounted values |
| `16_accommodation_decomposition.jl` | accommodation decomposition, uniform and density-constrained allocation |
| `17_scc_path_sensitivity.jl` | carbon price sensitivity |
| `18_recreation_income_sensitivity.jl` | recreation value for alternative income elasticities |
| `19_replacement_cost_annualised.jl` | annualised replacement cost, avoided damage bounded by it |
| `20_flood_benchmark.jl` | benchmark of the flood protection estimates |
| `21_services_by_wetland_type.jl` | services by wetland type |
| `22_sensitivity_table.jl` | one-at-a-time sensitivity table |
| `23_coast_protection_statistics.jl` | statistics on protected and unprotected coasts and population density |

## Running the model

The model needs the DIVACoast.jl library (https://github.com/GlobalClimateForum/DIVACoast.jl) and the DIVA input database, which is available on request. The archived model output is sufficient to reproduce the paper.

```bash
julia -t auto,0 RESTCOAST_assessment_run_D2_4.jl                                        # nine main runs
RESTCOAST_WETLAND_ALLOCATION=density julia -t auto,0 RESTCOAST_assessment_run_D2_4.jl   # density-constrained allocation
RESTCOAST_SENSITIVITY=<case> julia -t auto,0 RESTCOAST_assessment_run_D2_4.jl           # one sensitivity case
```

Sensitivity cases (reference scenario SSP2-4.5 with medium accommodation): `slr_q17`, `slr_q83`, `damage_depth_0p5`, `damage_depth_2`, `attenuation_observed`, `minimum_protection`.

Each launch writes `RESTCOAST_COUNTRY<suffix>.csv`, `RESTCOAST_COUNTRY_additional<suffix>.csv` and `RESTCOAST_FLOODPLAIN<suffix>.csv`. Copy them to `material/data/model_output/` as `country<suffix>.csv`, `country_additional<suffix>.csv` and `floodplain.csv`, then convert:

```bash
cd material/code
Rscript PPP_conversion.R                      # country.csv -> country_2020PPP.csv
Rscript PPP_conversion.R country_additional   # -> country_additional_2020PPP.csv
Rscript PPP_conversion.R country_density      # -> country_2020PPP_density.csv
Rscript PPP_conversion.R country_slr_q17      # -> country_2020PPP_slr_q17.csv, same for the other cases
Rscript PPP_conversion.R floodplain           # -> floodplain_2020PPP.csv
```

`PPP_conversion.R` needs the R package `GDPuc`.

The two preprocessing scripts rebuild the wetland areas per floodplain and the recreation covariates from the source maps and grids. They need the DIVA data and are not required to reproduce the paper.

## Version 2

Version 2 accompanies the revised manuscript.

- **Wetland area.** The model now holds 141,766 km² of mangrove and 50,143 km² of saltmarsh in 21,792 floodplains (version 1: 211,913 km² and 73,051 km² in 24,439 floodplains). The earlier assignment of wetland area to floodplains overstated the area. The stock was regenerated from the source maps on the published coastal segmentation, each coastline segment counted once, and now agrees with them. The values of all three services are about a third lower.
- **Blue carbon.** The social cost of carbon rises by 2% per year from 2020. The model output holds constant 2020 prices; `analysis_scripts/helpers.jl` applies the growth (`SCC_GROWTH`).
- **Additional model runs.** Nine runs with a density-constrained allocation of the wetland change and six sensitivity runs.
- **Additional outputs.** Avoided damage by wetland type and in floodplains protected by dikes, and a floodplain table for the base year.
- **Analysis.** Scripts 18 to 23 are new.

## Citation and licence

Data: https://doi.org/10.5281/zenodo.22069636

See `LICENSE` for terms. Input datasets retain their original licences.

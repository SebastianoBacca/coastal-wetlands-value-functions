# Accommodation space shapes global coastal wetland benefits under sea level rise

Model code and analysis scripts for the paper.

The study values three coastal wetland ecosystem services: flood protection, blue carbon and recreation, for coastal floodplains worldwide from 2020 to 2100, under three combinations of climate and socio-economic scenarios and three wetland change scenarios projecting how much accommodation space wetlands have to migrate inland.

## Overview

One model, two supporting parts.

```mermaid
flowchart TD
    A["DIVA coastal database<br/>profiles, sea levels, population, assets"] --> M
    B["Wetland extents<br/>mangrove and saltmarsh"] --> M
    C["Recreation evidence<br/>96 records from 49 studies"] --> R
    R["R: Regression_analysis.R<br/>Validation.R"] -->|"4 coefficients"| M
    M["DIVACoast model<br/>Julia"] -->|"country_2020PPP.csv"| W
    W["wetland_analysis<br/>Julia"] --> O["Tables and figures<br/>manuscript and SI"]
```

**DIVACoast is th core model.** It assigns mangrove and saltmarsh geometries to 24,439 coastal floodplains, combines them with coastal profiles, extreme sea levels, population, assets and existing protection standards, then simulates flooding, reactive migration and wetland change to 2100 and values the three services in each five-year step. Everything else in this repository either supplies DIVACoast with a parameter or reads its output.

**The recreation value function is one of the three service valuations.** Flood protection and blue carbon are computed inside DIVACoast from physical quantities and published unit values. Recreation has no such unit, so its value function is estimated separately as a benefit-transfer meta-regression on published valuation studies and handed to DIVACoast as four coefficients. It is the only component of the valuation that is estimated rather than applied, which is why it is the only part written in R.

**The results analysis reads the model output.** It takes the country-level file DIVACoast produces and generates tables and figures for the analysis and the paper.

### How each service is valued

| Service | Valuation | Estimated where |
| :--- | :--- | :--- |
| Flood protection | Avoided expected annual damage. Wetlands attenuate water levels by shifting the location parameter of the fitted surge distribution | DIVACoast |
| Blue carbon | Sequestration rate multiplied by the social cost of carbon | DIVACoast |
| Recreation | Benefit transfer from a Cobb-Douglas meta-regression in population and income | Estimated in R, applied in DIVACoast |

Replacement cost is also reported for flood protection as a comparison measure, not as a welfare flow.

## Repository layout

```text
.
├── RESTCOAST_types_and_functions.jl                        DIVACoast model (Julia)
├── RESTCOAST_model_construction_only.jl
├── RESTCOAST_assessment_functions.jl
├── RESTCOAST_assessment_functions_wetland_projections.jl
├── RESTCOAST_assessment_function_adaptation.jl
├── RESTCOAST_assessment_run_D2_4.jl
├── helper_hspf_profile_modification.jl                     hypsometric profile utilities
├── helpers.jl
├── PPP_conversion.R                                        2011 to 2020 Int$ PPP conversion
├── data_preprocessing/
│   └── Global_wetland_assign.jl                            wetland extents to floodplains
├── recreation_BT/                                          recreation value function (R)
│   ├── Regression_analysis.R
│   └── Validation.R
├── analysis_scripts/                                       paper figures and tables (Julia)
│   ├── helpers.jl                                          service definitions, scenario filter
│   ├── run_all.jl                                          runs everything, applies paper filenames
│   ├── 01_present_day_table.jl ... 17_scc_path_sensitivity.jl
│   └── Project.toml, Manifest.toml                         pinned dependencies

```

Only scripts live under `code/`. All data, input and output alike, sits in `material/data/`, which is what gets deposited on Zenodo:

```text
material/data/
├── model_output/
│   └── country_2020PPP.csv                                 DIVACoast output, 46 MB
├── recreation/
│   ├── esvd_recreation_coastal_wetlands.csv                171 valuation records
│   ├── diva_coastal_units.csv                              24,647 coastal units
│   └── analysis_ready_rp.csv                               the 96 estimation records
└── outputs/
    ├── analysis/                                           paper figures, tables, exports
    └── recreation/
        ├── results/                                        coefficients, predictions, run record
        ├── tables/                                         table 1, tables S1-S8
        └── figures/                                        figures 1, 2, S1-S3
```

## Components

### 1. DIVACoast — the model

<details>
<summary>File roles</summary>

| File | Role |
| :--- | :--- |
| `RESTCOAST_types_and_functions.jl` | Data types, coastal profiles, wetland and covariate fields |
| `RESTCOAST_model_construction_only.jl` | Builds the global model from the input databases |
| `RESTCOAST_assessment_functions.jl` | Flood damage, attenuation, migration, blue carbon |
| `RESTCOAST_assessment_functions_wetland_projections.jl` | Wetland trajectories and the service value functions |
| `RESTCOAST_assessment_function_adaptation.jl` | Dike heightening and replacement cost |
| `RESTCOAST_assessment_run_D2_4.jl` | Run configuration, loads the recreation coefficients |
| `helper_hspf_profile_modification.jl` | Adds land area to hypsometric profiles |
| `data_preprocessing/Global_wetland_assign.jl` | Assigns mangrove and saltmarsh extents to floodplains |

</details>

Output is the country-level file `country_2020PPP.csv` consumed by `analysis_scripts/`.

### 2. Recreation value function — R

Two scripts in `recreation_BT/`. `Regression_analysis.R` estimates the transfer function and predicts every coastal unit. `Validation.R` validates it out of sample by holding out one continent at a time, derives empirical transfer intervals, and stress tests the function across 810 scenarios.

```text
value/km2/yr = exp(4.2487) * (1 + population within 50 km)^0.1560
                           * (GDP per capita, PPP)^0.4745
```

Estimated on 96 revealed-preference records from 49 studies across six continents.

### 3. Paper figures and tables — Julia

Scripts in `analysis_scripts/`, one per output, reading `data/country_2020PPP.csv`. `run_all.jl` runs all seventeen in one process and renames the outputs to the filenames the LaTeX sources include. `helpers.jl` holds the service definitions, colour scheme and scenario filter shared by all of them.

<details>
<summary>Which script makes which figure or table</summary>

| Script | Output in the paper |
| :--- | :--- |
| `01_present_day_table.jl` | Table 1, present-day global account |
| `02_global_maps.jl` | SI maps of 2020 annual value, per service |
| `02b_global_maps_cumulative.jl` | Main-text cumulative avoided-damage map, SI companions |
| `04_country_rankings.jl` | SI rank-concordance figure, top-country tables |
| `05_sensitivity_decomposition.jl` | SI variance decomposition |
| `06_wetland_area_trajectory.jl` | SI wetland-area trajectories |
| `07_dominant_service_map.jl` | SI dominant-service map, 2020 |
| `07b_dominant_service_cumulative.jl` | SI dominant-service maps at 1% and 3% discounting |
| `08_value_per_area_map.jl` | SI value-per-unit-area map |
| `09_trajectory_envelopes.jl` | Main-text service trajectories, SI replacement-cost trajectory |
| `11_lorenz_curves.jl` | SI Lorenz curves and Gini coefficients |
| `12_regional_stacked_bars.jl` | SI regional decomposition |
| `13_temporal_stacked_3x3.jl` | SI 3x3 trajectory panels |
| `14_grid_3x3_shaded.jl` | SI shaded scenario grid |
| `15_export_global_tables.jl` | Global annual and cumulative exports quoted in the text |
| `16_accommodation_decomposition.jl` | Main-text accommodation decomposition |
| `17_scc_path_sensitivity.jl` | SI carbon-price path sensitivity |

</details>

Five figures are not produced by code: `diva_flow.pdf`, `AD_draw_revised.pdf` and `RC_draw_revised.pdf` are drawn diagrams, and `Figure_4.pdf` and `Figure_5.pdf` are GIS illustrations of the wetland to floodplain assignment.

## Reproducing

**Requirements.** R 4.5 or later with `clubSandwich`, `ggplot2` and `maps`. Julia 1.10 or later; dependencies are pinned in `analysis_scripts/Project.toml`.

Both steps are run from a terminal, from inside their own folder. Neither reads the shell's working directory: paths resolve relative to the script file, so the folder can be cloned anywhere.

**1. Recreation value function**

```bash
cd material/code/recreation_BT
Rscript Regression_analysis.R
Rscript Validation.R
```

Runs in under a minute. `Validation.R` must run second, since it reads the model and predictions the first script writes. Outputs land in `material/data/outputs/recreation/`.

**2. Paper figures and tables**

```bash
cd material/code/analysis_scripts
julia --project=. -e "using Pkg; Pkg.instantiate()"
julia --project=. run_all.jl
```

`instantiate` is needed once, to install the pinned dependencies. `run_all.jl` then runs all seventeen scripts in a single process and renames the outputs to the filenames the LaTeX sources include. Expect a few minutes. Everything lands in `material/data/outputs/analysis/`.

Individual scripts can also be run on their own, for example `julia --project=. 16_accommodation_decomposition.jl`. The one exception is `17_scc_path_sensitivity.jl`, which reads the `global_annual.csv` written by `15_export_global_tables.jl`, so run that one first. Scripts run individually keep their own output names rather than the publication ones.

### Where the data is

No data is stored under `code/`. Everything the scripts read and write lives in `material/data/`, so the whole data record can be archived on Zenodo independently of the repository. Paths below are relative to `material/`.

**Inputs**

| Path | Read by |
| :--- | :--- |
| `data/model_output/country_2020PPP.csv` | every script in `analysis_scripts/` |
| `data/recreation/esvd_recreation_coastal_wetlands.csv` | `Regression_analysis.R` |
| `data/recreation/diva_coastal_units.csv` | `Regression_analysis.R`, `Validation.R` |
| `data/recreation/analysis_ready_rp.csv` | written by `Regression_analysis.R`, read by `Validation.R` |

**Outputs**

| Path | Contents |
| :--- | :--- |
| `data/outputs/analysis/` | every paper and SI figure produced by code, plus the numerical exports and the present-day table |
| `data/outputs/recreation/results/` | model coefficients, DIVA predictions, error multipliers, run record |
| `data/outputs/recreation/tables/` | table 1 and tables S1-S8 |
| `data/outputs/recreation/figures/` | figures 1, 2 and S1-S3 |


> [!NOTE]
> Running the DIVACoast model itself requires the full DIVA input database, which is available upon request in a single JLD2 file. The archived `country_2020PPP.csv` is its output, so every result in the paper can be reproduced from that file without rerunning the model.

## Data

All input datasets are open and cited in the manuscript. Monetary values are constant 2020 international dollars at purchasing power parity throughout.

### What is archived on Zenodo

Zenodo accepts one deposit, so it holds **the three input files only**. Everything else in `material/data/` is an output that this repository regenerates in minutes.

| Archived file | Place it at | Size |
| :--- | :--- | ---: |
| `country_2020PPP.csv` | `material/data/model_output/` | 46 MB |
| `esvd_recreation_coastal_wetlands.csv` | `material/data/recreation/` | 65 KB |
| `diva_coastal_units.csv` | `material/data/recreation/` | 12 MB |

These three cannot be rebuilt from anything in this repository. `country_2020PPP.csv` is the DIVACoast run output and needs the full DIVA input database to regenerate; the other two are the frozen recreation evidence base and the coastal-unit covariates.

Nothing else is deposited. Figures, LaTeX table sources and the CSVs whose contents are printed in the manuscript or SI are all either visible in the paper or reproduced by running the code. `analysis_ready_rp.csv` is also omitted, since `Regression_analysis.R` rebuilds it from the evidence base.

### Reproducing the paper from the archive

1. Clone this repository.
2. Download the three files from the Zenodo record and place them as in the table above, creating `material/data/model_output/` and `material/data/recreation/` if needed.
3. Run the two steps under [Reproducing](#reproducing).

Everything under `material/data/outputs/` is then written from scratch. The complete input and output layout is shown in [Repository layout](#repository-layout) above, so you can check what should exist before and after each step.

### Currency conversion

**World Development Indicators** — The World Bank (`wb_wdi_linked`)

| | |
| :--- | :--- |
| Used for | Converting all monetary values to constant 2020 international dollars |
| Series | Purchasing power parity conversion factors and the linked GDP deflator |
| Retrieved | 30 April 2024 |
| Source | https://databank.worldbank.org/source/world-development-indicators |

The linked GDP deflator series is used rather than the unlinked one, so that
values remain comparable across countries and years where a country's series
has been rebased.

`PPP_conversion.R` performs the conversion. DIVACoast reports in constant 2011
international dollars; this script rebases the monetary columns to 2020 and
writes `country_2020PPP.csv`, the file every analysis script reads. It falls
back through four steps per country: exact conversion factors, then
interpolation of that country's own factors, then the mean factor for its UN
subregion, and finally `NA` where no defensible conversion exists. It needs the
`GDPuc` package and the unconverted `country.csv` which is available upon request.

```bash
cd material/code
Rscript PPP_conversion.R
```

Running it is optional. `country.csv` is not on Zenodo because the converted
file is deposited instead, so this script is included for transparency about how
the archived values were produced rather than as a step you need to repeat.

## Citation and licence

Zenodo DOI: 
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22069637.svg)](https://doi.org/10.5281/zenodo.22069637)

See  `LICENSE` for terms. Input datasets retain their original licences.

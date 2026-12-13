using Pkg

#Pkg.activate("../../../../../diva_library") #workstation path 
#Pkg.activate("C:/Users/sebas/DIVA/diva_library") #windows
Pkg.activate("/Users/sebapp/Documents/DIVA/diva_library") #mac

# Installs missing dependencies
Pkg.instantiate()

# Includes DIVACoast.jl module
#include("../../../../../diva_library/src/DIVACoast.jl") #workstation path 
#include("C:/Users/sebas/DIVA/diva_library/src/DIVACoast.jl") #windows
include("/Users/sebapp/Documents/DIVA/diva_library/src/DIVACoast.jl") #mac

using .DIVACoast

using CSV
using NearestNeighbors
using DataFrames
using Distances
using LsqFit
using Distributions
using NCDatasets
using Logging
using IterTools
using Printf

using JLD2

cd(@__DIR__)

#additional runs, selected with environment variables (not set: main analysis, the nine uniform runs)
#RESTCOAST_WETLAND_ALLOCATION = "density": density-constrained allocation of the wetland-area change (see WETLAND_ALLOCATION), nine runs
#RESTCOAST_SENSITIVITY: one assumption changed at a time, SSP2-4.5 with medium accommodation only
#  "slr_q17", "slr_q83": 17th and 83rd percentile of sea-level rise
#  "damage_depth_0p5", "damage_depth_2": water depth of half damage 0.5 m and 2 m (see ASSET_HALF_DAMAGE_DEPTH)
#  "attenuation_observed": low attenuation rates at observed surge gradients (see ATT_SM_LOW), read from the "_low" outputs
#  "minimum_protection": unprotected floodplains with more than 30 people per km² get a 1-in-10-year standard (see my_initial_protection_table)
wetland_allocation = get(ENV, "RESTCOAST_WETLAND_ALLOCATION", "uniform")
sensitivity_run = get(ENV, "RESTCOAST_SENSITIVITY", "none")
wetland_allocation in ("uniform", "density") || error("unknown RESTCOAST_WETLAND_ALLOCATION: $wetland_allocation")
sensitivity_run in ("none", "slr_q17", "slr_q83", "damage_depth_0p5", "damage_depth_2", "attenuation_observed", "minimum_protection") || error("unknown RESTCOAST_SENSITIVITY: $sensitivity_run")
#every additional run writes its own log and output files
output_suffix = (wetland_allocation == "density" ? "_density" : "") * (sensitivity_run == "none" ? "" : "_" * sensitivity_run)

global_logger(DIVALogger("$(ENV["DIVA_DATA"])/output/RESTCOAST_runs/01_paper_coastal_wetlands_valuation/restcoast_runs$(output_suffix).log"))


const MODEL_CACHE_PATH = "$(ENV["DIVA_DATA"])/project_data/RESTCOAST/model_construction/01_paper_wetland_valuation/RESTCOAST_global_model_recreation_meta.jld2"

#inputs for the recreation meta-regression
const RECREATION_RESULTS_DIR = "$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/recreation_meta_regression"
const _recreation_coef_df = CSV.read(joinpath(RECREATION_RESULTS_DIR, "diva_model_coefficients.csv"), DataFrame)
const RECREATION_COEFFICIENTS = Dict(String(row.parameter) => Float64(row.value) for row in eachrow(_recreation_coef_df))
const _recreation_error_df = CSV.read(joinpath(RECREATION_RESULTS_DIR, "diva_error_multipliers.csv"), DataFrame)
const RECREATION_LOWER_FACTOR = Float64(_recreation_error_df[_recreation_error_df.quantile .== 0.90, :multiply_prediction_by][1])
const RECREATION_UPPER_FACTOR = Float64(_recreation_error_df[_recreation_error_df.quantile .== 0.10, :multiply_prediction_by][1])
const _recreation_covariate_df = CSV.read(joinpath(RECREATION_RESULTS_DIR, "diva_recreation_covariates.csv"), DataFrame)
const RECREATION_BASELINE = Dict(Int(row.fpid) => (Float64(row.pop_50km), Float64(row.gdp_pc)) for row in eachrow(_recreation_covariate_df))

@info "Recreation handoff" directory=RECREATION_RESULTS_DIR coefficients=RECREATION_COEFFICIENTS lower_factor=RECREATION_LOWER_FACTOR upper_factor=RECREATION_UPPER_FACTOR baseline_units=length(RECREATION_BASELINE)

country_data = (CSV.read("$(ENV["DIVA_DATA"])/population/totalpop_GHSL_2015_COUNTRY.csv", DataFrame))
country_pop = Dict(country_data.countryid .=> country_data.totalpop)

@info "load SSP scenarios"
population_scenario = SSPScenarioReader{AnnualGrowthPercentage}(CSV.read("$(ENV["DIVA_DATA"])/scenarios/ssp/IIASA_pop_growth.csv", DataFrame))
gdp_scenario = SSPScenarioReader{AnnualGrowthPercentage}(CSV.read("$(ENV["DIVA_DATA"])/scenarios/ssp/OECD_GDP_growth.csv", DataFrame))

Base.@kwdef struct DIVA_configuration_classic
  maintenance_factor::Float64 = 0.01
  exdam_rtol::Float64 = 0.01
  deconstruction_cost_factor::Float64 = 0.0
  minimal_exposure_to_compute_exdam::Float64 = 0.1
  minimal_exposure_to_compute_exdam_rp::Float64 = 10000
  simplified_cba_test::Bool = false
end

include("RESTCOAST_assessment_functions_wetland_projections.jl")
include("RESTCOAST_assessment_functions.jl")
include("RESTCOAST_assessment_function_adaptation.jl")
WETLAND_ALLOCATION[] = wetland_allocation

adjust_initial_population(country_pop, population_scenario, 2015, 2020)

include("RESTCOAST_types_and_functions.jl")

if isfile(MODEL_CACHE_PATH)
  @info "Loading existing RESTCOAST global_model from $MODEL_CACHE_PATH"
  global_model = JLD2.jldopen(MODEL_CACHE_PATH, "r") do file
    file["RESTCOAST_global_model"]
  end
  @info "Loaded model with $(length(global_model.children)) countries"
else
  @info "Creating new global_model"
  include("RESTCOAST_model_construction_only.jl")
  @info "Saving RESTCOAST_global_model to $MODEL_CACHE_PATH"
  JLD2.jldopen(MODEL_CACHE_PATH, "w") do file
    file["RESTCOAST_global_model"] = global_model
  end
end

output = Dict{String,DataFrame}("GLOBAL" => DataFrame(), "COUNTRY" => DataFrame())

vlm = Dict()

#dike unit costs
country_data = (CSV.read("$(ENV["DIVA_DATA"])/databases/country_seadike_unitcost_abs_USD2011.csv", DataFrame))
dike_cost = Dict(country_data.locationid .=> collect(zip(country_data.seadike_unit_cost_rural, country_data.seadike_unit_cost_urban)))

slr_cell_indices_fp = Dict{Int,Tuple{Int,Int}}()
slr_cell_indices_cls = Dict{Int,Tuple{Int,Int}}()

local_compress(mtlock) = function (lcm::LocalCoastalImpactModel)
  compress_multithread!(lcm.coastal_plain_model, mtlock)
end

@info "compress data"
mtlock = ReentrantLock()
apply_multithread(global_model, local_compress(mtlock), "GADM1")

run_number = 0
scenario_combinations = [("126", "SSP1", "medium", 0.5), ("245", "SSP2", "medium", 0.5), ("585", "SSP5", "medium", 0.5)]
wetland_scenarios = [(5, "low"), (20, "medium"), (300, "high")]
if sensitivity_run != "none"
  scenario_combinations = [("245", "SSP2", "medium", sensitivity_run == "slr_q17" ? 0.17f0 : sensitivity_run == "slr_q83" ? 0.83f0 : 0.5)]
  wetland_scenarios = [(20, "medium")]
end
for scenario_combination in scenario_combinations
  rcp = scenario_combination[1]
  ssp = scenario_combination[2]
  conf = scenario_combination[3]
  quant = scenario_combination[4]

  @info "load SLR scenario $(ENV["DIVA_DATA"])/scenarios/slr/AR6_Projections/orig/preprocessed/total_ssp$(rcp)_$(conf)_confidence_values.nc"
  slr_scenario = SLRScenarioReader("$(ENV["DIVA_DATA"])/scenarios/slr/AR6_Projections/orig/preprocessed/total_ssp" * rcp * "_" * conf * "_confidence_values.nc", "sea_level_change", "lon", "lat", "time", "quantile")
  quant_ind = quantile_index(slr_scenario, quant)

  for migr in [true] #migration on
    for ada in ["Constant flood protection standards"]
      @info "starting adaptation scenario - RCP: $rcp  SSP: $ssp conf: $conf quantile: $quant adaptation: $ada migration: $migr"
      println("RCP: $rcp, SSP: $ssp, conf: $conf, quantile: $quant, Adaptation: $ada, Migration: $migr")
      @info "start computations"
      for wetland_scen in wetland_scenarios
        wetland_pop = wetland_scen[1]
        wetland_label = wetland_scen[2]
        global run_number += 1
        @info "compute run $run_number - RCP: $rcp SSP: $ssp conf: $conf quant: $quant ada: $ada migr: $migr wetland: $wetland_label"
        println("RCP: $rcp, SSP: $ssp, conf: $conf, quantile: $quant, Adaptation: $ada, Migration: $migr, Wetland: $wetland_label")
        @info "copy of the global model for the run"
        global_model_for_run = deepcopy(global_model)
        slr_reference_2020 = Dict{Int,Float64}()
        for times in partition([2020, 2020, 2025, 2030, 2035, 2040, 2045, 2050, 2055, 2060, 2065, 2070, 2075, 2080, 2085, 2090, 2095, 2100], 2, 1)
          time = times[2]
          prev_time = times[1]
          timespan = time - prev_time
          @info "  → timestep $prev_time → $time (Δ=$timespan yr) | run $run_number | RCP: $rcp SSP: $ssp quant: $quant ada: $ada migr: $migr wetland: $wetland_label"
          #SLR and socioeconomic drivers
          @info "computing SLR + socioeconomic drivers"
          slr(global_model_for_run, slr_scenario, vlm, quant_ind, slr_cell_indices_fp, slr_cell_indices_cls, time, prev_time, slr_reference_2020)
          socio_economic_development(global_model_for_run, population_scenario, gdp_scenario, ssp, prev_time, time)
          if (time == 2020)
            @info "initial protection (baseline year)"
            #2020 population density per floodplain, used to allocate the wetland-area change (see WETLAND_ALLOCATION)
            record_floodplain_population_density!(global_model_for_run)
            initial_protection(global_model_for_run, dike_cost)
          else
            @info "wetland change and adaptation"
            global_coastal_wetland_change!(global_model_for_run, timespan, time, rcp, wetland_pop)
            adaptation(global_model_for_run, ada, migr, dike_cost, timespan)
          end
          #Compute impacts & benefits
          @info "computing impacts (exposure, damages, attenuated, avoided)"
          compute_exposure(global_model_for_run)
          compute_damages(global_model_for_run)
          compute_attenuated_damages(global_model_for_run)
          compute_avoided_damages(global_model_for_run)
          @info "computing benefits (blue carbon, recreation)"
          compute_blue_carbon_benefits(global_model_for_run) #blue-carbon benefit
          compute_recreation_benefits_meta(global_model_for_run) #recreation benefit
          aggregate_wetland_areas(global_model_for_run)
          collect_data(global_model_for_run, output, [time, ssp, rcp, quant, ada, migr, wetland_label], ["locationid", "time", "ssp", "rcp", "quantile", "adaptation", "migration", "wetland_scenario"])
          standardize_output!(output, [:locationid, :ssp, :rcp, :quantile, :adaptation, :migration, :wetland_scenario, :time])
          @info "    writing CSV outputs for time=$time"
          for (level, data) in output
            CSV.write("$(ENV["DIVA_DATA"])/output/RESTCOAST_runs/01_paper_coastal_wetlands_valuation/RESTCOAST_" * level * output_suffix * ".csv", data, append=!(run_number == 1 && time == 2020))
            empty!(data)
          end
          #additional country outputs: avoided damages by wetland type, income growth used by the recreation function
          CSV.write("$(ENV["DIVA_DATA"])/output/RESTCOAST_runs/01_paper_coastal_wetlands_valuation/RESTCOAST_COUNTRY_additional$(output_suffix).csv", collect_additional_country_outputs(global_model_for_run, [time, ssp, rcp, quant, ada, migr, wetland_label]), append=!(run_number == 1 && time == 2020))
          #floodplain table of the base year: coastline, population density, protection and avoided damages of every FP unit
          if (run_number == 1 && time == 2020)
            CSV.write("$(ENV["DIVA_DATA"])/output/RESTCOAST_runs/01_paper_coastal_wetlands_valuation/RESTCOAST_FLOODPLAIN$(output_suffix).csv", collect_floodplain_table(global_model_for_run))
          end
          @info "finished timestep $time"
        end # time loop
        @info "finished run $run_number (wetland: $wetland_label)"
      end # wetland loop
    end # adaptation loop
  end # migration loop
end # combination loop
@info "finished computations"


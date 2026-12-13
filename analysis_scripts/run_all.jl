# Runs every analysis script in one Julia process and renames the outputs to the names used in the paper.
#   julia --project=. run_all.jl

const SCRIPTS = [
    "01_present_day_table.jl",
    "02_global_maps.jl",
    "02b_global_maps_cumulative.jl",
    "04_country_rankings.jl",
    "05_sensitivity_decomposition.jl",
    "06_wetland_area_trajectory.jl",
    "07_dominant_service_map.jl",
    "07b_dominant_service_cumulative.jl",
    "08_value_per_area_map.jl",
    "09_trajectory_envelopes.jl",
    "11_lorenz_curves.jl",
    "12_regional_stacked_bars.jl",
    "13_temporal_stacked_3x3.jl",
    "14_grid_3x3_shaded.jl",
    "15_export_global_tables.jl",
    "16_accommodation_decomposition.jl",
    "17_scc_path_sensitivity.jl",
    "19_replacement_cost_annualised.jl",
    "20_flood_benchmark.jl",
    "18_recreation_income_sensitivity.jl",
    "21_services_by_wetland_type.jl",
    "22_sensitivity_table.jl",
    "23_coast_protection_statistics.jl",
]

# Script output rename
const PUBLICATION_NAMES = [
    "map_ad_2020"                    => "SSP2_rcp245_medium_AD",
    "map_bc_2020"                    => "SSP2_rcp245_medium_BC",
    "map_rec_2020"                   => "SSP2_rcp245_medium_recr",
    "map_ad_cumulative"              => "SSP2_rcp245_medium_AD_cumulative",
    "map_bc_cumulative"              => "SSP2_rcp245_medium_BC_cumulative",
    "map_rec_cumulative"             => "SSP2_rcp245_medium_recr_cumulative",
    "map_dominant_service_ad"        => "SSP2_rcp245_medium_dominant_ESS",
    "map_dominant_service_ad_cum_r1" => "SSP2_rcp245_medium_dominant_ESS_cum_1pct",
    "map_dominant_service_ad_cum_r3" => "SSP2_rcp245_medium_dominant_ESS_cum_3pct",
    "trajectory_envelopes"           => "service_trajectory_envelopes",
    "temporal_stacked_3x3_ad"        => "trajectories_3x3_stacked",
]

const HERE    = @__DIR__
const RESULTS = normpath(joinpath(HERE, "..", "..", "data", "outputs", "analysis"))

function run_script(script)
    mod = Module(Symbol("Run_", replace(script, r"[.\-]" => "_")))
    Core.eval(mod, :(const __SCRIPTDIR__ = $HERE))
    Core.eval(mod, :(include(p::AbstractString) = Base.include($mod, joinpath(__SCRIPTDIR__, p))))
    Base.include(mod, joinpath(HERE, script))
end

failures = String[]
for script in SCRIPTS
    print("$script ... ")
    try
        run_script(script)
        println("ok")
    catch err
        println("FAILED: ", sprint(showerror, err))
        push!(failures, script)
    end
end

for (from, to) in PUBLICATION_NAMES
    src, dst = joinpath(RESULTS, from * ".pdf"), joinpath(RESULTS, to * ".pdf")
    isfile(src) && mv(src, dst; force = true)
end

println()
if isempty(failures)
    println("All scripts completed. Outputs in ", RESULTS)
else
    println("Failed: ", join(failures, ", "))
end

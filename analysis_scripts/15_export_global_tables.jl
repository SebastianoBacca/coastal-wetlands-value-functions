# Global annual and cumulative numerical exports, aggregated from the
# country-level file. Carries both blue-carbon price series: `bc_scc_mean` is
# the central US$283 convention used in the manuscript, `blue_carbon_benefit`
# the low-price sensitivity.

include("helpers.jl")

df = filter_main_text(load_data("country_2020PPP.csv"))

const EXPORT_COLS = [
    :RC_high, :RC_low, :RC_med,
    :expected_annual_damages_avoided_high,
    :expected_annual_damages_avoided_low,
    :expected_annual_damages_avoided_med,
    :bc_scc_mean, :bc_scc_mean_low, :bc_scc_mean_high,
    :blue_carbon_benefit, :blue_carbon_benefit_low, :blue_carbon_benefit_high,
    :bc_scc_high, :bc_scc_high_low, :bc_scc_high_high,
    :ecotourism_benefit, :ecotourism_benefit_lower, :ecotourism_benefit_upper,
    :mangrove_bc_scc_mean, :mangrove_bc_scc_mean_low, :mangrove_bc_scc_mean_high,
    :mangrove_blue_carbon, :mangrove_blue_carbon_low, :mangrove_blue_carbon_high,
    :mangrove_ecotourism_benefit,
    :mangrove_ecotourism_benefit_lower,
    :mangrove_ecotourism_benefit_upper,
    :saltmarsh_bc_scc_mean, :saltmarsh_bc_scc_mean_low, :saltmarsh_bc_scc_mean_high,
    :saltmarsh_blue_carbon, :saltmarsh_blue_carbon_low, :saltmarsh_blue_carbon_high,
    :saltmarsh_ecotourism_benefit,
    :saltmarsh_ecotourism_benefit_lower,
    :saltmarsh_ecotourism_benefit_upper,
]

safe_sum_col(x) = sum(safe_value, x)

annual = combine(
    groupby(df, [:ssp, :rcp, :wetland_scenario, :time]),
    EXPORT_COLS .=> safe_sum_col .=> EXPORT_COLS,
)
sort!(annual, [:rcp, :wetland_scenario, :time])

function trapezoid(years, values)
    sum((values[i] + values[i + 1]) / 2 * (years[i + 1] - years[i])
        for i in 1:(length(years) - 1))
end

cumulative = combine(groupby(annual, [:ssp, :rcp, :wetland_scenario])) do sub
    sort!(sub, :time)
    years = Int.(sub.time)
    pairs = [Symbol(:cum_, col) => trapezoid(years, Float64.(sub[!, col]))
             for col in EXPORT_COLS]
    DataFrame(; pairs...)
end
sort!(cumulative, [:rcp, :wetland_scenario])

outdir = OUTPUT_DIR
mkpath(outdir)
CSV.write(joinpath(outdir, "global_annual.csv"), annual)
CSV.write(joinpath(outdir, "cumulative_global.csv"), cumulative)

ref_annual = filter(r -> r.rcp == REF_RCP &&
                         r.wetland_scenario == REF_WETLAND &&
                         r.time == 2020, annual)
ref_cumulative = filter(r -> r.rcp == REF_RCP &&
                             r.wetland_scenario == REF_WETLAND, cumulative)
@assert nrow(ref_annual) == 1
@assert nrow(ref_cumulative) == 1
@assert isapprox(ref_annual.bc_scc_mean[1], 56.884827e9; rtol=1e-6)
@assert isapprox(ref_cumulative.cum_bc_scc_mean[1], 4.527994e12; rtol=1e-6)

println("Wrote results/{global_annual.csv,cumulative_global.csv}")
println("Central blue carbon is explicit as bc_scc_mean / cum_bc_scc_mean.")

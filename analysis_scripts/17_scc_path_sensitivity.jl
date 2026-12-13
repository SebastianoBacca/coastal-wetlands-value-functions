# Service composition of the reference scenario for alternative levels and growth rates of the social
# cost of carbon. Run 15_export_global_tables.jl first.

using CSV, DataFrames

const CENTRAL_SCC_2020 = 283.0
const CENTRAL_GROWTH = 0.02   # must equal SCC_GROWTH in helpers.jl (checked below)
const REF_SSP = "SSP2"
const REF_RCP = 245
const REF_WETLAND = "medium"

function trapezoid(years, values)
    length(years) == length(values) || error("Years and values differ in length")
    length(years) > 1 || error("At least two time steps are required")
    return sum(diff(years) .* (values[1:end-1] .+ values[2:end]) ./ 2)
end

assumptions = [
    (id = "rising_283_2pct", label = "US\$283 rising 2% yr^-1 (central)", scc_2020 = 283.0, growth = 0.02),
    (id = "constant_283", label = "US\$283 constant", scc_2020 = 283.0, growth = 0.0),
    (id = "rising_283_1pct", label = "US\$283 rising 1% yr^-1", scc_2020 = 283.0, growth = 0.01),
    (id = "rising_283_3pct", label = "US\$283 rising 3% yr^-1", scc_2020 = 283.0, growth = 0.03),
    (id = "rising_32_2pct", label = "US\$32 rising 2% yr^-1", scc_2020 = 32.0, growth = 0.02),
    (id = "rising_874_2pct", label = "US\$874 rising 2% yr^-1", scc_2020 = 874.0, growth = 0.02),
]

annual_path = joinpath(@__DIR__, "..", "..", "data", "outputs", "analysis", "global_annual.csv")
isfile(annual_path) || error("Missing results/global_annual.csv; run 15_export_global_tables.jl first")
annual = CSV.read(annual_path, DataFrame)

ref = filter(r -> r.ssp == REF_SSP && r.rcp == REF_RCP &&
                  r.wetland_scenario == REF_WETLAND, annual)
sort!(ref, :time)
nrow(ref) == 17 || error("Expected 17 five-year model steps from 2020 to 2100")

years = Float64.(ref.time)
ad = Float64.(ref.expected_annual_damages_avoided_med)
bc_central = Float64.(ref.bc_scc_mean)
# series at the constant 2020 price, recovered from the central rising series
bc_at_283 = bc_central ./ (1 + CENTRAL_GROWTH) .^ (years .- 2020)
recreation = Float64.(ref.ecotourism_benefit)

rows = NamedTuple[]
for a in assumptions
    scc_path = a.scc_2020 .* (1 + a.growth) .^ (years .- 2020)
    bc = bc_at_283 .* (scc_path ./ CENTRAL_SCC_2020)
    crossover_index = findfirst(ad .>= bc)   # nothing: no crossover by 2100

    cumulative_ad = trapezoid(years, ad)
    cumulative_bc = trapezoid(years, bc)
    cumulative_recreation = trapezoid(years, recreation)
    cumulative_total = cumulative_ad + cumulative_bc + cumulative_recreation

    push!(rows, (
        assumption_id = a.id,
        assumption = a.label,
        ssp = REF_SSP,
        rcp = REF_RCP,
        wetland_scenario = REF_WETLAND,
        scc_2020_usd_per_tco2 = a.scc_2020,
        annual_real_growth_percent = 100 * a.growth,
        scc_2100_usd_per_tco2 = scc_path[end],
        annual_crossover_first_model_step = crossover_index === nothing ? missing : Int(years[crossover_index]),
        cumulative_avoided_damage_usd = cumulative_ad,
        cumulative_blue_carbon_usd = cumulative_bc,
        cumulative_recreation_usd = cumulative_recreation,
        cumulative_total_usd = cumulative_total,
        avoided_damage_share_percent = 100 * cumulative_ad / cumulative_total,
        blue_carbon_share_percent = 100 * cumulative_bc / cumulative_total,
        recreation_share_percent = 100 * cumulative_recreation / cumulative_total,
    ))
end

out = DataFrame(rows)
rising = only(eachrow(filter(:assumption_id => ==("rising_283_2pct"), out)))
@assert isapprox(rising.cumulative_blue_carbon_usd, trapezoid(years, bc_central); rtol = 1e-10)
@assert rising.annual_crossover_first_model_step == 2075
@assert isapprox(rising.cumulative_avoided_damage_usd, 7.51255481580319e12; rtol = 1e-10)
@assert isapprox(rising.cumulative_blue_carbon_usd, 7.46978861150484e12; rtol = 1e-10)
@assert isapprox(rising.cumulative_recreation_usd, 1.09787945950912e12; rtol = 1e-10)

output_path = joinpath(@__DIR__, "..", "..", "data", "outputs", "analysis", "scc_path_sensitivity.csv")
CSV.write(output_path, out)
println("Wrote results/scc_path_sensitivity.csv")
show(stdout, MIME("text/plain"), out)
println()

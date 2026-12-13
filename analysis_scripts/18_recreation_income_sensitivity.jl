# Recreation value for alternative income elasticities.
# Block 1: elasticity changed after 2020 only, from the income growth factor of the additional country output.
# Block 2: function refitted with the elasticity fixed (recreation_BT/Validation.R), evaluated at floodplain level.

include("helpers.jl")

const RECREATION_DIR = normpath(joinpath(DATA_DIR, "..", "recreation"))
const RECREATION_OUT = normpath(joinpath(DATA_DIR, "..", "outputs", "recreation"))

function read_recreation_file(path)
    isfile(path) || error("missing input: $path\n  run the recreation_BT scripts first, see README")
    return CSV.read(path, DataFrame)
end

const COEFFICIENTS = read_recreation_file(joinpath(RECREATION_OUT, "results", "diva_model_coefficients.csv"))
const CENTRAL_ELASTICITY = only(COEFFICIENTS.value[COEFFICIENTS.parameter .== "elasticity_gdp_per_capita"])
const ELASTICITIES_AFTER_2020 = [0.0, CENTRAL_ELASTICITY, 0.74, 1.0]

function trapezoid(years, values)
    length(years) == length(values) || error("Years and values differ in length")
    length(years) > 1 || error("At least two time steps are required")
    return sum(diff(years) .* (values[1:end-1] .+ values[2:end]) ./ 2)
end

let
    scenario_keys = [COUNTRY_COL, :ssp, :rcp, :wetland_scenario, :time]
    main = filter_main_text(load_data("country_2020PPP.csv"))
    extra = filter_main_text(load_data("country_additional_2020PPP.csv"))

    df = innerjoin(main[!, vcat(scenario_keys, [:expected_annual_damages_avoided_med, :bc_scc_mean,
                                                 :ecotourism_benefit, :totalpop, :wetlands_area])],
                   extra[!, vcat(scenario_keys, [:recreation_income_growth_factor])],
                   on = scenario_keys)
    nrow(df) == nrow(main) || error("Additional country output does not match the main file")
    base_year = filter(:time => ==(2020), df)
    all(isapprox.(base_year.recreation_income_growth_factor, 1.0; rtol = 1e-8)) ||
        error("Income growth factor is not 1 in 2020")

    refits = read_recreation_file(joinpath(RECREATION_OUT, "tables", "table_S3b_income_elasticity_refits.csv"))
    units = read_recreation_file(joinpath(RECREATION_DIR, "diva_coastal_units.csv"))
    units = filter(r -> r.wetland_km2 > 0 && r.gdp_pc > 0, units)

    rows = NamedTuple[]
    for scenario in groupby(df, [:ssp, :rcp, :wetland_scenario])
        years = sort(unique(scenario.time))
        steps = Float64.(years)
        at_year(values, y) = values[scenario.time .== y]
        ad = [sum(safe_value, at_year(scenario.expected_annual_damages_avoided_med, y)) for y in years]
        bc = [sum(safe_value, at_year(scenario.bc_scc_mean, y)) for y in years]
        central = [sum(safe_value, at_year(scenario.ecotourism_benefit, y)) for y in years]
        cumulative_ad = trapezoid(steps, ad)
        cumulative_bc = trapezoid(steps, bc)
        add_row(variant, elasticity, annual) = begin
            cumulative = trapezoid(steps, annual)
            push!(rows, (
                ssp = scenario.ssp[1],
                rcp = scenario.rcp[1],
                wetland_scenario = scenario.wetland_scenario[1],
                variant = variant,
                income_elasticity = elasticity,
                recreation_2020_usd = annual[1],
                recreation_2100_usd = annual[end],
                cumulative_recreation_usd = cumulative,
                cumulative_total_usd = cumulative_ad + cumulative_bc + cumulative,
                recreation_share_percent = 100 * cumulative / (cumulative_ad + cumulative_bc + cumulative),
            ))
        end

        # Block 1: elasticity changed after 2020 only
        for elasticity in ELASTICITIES_AFTER_2020
            recreation = safe_value.(scenario.ecotourism_benefit) .*
                         scenario.recreation_income_growth_factor .^ (elasticity - CENTRAL_ELASTICITY)
            add_row("elasticity changed after 2020 only", elasticity,
                    [sum(at_year(recreation, y)) for y in years])
        end

        # Block 2: function refitted with the elasticity fixed
        area = [sum(safe_value, at_year(scenario.wetlands_area, y)) for y in years]
        area_factor = area ./ area[1]
        population_factor = Dict{String,Vector{Float64}}()
        income_factor = Dict{String,Vector{Float64}}()
        for c in groupby(scenario, COUNTRY_COL)
            c = sort(c, :time)
            c.time == years || error("Time steps do not match for $(c[1, COUNTRY_COL])")
            population = safe_value.(c.totalpop)
            population_factor[String(c[1, COUNTRY_COL])] = population[1] > 0 ? population ./ population[1] : ones(length(years))
            income_factor[String(c[1, COUNTRY_COL])] = Float64.(c.recreation_income_growth_factor)
        end
        evaluate(intercept, elasticity_population, elasticity_income) = begin
            series = zeros(length(years))
            for u in eachrow(units)
                country = String(u.countryid)
                haskey(population_factor, country) || continue
                for k in eachindex(years)
                    series[k] += exp(intercept + elasticity_population * log1p(u.pop_50km * population_factor[country][k]) +
                                     elasticity_income * log(u.gdp_pc * income_factor[country][k])) *
                                 u.wetland_km2 * area_factor[k]
                end
            end
            return series
        end
        estimated = only(eachrow(filter(:model => ==("Estimated income elasticity"), refits)))
        replication = evaluate(estimated.intercept, estimated.elasticity_population, estimated.elasticity_gdp_per_capita)
        maximum(abs.(replication ./ central .- 1)) < 0.01 ||
            error("Floodplain-level evaluation does not reproduce the model output within 1%")
        for refit in eachrow(filter(:model => !=("Estimated income elasticity"), refits))
            series = evaluate(refit.intercept, refit.elasticity_population, refit.elasticity_gdp_per_capita)
            add_row("function refitted with the elasticity fixed", refit.elasticity_gdp_per_capita,
                    central .* series ./ replication)
        end
    end

    out = sort(DataFrame(rows), [:rcp, :wetland_scenario, :variant, :income_elasticity])
    outdir = OUTPUT_DIR
    mkpath(outdir)
    CSV.write(joinpath(outdir, "recreation_income_sensitivity.csv"), out)
    println("Wrote results/recreation_income_sensitivity.csv")
    ref = filter(r -> r.rcp == REF_RCP && r.wetland_scenario == REF_WETLAND, out)
    show(stdout, MIME("text/plain"), ref[!, [:variant, :income_elasticity, :recreation_2020_usd, :recreation_2100_usd,
                                             :cumulative_recreation_usd, :recreation_share_percent]])
    println()
end

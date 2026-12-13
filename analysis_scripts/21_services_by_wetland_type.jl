# Services by wetland type. Avoided damage by type comes from the additional country output.

include("helpers.jl")

function trapezoid(years, values)
    length(years) == length(values) || error("Years and values differ in length")
    length(years) > 1 || error("At least two time steps are required")
    return sum(diff(years) .* (values[1:end-1] .+ values[2:end]) ./ 2)
end

let
    scenario_keys = [COUNTRY_COL, :ssp, :rcp, :wetland_scenario, :time]
    main = filter_main_text(load_data("country_2020PPP.csv"))
    extra = filter_main_text(load_data("country_additional_2020PPP.csv"))
    df = innerjoin(main[!, vcat(scenario_keys, [:expected_annual_damages_avoided_med,
                                                 :mangroves_area, :saltmarshes_area,
                                                 :mangrove_bc_scc_mean, :saltmarsh_bc_scc_mean,
                                                 :mangrove_ecotourism_benefit, :saltmarsh_ecotourism_benefit])],
                   extra[!, vcat(scenario_keys, [:mangrove_expected_annual_damages_avoided_med,
                                                  :saltmarsh_expected_annual_damages_avoided_med])],
                   on = scenario_keys)
    nrow(df) == nrow(main) || error("Additional country output does not match the main file")

    quantities = [
        (name = "wetland area (km2)", mangrove = :mangroves_area, saltmarsh = :saltmarshes_area),
        (name = "avoided damage", mangrove = :mangrove_expected_annual_damages_avoided_med,
         saltmarsh = :saltmarsh_expected_annual_damages_avoided_med),
        (name = "blue carbon", mangrove = :mangrove_bc_scc_mean, saltmarsh = :saltmarsh_bc_scc_mean),
        (name = "recreation", mangrove = :mangrove_ecotourism_benefit, saltmarsh = :saltmarsh_ecotourism_benefit),
    ]

    rows = NamedTuple[]
    for scenario in groupby(df, [:ssp, :rcp, :wetland_scenario])
        years = sort(unique(scenario.time))
        steps = Float64.(years)
        series(col) = [sum(safe_value, scenario[scenario.time .== y, col]) for y in years]

        # the two habitat parts must add up to the avoided damage of the model
        total_avoided = series(:expected_annual_damages_avoided_med)
        split_avoided = series(:mangrove_expected_annual_damages_avoided_med) .+
                        series(:saltmarsh_expected_annual_damages_avoided_med)
        all(isapprox.(split_avoided, total_avoided; rtol = 1e-6)) ||
            error("Avoided damage by wetland type does not add up to the total")

        for q in quantities
            mangrove = series(q.mangrove)
            saltmarsh = series(q.saltmarsh)
            cumulative_mangrove = trapezoid(steps, mangrove)
            cumulative_saltmarsh = trapezoid(steps, saltmarsh)
            push!(rows, (
                ssp = scenario.ssp[1],
                rcp = scenario.rcp[1],
                wetland_scenario = scenario.wetland_scenario[1],
                quantity = q.name,
                mangrove_2020 = mangrove[1],
                saltmarsh_2020 = saltmarsh[1],
                mangrove_share_2020_percent = 100 * mangrove[1] / (mangrove[1] + saltmarsh[1]),
                mangrove_2100 = mangrove[end],
                saltmarsh_2100 = saltmarsh[end],
                mangrove_share_2100_percent = 100 * mangrove[end] / (mangrove[end] + saltmarsh[end]),
                mangrove_cumulative = cumulative_mangrove,
                saltmarsh_cumulative = cumulative_saltmarsh,
                mangrove_share_cumulative_percent = 100 * cumulative_mangrove / (cumulative_mangrove + cumulative_saltmarsh),
            ))
        end
    end

    out = sort(DataFrame(rows), [:rcp, :wetland_scenario])
    outdir = OUTPUT_DIR
    mkpath(outdir)
    CSV.write(joinpath(outdir, "services_by_wetland_type.csv"), out)
    println("Wrote results/services_by_wetland_type.csv")
    ref = filter(r -> r.rcp == REF_RCP && r.wetland_scenario == REF_WETLAND, out)
    show(stdout, MIME("text/plain"), ref[!, [:quantity, :mangrove_2020, :saltmarsh_2020, :mangrove_share_2020_percent,
                                             :mangrove_share_2100_percent, :mangrove_share_cumulative_percent]])
    println()
end

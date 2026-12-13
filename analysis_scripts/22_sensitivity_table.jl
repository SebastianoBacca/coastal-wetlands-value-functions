# One-at-a-time sensitivity around the reference case. Cases with their own model run are read from
# country_2020PPP_<case>.csv and skipped if the file is missing.

include("helpers.jl")

const NAMED_COUNTRIES = ["USA", "BGD", "NGA"]
const AD_MED = :expected_annual_damages_avoided_med
const AD_LOW = :expected_annual_damages_avoided_low
const AD_HIGH = :expected_annual_damages_avoided_high

function trapezoid(years, values)
    length(years) == length(values) || error("Years and values differ in length")
    length(years) > 1 || error("At least two time steps are required")
    return sum(diff(years) .* (values[1:end-1] .+ values[2:end]) ./ 2)
end

"One scenario of a country file, any sea-level quantile (a sensitivity file holds one)."
function scenario(df; rcp = REF_RCP, wetland = REF_WETLAND)
    out = filter(:adaptation => ==(MAIN_TEXT_ADAPTATION), df)
    out = filter(:migration => ==(MAIN_TEXT_MIGRATION), out)
    out = filter([:rcp, :wetland_scenario] => (r, w) -> r == rcp && w == wetland, out)
    length(unique(out.quantile)) == 1 || error("More than one sea-level quantile in the scenario")
    return out
end

"""
Headline quantities of one scenario for the avoided-damage column `ad` and the carbon price growth `scc_growth`.
"""
function headline(df; ad = AD_MED, scc_growth = SCC_GROWTH)
    years = sort(unique(df.time))
    steps = Float64.(years)
    total(col) = [sum(safe_value, df[df.time .== y, col]) for y in years]
    avoided = total(ad)
    carbon = total(:bc_scc_mean) .* ((1 + scc_growth) / (1 + SCC_GROWTH)) .^ (steps .- 2020)
    recreation = total(:ecotourism_benefit)
    crossover = findfirst(avoided .>= carbon)
    country(iso) = begin
        sub = df[string.(df[!, COUNTRY_COL]) .== iso, :]
        trapezoid(steps, [sum(safe_value, sub[sub.time .== y, ad]) for y in years])
    end
    return (avoided_2020 = avoided[1], avoided_2100 = avoided[end],
            cumulative_avoided = trapezoid(steps, avoided),
            cumulative_total = trapezoid(steps, avoided) + trapezoid(steps, carbon) + trapezoid(steps, recreation),
            crossover = crossover === nothing ? missing : years[crossover],
            countries = [country(iso) for iso in NAMED_COUNTRIES])
end

let
    main = load_data("country_2020PPP.csv")
    reference = headline(scenario(main))

    rows = NamedTuple[]
    shift(new, old) = 100 * (new / old - 1)
    add(group, label, h) = push!(rows, merge((
        assumption = group,
        case = label,
        avoided_2020_usd = h.avoided_2020,
        avoided_2020_shift_percent = shift(h.avoided_2020, reference.avoided_2020),
        avoided_2100_shift_percent = shift(h.avoided_2100, reference.avoided_2100),
        cumulative_avoided_shift_percent = shift(h.cumulative_avoided, reference.cumulative_avoided),
        cumulative_total_shift_percent = shift(h.cumulative_total, reference.cumulative_total),
        crossover_first_model_step = h.crossover,
    ), NamedTuple{Tuple(Symbol.("cumulative_avoided_", NAMED_COUNTRIES, "_shift_percent"))}(
        Tuple(shift.(h.countries, reference.countries)))))

    add("Reference", "SSP2-4.5, medium accommodation, median sea level", reference)

    # cases with their own model run
    run_cases = [
        ("Sea-level quantile", "17th percentile", "slr_q17", AD_MED),
        ("Sea-level quantile", "83rd percentile", "slr_q83", AD_MED),
        ("Depth-damage function", "half damage at 0.5 m", "damage_depth_0p5", AD_MED),
        ("Depth-damage function", "half damage at 2 m", "damage_depth_2", AD_MED),
        ("Protection", "minimum protection (1 in 10 years above 30 persons per km2)", "minimum_protection", AD_MED),
        # in this run the low rates are set to the observed gradients, so the low column is read
        ("Attenuation", "observed surge gradients (0.07 m per km)", "attenuation_observed", AD_LOW),
        ("Allocation of wetland change", "density-constrained", "density", AD_MED),
    ]
    for (group, label, case, ad) in run_cases
        name = "country_2020PPP_$(case).csv"
        if isfile(joinpath(DATA_DIR, name))
            add(group, label, headline(scenario(load_data(name)); ad = ad))
        else
            println("Skipped $(case): $(name) not found")
        end
    end

    # cases from columns or scenarios of the main file
    add("Attenuation", "low rates", headline(scenario(main); ad = AD_LOW))
    add("Attenuation", "high rates", headline(scenario(main); ad = AD_HIGH))
    add("Carbon price path", "constant", headline(scenario(main); scc_growth = 0.0))
    add("Carbon price path", "rising 1% per year", headline(scenario(main); scc_growth = 0.01))
    add("Carbon price path", "rising 3% per year", headline(scenario(main); scc_growth = 0.03))
    add("Accommodation", "low", headline(scenario(main; wetland = "low")))
    add("Accommodation", "high", headline(scenario(main; wetland = "high")))

    out = DataFrame(rows)
    outdir = OUTPUT_DIR
    mkpath(outdir)
    CSV.write(joinpath(outdir, "sensitivity_table.csv"), out)
    println("Wrote results/sensitivity_table.csv")
    show(stdout, MIME("text/plain"), out[!, [:assumption, :case, :avoided_2100_shift_percent,
                                             :cumulative_avoided_shift_percent, :cumulative_total_shift_percent,
                                             :crossover_first_model_step]]; allrows = true)
    println()
end

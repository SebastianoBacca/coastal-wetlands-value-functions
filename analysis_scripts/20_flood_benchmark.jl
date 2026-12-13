# Benchmark of the flood protection estimates: water-level reduction per floodplain (wetland width times
# attenuation rate), share of expected annual damage avoided, avoided damage per km2 in the United States.

include("helpers.jl")

# Attenuation rates (m per km of wetland width), as in the model code
# (ATT_SM_* and ATT_MG_* in RESTCOAST_assessment_functions.jl).
const ATTENUATION = (
    low    = (saltmarsh = 0.10, mangrove = 0.25),
    medium = (saltmarsh = 0.20, mangrove = 0.50),
    high   = (saltmarsh = 0.26, mangrove = 0.70),
)

# Floodplains that hold most of the wetland of the two benchmark sites
const BENCHMARK_SITES = [
    (fpid = 87661, site = "Southwest Florida, mangroves"),
    (fpid = 85739, site = "Louisiana, marshes"),
]

"Linear-interpolation percentile of a vector (p in percent)."
function percentile(values, p)
    v = sort(values)
    k = (length(v) - 1) * p / 100
    lo = floor(Int, k)
    hi = min(lo + 1, length(v) - 1)
    return v[lo + 1] + (v[hi + 1] - v[lo + 1]) * (k - lo)
end

let
    units_path = normpath(joinpath(DATA_DIR, "..", "recreation", "diva_coastal_units.csv"))
    isfile(units_path) || error("missing input: $units_path\n  see README, section Data")
    units = CSV.read(units_path, DataFrame)
    units = filter(r -> r.coast_length > 0 && (r.saltmarshes_area + r.mangroves_area) > 0, units)

    units.wetland_width_km = (units.saltmarshes_area .+ units.mangroves_area) ./ units.coast_length
    for (name, rates) in pairs(ATTENUATION)
        units[!, Symbol("reduction_", name, "_m")] =
            units.saltmarshes_area ./ units.coast_length .* rates.saltmarsh .+
            units.mangroves_area ./ units.coast_length .* rates.mangrove
    end

    rows = NamedTuple[]
    add(quantity, value, unit) = push!(rows, (quantity = quantity, value = value, unit = unit))

    add("floodplains with wetlands", nrow(units), "count")
    for p in (50, 95, 99)
        add("wetland width, percentile $p", percentile(units.wetland_width_km, p), "km")
    end
    for p in (50, 95)
        add("reduction at medium rates, percentile $p", percentile(units.reduction_medium_m, p), "m")
    end
    above = units.reduction_medium_m .> 1.0
    wetland_area = units.saltmarshes_area .+ units.mangroves_area
    add("floodplains with a reduction above 1 m (medium rates)", 100 * count(above) / nrow(units), "% of floodplains")
    add("wetland area in these floodplains", 100 * sum(wetland_area[above]) / sum(wetland_area), "% of wetland area")

    for site in BENCHMARK_SITES
        unit = only(eachrow(filter(:fpid => ==(site.fpid), units)))
        add("$(site.site): wetland width", unit.wetland_width_km, "km")
        for name in keys(ATTENUATION)
            add("$(site.site): reduction at $name rates", unit[Symbol("reduction_", name, "_m")], "m")
        end
    end

    # Damage ratios in 2020, reference scenario
    df = filter_main_text(load_data("country_2020PPP.csv"); year = 2020)
    df = filter([:rcp, :wetland_scenario] => (r, w) -> r == REF_RCP && w == REF_WETLAND, df)
    damage = sum(safe_value, df.expected_annual_damages)
    for (name, col) in (("medium", :expected_annual_damages_avoided_med),
                        ("low", :expected_annual_damages_avoided_low),
                        ("high", :expected_annual_damages_avoided_high))
        add("global expected annual damage avoided, $name rates", 100 * sum(safe_value, df[!, col]) / damage, "%")
    end
    usa = only(eachrow(filter(COUNTRY_COL => ==("USA"), df)))
    for (name, col) in (("medium", :expected_annual_damages_avoided_med),
                        ("low", :expected_annual_damages_avoided_low),
                        ("high", :expected_annual_damages_avoided_high))
        add("United States: avoided damage per km2 of wetland, $name rates", usa[col] / usa.wetlands_area, "US\$ per km2 per year")
    end

    out = DataFrame(rows)
    outdir = OUTPUT_DIR
    mkpath(outdir)
    CSV.write(joinpath(outdir, "flood_benchmark.csv"), out)
    println("Wrote results/flood_benchmark.csv")
    show(stdout, MIME("text/plain"), out; allrows = true)
    println()
end

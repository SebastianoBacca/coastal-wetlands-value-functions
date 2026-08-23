# Categorical choropleth: which service contributes the largest share of
# CUMULATIVE 2020-2100 wetland value in each country?
#
# Companion to 07_dominant_service_map.jl, which does the same on present-day
# (2020) values. Three maps are produced: undiscounted, and at 1% and 3%
# discount rates, so the reader can see whether the dominant service is robust
# to the discounting choice.
#
# Integration follows the convention stated in the SI: the undiscounted total
# is trapezoidal between model years; discounted totals interpolate annual
# values between model years and then weight them by (1+r)^-(t-2020).

include("helpers.jl")
using CairoMakie, GeoMakie, NaturalEarth

"Trapezoidal integral of `values` over `years` (assumed sorted)."
function trapezoid(years::AbstractVector{<:Integer}, values::AbstractVector{<:Real})
    total = 0.0
    for k in 1:(length(years) - 1)
        total += (values[k] + values[k+1]) / 2 * (years[k+1] - years[k])
    end
    return total
end

"Discounted cumulative value: interpolate to annual resolution, then discount."
function discounted(years::AbstractVector{<:Integer}, values::AbstractVector{<:Real}, r::Real)
    r == 0 && return trapezoid(years, values)
    yrs, vals = interp_yearly(years, values)
    total = 0.0
    for (y, v) in zip(yrs, vals)
        y == yrs[end] && continue          # half-open interval, as in trapezoid
        total += v / (1 + r)^(y - yrs[1])
    end
    return total
end

let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df)
    df = filter([:rcp, :wetland_scenario] =>
                (r, w) -> r == REF_RCP && w == REF_WETLAND, df)
    sort!(df, [COUNTRY_COL, :time])

    cols   = [:expected_annual_damages_avoided_med, :bc_scc_mean, :ecotourism_benefit]
    labels = ["Flood protection (AD)", "Blue carbon", "Recreation"]

    countries  = naturalearth("admin_0_countries", 110)
    iso_codes  = [string(get(f.properties, :ADM0_A3, "")) for f in countries]
    geometries = [f.geometry for f in countries]

    outdir = OUTPUT_DIR; mkpath(outdir)
    # Canonical service colours: flood protection blue, blue carbon green,
    # recreation orange (helpers.jl).
    palette = [SERVICE_COLOR[:ad], SERVICE_COLOR[:bc], SERVICE_COLOR[:rec]]

    rates = [(key = "r0", rate = 0.00, title = "undiscounted"),
             (key = "r1", rate = 0.01, title = "1% discount rate"),
             (key = "r3", rate = 0.03, title = "3% discount rate")]

    for spec in rates
        # Cumulative value per country per service.
        rows = Tuple{String,Float64,Float64,Float64}[]
        for g in groupby(df, COUNTRY_COL)
            years = Int.(g.time)
            cum = [discounted(years, safe_value.(g[!, c]), spec.rate) for c in cols]
            push!(rows, (string(g[1, COUNTRY_COL]), cum[1], cum[2], cum[3]))
        end

        dominant = Dict(r[1] => argmax([r[2], r[3], r[4]]) for r in rows)
        cat = [Float64(get(dominant, iso, 0)) for iso in iso_codes]
        cat[cat .== 0] .= NaN

        fig = Figure(size = (1100, 600))
        ga  = GeoAxis(fig[1, 1];
                      # Title suppressed: the figure caption carries it.
                      dest               = "+proj=robin",
                      xticklabelsvisible = false,
                      yticklabelsvisible = false,
                      xgridvisible       = false,
                      ygridvisible       = false)
        poly!(ga, geometries; color = :grey90, strokecolor = :white, strokewidth = 0.3)
        for k in 1:3
            sel = cat .== k
            any(sel) && poly!(ga, geometries[sel];
                              color = palette[k], strokecolor = :white, strokewidth = 0.3)
        end
        present_categories = [k for k in 1:3 if any(v -> v == k, values(dominant))]
        elements = [PolyElement(color = palette[k]) for k in present_categories]
        Legend(fig[2, 1], elements, labels[present_categories];
               orientation = :horizontal, framevisible = false, tellwidth = false,
               labelsize = MAP_FONTSIZE, patchsize = (34, 22))

        fname = "map_dominant_service_ad_cum_$(spec.key).pdf"
        save(joinpath(outdir, fname), fig; px_per_unit = 3)
        println("Wrote results/$fname  ($(spec.title))")
        for k in 1:3
            println("    $(labels[k]): $(count(v -> v == k, values(dominant))) countries")
        end
    end
end

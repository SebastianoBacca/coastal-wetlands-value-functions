# Country choropleth maps of CUMULATIVE 2020-2100 undiscounted value, one per
# service. Companion to 02_global_maps.jl, which does the same on present-day
# (2020) annual flows.
#
# Cumulation is trapezoidal between model years, matching the convention used
# for the headline cumulative totals in the SI.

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

df = load_data("country_2020PPP.csv")
df = filter_main_text(df)
df = filter([:rcp, :wetland_scenario] =>
        (r, w) -> r == REF_RCP && w == REF_WETLAND, df)
sort!(df, [COUNTRY_COL, :time])

countries = naturalearth("admin_0_countries", 110)

function find_iso_field(fc)
    props = keys(fc[1].properties)
    for candidate in (:ADM0_A3, :ISO_A3, :ISO_A3_EH, :GU_A3)
        candidate in props && return candidate
    end
    error("No ISO field found. Available: $(sort(collect(props)))")
end
iso_field  = find_iso_field(countries)
iso_codes  = [string(get(f.properties, iso_field, "")) for f in countries]
geometries = [f.geometry for f in countries]

outdir = OUTPUT_DIR; mkpath(outdir)

# Cumulative totals span roughly 1e5 to 1e12.4 across countries and services.
const LO, HI = 6, 13
const TICK_EXPS   = collect(LO:HI)
const TICK_LABELS = ["1 M", "10 M", "100 M", "1 B", "10 B", "100 B", "1 T", "10 T"]

for s in SERVICES
    by_iso = Dict{String,Float64}()
    for g in groupby(df, COUNTRY_COL)
        by_iso[string(g[1, COUNTRY_COL])] = trapezoid(Int.(g.time), safe_value.(g[!, s.central]))
    end

    vlog = [
        begin
            v = get(by_iso, iso, 0.0)
            v > 1.0 ? log10(v) : NaN
        end
        for iso in iso_codes
    ]

    cmap = service_colormap(s.key)

    fig = Figure(size = (1100, 600))
    ga = GeoAxis(fig[1, 1];
        # Title suppressed: the figure caption carries it in the manuscript.
        dest               = "+proj=robin",
        xticklabelsvisible = false,
        yticklabelsvisible = false,
        xgridvisible       = false,
        ygridvisible       = false)

    poly!(ga, geometries; color = :grey90, strokecolor = :white, strokewidth = 0.3)

    has_val = .!isnan.(vlog)
    if any(has_val)
        poly!(ga, geometries[has_val];
            color       = vlog[has_val],
            colormap    = cmap,
            colorrange  = (LO, HI),
            strokecolor = :white,
            strokewidth = 0.3)
        Colorbar(fig[1, 2];
            colorrange     = (LO, HI),
            colormap       = cmap,
            ticks          = (Float64.(TICK_EXPS), TICK_LABELS),
            label          = "US\$, undiscounted",
            labelsize      = MAP_FONTSIZE,
            ticklabelsize  = MAP_FONTSIZE,
            width          = 30,
            height         = Relative(0.92))
    end

    save(joinpath(outdir, "map_$(s.key)_cumulative.pdf"), fig; px_per_unit = 3)
    println("Wrote results/map_$(s.key)_cumulative.pdf")
end

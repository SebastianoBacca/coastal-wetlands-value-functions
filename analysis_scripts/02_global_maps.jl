# §3.4 — Country choropleth maps of present-day annual value, one per service.
# naturalearth() returns a GeoJSON.FeatureCollection; properties are accessed
# by iterating over features, not with DataFrame column syntax.

include("helpers.jl")
using CairoMakie, GeoMakie, NaturalEarth

df = load_data("country_2020PPP.csv")
df = filter_main_text(df; year=2020)
df = filter([:rcp, :wetland_scenario] =>
        (r, w) -> r == REF_RCP && w == REF_WETLAND, df)

countries = naturalearth("admin_0_countries", 110)

# Detect which ISO field name this version of Natural Earth uses.
function find_iso_field(fc)
    props = keys(fc[1].properties)
    for candidate in (:ADM0_A3, :ISO_A3, :ISO_A3_EH, :GU_A3)
        candidate in props && return candidate
    end
    error("No ISO field found. Available: $(sort(collect(props)))")
end
iso_field = find_iso_field(countries)
iso_codes = [string(get(f.properties, iso_field, "")) for f in countries]
geometries = [f.geometry for f in countries]

outdir = OUTPUT_DIR;
mkpath(outdir);

for s in SERVICES
    cdf = combine(groupby(df, COUNTRY_COL), s.central => sum => :value)
    by_iso = Dict(string(r[COUNTRY_COL]) => r.value for r in eachrow(cdf))

    # log10 scale; countries with no wetland value get NaN (rendered as grey).
    vlog = [
        begin
            v = coalesce(get(by_iso, iso, missing), 0.0)
            v > 1.0 ? log10(v) : NaN
        end
        for iso in iso_codes
    ]

    cmap = service_colormap(s.key)

    fig = Figure(size=(1100, 600))
    ga = GeoAxis(fig[1, 1];
        # Title suppressed: the figure caption carries it in the manuscript.
        dest="+proj=robin",
        xticklabelsvisible=false,
        yticklabelsvisible=false,
        xgridvisible=false,
        ygridvisible=false)

    # Grey background for all countries.
    poly!(ga, geometries; color=:grey90, strokecolor=:white, strokewidth=0.3)

    # Colored overlay for countries with data.
    has_val = .!isnan.(vlog)
    if any(has_val)
        poly!(ga, geometries[has_val];
            color=vlog[has_val],
            colormap=cmap,
            colorrange=(4, 11),
            strokecolor=:white,
            strokewidth=0.3)

        # Colorbar ticks in level space (e.g. "10 K", "1 M", "1 B")
        tick_exps = [4, 5, 6, 7, 8, 9, 10, 11]
        tick_labels = ["10 K", "100 K", "1 M", "10 M", "100 M", "1 B", "10 B", "100 B"]
        Colorbar(fig[1, 2];
            colorrange=(4, 11),
            colormap=cmap,
            ticks=(Float64.(tick_exps), tick_labels),
            label="US\$ yr⁻¹",
            labelsize=MAP_FONTSIZE,
            ticklabelsize=MAP_FONTSIZE,
            width=30,
            height=Relative(0.92))
    end

    save(joinpath(outdir, "map_$(s.key)_2020.pdf"), fig; px_per_unit=3)
    println("Wrote results/map_$(s.key)_2020.pdf")
end

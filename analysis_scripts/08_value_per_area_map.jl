# Choropleth of total wetland value normalized by national wetland area
# (US$ yr⁻¹ km⁻²). Separates "high value because lots of wetland" from
#
# Produced separately for AD-based and RC-based totals.

include("helpers.jl")
using CairoMakie, GeoMakie, NaturalEarth

let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df; year=2020)
    df = filter([:rcp, :wetland_scenario] =>
            (r, w) -> r == REF_RCP && w == REF_WETLAND, df)

    countries = naturalearth("admin_0_countries", 110)
    iso_codes = [string(get(f.properties, :ADM0_A3, "")) for f in countries]
    geometries = [f.geometry for f in countries]

    outdir = OUTPUT_DIR
    mkpath(outdir)

    fp_choices = [
        (key=:ad, label="AD", col=:expected_annual_damages_avoided_med),
        (key=:rc, label="RC", col=:RC_med),
    ]

    for fp in fp_choices
        cdf = combine(groupby(df, COUNTRY_COL),
            fp.col => sum => :fp,
            :bc_scc_mean => sum => :bc,
            :ecotourism_benefit => sum => :rec,
            :wetlands_area => sum => :area_km2)
        rename!(cdf, COUNTRY_COL => :country)
        cdf.total =
            coalesce.(cdf.fp, 0.0) .+
            coalesce.(cdf.bc, 0.0) .+
            coalesce.(cdf.rec, 0.0)

        area = coalesce.(cdf.area_km2, 0.0)

        cdf.value_per_km2 =
            ifelse.(area .> 0,
                cdf.total ./ area,
                NaN)

        by_iso = Dict(string(r.country) => r.value_per_km2 for r in eachrow(cdf))
        vlog = [
            begin
                v = coalesce(get(by_iso, iso, missing), NaN)
                (isnan(v) || v <= 1.0) ? NaN : log10(v)
            end
            for iso in iso_codes
        ]

        fig = Figure(size=(1100, 600))
        ga = GeoAxis(fig[1, 1];
            dest="+proj=robin",
            # Title suppressed: the figure caption carries it.
            xticklabelsvisible=false,
            yticklabelsvisible=false,
            xgridvisible=false,
            ygridvisible=false)
        poly!(ga, geometries; color=:grey90, strokecolor=:white, strokewidth=0.3)
        has_val = .!isnan.(vlog)
        if any(has_val)
            poly!(ga, geometries[has_val];
                color=vlog[has_val],
                colormap=:magma,
                colorrange=(3, 8),
                strokecolor=:white, strokewidth=0.3)
            tick_exps = [3, 4, 5, 6, 7, 8]
            tick_labels = ["1 K", "10 K", "100 K", "1 M", "10 M", "100 M"]
            Colorbar(fig[1, 2];
                colorrange=(3, 8),
                colormap=:magma,
                ticks=(Float64.(tick_exps), tick_labels),
                label="US\$ yr⁻¹ km⁻²",
                labelsize=MAP_FONTSIZE,
                ticklabelsize=MAP_FONTSIZE,
                width=30,
                height=Relative(0.92))
        end

        save(joinpath(outdir, "map_value_per_area_$(fp.key).pdf"), fig; px_per_unit=3)
        println("Wrote results/map_value_per_area_$(fp.key).pdf")

        sort!(cdf, :value_per_km2; rev=true)
        println("  Top-10 countries by value per km² of wetland ($(fp.label) basis):")
        show(first(cdf[:, [:country, :total, :area_km2, :value_per_km2]], 10);
            allcols=true)
        println()
    end
end

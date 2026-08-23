# Categorical choropleth: which service contributes the largest share of
# total wetland value in each country?
#
# AD and RC are alternative valuations of the same service (flood protection),
# so each map uses *one* of them as the FP measure. Two parallel maps are
# produced — one AD-based, one RC-based — so the reader can see both methods.

include("helpers.jl")
using CairoMakie, GeoMakie, NaturalEarth

let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df; year = 2020)
    df = filter([:rcp, :wetland_scenario] =>
                (r, w) -> r == REF_RCP && w == REF_WETLAND, df)

    # Country geometries (loaded once, reused for both maps).
    countries = naturalearth("admin_0_countries", 110)
    iso_codes  = [string(get(f.properties, :ADM0_A3, "")) for f in countries]
    geometries = [f.geometry for f in countries]

    outdir = OUTPUT_DIR; mkpath(outdir)

    # Two parallel analyses: AD-based and RC-based.
    fp_choices = [
        (key = :ad, label = "Flood protection (AD)", col = :expected_annual_damages_avoided_med),
        (key = :rc, label = "Flood protection (RC)", col = :RC_med),
    ]

    for fp in fp_choices
        cols   = [fp.col, :bc_scc_mean, :ecotourism_benefit]
        labels = [fp.label, "Blue carbon", "Recreation"]
        cdf = combine(groupby(df, COUNTRY_COL),
                      (c => sum => c for c in cols)...)
        rename!(cdf, COUNTRY_COL => :country)

        mat      = Matrix(cdf[:, cols])
        dominant = [argmax(view(mat, i, :)) for i in 1:size(mat, 1)]
        by_iso   = Dict(string(cdf.country[i]) => dominant[i] for i in 1:nrow(cdf))

        cat = [Float64(get(by_iso, iso, 0)) for iso in iso_codes]
        cat[cat .== 0] .= NaN

        # Canonical service colours: flood protection blue, blue carbon green,
        # recreation orange (helpers.jl).
        palette = [SERVICE_COLOR[fp.key], SERVICE_COLOR[:bc], SERVICE_COLOR[:rec]]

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
                              color       = palette[k],
                              strokecolor = :white,
                              strokewidth = 0.3)
        end
        present_categories = [k for k in 1:3 if any(==(k), dominant)]
        elements = [PolyElement(color = palette[k]) for k in present_categories]
        Legend(fig[2, 1], elements, labels[present_categories];
               orientation = :horizontal, framevisible = false, tellwidth = false,
               labelsize = MAP_FONTSIZE, patchsize = (34, 22))

        save(joinpath(outdir, "map_dominant_service_$(fp.key).pdf"), fig; px_per_unit = 3)
        println("Wrote results/map_dominant_service_$(fp.key).pdf")

        println("  Countries by dominant service (using $(uppercase(String(fp.key)))):")
        for k in 1:3
            println("    $(labels[k]): $(count(==(k), dominant)) countries")
        end
    end
end

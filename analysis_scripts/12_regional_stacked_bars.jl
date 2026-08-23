# Stacked bars by UN region, decomposed by service. Two parallel figures:
# one with AD as the flood-protection measure, one with RC.

include("helpers.jl")
using CairoMakie, NaturalEarth

let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df; year = 2020)
    df = filter([:rcp, :wetland_scenario] =>
                (r, w) -> r == REF_RCP && w == REF_WETLAND, df)

    ne = naturalearth("admin_0_countries", 110)
    iso2region = Dict(
        string(get(f.properties, :ADM0_A3, "")) =>
            string(get(f.properties, :REGION_UN, "Other"))
        for f in ne)

    outdir = OUTPUT_DIR; mkpath(outdir)

    fp_choices = [
        (key = :ad, label = "AD",  col = :expected_annual_damages_avoided_med),
        (key = :rc, label = "RC",  col = :RC_med),
    ]

    for fp in fp_choices
        cdf = combine(groupby(df, COUNTRY_COL),
                      fp.col              => sum => :fp,
                      :bc_scc_mean        => sum => :bc,
                      :ecotourism_benefit => sum => :rec)
        rename!(cdf, COUNTRY_COL => :country)
        cdf.region = [get(iso2region, string(c), "Other") for c in cdf.country]
        filter!(r -> r.region != "Antarctica" && r.region != "Seven seas (open ocean)", cdf)

        agg = combine(groupby(cdf, :region),
                      :fp  => sum => :fp,
                      :bc  => sum => :bc,
                      :rec => sum => :rec)
        agg.total = agg.fp .+ agg.bc .+ agg.rec
        sort!(agg, :total; rev = true)

        n        = nrow(agg)
        services = [:fp, :bc, :rec]
        labels   = ["Flood protection ($(fp.label))", "Blue carbon", "Recreation"]
        colors   = [SERVICE_COLOR[fp.key], SERVICE_COLOR[:bc], SERVICE_COLOR[:rec]]

        xs   = repeat(1:n, outer = length(services))
        ys   = vcat([to_billion.(agg[!, c]) for c in services]...)
        grps = vcat([fill(i, n) for i in 1:length(services)]...)

        fig = Figure(size = (900, 550))
        ax  = Axis(fig[1, 1];
                   xlabel             = "UN region",
                   ylabel             = "Annual wetland value (B US\$ yr⁻¹)",
                   # Title suppressed: the figure caption carries it.
                   xticks             = (1:n, agg.region),
                   xticklabelrotation = π/6,
                   xticklabelsize     = 20)
        barplot!(ax, xs, ys;
                 stack       = grps,
                 color       = grps,
                 colormap    = colors,
                 strokewidth = 0.3)
        elements = [PolyElement(color = colors[i]) for i in 1:length(services)]
        Legend(fig[1, 2], elements, labels; framevisible = false)

        save(joinpath(outdir, "regional_stacked_bars_$(fp.key).pdf"), fig; px_per_unit = 3)
        CSV.write(joinpath(outdir, "regional_totals_$(fp.key).csv"), agg)
        println("Wrote results/regional_stacked_bars_$(fp.key).pdf and regional_totals_$(fp.key).csv")
    end
end

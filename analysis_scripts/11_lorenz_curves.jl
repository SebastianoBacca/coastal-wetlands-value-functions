# SI figure: Lorenz curves and Gini coefficients for the cumulative share of
# global value held by the bottom-N% of countries, per service.

include("helpers.jl")
using CairoMakie
let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df; year=2020)
    df = filter([:rcp, :wetland_scenario] =>
            (r, w) -> r == REF_RCP && w == REF_WETLAND, df)

    # --- corrected Lorenz and Gini ---
    function lorenz(v)
        v = collect(skipmissing(v))
        v = sort(filter(!isnan, v))
        any(v .< 0) && (v = max.(v, 0.0))
        n = length(v)
        cum_pop = collect(0:n) ./ n
        cum_val = vcat(0.0, cumsum(v) ./ sum(v))
        return cum_pop, cum_val
    end

    function gini(v)
        v = collect(skipmissing(v))
        v = sort(filter(!isnan, v))
        v = max.(v, 0.0)
        n = length(v)
        s = sum(v)
        s == 0 ? 0.0 : (2 * sum((1:n) .* v) - (n + 1) * s) / (n * s)
    end

    fig = Figure(size=(700, 600))
    ax = Axis(fig[1, 1];
        xlabel="Cumulative share of countries",
        ylabel="Cumulative share of value",
        # Title suppressed: the figure caption carries it.
        aspect=1)

    lines!(ax, [0, 1], [0, 1]; linestyle=:dash, color=:grey50,
        label="Perfect equality")

    palette = [SERVICE_COLOR[s.key] for s in SERVICES]
    ginis = Dict{Symbol,Float64}()

    for (i, s) in enumerate(SERVICES)
        cdf = combine(groupby(df, COUNTRY_COL), s.central => sum => :v)
        cp, cv = lorenz(cdf.v)
        g = gini(cdf.v)
        ginis[s.key] = g
        lines!(ax, cp, cv;
            color=palette[i], linewidth=2,
            label="$(s.label) (G=$(round(g; digits=2)))")
    end

    axislegend(ax; position=:lt, framevisible=false, labelsize=18)
    xlims!(ax, 0, 1)
    ylims!(ax, 0, 1)

    outdir = OUTPUT_DIR
    mkpath(outdir)
    save(joinpath(outdir, "lorenz_curves.pdf"), fig; px_per_unit=3)
    println("Wrote results/lorenz_curves.pdf")
    println()
    println("Gini coefficients (1.0 = total concentration in one country):")
    for s in SERVICES
        println("  $(rpad(s.label, 40)) $(round(ginis[s.key]; digits = 3))")
    end
end

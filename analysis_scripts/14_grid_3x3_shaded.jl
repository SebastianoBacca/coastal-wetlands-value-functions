# 3x3 panels of annual value 2020-2100 with the service-specific uncertainty bands: rows are accommodation
# scenarios, columns pathways. Each cell has three stacked sub-axes because the magnitudes differ
# (avoided damage and recreation, blue carbon, replacement cost).

include("helpers.jl")
using CairoMakie

let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df)

    pathways = [("SSP1", 126, "SSP1-2.6"), ("SSP2", 245, "SSP2-4.5"), ("SSP5", 585, "SSP5-8.5")]
    accom    = ["high", "medium", "low"]

    # Service tiers: (central, low, high, label, colour), grouped by magnitude.
    tiers = [
        [(:expected_annual_damages_avoided_med, :expected_annual_damages_avoided_low,
          :expected_annual_damages_avoided_high, "Flood protection (AD)", SERVICE_COLOR[:ad]),
         (:ecotourism_benefit, :ecotourism_benefit_lower,
          :ecotourism_benefit_upper, "Recreation", SERVICE_COLOR[:rec])],
        [(:bc_scc_mean, :bc_scc_mean_low, :bc_scc_mean_high,
          "Blue carbon", SERVICE_COLOR[:bc])],
        [(:RC_med, :RC_low, :RC_high,
          "Flood protection (RC)", SERVICE_COLOR[:rc])],
    ]

    years_5yr = sort(unique(df.time))

    "Global annual series for one column, as (years, values in US\$ bn)."
    function series(ssp, rcp, ws, col)
        sub = filter(r -> r.ssp == ssp && r.rcp == rcp && r.wetland_scenario == ws, df)
        g   = combine(groupby(sub, :time), col => (c -> sum(safe_value, c)) => :v)
        sort!(g, :time)
        yrs, vals = interp_yearly(Int.(g.time), g.v)
        return yrs, to_billion.(vals)
    end

    # Layout: shared y label in column 1, cells in columns 2-4, accommodation strips in column 5.
    fig = Figure(size = (1500, 1300))

    for (j, p) in enumerate(pathways)
        Box(fig[1, j + 1]; color = :gray85, strokecolor = :gray55, strokewidth = 1,
            tellwidth = false, tellheight = false)
        Label(fig[1, j + 1], p[3]; fontsize = 24, color = :black,
              tellwidth = false, tellheight = false)
    end
    for (i, ws) in enumerate(accom)
        Box(fig[i + 1, 5]; color = :gray85, strokecolor = :gray55, strokewidth = 1,
            tellwidth = false, tellheight = false)
        Label(fig[i + 1, 5], get(WETLAND_LABELS, ws, ws);
              fontsize = 24, color = :black, rotation = -π/2,
              tellwidth = false, tellheight = false)
    end
    Label(fig[2:4, 1], "Global annual value (B US\$ yr⁻¹)";
          rotation = π/2, fontsize = 24, tellheight = false)
    Label(fig[5, 2:4], "Year"; fontsize = 24, tellwidth = false)
    rowsize!(fig.layout, 1, Fixed(42))
    colsize!(fig.layout, 5, Fixed(42))
    # Wide gaps only between the panel columns, so that the "2100" and "2020"
    # tick labels of neighbouring cells cannot run into each other.
    colgap!(fig.layout, 1, 6)
    colgap!(fig.layout, 2, 48)
    colgap!(fig.layout, 3, 48)
    colgap!(fig.layout, 4, 6)

    tier_axes = [Axis[] for _ in tiers]

    for (i, ws) in enumerate(accom), (j, p) in enumerate(pathways)
        ssp, rcp, _ = p
        gl = fig[i + 1, j + 1] = GridLayout()

        axs = [Axis(gl[k, 1];
                    xticks             = [2020, 2060, 2100],
                    yticks             = LinearTicks(3),
                    yticklabelsize     = 17,
                    xticklabelsize     = 17,
                    yticklabelsvisible = (j == 1))
               for k in 1:length(tiers)]

        linkxaxes!(axs...)
        for ax in axs[1:end-1]
            hidexdecorations!(ax; grid = false, ticks = false)
        end
        axs[end].xticklabelsvisible = (i == 3)

        for (k, tier) in enumerate(tiers)
            ax = axs[k]
            push!(tier_axes[k], ax)
            for (med, lo, hi, _, clr) in tier
                yrs, v_med = series(ssp, rcp, ws, med)
                _,   v_lo  = series(ssp, rcp, ws, lo)
                _,   v_hi  = series(ssp, rcp, ws, hi)
                isempty(yrs) && continue
                band!(ax, yrs, v_lo, v_hi; color = (clr, 0.22))
                lines!(ax, yrs, v_med; color = clr, linewidth = 2.2)
            end
            xlims!(ax, minimum(years_5yr), maximum(years_5yr))
        end

        for g in 1:(length(tiers) - 1)
            rowgap!(gl, g, 4)
        end
    end

    # Common y-scale per tier, so panels can be compared across the grid.
    for axs in tier_axes
        linkyaxes!(axs...)
    end

    entries = [LineElement(color = s[5], linewidth = 3) for tier in tiers for s in tier]
    labels  = [s[4] for tier in tiers for s in tier]
    Legend(fig[6, 1:5], entries, labels;
           orientation = :horizontal, framevisible = false, tellwidth = false,
           labelsize = 22)

    # Figure title suppressed: the caption carries it, and the facet strips
    # label the rows and columns in the figure itself.

    outdir = OUTPUT_DIR; mkpath(outdir)
    save(joinpath(outdir, "grid_3x3_shaded.pdf"), fig; px_per_unit = 3)
    println("Wrote results/grid_3x3_shaded.pdf")
end

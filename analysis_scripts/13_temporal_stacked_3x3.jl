# SI figure: 3x3 small multiples of total wetland benefit 2020-2100,
# decomposed by service, under all nine combinations of accommodation and
# emissions scenario.
#
#   rows = wetland accommodation: high / medium / low (top to bottom)
#   cols = emissions: RCP1.26 / 2.45 / 5.85
#   each panel: stacked area of three services (FP + BC + Rec)
#
# Produced separately for AD-based and RC-based totals.
#
# Aggregation is done row-by-row (explicit Dict accumulation) to avoid any
# subtle DataFrames type-coercion issues with missing/NaN cells. The 5-year
# series are linearly interpolated to annual resolution for visual smoothness;
# this does not alter the underlying annual values.

include("helpers.jl")
using CairoMakie

let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df)

    outdir = OUTPUT_DIR; mkpath(outdir)

    fp_choices = [
        (key = :ad, label = "AD", col = :expected_annual_damages_avoided_med),
        (key = :rc, label = "RC", col = :RC_med),
    ]

    # Row-by-row aggregation to a Dict keyed by (rcp, wetland_scenario, time).
    function aggregate(col::Symbol)
        d = Dict{Tuple{Int,String,Int},Float64}()
        rcp_vec  = df.rcp
        ws_vec   = df.wetland_scenario
        t_vec    = df.time
        col_vec  = df[!, col]
        @inbounds for i in 1:nrow(df)
            k = (rcp_vec[i], string(ws_vec[i]), t_vec[i])
            d[k] = get(d, k, 0.0) + safe_value(col_vec[i])
        end
        return d
    end

    rcps         = [126, 245, 585]
    wetland_rows = ["high", "medium", "low"]
    years_5yr    = sort(unique(df.time))

    for fp in fp_choices
        stacked = [
            (key = :fp,  label = "Flood protection ($(fp.label))",
             col = fp.col,                           color = SERVICE_COLOR[fp.key]),
            (key = :bc,  label = "Blue carbon",
             col = :bc_scc_mean,                     color = SERVICE_COLOR[:bc]),
            (key = :rec, label = "Recreation",
             col = :ecotourism_benefit,              color = SERVICE_COLOR[:rec]),
        ]

        agg = Dict(s.key => aggregate(s.col) for s in stacked)

        # Diagnostic: sample global totals at the reference point.
        println()
        println("[$(fp.label) basis] Sample global totals (B US\$ yr⁻¹) at RCP245, medium accommodation:")
        for t in [2020, 2050, 2100]
            row_strs = String[]
            for s in stacked
                v = get(agg[s.key], (245, "medium", t), 0.0)
                push!(row_strs, "$(s.label)=$(round(to_billion(v); digits = 2))")
            end
            println("  $t: " * join(row_strs, "  |  "))
        end

        # Shared y-limit across all panels.
        ymax = 0.0
        for rcp in rcps, ws in wetland_rows, t in years_5yr
            total = sum(get(agg[s.key], (rcp, ws, t), 0.0) for s in stacked)
            ymax  = max(ymax, to_billion(total))
        end
        ymax *= 1.05
        println("[$(fp.label) basis] panel ymax = $(round(ymax; digits = 2)) B US\$ yr⁻¹")

        # Layout: column 1 carries a single shared y label, columns 2-4 the
        # panels, column 5 the accommodation strips. Row 1 holds the pathway
        # strips, rows 2-4 the panels, row 5 the x label, row 6 the legend.
        # Tick labels appear only on the outer edge, so they cannot collide.
        fig = Figure(size = (1250, 950))

        for (j, rcp) in enumerate(rcps)
            Box(fig[1, j + 1]; color = :gray85, strokecolor = :gray55, strokewidth = 1,
                tellwidth = false, tellheight = false)
            Label(fig[1, j + 1], get(RCP_LABELS, rcp, "RCP$rcp");
                  fontsize = 24, color = :black, tellwidth = false, tellheight = false)
        end
        for (i, ws) in enumerate(wetland_rows)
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
        # Wide gaps only between the panel columns, so that the "2100" and
        colgap!(fig.layout, 1, 6)
        colgap!(fig.layout, 2, 48)
        colgap!(fig.layout, 3, 48)
        colgap!(fig.layout, 4, 6)

        for (i, ws) in enumerate(wetland_rows), (j, rcp) in enumerate(rcps)
            ax = Axis(fig[i + 1, j + 1];
                      xticks             = [2020, 2060, 2100],
                      xticklabelsize     = 19,
                      yticklabelsize     = 19,
                      xticklabelsvisible = (i == 3),
                      yticklabelsvisible = (j == 1))

            # For each service: pull the 5-year series, interpolate to yearly.
            per_service = NamedTuple[]
            for s in stacked
                vals_5  = [to_billion(get(agg[s.key], (rcp, ws, t), 0.0)) for t in years_5yr]
                yrs, vs = interp_yearly(years_5yr, vals_5)
                push!(per_service, (years = yrs, values = vs))
            end

            yrs = per_service[1].years
            cum_lower = zeros(length(yrs))
            for (k, s) in enumerate(stacked)
                cum_upper = cum_lower .+ per_service[k].values
                band!(ax, yrs, cum_lower, cum_upper; color = (s.color, 0.85))
                cum_lower = cum_upper
            end

            ylims!(ax, 0, ymax)
            xlims!(ax, minimum(years_5yr), maximum(years_5yr))

        end

        elements = [PolyElement(color = s.color) for s in stacked]
        labels   = [s.label for s in stacked]
        Legend(fig[6, 1:5], elements, labels;
               orientation = :horizontal, framevisible = false, tellwidth = false)

        # Figure title suppressed: the caption carries the row and column
        # meaning, and the facet strips label them in the figure itself.
        # Label(fig[0, 1:3],
        #       fontsize = 11, color = :grey30)

        save(joinpath(outdir, "temporal_stacked_3x3_$(fp.key).pdf"), fig; px_per_unit = 3)
        println("Wrote results/temporal_stacked_3x3_$(fp.key).pdf")
    end
end

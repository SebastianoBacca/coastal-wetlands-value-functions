# SI figure: global wetland area 2020-2100 under all nine scenario combinations
# (3 RCPs x 3 accommodation scenarios, median SLR). Also prints the low-to-high
# accommodation swing at 2100 under each RCP, quoted in the SI caption.

include("helpers.jl")
using CairoMakie

df = filter_main_text(load_data("country_2020PPP.csv"))

# Global wetland area = sum of all floodplain wetland areas.
area_series = combine(groupby(df, [:rcp, :wetland_scenario, :time]),
                      :wetlands_area => sum => :area_km2)
sort!(area_series, :time)

# Anchor: global total in 2020 (should be identical across scenarios).
area_2020 = filter(:time => ==(2020), area_series)
ref_area   = first(combine(groupby(area_2020, :rcp),
                           :area_km2 => mean => :ref_area_km2).ref_area_km2)

# ---- Print the accommodation swing numbers --------------------------------
println("Global wetland area at 2100 (% of 2020 baseline = $(round(ref_area/1e6; digits=2)) M km²)")
println("-"^60)
for rcp in sort(unique(area_series.rcp))
    sub2100 = filter(r -> r.rcp == rcp && r.time == 2100, area_series)
    sort!(sub2100, :wetland_scenario)
    println("$(get(RCP_LABELS, rcp, rcp))")
    for row in eachrow(sub2100)
        pct = 100 * row.area_km2 / ref_area
        println("  $(rpad(row.wetland_scenario, 8)) : $(round(row.area_km2/1e6; digits=3)) M km²  " *
                "($(round(pct; digits=1))% of 2020)")
    end
    ws_vals = Dict(r.wetland_scenario => r.area_km2 for r in eachrow(sub2100))
    if haskey(ws_vals, "high") && haskey(ws_vals, "low")
        swing_pp = 100 * (ws_vals["high"] - ws_vals["low"]) / ref_area
        println("  Accommodation swing: $(round(swing_pp; digits=1)) pp")
    end
end

# ---- Plot -----------------------------------------------------------------
fig = Figure(size = (1150, 500))
ax  = Axis(fig[1, 1];
           xlabel = "Year",
           ylabel = "Global wetland area (M km²)",
           )   # Title suppressed: the figure caption carries it.

# Keys must be Int to match the CSV storage type (see helpers.jl RCP_LABELS).
rcp_colors = Dict(126 => :steelblue, 245 => :goldenrod, 585 => :firebrick)
ws_styles  = Dict("low" => :dot, "medium" => :solid, "high" => :dash)

for rcp in sort(unique(area_series.rcp)),
    ws  in ["low", "medium", "high"]
    sub = filter(r -> r.rcp == rcp && r.wetland_scenario == ws, area_series)
    isempty(sub) && continue
    lines!(ax, sub.time, sub.area_km2 ./ 1e6;
           color     = get(rcp_colors, rcp, :black),
           linestyle = get(ws_styles, ws, :solid),
           linewidth = 1.8,
           label     = "$(get(RCP_LABELS, rcp, rcp)), $(get(WETLAND_LABELS, ws, ws))")
end
# Legend outside the axis: nine entries overlap the 2020-2045 fan-out if placed inside.
Legend(fig[1, 2], ax; framevisible = true, labelsize = 16)

# Mark 2020 baseline.
hlines!(ax, [ref_area / 1e6]; linestyle = :dash, color = :black, linewidth = 1)
text!(ax, 2022, ref_area / 1e6 + 0.01;
      text = "2020 baseline", fontsize = 18, color = :black)

outdir = OUTPUT_DIR; mkpath(outdir)
save(joinpath(outdir, "wetland_area_trajectory.pdf"), fig; px_per_unit = 3)
println("\nWrote results/wetland_area_trajectory.pdf")

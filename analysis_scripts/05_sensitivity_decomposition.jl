# §3.3 — Decompose 2100 global-value uncertainty across three axes:
#   (1) emissions pathway        (varying RCP, others fixed at central)
#   (2) accommodation policy     (varying wetland_scenario, others fixed)
#   (3) methodological           (low vs high column at central scenario)
#
# This is the diagnostic that makes the "accommodation dominates emissions"
# claim directly visible: spread_accom > spread_emis per service.

include("helpers.jl")
using CairoMakie

df = load_data("country_2020PPP.csv")
df = filter_main_text(df; year = 2100)

global_sum(sub, col) =
    combine(groupby(sub, [:rcp, :wetland_scenario]), col => sum => :value)

rows = NamedTuple[]
for s in SERVICES
    # (1) Vary RCP, hold wetland scenario at central.
    sub_r = filter(:wetland_scenario => ==(REF_WETLAND), df)
    g_r   = global_sum(sub_r, s.central)
    spread_emis = isempty(g_r) ? 0.0 :
                  maximum(g_r.value) - minimum(g_r.value)

    # (2) Vary wetland scenario, hold RCP at central.
    sub_w = filter(:rcp => ==(REF_RCP), df)
    g_w   = global_sum(sub_w, s.central)
    spread_accom = isempty(g_w) ? 0.0 :
                   maximum(g_w.value) - minimum(g_w.value)

    # (3) Methodological: high column total - low column total at central scenario.
    sub_c = filter([:rcp, :wetland_scenario] =>
                   (r, w) -> r == REF_RCP && w == REF_WETLAND, df)
    spread_method = isempty(sub_c) ? 0.0 :
                    sum(sub_c[!, s.high]) - sum(sub_c[!, s.low])

    push!(rows, (
        service       = s.label,
        spread_emis   = to_billion(spread_emis),
        spread_accom  = to_billion(spread_accom),
        spread_method = to_billion(spread_method),
    ))
end
decomp = DataFrame(rows)

outdir = OUTPUT_DIR; mkpath(outdir)
CSV.write(joinpath(outdir, "sensitivity_decomp_2100.csv"), decomp)

# Grouped bar plot (Makie idiom: x repeated, group via `dodge`).
n = nrow(decomp)
xs  = repeat(1:n, outer = 3)
ys  = vcat(decomp.spread_emis, decomp.spread_accom, decomp.spread_method)
grp = vcat(fill(1, n), fill(2, n), fill(3, n))
labels = ["Emissions (RCP)", "Accommodation", "Methodological"]

# Three ordered greys. These bars are sources of variation rather than
# services, so they stay outside the service colour scheme.
source_colors = ["#BDBDBD", "#737373", "#252525"]

fig = Figure(size = (1050, 560))
ax  = Axis(fig[1, 1];
           xlabel             = "Service",
           ylabel             = "Spread in 2100 (B US\$ yr⁻¹)",
           xticks             = (1:n, [r.service for r in eachrow(decomp)]),
           xticklabelrotation = π/8,
           xticklabelsize     = 18)
barplot!(ax, xs, ys;
         dodge       = grp,
         color       = [source_colors[g] for g in grp],
         strokewidth = 0.4)

elements = [PolyElement(color = c) for c in source_colors]
Legend(fig[1, 2], elements, labels; framevisible = false)

save(joinpath(outdir, "sensitivity_decomp_2100.pdf"), fig; px_per_unit = 3)
println("Wrote results/sensitivity_decomp_2100.{csv,pdf}")

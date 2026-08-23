# §3.2 — Present-day global table.
# Rows: services. Columns: low / central / high under each service's own
# sensitivity axis. Outputs both a readable .txt and a LaTeX-ready .tex.

using Printf
include("helpers.jl")

df = load_data("country_2020PPP.csv")
df = filter_main_text(df; year = 2020)
df = filter([:rcp, :wetland_scenario] =>
            (r, w) -> r == REF_RCP && w == REF_WETLAND, df)

rows = NamedTuple[]
for s in SERVICES
    push!(rows, (
        service = s.label,
        axis    = s.axis,
        low     = to_billion(sum(skipmissing(df[!, s.low]))),
        central = to_billion(sum(skipmissing(df[!, s.central]))),
        high    = to_billion(sum(skipmissing(df[!, s.high]))),
    ))
end
table = DataFrame(rows)

outdir = OUTPUT_DIR; mkpath(outdir)

f2(x) = @sprintf("%.2f", x)   # format a number to 2 decimal places

# ---- Plain text -----------------------------------------------------------
open(joinpath(outdir, "table_3p2_present_day.txt"), "w") do io
    println(io, @sprintf("%-42s  %-28s  %8s  %8s  %8s",
        "Service", "Sensitivity axis", "Low", "Central", "High"))
    println(io, "-"^102)
    for r in eachrow(table)
        println(io, @sprintf("%-42s  %-28s  %8s  %8s  %8s",
            r.service, r.axis, f2(r.low), f2(r.central), f2(r.high)))
    end
    println(io, "\nUnits: B US\$ yr⁻¹  |  Scenario: $(REF_RCP), wetland=$(REF_WETLAND), year=2020")
end

# ---- LaTeX ----------------------------------------------------------------
open(joinpath(outdir, "table_3p2_present_day.tex"), "w") do io
    println(io, "\\begin{tabular}{llrrr}")
    println(io, "\\toprule")
    println(io, "Service & Sensitivity axis & Low & Central & High \\\\")
    println(io, "\\midrule")
    for r in eachrow(table)
        println(io, "$(r.service) & $(r.axis) & $(f2(r.low)) & $(f2(r.central)) & $(f2(r.high)) \\\\")
    end
    println(io, "\\bottomrule")
    println(io, "\\end{tabular}")
end

println("Wrote results/table_3p2_present_day.{txt,tex}")
println()
println(@sprintf("%-42s  %-28s  %8s  %8s  %8s",
    "Service", "Sensitivity axis", "Low", "Central", "High"))
println("-"^102)
for r in eachrow(table)
    println(@sprintf("%-42s  %-28s  %8s  %8s  %8s",
        r.service, r.axis, f2(r.low), f2(r.central), f2(r.high)))
end

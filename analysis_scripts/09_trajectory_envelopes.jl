# Main-text trajectories show the three annual welfare flows. Replacement cost
# is generated separately because its 2020 observation is a capital stock while
# later observations are additional investment requirements.

include("helpers.jl")
using CairoMakie

function trajectory_axis!(slot, df, service)
    colour = SERVICE_COLOR[service.key]
    ax = Axis(slot;
              title = service.label,
              xlabel = "Year",
              ylabel = "Global value (B US\$ yr⁻¹)")

    grouped = combine(groupby(df, [:rcp, :wetland_scenario, :time]),
                      service.central => sum => :value)
    envelope = combine(groupby(grouped, :time),
                       :value => minimum => :lo,
                       :value => maximum => :hi)
    sort!(envelope, :time)

    central = filter(r -> r.rcp == REF_RCP &&
                          r.wetland_scenario == REF_WETLAND, grouped)
    sort!(central, :time)

    band!(ax, envelope.time, to_billion.(envelope.lo), to_billion.(envelope.hi);
          color = (colour, 0.25))
    lines!(ax, central.time, to_billion.(central.value);
           color = colour, linewidth = 2.2)
    lines!(ax, envelope.time, to_billion.(envelope.lo);
           color = (colour, 0.7), linestyle = :dot, linewidth = 1)
    lines!(ax, envelope.time, to_billion.(envelope.hi);
           color = (colour, 0.7), linestyle = :dot, linewidth = 1)
    return ax
end

let
    df = filter_main_text(load_data("country_2020PPP.csv"))

    flow_services = filter(s -> s.key != :rc, SERVICES)
    fig = Figure(size = (1500, 480))
    for (i, service) in enumerate(flow_services)
        trajectory_axis!(fig[1, i], df, service)
    end

    outdir = OUTPUT_DIR
    mkpath(outdir)
    save(joinpath(outdir, "trajectory_envelopes.pdf"), fig; px_per_unit = 3)
    println("Wrote results/trajectory_envelopes.pdf")

    replacement = only(filter(s -> s.key == :rc, SERVICES))
    rcfig = Figure(size = (1250, 520))

    base = filter(r -> r.rcp == REF_RCP &&
                       r.wetland_scenario == REF_WETLAND && r.time == 2020, df)
    base_values = combine(base,
                          replacement.central => sum => :central,
                          replacement.low => sum => :low,
                          replacement.high => sum => :high)
    central_stock = to_billion(base_values.central[1])
    low_stock = to_billion(base_values.low[1])
    high_stock = to_billion(base_values.high[1])

    ax_stock = Axis(rcfig[1, 1],
                    title = "2020 replacement-cost stock",
                    ylabel = "Global value (B US\$)",
                    xticks = ([1], ["SSP2-4.5\nmedium accom."]))
    barplot!(ax_stock, [1], [central_stock]; color = SERVICE_COLOR[:rc])
    errorbars!(ax_stock, [1], [central_stock],
               [central_stock - low_stock], [high_stock - central_stock];
               color = :black, whiskerwidth = 16)
    ylims!(ax_stock, 0, high_stock * 1.12)
    xlims!(ax_stock, 0.35, 1.65)

    later = filter(:time => >=(2025), df)
    trajectory_axis!(rcfig[1, 2], later, replacement)
    save(joinpath(outdir, "replacement_cost_trajectory.pdf"), rcfig; px_per_unit = 3)
    println("Wrote results/replacement_cost_trajectory.pdf")
end

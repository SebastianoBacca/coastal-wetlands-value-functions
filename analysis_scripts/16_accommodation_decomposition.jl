# Gain from high instead of low accommodation, split into the wetland area retained through time and
# the gross value per retained unit.

include("helpers.jl")
using CairoMakie

function trapezoid(years, values)
    length(years) == length(values) || error("Years and values differ in length")
    length(years) > 1 || error("At least two time steps are required")
    return sum(diff(years) .* (values[1:end-1] .+ values[2:end]) ./ 2)
end

"""
Gain from high instead of low accommodation by pathway, from a country-level model output.
"""
function decompose(df)
    keep = [:wetlands_area,
            :expected_annual_damages_avoided_med,
            :bc_scc_mean,
            :ecotourism_benefit]
    global_series = combine(groupby(df, [:ssp, :rcp, :wetland_scenario, :time]),
                            [c => (x -> sum(skipmissing(x))) => c for c in keep])

    pathways = [
        (ssp = "SSP1", rcp = 126, label = "SSP1-2.6"),
        (ssp = "SSP2", rcp = 245, label = "SSP2-4.5"),
        (ssp = "SSP5", rcp = 585, label = "SSP5-8.5"),
    ]

    rows = NamedTuple[]
    for p in pathways
        low = sort(filter(r -> r.ssp == p.ssp && r.rcp == p.rcp &&
                              r.wetland_scenario == "low", global_series), :time)
        high = sort(filter(r -> r.ssp == p.ssp && r.rcp == p.rcp &&
                               r.wetland_scenario == "high", global_series), :time)

        low.time == high.time || error("Time steps do not match for $(p.label)")
        years = Float64.(low.time)
        area_years = trapezoid(years, high.wetlands_area .- low.wetlands_area)
        ad_gain = trapezoid(years, high.expected_annual_damages_avoided_med .-
                                   low.expected_annual_damages_avoided_med)
        bc_gain = trapezoid(years, high.bc_scc_mean .- low.bc_scc_mean)
        rec_gain = trapezoid(years, high.ecotourism_benefit .-
                                    low.ecotourism_benefit)
        total_gain = ad_gain + bc_gain + rec_gain
        gross_per_km2_year = total_gain / area_years

        push!(rows, (
            pathway = p.label,
            ssp = p.ssp,
            rcp = p.rcp,
            extra_wetland_area_years_km2 = area_years,
            avoided_damage_gain_usd = ad_gain,
            blue_carbon_gain_usd = bc_gain,
            recreation_gain_usd = rec_gain,
            total_gain_usd = total_gain,
            avoided_damage_share_percent = 100 * ad_gain / total_gain,
            blue_carbon_share_percent = 100 * bc_gain / total_gain,
            recreation_share_percent = 100 * rec_gain / total_gain,
            gross_value_per_km2_year_usd = gross_per_km2_year,
            gross_value_per_ha_year_usd = gross_per_km2_year / 100,
        ))
    end

    out = DataFrame(rows)
    out.extra_wetland_area_years_ha = 100 .* out.extra_wetland_area_years_km2
    out.area_multiplier_vs_ssp1 = out.extra_wetland_area_years_km2 ./
                                  out.extra_wetland_area_years_km2[1]
    out.value_intensity_multiplier_vs_ssp1 = out.gross_value_per_km2_year_usd ./
                                             out.gross_value_per_km2_year_usd[1]
    out.total_gain_multiplier_vs_ssp1 = out.total_gain_usd ./ out.total_gain_usd[1]

    all(out.extra_wetland_area_years_km2 .> 0) || error("Non-positive area gain")
    all(out.total_gain_usd .> 0) || error("Non-positive benefit gain")
    reconstructed = out.extra_wetland_area_years_km2 .* out.gross_value_per_km2_year_usd
    all(isapprox.(reconstructed, out.total_gain_usd; rtol = 1e-12)) ||
        error("Area-value decomposition does not reconstruct total gains")
    return out
end

let
    out = decompose(filter_main_text(load_data("country_2020PPP.csv")))

    outdir = OUTPUT_DIR
    mkpath(outdir)
    CSV.write(joinpath(outdir, "accommodation_decomposition.csv"), out)

    labels = out.pathway
    x = collect(1:nrow(out))
    fig = Figure(size = (1500, 500))

    ax1 = Axis(fig[1, 1],
               title = "Retained wetland area",
               ylabel = "Additional area (million ha yr)",
               xticks = (x, labels))
    area_plot = out.extra_wetland_area_years_ha ./ 1e6
    barplot!(ax1, x, area_plot; color = "#56B4E9")
    text!(ax1, x, area_plot; text = string.(round.(area_plot; digits = 2)),
          align = (:center, :bottom), offset = (0, 8), fontsize = 18)
    ylims!(ax1, 0, maximum(area_plot) * 1.12)

    ax2 = Axis(fig[1, 2],
               title = "Gross value intensity",
               ylabel = "Thousand US\$ ha⁻¹ yr⁻¹",
               xticks = (x, labels))
    intensity_plot = out.gross_value_per_ha_year_usd ./ 1e3
    barplot!(ax2, x, intensity_plot; color = "#CC79A7")
    text!(ax2, x, intensity_plot; text = string.(round.(intensity_plot; digits = 1)),
          align = (:center, :bottom), offset = (0, 8), fontsize = 18)
    ylims!(ax2, 0, maximum(intensity_plot) * 1.12)

    ax3 = Axis(fig[1, 3],
               title = "Cumulative accommodation gain",
               ylabel = "Undiscounted value (US\$ trillion)",
               xticks = (x, labels))
    bottom = zeros(nrow(out))
    service_parts = [
        (:avoided_damage_gain_usd, "Avoided damage", SERVICE_COLOR[:ad]),
        (:blue_carbon_gain_usd, "Blue carbon", SERVICE_COLOR[:bc]),
        (:recreation_gain_usd, "Recreation", SERVICE_COLOR[:rec]),
    ]
    for (column, label, colour) in service_parts
        heights = out[!, column] ./ 1e12
        top = bottom .+ heights
        barplot!(ax3, x, top; fillto = bottom, color = colour, label = label)
        bottom = top
    end
    text!(ax3, x, bottom; text = string.(round.(bottom; digits = 2)),
          align = (:center, :bottom), offset = (0, 8), fontsize = 18)
    ylims!(ax3, 0, maximum(bottom) * 1.12)
    axislegend(ax3; position = :lt, framevisible = false, labelsize = 17)

    for ax in (ax1, ax2, ax3)
        xlims!(ax, 0.35, 3.65)
    end
    rowgap!(fig.layout, 10)
    colgap!(fig.layout, 34)

    save(joinpath(outdir, "accommodation_decomposition.pdf"), fig; px_per_unit = 3)
    println("Wrote results/accommodation_decomposition.csv")
    println("Wrote results/accommodation_decomposition.pdf")

    # Same decomposition for the density-constrained allocation of the wetland
    # change (additional runs): gains only in floodplains at or below the
    # population density threshold of the scenario, losses only above it.
    if isfile(joinpath(DATA_DIR, "country_2020PPP_density.csv"))
        density = decompose(filter_main_text(load_data("country_2020PPP_density.csv")))
        CSV.write(joinpath(outdir, "accommodation_decomposition_density.csv"), density)
        comparison = DataFrame(
            pathway = out.pathway,
            gain_uniform_usd = out.total_gain_usd,
            gain_density_usd = density.total_gain_usd,
            area_uniform_ha_years = out.extra_wetland_area_years_ha,
            area_density_ha_years = density.extra_wetland_area_years_ha,
            intensity_uniform_usd_per_ha_year = out.gross_value_per_ha_year_usd,
            intensity_density_usd_per_ha_year = density.gross_value_per_ha_year_usd,
            avoided_damage_share_uniform_percent = out.avoided_damage_share_percent,
            avoided_damage_share_density_percent = density.avoided_damage_share_percent,
        )
        CSV.write(joinpath(outdir, "allocation_comparison.csv"), comparison)
        println("Wrote results/{accommodation_decomposition_density.csv,allocation_comparison.csv}")
    else
        println("Skipped the density-constrained allocation: country_2020PPP_density.csv not found")
    end
end

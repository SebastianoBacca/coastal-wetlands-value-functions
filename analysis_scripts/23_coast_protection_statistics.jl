# Statistics on protected and unprotected coasts and on population density, from the floodplain table of
# the base year (floodplain_2020PPP.csv).

include("helpers.jl")

"Median of `values` weighted by `weights`."
function weighted_median(values, weights)
    order = sortperm(values)
    cumulative = cumsum(weights[order])
    return values[order][findfirst(>=(cumulative[end] / 2), cumulative)]
end

let
    path = joinpath(DATA_DIR, "floodplain_2020PPP.csv")
    if !isfile(path)
        println("Skipped the coast protection statistics: floodplain_2020PPP.csv not found")
    else
        fp = load_data("floodplain_2020PPP.csv")
        fp.wetland = fp.saltmarshes_area .+ fp.mangroves_area
        coast = fp.coast_length
        damage = safe_value.(fp.expected_annual_damages)
        avoided = safe_value.(fp.expected_annual_damages_avoided_med)
        density = fp.population_density_2020
        protected = fp.protection_level .> 0
        share(mask, x) = 100 * sum(x[mask]) / sum(x)

        rows = NamedTuple[]
        add(quantity, value, unit) = push!(rows, (quantity = quantity, value = value, unit = unit))

        add("floodplains", nrow(fp), "count")
        add("floodplain coastline", sum(coast), "km")

        add("protected floodplains: share of floodplains", 100 * count(protected) / nrow(fp), "%")
        add("protected floodplains: share of coastline", share(protected, coast), "%")
        add("protected floodplains: share of expected flood damage", share(protected, damage), "%")
        add("protected floodplains: share of avoided damage", share(protected, avoided), "%")
        add("protected floodplains: share of wetland area", share(protected, fp.wetland), "%")
        per_km(mask, x) = sum(x[mask]) / sum(coast[mask])
        add("expected flood damage per km of coast, protected against unprotected", per_km(protected, damage) / per_km(.!protected, damage), "ratio")

        add("coastline below 30 persons per km2", share(density .< 30, coast), "%")
        add("coastline below 5 persons per km2", share(density .< 5, coast), "%")
        add("unprotected coastline below 30 persons per km2", 100 * sum(coast[.!protected .& (density .< 30)]) / sum(coast[.!protected]), "%")
        add("median density along the protected coast, weighted by coastline", weighted_median(density[protected], coast[protected]), "persons per km2")
        add("median density along the unprotected coast, weighted by coastline", weighted_median(density[.!protected], coast[.!protected]), "persons per km2")
        for threshold in (5, 20, 300)
            add("wetland area at or below $threshold persons per km2", share(density .<= threshold, fp.wetland), "%")
        end

        # unprotected coastline ordered by avoided damage: the part that together yields 10% of it
        open_coast = coast[.!protected]
        open_avoided = avoided[.!protected]
        order = sortperm(open_avoided)
        low = cumsum(open_avoided[order]) .<= 0.1 * sum(open_avoided)
        add("unprotected coastline that yields 10% of its avoided damage", 100 * sum(open_coast[order][low]) / sum(open_coast), "%")
        add("avoided damage per km on that coastline", sum(open_avoided[order][low]) / sum(open_coast[order][low]), "US\$ per km per year")
        add("avoided damage per km of unprotected coastline", sum(open_avoided) / sum(open_coast), "US\$ per km per year")
        add("avoided damage per km of protected coastline", per_km(protected, avoided), "US\$ per km per year")

        annualised_path = joinpath(OUTPUT_DIR, "replacement_cost_annualised.csv")
        if isfile(annualised_path)
            annualised = CSV.read(annualised_path, DataFrame)
            annualised = filter(r -> string(r.rcp) == string(REF_RCP) && r.wetland_scenario == REF_WETLAND &&
                                     r.attenuation == "medium" && r.time == 2020, annualised)
            cost = annualised.annualised_replacement_cost_usd ./ sum(coast[protected])
            add("annualised replacement cost per km of protected coastline, lowest case", minimum(cost), "US\$ per km per year")
            add("annualised replacement cost per km of protected coastline, highest case", maximum(cost), "US\$ per km per year")
        else
            println("Annualised replacement cost not found: run 19_replacement_cost_annualised.jl first")
        end

        out = DataFrame(rows)
        outdir = OUTPUT_DIR
        mkpath(outdir)
        CSV.write(joinpath(outdir, "coast_protection_statistics.csv"), out)
        println("Wrote results/coast_protection_statistics.csv")
        show(stdout, MIME("text/plain"), out; allrows = true)
        println()
    end
end

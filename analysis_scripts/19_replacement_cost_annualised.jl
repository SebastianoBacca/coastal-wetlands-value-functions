# Annualised replacement cost, A = K r / (1 - (1 + r)^-T) + M, for a range of discount rates r and dike
# lifetimes T (K capital, M yearly maintenance), compared with avoided damage.

include("helpers.jl")

const ANNUALISATION_CASES = [
    (rate = 0.01, lifetime = 100),
    (rate = 0.03, lifetime = 100),
    (rate = 0.03, lifetime = 50),
    (rate = 0.05, lifetime = 100),
    (rate = 0.05, lifetime = 50),
]

capital_recovery_factor(rate, lifetime) = rate / (1 - (1 + rate)^(-lifetime))

let
    df = filter_main_text(load_data("country_2020PPP.csv"))

    keep = [:dike_cost_investment, :dike_cost_maintenance,
            :dike_cost_investment_rc_low, :dike_cost_investment_rc_med, :dike_cost_investment_rc_high,
            :dike_cost_maintenance_rc_low, :dike_cost_maintenance_rc_med, :dike_cost_maintenance_rc_high,
            :RC_low, :RC_med, :RC_high,
            :expected_annual_damages_avoided_low,
            :expected_annual_damages_avoided_med,
            :expected_annual_damages_avoided_high]
    global_series = combine(groupby(df, [:ssp, :rcp, :wetland_scenario, :time]),
                            [c => (x -> sum(safe_value, x)) => c for c in keep])

    rows = NamedTuple[]
    for scenario in groupby(global_series, [:ssp, :rcp, :wetland_scenario])
        s = sort(scenario, :time)
        s.time[1] == 2020 || error("First model step is not 2020")
        for (attenuation, suffix) in (("low", "low"), ("medium", "med"), ("high", "high"))
            capital = s.dike_cost_investment[1] - s[1, Symbol("dike_cost_investment_rc_", suffix)]
            maintenance = s.dike_cost_maintenance[1] - s[1, Symbol("dike_cost_maintenance_rc_", suffix)]
            replacement_cost = s[!, Symbol("RC_", suffix)]
            avoided_damage = s[!, Symbol("expected_annual_damages_avoided_", suffix)]
            isapprox(capital + maintenance, replacement_cost[1]; rtol = 1e-8) ||
                error("2020 replacement cost is not capital plus maintenance")
            for case in ANNUALISATION_CASES
                annuity = capital * capital_recovery_factor(case.rate, case.lifetime)
                for (i, time) in enumerate(s.time)
                    # 2020: annuity plus maintenance; later steps: annuity plus the
                    # yearly investment and maintenance reported by the model
                    annualised = annuity + (time == 2020 ? maintenance : replacement_cost[i])
                    push!(rows, (
                        ssp = s.ssp[1],
                        rcp = s.rcp[1],
                        wetland_scenario = s.wetland_scenario[1],
                        attenuation = attenuation,
                        discount_rate_percent = 100 * case.rate,
                        lifetime_years = case.lifetime,
                        time = time,
                        capital_2020_usd = capital,
                        maintenance_2020_usd = maintenance,
                        annualised_replacement_cost_usd = annualised,
                        avoided_damage_usd = avoided_damage[i],
                        share_of_avoided_damage_percent = 100 * annualised / avoided_damage[i],
                    ))
                end
            end
        end
    end

    out = DataFrame(rows)
    outdir = OUTPUT_DIR
    mkpath(outdir)
    CSV.write(joinpath(outdir, "replacement_cost_annualised.csv"), out)
    println("Wrote results/replacement_cost_annualised.csv")

    ref = filter(r -> r.rcp == REF_RCP && r.wetland_scenario == REF_WETLAND &&
                      r.time == 2020, out)
    wide = unstack(ref, [:discount_rate_percent, :lifetime_years], :attenuation,
                   :annualised_replacement_cost_usd)
    show(stdout, MIME("text/plain"), wide)
    println()
    println("Range of the annualised cost over all steps, pathways and cases (medium attenuation): ",
            extrema(filter(:attenuation => ==("medium"), out).annualised_replacement_cost_usd))

    # Avoided damage capped at the annualised replacement cost in the protected floodplains, per country.
    if isfile(joinpath(DATA_DIR, "country_additional_2020PPP.csv"))
        scenario_keys = [COUNTRY_COL, :ssp, :rcp, :wetland_scenario, :time]
        extra = filter_main_text(load_data("country_additional_2020PPP.csv"))
        country = innerjoin(df[!, vcat(scenario_keys, [:dike_cost_investment, :dike_cost_maintenance,
                                                        :dike_cost_investment_rc_med, :dike_cost_maintenance_rc_med,
                                                        :RC_med, :expected_annual_damages_avoided_med])],
                            extra[!, vcat(scenario_keys, [:protected_expected_annual_damages_avoided_med])],
                            on = scenario_keys)
        nrow(country) == nrow(df) || error("Additional country output does not match the main file")

        annual_rows = NamedTuple[]
        cumulative_rows = NamedTuple[]
        for scenario in groupby(country, [:ssp, :rcp, :wetland_scenario])
            years = sort(unique(scenario.time))
            for case in ANNUALISATION_CASES
                factor = capital_recovery_factor(case.rate, case.lifetime)
                total = zeros(length(years))
                protected = zeros(length(years))
                cost = zeros(length(years))
                bounded = zeros(length(years))
                for c in groupby(scenario, COUNTRY_COL)
                    c = sort(c, :time)
                    c.time == years || error("Time steps do not match for $(c[1, COUNTRY_COL])")
                    capital = safe_value(c.dike_cost_investment[1]) - safe_value(c.dike_cost_investment_rc_med[1])
                    maintenance = safe_value(c.dike_cost_maintenance[1]) - safe_value(c.dike_cost_maintenance_rc_med[1])
                    for (i, time) in enumerate(years)
                        annualised = max(0.0, capital * factor + (time == 2020 ? maintenance : safe_value(c.RC_med[i])))
                        avoided = safe_value(c.expected_annual_damages_avoided_med[i])
                        avoided_protected = safe_value(c.protected_expected_annual_damages_avoided_med[i])
                        total[i] += avoided
                        protected[i] += avoided_protected
                        cost[i] += annualised
                        bounded[i] += avoided - avoided_protected + min(avoided_protected, annualised)
                    end
                end
                scenario_id = (ssp = scenario.ssp[1], rcp = scenario.rcp[1],
                               wetland_scenario = scenario.wetland_scenario[1],
                               discount_rate_percent = 100 * case.rate, lifetime_years = case.lifetime)
                for (i, time) in enumerate(years)
                    push!(annual_rows, merge(scenario_id, (
                        time = time,
                        avoided_damage_usd = total[i],
                        avoided_damage_protected_usd = protected[i],
                        annualised_replacement_cost_usd = cost[i],
                        bounded_avoided_damage_usd = bounded[i],
                    )))
                end
                steps = Float64.(years)
                push!(cumulative_rows, merge(scenario_id, (
                    cumulative_avoided_damage_usd = sum(diff(steps) .* (total[1:end-1] .+ total[2:end]) ./ 2),
                    cumulative_avoided_damage_protected_usd = sum(diff(steps) .* (protected[1:end-1] .+ protected[2:end]) ./ 2),
                    cumulative_bounded_avoided_damage_usd = sum(diff(steps) .* (bounded[1:end-1] .+ bounded[2:end]) ./ 2),
                )))
            end
        end
        CSV.write(joinpath(outdir, "flood_protection_bounded_annual.csv"), DataFrame(annual_rows))
        CSV.write(joinpath(outdir, "flood_protection_bounded_cumulative.csv"), DataFrame(cumulative_rows))
        println("Wrote results/flood_protection_bounded_{annual,cumulative}.csv")
    else
        println("Skipped the bounded flood protection value: country_additional_2020PPP.csv not found")
    end
end

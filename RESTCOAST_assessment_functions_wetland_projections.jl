using LinearAlgebra

#Global social cost of carbon constants [USD/tCO2e]
const GSCC_low = 32.0   # Moore et al. (2024) 5%
const GSCC_med = 283.0   # Moore et al. (2024) mean
const GSCC_high = 874.0   # Moore et al. (2024) 95% 
##Global coastal wetland projections SCHUERCH ET AL. (2018) LOOKUP TABLE 
const SCHUERCH2018 = Dict{Tuple{String,Int},Float64}(
    ("126", 5) => -8.0,
    ("126", 20) => 0.0,
    #("126", 150) => 12.0,
    ("126", 300) => 15.0,
    ("245", 5) => -12.0,
    ("245", 20) => -1.0,
    #("245", 150) => 15.0,
    ("245", 300) => 20.0,
    ("585", 5) => -30.0,
    ("585", 20) => -8.0,
    #("585", 150) => 42.0,
    ("585", 300) => 60.0,
)

"""
    schuerch_wetland_factor(rcp, timespan) → Float64

Per-timestep total wetland area multiplier.
f = (1 + pct/100)^(timespan/80), 80 = simulation period 2020 ==> 2100.
"""
function schuerch_wetland_factor(rcp::String, timespan::Int, pop_scenario::Int)::Float64
    pct = get(SCHUERCH2018, (rcp, pop_scenario)) do
        @warn "Schuerch 2018: unknown RCP/Pop '$rcp'/'$pop_scenario' — no wetland change applied"
        return 0.0
    end
    return (1.0 + pct / 100.0)^(timespan / 80.0)
end


## WETLAND LOSS/GAIN SCENARIOS
#allocation of the global wetland change to the FP units
#"uniform" (main analysis): every FP unit changes by the same factor
#"density" (additional runs): gains only in FP units at or below the population density threshold of the wetland scenario
#(5, 20 or 300 persons/km² in the 1-in-100-year floodplain), losses only in FP units above it; same global change as "uniform"
const WETLAND_ALLOCATION = Ref("uniform")
#population density [persons/km²] in the 1-in-100-year floodplain in 2020, by floodplain id (filled in the 2020 step of each run)
const WETLAND_POPDENS_2020 = Dict{Int,Float64}()

"""
    record_floodplain_population_density!(global_model)

Stores the 2020 population density in the 1-in-100-year floodplain of all FP units
(same definition as in my_initial_protection_table).
"""
function record_floodplain_population_density!(global_model)
    empty!(WETLAND_POPDENS_2020)
    for (_, country) in global_model.children
        for (_, gadm1) in country.children
            for (_, unit) in gadm1.children
                for (_, lcm) in unit.children
                    isa(lcm, LocalCoastalImpactModel) || continue
                    lcm.data.type == "FP" || continue
                    local_exposure = exposure(lcm, quantile(lcm.surge_model, 0.99))
                    WETLAND_POPDENS_2020[Int(lcm.id)] = local_exposure[1] > 0 ? local_exposure[2][1] / local_exposure[1] : 0.0
                end
            end
        end
    end
end

"""
    density_wetland_factors(global_model, factor, pop_scenario) → (factor_open, factor_blocked)

Per-timestep wetland area multipliers for the "density" allocation.
factor_open: FP units at or below the population density threshold (take the gains).
factor_blocked: FP units above the threshold (take the losses).
The global area still changes by `factor`.
"""
function density_wetland_factors(global_model, factor::Float64, pop_scenario::Int)
    area_open = 0.0
    area_blocked = 0.0
    for (_, country) in global_model.children
        for (_, gadm1) in country.children
            for (_, unit) in gadm1.children
                for (_, lcm) in unit.children
                    isa(lcm, LocalCoastalImpactModel) || continue
                    lcm.data.type == "FP" || continue
                    if WETLAND_POPDENS_2020[Int(lcm.id)] <= pop_scenario
                        area_open += lcm.data.wetlands_area
                    else
                        area_blocked += lcm.data.wetlands_area
                    end
                end
            end
        end
    end
    change = (factor - 1.0) * (area_open + area_blocked) #global area change of the timestep [km²]
    if change > 0.0
        area_open > 0.0 || error("Schuerch 2018: no wetlands at or below $pop_scenario persons/km² to take the gain")
        return (1.0 + change / area_open, 1.0)
    elseif change < 0.0
        area_blocked + change > 0.0 || error("Schuerch 2018: wetlands above $pop_scenario persons/km² cannot take the loss")
        return (1.0, 1.0 + change / area_blocked)
    end
    return (1.0, 1.0)
end

"""
    global_coastal_wetland_change!(model, timespan, time, rcp, pop_scenario)

Applies the Schuerch et al. (2018) global wetland change to the FP units.
SM/MG proportions preserved; total area scaled by per-timestep factor.
Allocation to the FP units according to WETLAND_ALLOCATION ("uniform" or "density").
Updates: saltmarshes_area, mangroves_area, wetlands_area,
         wetlands_change, wetlands_actual_loss.
"""
function global_coastal_wetland_change!(global_model, timespan::Int, time::Int, rcp::String, pop_scenario::Int)
    time == 2020 && return

    factor = schuerch_wetland_factor(rcp, timespan, pop_scenario)
    density_allocation = WETLAND_ALLOCATION[] == "density"
    factor_open, factor_blocked = density_allocation ? density_wetland_factors(global_model, factor, pop_scenario) : (factor, factor)
    @info ("Schuerch 2018 — time=$time rcp=$rcp pop_scenario=$pop_scenario factor=$(round(factor, digits=5)) allocation=$(WETLAND_ALLOCATION[]) factor_open=$(round(factor_open, digits=5)) factor_blocked=$(round(factor_blocked, digits=5))")

    for (_, country) in global_model.children
        for (_, gadm1) in country.children
            for (_, unit) in gadm1.children
                for (_, lcm) in unit.children
                    isa(lcm, LocalCoastalImpactModel) || continue
                    lcm.data.type == "FP" || continue
                    lcm.data.wetlands_area > 0.0 || continue
                    #density allocation: FP units above the population density threshold take the losses, the others the gains
                    lcm_factor = (density_allocation && WETLAND_POPDENS_2020[Int(lcm.id)] > pop_scenario) ? factor_blocked : factor_open
                    prev = lcm.data.wetlands_area
                    lcm.data.saltmarshes_area = max(0.0, lcm.data.saltmarshes_area * lcm_factor)
                    lcm.data.mangroves_area = max(0.0, lcm.data.mangroves_area * lcm_factor)
                    lcm.data.wetlands_area = lcm.data.saltmarshes_area + lcm.data.mangroves_area
                    lcm.data.wetlands_width = profile_width(lcm.data.wetlands_area, lcm.data.coast_length)
                    lcm.data.wetlands_change = lcm.data.wetlands_area - prev
                    lcm.data.wetlands_actual_loss = max(0.0, lcm.data.initial_wetland_area - lcm.data.wetlands_area)
                end
            end
        end
    end
end

# getter: read the already-computed leaf area fields for aggregation
function wetland_area_get(lcm::LocalCoastalImpactModel)
    return (lcm.data.saltmarshes_area,
        lcm.data.mangroves_area,
        lcm.data.wetlands_area,
        lcm.data.initial_wetland_area)
end

# store: write summed areas onto each aggregate node
function wetland_area_store(res, model::CIU) where {CIU<:CoastalImpactUnit}
    model.data.saltmarshes_area = res[1]
    model.data.mangroves_area = res[2]
    model.data.wetlands_area = res[3]
    model.data.initial_wetland_area = res[4]
    # cumulative net loss relative to the 2020 baseline (>= 0; gains -> 0)
    model.data.wetlands_actual_loss = max(0.0, res[4] - res[3])
end


function aggregate_wetland_areas(global_model)
    @info "Aggregating wetland areas + cumulative loss (local → global)"
    apply_accumulate_store_multithread(global_model, wetland_area_get, .+, wetland_area_store, "GADM1")
end

"""
    wetlands_blue_carbon_benefit(saltmarsh_area, mangrove_area)

Compute blue carbon benefits for all 3 GSCC variants simultaneously.
Carbon quantities (tCO2/yr) computed once, then multiplied by each SCC.

Returns 27-tuple (9 per GSCC value):
Each group: total, sm, mg, total_low, sm_low, mg_low, total_high, sm_high, mg_high

We use the recent paper from Moore et al. (2024) estimating syntetic values from a distribution obtained though a comprehensive meta-analysis and expert elicitation
Social cost of carbon used here:
GSCC low = 32 USD/tCO2 2020 (corresponding to the 5% CI of the distribution)
GSCC medium = 283 USD/tCO2 2020 (corresponding to the mean of the distribution) ==> default value if GSCC is not specified
GSCC high = 874 USD/tCO2 2020 (corresponding to the 95% CI of the distribution)

other SCC used in literature 
GSCC = 187 (Estrada standard)
GSCC = 490 (Estrada urban warming)
GSCC = 640 (Bertram)

Sequestration rates [tC km⁻² yr⁻¹] from Bertram et al. (2021):
  saltmarsh: mean 245 ± s.e. 26  → low 219, high 271
  mangrove:  mean 174 ± s.e. 23  → low 151, high 197
Converted to tCO2e: × 3.67
"""
function wetlands_blue_carbon_benefit(saltmarsh_area::Float64, mangrove_area::Float64)

    #sequestration rates [tCO2/km²/yr]
    saltmarsh_seq = 245.0 * 3.67
    mangrove_seq = 174.0 * 3.67
    saltmarsh_seq_low = 219.0 * 3.67
    mangrove_seq_low = 151.0 * 3.67
    saltmarsh_seq_high = 271.0 * 3.67
    mangrove_seq_high = 197.0 * 3.67

    #base carbon quantities [tCO2/yr] —> compute once, multiply by each SCC
    sm_co2 = saltmarsh_area > 0 ? saltmarsh_area * saltmarsh_seq : 0.0
    mg_co2 = mangrove_area > 0 ? mangrove_area * mangrove_seq : 0.0
    sm_co2_low = saltmarsh_area > 0 ? saltmarsh_area * saltmarsh_seq_low : 0.0
    mg_co2_low = mangrove_area > 0 ? mangrove_area * mangrove_seq_low : 0.0
    sm_co2_high = saltmarsh_area > 0 ? saltmarsh_area * saltmarsh_seq_high : 0.0
    mg_co2_high = mangrove_area > 0 ? mangrove_area * mangrove_seq_high : 0.0

    # Helper: 9 values for a given SCC
    function bc_group(scc)
        return (
            (sm_co2 + mg_co2) * scc,                # total
            sm_co2 * scc,                            # saltmarsh
            mg_co2 * scc,                            # mangrove
            (sm_co2_low + mg_co2_low) * scc,         # total_low
            sm_co2_low * scc,                        # saltmarsh_low
            mg_co2_low * scc,                        # mangrove_low
            (sm_co2_high + mg_co2_high) * scc,       # total_high
            sm_co2_high * scc,                       # saltmarsh_high
            mg_co2_high * scc                        # mangrove_high
        )
    end

    return (bc_group(GSCC_low)..., bc_group(GSCC_med)..., bc_group(GSCC_high)...)
end


function blue_carbon_benefit(lcm::LocalCoastalImpactModel) #getter
    res = wetlands_blue_carbon_benefit(lcm.data.saltmarshes_area, lcm.data.mangroves_area)

    # GSCC low 
    lcm.data.blue_carbon_benefit = res[1]
    lcm.data.saltmarsh_blue_carbon = res[2]
    lcm.data.mangrove_blue_carbon = res[3]
    lcm.data.blue_carbon_benefit_low = res[4]
    lcm.data.saltmarsh_blue_carbon_low = res[5]
    lcm.data.mangrove_blue_carbon_low = res[6]
    lcm.data.blue_carbon_benefit_high = res[7]
    lcm.data.saltmarsh_blue_carbon_high = res[8]
    lcm.data.mangrove_blue_carbon_high = res[9]
    # GSCC medium 
    lcm.data.bc_scc_mean = res[10]
    lcm.data.saltmarsh_bc_scc_mean = res[11]
    lcm.data.mangrove_bc_scc_mean = res[12]
    lcm.data.bc_scc_mean_low = res[13]
    lcm.data.saltmarsh_bc_scc_mean_low = res[14]
    lcm.data.mangrove_bc_scc_mean_low = res[15]
    lcm.data.bc_scc_mean_high = res[16]
    lcm.data.saltmarsh_bc_scc_mean_high = res[17]
    lcm.data.mangrove_bc_scc_mean_high = res[18]
    # GSCC high
    lcm.data.bc_scc_high = res[19]
    lcm.data.saltmarsh_bc_scc_high = res[20]
    lcm.data.mangrove_bc_scc_high = res[21]
    lcm.data.bc_scc_high_low = res[22]
    lcm.data.saltmarsh_bc_scc_high_low = res[23]
    lcm.data.mangrove_bc_scc_high_low = res[24]
    lcm.data.bc_scc_high_high = res[25]
    lcm.data.saltmarsh_bc_scc_high_high = res[26]
    lcm.data.mangrove_bc_scc_high_high = res[27]

    return res
end

function blue_carbon_benefit_store(res, model::CIU) where {CIU<:CoastalImpactUnit} #store function for aggregation
    # GSCC low = 32 USD/tCO2e
    model.data.blue_carbon_benefit = res[1]
    model.data.saltmarsh_blue_carbon = res[2]
    model.data.mangrove_blue_carbon = res[3]
    model.data.blue_carbon_benefit_low = res[4]
    model.data.saltmarsh_blue_carbon_low = res[5]
    model.data.mangrove_blue_carbon_low = res[6]
    model.data.blue_carbon_benefit_high = res[7]
    model.data.saltmarsh_blue_carbon_high = res[8]
    model.data.mangrove_blue_carbon_high = res[9]
    # GSCC central = 283 USD/tCO2e
    model.data.bc_scc_mean = res[10]
    model.data.saltmarsh_bc_scc_mean = res[11]
    model.data.mangrove_bc_scc_mean = res[12]
    model.data.bc_scc_mean_low = res[13]
    model.data.saltmarsh_bc_scc_mean_low = res[14]
    model.data.mangrove_bc_scc_mean_low = res[15]
    model.data.bc_scc_mean_high = res[16]
    model.data.saltmarsh_bc_scc_mean_high = res[17]
    model.data.mangrove_bc_scc_mean_high = res[18]
    # GSCC high = 874 USD/tCO2e
    model.data.bc_scc_high = res[19]
    model.data.saltmarsh_bc_scc_high = res[20]
    model.data.mangrove_bc_scc_high = res[21]
    model.data.bc_scc_high_low = res[22]
    model.data.saltmarsh_bc_scc_high_low = res[23]
    model.data.mangrove_bc_scc_high_low = res[24]
    model.data.bc_scc_high_high = res[25]
    model.data.saltmarsh_bc_scc_high_high = res[26]
    model.data.mangrove_bc_scc_high_high = res[27]
end

function compute_blue_carbon_benefits(global_model) #compute at local level then aggregate
    @info "Computing blue carbon benefits (GSCC 32, 283, 874 USD/tCO2e)"
    apply_accumulate_store_multithread(global_model, blue_carbon_benefit, .+, blue_carbon_benefit_store, "GADM1")
end

#Recreation meta regression
function recreation_value_per_km2(lcm::LocalCoastalImpactModel)::Float64
    pop = max(lcm.data.recreation_population_50km, 0.0)
    gdp = max(lcm.data.recreation_gdp_pc, eps(Float64))
    value = exp(RECREATION_COEFFICIENTS["intercept"] + RECREATION_COEFFICIENTS["elasticity_population"] * log1p(pop) + RECREATION_COEFFICIENTS["elasticity_gdp_per_capita"] * log(gdp))
    isfinite(value) && value > 0.0 || error("Invalid recreation value for floodplain $(lcm.id): $value")
    return value
end
#The expenditure coefficient is a training control only, so DIVA evaluates the function at the non-expenditure reference (expenditure = 0).
function make_recreation_benefits_meta()
    function (lcm::LocalCoastalImpactModel)
        minimum((lcm.data.wetlands_area, lcm.data.saltmarshes_area, lcm.data.mangroves_area)) >= 0.0 || error("Negative wetland area for floodplain $(lcm.id)")
        value_perkm2 = recreation_value_per_km2(lcm)
        lwr = value_perkm2 * RECREATION_LOWER_FACTOR
        upr = value_perkm2 * RECREATION_UPPER_FACTOR

        lcm.data.ecotourism_benefit = lcm.data.wetlands_area * value_perkm2
        lcm.data.saltmarsh_ecotourism_benefit = lcm.data.saltmarshes_area * value_perkm2
        lcm.data.mangrove_ecotourism_benefit = lcm.data.mangroves_area * value_perkm2
        lcm.data.ecotourism_benefit_lower = lcm.data.wetlands_area * lwr
        lcm.data.ecotourism_benefit_upper = lcm.data.wetlands_area * upr
        lcm.data.saltmarsh_ecotourism_benefit_lower = lcm.data.saltmarshes_area * lwr
        lcm.data.saltmarsh_ecotourism_benefit_upper = lcm.data.saltmarshes_area * upr
        lcm.data.mangrove_ecotourism_benefit_lower = lcm.data.mangroves_area * lwr
        lcm.data.mangrove_ecotourism_benefit_upper = lcm.data.mangroves_area * upr

        return (lcm.data.ecotourism_benefit,
                lcm.data.saltmarsh_ecotourism_benefit,
                lcm.data.mangrove_ecotourism_benefit,
                lcm.data.ecotourism_benefit_lower,
                lcm.data.ecotourism_benefit_upper,
                lcm.data.saltmarsh_ecotourism_benefit_lower,
                lcm.data.saltmarsh_ecotourism_benefit_upper,
                lcm.data.mangrove_ecotourism_benefit_lower,
                lcm.data.mangrove_ecotourism_benefit_upper)
    end
end

function ecotourism_benefit_store(res, model::CIU) where {CIU<:CoastalImpactUnit}
    model.data.ecotourism_benefit = res[1]
    model.data.saltmarsh_ecotourism_benefit = res[2]
    model.data.mangrove_ecotourism_benefit = res[3]
    model.data.ecotourism_benefit_lower = res[4]
    model.data.ecotourism_benefit_upper = res[5]
    model.data.saltmarsh_ecotourism_benefit_lower = res[6]
    model.data.saltmarsh_ecotourism_benefit_upper = res[7]
    model.data.mangrove_ecotourism_benefit_lower = res[8]
    model.data.mangrove_ecotourism_benefit_upper = res[9]
end

function compute_recreation_benefits_meta(global_model)
    getter = make_recreation_benefits_meta()
    apply_accumulate_store_multithread(global_model, getter, .+, ecotourism_benefit_store, "GADM1")
end

#initial protection level rule and dike positioning
@inline my_initial_protection_table(dike_unitcost::Tuple{Float64,Float64}, is_netherlands::Bool) = function (lcm::LocalCoastalImpactModel)

    local_exposure = exposure(lcm, quantile(lcm.surge_model, 0.99))
    local_popdens = if (local_exposure[1] > 0)
        local_exposure[2][1] / local_exposure[1]
    else
        0.0
    end
    #protection rule special case 1: check if the floodplain has coastal city protection level 
    if hasfield(typeof(lcm.data), :coastal_city_pl) && lcm.data.coastal_city_pl > 0
        lcm.protection_level = lcm.data.coastal_city_pl
    elseif is_netherlands
        lcm.protection_level = 10000 #special case 2: Netherlands protects against 1-in-10,000 year flood events 
    #rest of floodplains with no special case handling gets protection level based on pop density and income 
    elseif local_popdens <= 30
        lcm.protection_level = 0
    elseif local_popdens <= 1500
        if lcm.data.local_gdpc < lower_middle_income
            lcm.protection_level = 0
        elseif lcm.data.local_gdpc < upper_middle_income
            lcm.protection_level = 20
        else
            lcm.protection_level = 50
        end
    else
        if lcm.data.local_gdpc < low_income
            lcm.protection_level = 10
        elseif lcm.data.local_gdpc < lower_middle_income
            lcm.protection_level = 25
        elseif lcm.data.local_gdpc < upper_middle_income
            lcm.protection_level = 100
        else
            lcm.protection_level = 200
        end
    end
    #sensitivity run "minimum_protection": floodplains with more than 30 people per km² that the table leaves unprotected get a 1-in-10-year standard
    if SENSITIVITY_RUN == "minimum_protection" && lcm.protection_level == 0 && local_popdens > 30
        lcm.protection_level = 10
    end

    lcm.data.dike_base = dike_base_position!(lcm) #apply dike base positioning rule

    if lcm.protection_level > 0
        lcm.data.dike_height = dike_height_counterfactual(lcm, lcm.protection_level, lcm.data.dike_base)
    end
    lcm.data.dike_cost_investment = dike_investment_cost(lcm.data.dike_height, 0.0, lcm.data.coast_length, dike_unitcost, 0.0, local_popdens)
    lcm.data.dike_cost_maintenance = annual_maintenance_cost(lcm.data.dike_height, lcm.data.coast_length, dike_unitcost, 0.01, local_popdens)

    #dike initialisation with wetlands
    if lcm.protection_level > 0
        lcm.data.dike_height_rc_low = dike_height_wetlands(lcm, lcm.protection_level, lcm.data.dike_base, ATT_SM_LOW, ATT_MG_LOW)
        lcm.data.dike_height_rc_med = dike_height_wetlands(lcm, lcm.protection_level, lcm.data.dike_base, ATT_SM_MED, ATT_MG_MED)
        lcm.data.dike_height_rc_high = dike_height_wetlands(lcm, lcm.protection_level, lcm.data.dike_base, ATT_SM_HIGH, ATT_MG_HIGH)
    end

    lcm.data.dike_cost_investment_rc_low = dike_investment_cost(lcm.data.dike_height_rc_low, 0.0, lcm.data.coast_length, dike_unitcost, 0.0, local_popdens)
    lcm.data.dike_cost_maintenance_rc_low = annual_maintenance_cost(lcm.data.dike_height_rc_low, lcm.data.coast_length, dike_unitcost, 0.01, local_popdens)

    lcm.data.dike_cost_investment_rc_med = dike_investment_cost(lcm.data.dike_height_rc_med, 0.0, lcm.data.coast_length, dike_unitcost, 0.0, local_popdens)
    lcm.data.dike_cost_maintenance_rc_med = annual_maintenance_cost(lcm.data.dike_height_rc_med, lcm.data.coast_length, dike_unitcost, 0.01, local_popdens)

    lcm.data.dike_cost_investment_rc_high = dike_investment_cost(lcm.data.dike_height_rc_high, 0.0, lcm.data.coast_length, dike_unitcost, 0.0, local_popdens)
    lcm.data.dike_cost_maintenance_rc_high = annual_maintenance_cost(lcm.data.dike_height_rc_high, lcm.data.coast_length, dike_unitcost, 0.01, local_popdens)

    #replacement cost
    lcm.data.RC_low = (lcm.data.dike_cost_investment + lcm.data.dike_cost_maintenance) - (lcm.data.dike_cost_investment_rc_low + lcm.data.dike_cost_maintenance_rc_low)
    lcm.data.RC_med = (lcm.data.dike_cost_investment + lcm.data.dike_cost_maintenance) - (lcm.data.dike_cost_investment_rc_med + lcm.data.dike_cost_maintenance_rc_med)
    lcm.data.RC_high = (lcm.data.dike_cost_investment + lcm.data.dike_cost_maintenance) - (lcm.data.dike_cost_investment_rc_high + lcm.data.dike_cost_maintenance_rc_high)
end

@inline
function initial_protection_store(lcm::LocalCoastalImpactModel)
    lcm.data.protection_level = lcm.protection_level
    lcm.data.protection_level_initial = lcm.data.protection_level
    lcm.data.dike_height_initial = lcm.data.dike_height
    lcm.data.dike_cost_investment_initial = lcm.data.dike_cost_investment
    lcm.data.dike_height_rc_low_initial = lcm.data.dike_height_rc_low
    lcm.data.dike_height_rc_med_initial = lcm.data.dike_height_rc_med
    lcm.data.dike_height_rc_high_initial = lcm.data.dike_height_rc_high
    lcm.data.dike_cost_investment_initial_rc_low = lcm.data.dike_cost_investment_rc_low
    lcm.data.dike_cost_investment_initial_rc_med = lcm.data.dike_cost_investment_rc_med
    lcm.data.dike_cost_investment_initial_rc_high = lcm.data.dike_cost_investment_rc_high
    lcm.data.dike_base_initial = lcm.data.dike_base
end

function initial_protection_store(ccm::CIU) where {CIU<:CoastalImpactUnit}
    adaptation_store(ccm)
    ccm.data.dike_cost_investment_initial = ccm.data.dike_cost_investment
    ccm.data.dike_cost_investment_initial_rc_low = ccm.data.dike_cost_investment_rc_low
    ccm.data.dike_cost_investment_initial_rc_med = ccm.data.dike_cost_investment_rc_med
    ccm.data.dike_cost_investment_initial_rc_high = ccm.data.dike_cost_investment_rc_high
    ccm.data.dike_height_rc_low_initial = ccm.data.dike_height_rc_low
    ccm.data.dike_height_rc_med_initial = ccm.data.dike_height_rc_med
    ccm.data.dike_height_rc_high_initial = ccm.data.dike_height_rc_high
end

my_initial_protection(dike_unitcost::Dict) = function (ccm::ComposedImpactModel{IT1,IT2,DATA,CM}) where {IT1,IT2,DATA,CM}
    if (ccm.level == "COUNTRY")
        is_netherlands = (ccm.id == "NLD")
        country_dike_unitcost =
            if haskey(dike_unitcost, ccm.id)
                dike_unitcost[ccm.id]
            else
                @warn "no seadike unit cost found for $(ccm.id)"
                reduce(.+, collect(values(dike_cost))) ./ size(collect(values(dike_cost)), 1)
            end
        apply_store_multithread(ccm, my_initial_protection_table(country_dike_unitcost, is_netherlands), initial_protection_store, "GADM1")
        return true
    else
        return false
    end
end

function initial_protection(global_model, dike_unitcost::Dict)
    apply_break_store(global_model, my_initial_protection(dike_unitcost), initial_protection_store)
end

#DIKE COST FUNCTIONS
"""
Linearly interpolate dike unit cost between rural and urban values based on population density.

- popdens ≤ pd_rural  ==> full rural cost
- popdens ≥ pd_urban  ==> full urban cost
- in between         ==> linear interpolation
"""
function dike_unitcost_interpolation(popdens::Real, rural_cost::Real, urban_cost::Real; pd_rural::Real=30.0, pd_urban::Real=1500.0)
    t = clamp((popdens - pd_rural) / (pd_urban - pd_rural), 0.0, 1.0)
    return rural_cost + t * (urban_cost - rural_cost)
end

function dike_investment_cost(height_new::Real, height_old::Real, coastlength::Real, construction_unitcost::Tuple{Float64,Float64}, deconstruction_unitcost::Real, popdens::Real)
    # construction_unitcost = (rural, urban)
    l_interpolated_cost = dike_unitcost_interpolation(popdens, construction_unitcost[1], construction_unitcost[2])
    additional_height = height_new - height_old
    if additional_height >= 0
        additional_height * coastlength * l_interpolated_cost
    else
        -additional_height * coastlength * deconstruction_unitcost
    end
end

#maintenance
#annual_maintenance_cost(height::Real, coastlength::Real, construction_unitcost::Real, maintenance_factor::Real) = height * coastlength * construction_unitcost * maintenance_factor

function annual_maintenance_cost(height::Real, coastlength::Real, construction_unitcost::Tuple{Float64,Float64}, maintenance_factor::Real, popdens::Real)
    l_interpolated_cost = dike_unitcost_interpolation(popdens, construction_unitcost[1], construction_unitcost[2])
    height * coastlength * l_interpolated_cost * maintenance_factor
end

#HELPER FUNCTIONS
"""
    apply_reactive_migration!(lcm, migration, sm_coeff, mg_coeff) => Float64 (cumulative population below effective S1)

Returns the population currently below the effective 1-in-1-year flood level at the given attenuation coefficients. 
"""
function apply_reactive_migration!(lcm::LocalCoastalImpactModel, migration::Bool, sm_coeff::Float64, mg_coeff::Float64)
    !migration && return [0.0, 0.0]

    if lcm.data.wetlands_area == 0.0 || (sm_coeff == 0.0 && mg_coeff == 0.0)
        exp_result = exposure(lcm, quantile(lcm.surge_model, 0.01))
        return [exp_result[2][1], exp_result[2][2]]
    else
        att = compute_attenuation_height(lcm, sm_coeff, mg_coeff)
        att_surge = GeneralizedPareto(max(0.0, lcm.surge_model.µ - att), lcm.surge_model.σ, lcm.surge_model.ξ)
        exp_result = exposure(lcm, quantile(att_surge, 0.01))
        return [exp_result[2][1], exp_result[2][2]]
    end
end

"""
    dike_height_counterfactual(lcm, protection_level, dike_base) 

Calculate dike height (dike design) needed for given protection level for the counterfactual no wetlands.
"""
function dike_height_counterfactual(lcm::LocalCoastalImpactModel, protection_level::Real, dike_base::Real)
    if protection_level <= 0
        return 0.0
    end
    return max(0.0, quantile(lcm.surge_model, 1 - 1 / protection_level) - dike_base) #1 - (1/rp) is the non-exceedance probabilty
end

"""
    dike_height_wetlands(lcm, protection_level, dike_base) 

Calculate dike height (dike design) needed for given protection level considering  wetlands attenuation.
"""
function dike_height_wetlands(lcm::LocalCoastalImpactModel, protection_level::Real, dike_base::Real, sm_coeff::Float64, mg_coeff::Float64)
    if protection_level <= 0
        return 0.0
    end
    if lcm.data.wetlands_area == 0
        return max(0.0, quantile(lcm.surge_model, 1 - 1 / protection_level) - dike_base)
    end
    lcm_att = deepcopy(lcm)
    att = compute_attenuation_height(lcm, sm_coeff, mg_coeff)
    lcm_att.surge_model = GeneralizedPareto(max(0.0, lcm.surge_model.µ - att), lcm.surge_model.σ, lcm.surge_model.ξ)
    return max(0.0, quantile(lcm_att.surge_model, 1 - 1 / protection_level) - dike_base)

end


"""
    apply_land_loss(lcm, timespan)

Calculate and apply land loss for unprotected areas.
"""
function apply_land_loss(lcm::LocalCoastalImpactModel, sm_coeff::Float64, mg_coeff::Float64)

    if lcm.data.wetlands_area == 0 || (sm_coeff == 0 && mg_coeff == 0)
        current_exposure = exposure(lcm, quantile(lcm.surge_model, 0.01))[1]
    else
        lcm_att = deepcopy(lcm)
        att = compute_attenuation_height(lcm, sm_coeff, mg_coeff)
        lcm_att.surge_model = GeneralizedPareto(max(0.0, lcm.surge_model.µ - att), lcm.surge_model.σ, lcm.surge_model.ξ)
        current_exposure = exposure(lcm_att, quantile(lcm_att.surge_model, 0.01))[1]
    end
    return current_exposure
end


#ADAPTATION FUNCTIONS
#CFPS - constant flood protection standards ==> dikes raised to maintain protection level
my_constant_flood_protection_standards_protection(migration::Bool, dike_unitcost::Tuple{Float64,Float64}, timespan::Int, conf::DIVA_configuration_classic=DIVA_configuration_classic()) = function (lcm::LocalCoastalImpactModel)

    if lcm.protection_level > 0
        local_exposure = exposure(lcm, quantile(lcm.surge_model, 0.99))
        local_popdens = if (local_exposure[1] > 0)
            local_exposure[2][1] / local_exposure[1]
        else
            0.0
        end
        if lcm.data.dike_height > 0
            dike_height_old = lcm.data.dike_height
            lcm.data.dike_height = dike_height_counterfactual(lcm, lcm.protection_level, lcm.data.dike_base_initial)
            lcm.data.dike_cost_investment = dike_investment_cost(lcm.data.dike_height, dike_height_old, lcm.data.coast_length, dike_unitcost, dike_unitcost[1] * conf.deconstruction_cost_factor, local_popdens) / timespan
            lcm.data.dike_cost_maintenance = annual_maintenance_cost(lcm.data.dike_height, lcm.data.coast_length, dike_unitcost, conf.maintenance_factor, local_popdens)
        end
        #replacement cost calculation
        if lcm.data.dike_height_rc_low > 0
            dike_height_old_rc = lcm.data.dike_height_rc_low
            lcm.data.dike_height_rc_low = dike_height_wetlands(lcm, lcm.protection_level, lcm.data.dike_base_initial, ATT_SM_LOW, ATT_MG_LOW)
            lcm.data.dike_cost_investment_rc_low = dike_investment_cost(lcm.data.dike_height_rc_low, dike_height_old_rc, lcm.data.coast_length, dike_unitcost, dike_unitcost[1] * conf.deconstruction_cost_factor, local_popdens) / timespan
            lcm.data.dike_cost_maintenance_rc_low = annual_maintenance_cost(lcm.data.dike_height_rc_low, lcm.data.coast_length, dike_unitcost, conf.maintenance_factor, local_popdens)
        end
        if lcm.data.dike_height_rc_med > 0
            dike_height_old_rc = lcm.data.dike_height_rc_med
            lcm.data.dike_height_rc_med = dike_height_wetlands(lcm, lcm.protection_level, lcm.data.dike_base_initial, ATT_SM_MED, ATT_MG_MED)
            lcm.data.dike_cost_investment_rc_med = dike_investment_cost(lcm.data.dike_height_rc_med, dike_height_old_rc, lcm.data.coast_length, dike_unitcost, dike_unitcost[1] * conf.deconstruction_cost_factor, local_popdens) / timespan
            lcm.data.dike_cost_maintenance_rc_med = annual_maintenance_cost(lcm.data.dike_height_rc_med, lcm.data.coast_length, dike_unitcost, conf.maintenance_factor, local_popdens)
        end
        if lcm.data.dike_height_rc_high > 0
            dike_height_old_rc = lcm.data.dike_height_rc_high
            lcm.data.dike_height_rc_high = dike_height_wetlands(lcm, lcm.protection_level, lcm.data.dike_base_initial, ATT_SM_HIGH, ATT_MG_HIGH)
            lcm.data.dike_cost_investment_rc_high = dike_investment_cost(lcm.data.dike_height_rc_high, dike_height_old_rc, lcm.data.coast_length, dike_unitcost, dike_unitcost[1] * conf.deconstruction_cost_factor, local_popdens) / timespan
            lcm.data.dike_cost_maintenance_rc_high = annual_maintenance_cost(lcm.data.dike_height_rc_high, lcm.data.coast_length, dike_unitcost, conf.maintenance_factor, local_popdens)
        end
        lcm.data.population_migration = 0.0
        lcm.data.migration_cost = 0.0
        lcm.data.land_loss = 0.0
        lcm.data.population_migration_low = 0.0
        lcm.data.migration_cost_low = 0.0
        lcm.data.land_loss_low = 0.0
        lcm.data.population_migration_med = 0.0
        lcm.data.migration_cost_med = 0.0
        lcm.data.land_loss_med = 0.0
        lcm.data.population_migration_high = 0.0
        lcm.data.migration_cost_high = 0.0
        lcm.data.land_loss_high = 0.0

        lcm.data.RC_low = (lcm.data.dike_cost_investment + lcm.data.dike_cost_maintenance) - (lcm.data.dike_cost_investment_rc_low + lcm.data.dike_cost_maintenance_rc_low)
        lcm.data.RC_med = (lcm.data.dike_cost_investment + lcm.data.dike_cost_maintenance) - (lcm.data.dike_cost_investment_rc_med + lcm.data.dike_cost_maintenance_rc_med)
        lcm.data.RC_high = (lcm.data.dike_cost_investment + lcm.data.dike_cost_maintenance) - (lcm.data.dike_cost_investment_rc_high + lcm.data.dike_cost_maintenance_rc_high)

    else #(lcm.protection_level == 0)
        lcm.data.dike_height = 0.0
        lcm.data.dike_cost_investment = 0.0
        lcm.data.dike_cost_maintenance = 0.0

        lcm.data.dike_height_rc_low = 0.0
        lcm.data.dike_cost_investment_rc_low = 0.0
        lcm.data.dike_cost_maintenance_rc_low = 0.0

        lcm.data.dike_height_rc_med = 0.0
        lcm.data.dike_cost_investment_rc_med = 0.0
        lcm.data.dike_cost_maintenance_rc_med = 0.0

        lcm.data.dike_height_rc_high = 0.0
        lcm.data.dike_cost_investment_rc_high = 0.0
        lcm.data.dike_cost_maintenance_rc_high = 0.0

        lcm.data.RC_low = 0.0
        lcm.data.RC_med = 0.0
        lcm.data.RC_high = 0.0

        # Counterfactual
        cm_cf = apply_reactive_migration!(lcm, migration, 0.0, 0.0)
        lcm.data.population_migration = max(0.0, cm_cf[1] - lcm.data.total_migration_cf) / timespan
        lcm.data.total_migration_cf = max(0.0, cm_cf[1])
        lcm.data.migration_cost = max(0.0, cm_cf[2] - lcm.data.total_migration_assets_cf) / timespan
        lcm.data.total_migration_assets_cf = max(0.0, cm_cf[2])

        ce_cf = apply_land_loss(lcm, 0.0, 0.0)
        lcm.data.land_loss = max(0.0, ce_cf - lcm.data.total_land_loss) / timespan
        lcm.data.total_land_loss = max(0.0, ce_cf)

        # Low
        cm_low = apply_reactive_migration!(lcm, migration, ATT_SM_LOW, ATT_MG_LOW)
        lcm.data.population_migration_low = max(0.0, cm_low[1] - lcm.data.total_migration_low) / timespan
        lcm.data.total_migration_low = max(0.0, cm_low[1])
        lcm.data.migration_cost_low = max(0.0, cm_low[2] - lcm.data.total_migration_assets_low) / timespan
        lcm.data.total_migration_assets_low = max(0.0, cm_low[2])

        ce_low = apply_land_loss(lcm, ATT_SM_LOW, ATT_MG_LOW)
        lcm.data.land_loss_low = max(0.0, ce_low - lcm.data.total_land_loss_low) / timespan
        lcm.data.total_land_loss_low = max(0.0, ce_low)

        # Med
        cm_med = apply_reactive_migration!(lcm, migration, ATT_SM_MED, ATT_MG_MED)
        lcm.data.population_migration_med = max(0.0, cm_med[1] - lcm.data.total_migration_med) / timespan
        lcm.data.total_migration_med = max(0.0, cm_med[1])
        lcm.data.migration_cost_med = max(0.0, cm_med[2] - lcm.data.total_migration_assets_med) / timespan
        lcm.data.total_migration_assets_med = max(0.0, cm_med[2])

        ce_med = apply_land_loss(lcm, ATT_SM_MED, ATT_MG_MED)
        lcm.data.land_loss_med = max(0.0, ce_med - lcm.data.total_land_loss_med) / timespan
        lcm.data.total_land_loss_med = max(0.0, ce_med)

        # High
        cm_high = apply_reactive_migration!(lcm, migration, ATT_SM_HIGH, ATT_MG_HIGH)
        lcm.data.population_migration_high = max(0.0, cm_high[1] - lcm.data.total_migration_high) / timespan
        lcm.data.total_migration_high = max(0.0, cm_high[1])
        lcm.data.migration_cost_high = max(0.0, cm_high[2] - lcm.data.total_migration_assets_high) / timespan
        lcm.data.total_migration_assets_high = max(0.0, cm_high[2])

        ce_high = apply_land_loss(lcm, ATT_SM_HIGH, ATT_MG_HIGH)
        lcm.data.land_loss_high = max(0.0, ce_high - lcm.data.total_land_loss_high) / timespan
        lcm.data.total_land_loss_high = max(0.0, ce_high)
    end
end


#ADAPTATION STORE
@inline
function adaptation_store(lcm::LocalCoastalImpactModel)
    lcm.data.protection_level = lcm.protection_level
end

function adaptation_store(ccm::CIU) where {CIU<:CoastalImpactUnit}
    pl_sum = 0.0
    dh_sum = 0.0
    dh_low_sum = 0.0
    dh_med_sum = 0.0
    dh_high_sum = 0.0
    protected_length = 0.0
    dp_sum = 0.0
    dp_initial_sum = 0.0
    lewe_sum = 0.0
    s1_sum = 0.0

    ccm.data.dike_cost_investment = 0.0
    ccm.data.dike_cost_maintenance = 0.0
    ccm.data.dike_cost_investment_rc_low = 0.0
    ccm.data.dike_cost_maintenance_rc_low = 0.0
    ccm.data.dike_cost_investment_rc_med = 0.0
    ccm.data.dike_cost_maintenance_rc_med = 0.0
    ccm.data.dike_cost_investment_rc_high = 0.0
    ccm.data.dike_cost_maintenance_rc_high = 0.0
    ccm.data.RC_low = 0.0
    ccm.data.RC_med = 0.0
    ccm.data.RC_high = 0.0
    ccm.data.protection_level = 0.0
    ccm.data.dike_height = 0.0
    ccm.data.dike_height_rc_low = 0.0
    ccm.data.dike_height_rc_med = 0.0
    ccm.data.dike_height_rc_high = 0.0
    ccm.data.length_protected = 0.0
    ccm.data.population_migration = 0.0
    ccm.data.migration_cost = 0.0
    ccm.data.population_migration_low = 0.0
    ccm.data.migration_cost_low = 0.0
    ccm.data.population_migration_med = 0.0
    ccm.data.migration_cost_med = 0.0
    ccm.data.population_migration_high = 0.0
    ccm.data.migration_cost_high = 0.0
    ccm.data.land_loss = 0.0
    ccm.data.land_loss_low = 0.0
    ccm.data.land_loss_med = 0.0
    ccm.data.land_loss_high = 0.0
    ccm.data.dike_base = 0.0
    ccm.data.dike_base_initial = 0.0
    ccm.data.LEWE = 0.0
    ccm.data.s1 = 0.0

    for (id, child) in ccm.children
        if (ccm.level == "SEGMENT") || (ccm.level == "FLOODPLAIN")
            pl_sum += child.data.protection_level * child.data.coast_length
            dh_sum += child.data.dike_height * child.data.coast_length
            dh_low_sum += child.data.dike_height_rc_low * child.data.coast_length
            dh_med_sum += child.data.dike_height_rc_med * child.data.coast_length
            dh_high_sum += child.data.dike_height_rc_high * child.data.coast_length
            dp_sum += child.data.dike_base * child.data.coast_length
            dp_initial_sum += child.data.dike_base_initial * child.data.coast_length
            lewe_sum += child.data.LEWE * child.data.coast_length
            s1_sum += child.data.s1 * child.data.coast_length

            if child.data.protection_level > 0
                protected_length += child.data.coast_length
            end

        else
            pl_sum += child.data.protection_level * child.data.length_protected
            dh_sum += child.data.dike_height * child.data.length_protected
            dh_low_sum += child.data.dike_height_rc_low * child.data.length_protected
            dh_med_sum += child.data.dike_height_rc_med * child.data.length_protected
            dh_high_sum += child.data.dike_height_rc_high * child.data.length_protected
            protected_length += child.data.length_protected
            dp_sum += child.data.dike_base * child.data.coast_length
            dp_initial_sum += child.data.dike_base_initial * child.data.coast_length
            lewe_sum += child.data.LEWE * child.data.coast_length
            s1_sum += child.data.s1 * child.data.coast_length
        end

        #additive quantities, these are summed unconditionally
        ccm.data.dike_cost_investment += child.data.dike_cost_investment
        ccm.data.dike_cost_maintenance += child.data.dike_cost_maintenance
        ccm.data.dike_cost_investment_rc_low += child.data.dike_cost_investment_rc_low
        ccm.data.dike_cost_maintenance_rc_low += child.data.dike_cost_maintenance_rc_low
        ccm.data.dike_cost_investment_rc_med += child.data.dike_cost_investment_rc_med
        ccm.data.dike_cost_maintenance_rc_med += child.data.dike_cost_maintenance_rc_med
        ccm.data.dike_cost_investment_rc_high += child.data.dike_cost_investment_rc_high
        ccm.data.dike_cost_maintenance_rc_high += child.data.dike_cost_maintenance_rc_high
        ccm.data.RC_low += child.data.RC_low
        ccm.data.RC_med += child.data.RC_med
        ccm.data.RC_high += child.data.RC_high
        ccm.data.population_migration += child.data.population_migration
        ccm.data.population_migration_low += child.data.population_migration_low
        ccm.data.population_migration_med += child.data.population_migration_med
        ccm.data.population_migration_high += child.data.population_migration_high
        ccm.data.land_loss += child.data.land_loss
        ccm.data.land_loss_low += child.data.land_loss_low
        ccm.data.land_loss_med += child.data.land_loss_med
        ccm.data.land_loss_high += child.data.land_loss_high
        ccm.data.migration_cost += child.data.migration_cost
        ccm.data.migration_cost_low += child.data.migration_cost_low
        ccm.data.migration_cost_med += child.data.migration_cost_med
        ccm.data.migration_cost_high += child.data.migration_cost_high
    end

    #weighted averages
    if protected_length > 0
        ccm.data.protection_level = pl_sum / protected_length
        ccm.data.dike_height = dh_sum / protected_length
        ccm.data.dike_height_rc_low = dh_low_sum / protected_length
        ccm.data.dike_height_rc_med = dh_med_sum / protected_length
        ccm.data.dike_height_rc_high = dh_high_sum / protected_length
        ccm.data.length_protected = protected_length
        ccm.data.dike_base = dp_sum / protected_length
        ccm.data.dike_base_initial = dp_initial_sum / protected_length
    end

    if ccm.data.coast_length > 0
        ccm.data.LEWE = lewe_sum / ccm.data.coast_length
        ccm.data.s1 = s1_sum / ccm.data.coast_length
    end
end


#MAIN ADAPTATION DISPATCHER

my_adaptation(adaptation_mode::String, migration::Bool, dike_unitcost::Dict, timespan::Int, conf::DIVA_configuration_classic=DIVA_configuration_classic()) = function (ccm::ComposedImpactModel{IT1,IT2,DATA,CM}) where {IT1,IT2,DATA,CM}
    if (ccm.level == "COUNTRY")
        country_dike_unitcost =
            if haskey(dike_unitcost, ccm.id)
                dike_unitcost[ccm.id]
            else
                @warn "no seadike unit cost found for $(ccm.id)"
                reduce(.+, collect(values(dike_unitcost))) ./ length(dike_unitcost)
            end

        if adaptation_mode == "Constant flood protection standards"
            apply_store_multithread(ccm, my_constant_flood_protection_standards_protection(migration, country_dike_unitcost, timespan, conf), adaptation_store, "GADM1")
        elseif adaptation_mode == "Constant dike height"
            apply_store_multithread(ccm, my_constant_dike_height_protection(migration, country_dike_unitcost, timespan, conf), adaptation_store, "GADM1")
        else
            println("WARNING: unknown adaptation mode: ", adaptation_mode)
        end
        return true
    else
        return false
    end
end

function adaptation(global_model, adaptation_mode::String, migration::Bool, dike_unitcost::Dict, timespan::Int, conf::DIVA_configuration_classic=DIVA_configuration_classic())
    apply_break_store(global_model, my_adaptation(adaptation_mode, migration, dike_unitcost, timespan, conf), adaptation_store)
end
### RESTCOAST types and functions ###
#this file contains type definitions and helper functions for constructing RESTCOAST_model, 
#it must be included BEFORE loading a saved model or constructing a new one

#2020 World Bank income level values
const global low_income = 1035
const global lower_middle_income = 4045
const global upper_middle_income = 12535



include("helpers.jl")
include("helper_hspf_profile_modification.jl")

#STRUCT DEFINITIONS
mutable struct RESTCOASTLocalData
  coast_length::Float64
  lon::Float64
  lat::Float64
  type::String
  area_below_01p0::Float64
  area_below_02p0::Float64
  area_below_10p0::Float64
  area_below_20p0::Float64
  area_below_h100::Float64
  assets_below_01p0::Float64
  assets_below_02p0::Float64
  assets_below_10p0::Float64
  assets_below_20p0::Float64
  assets_below_h100::Float64
  expected_people_flooded::Float64
  expected_annual_damages::Float64
  expected_annual_damages_attenuated_low::Float64
  expected_annual_damages_attenuated_med::Float64
  expected_annual_damages_attenuated_high::Float64
  expected_people_flooded_attenuated_low::Float64
  expected_people_flooded_attenuated_med::Float64
  expected_people_flooded_attenuated_high::Float64
  local_gdpc::Float64
  recreation_population_50km::Float64
  recreation_gdp_pc::Float64
  coastal_city_pl::Float64
  population_below_01p0::Float64
  population_below_02p0::Float64
  population_below_10p0::Float64
  population_below_20p0::Float64
  population_below_h100::Float64
  rslr::Float64
  slr_climate::Float64
  slr_nonclimate::Float64
  protection_level_initial::Float64
  protection_level::Float64
  dike_cost_investment::Float64
  dike_cost_investment_initial::Float64
  dike_cost_maintenance::Float64
  dike_height_initial::Float64
  dike_height::Float64
  population_migration::Float64
  migration_cost::Float64
  land_loss::Float64
  total_land_loss::Float64
  relocation_cost::Float64
  saltmarshes_area::Float64
  mangroves_area::Float64
  wetlands_area::Float64
  initial_wetland_area::Float64
  initial_width::Float64
  blue_carbon_benefit::Float64
  saltmarsh_blue_carbon::Float64
  mangrove_blue_carbon::Float64
  blue_carbon_benefit_low::Float64
  saltmarsh_blue_carbon_low::Float64
  mangrove_blue_carbon_low::Float64
  blue_carbon_benefit_high::Float64
  saltmarsh_blue_carbon_high::Float64
  mangrove_blue_carbon_high::Float64
  wetlands_lower_bound::Float64
  wetlands_upper_bound::Float64
  wetlands_upper_bound_initial::Float64
  wetlands_change::Float64
  saltmarsh_width::Float64
  mangrove_width::Float64
  wetlands_slope::Float64
  wetlands_actual_loss::Float64
  bc_scc_mean::Float64
  saltmarsh_bc_scc_mean::Float64
  mangrove_bc_scc_mean::Float64
  bc_scc_mean_low::Float64
  saltmarsh_bc_scc_mean_low::Float64
  mangrove_bc_scc_mean_low::Float64
  bc_scc_mean_high::Float64
  saltmarsh_bc_scc_mean_high::Float64
  mangrove_bc_scc_mean_high::Float64
  bc_scc_high::Float64
  saltmarsh_bc_scc_high::Float64
  mangrove_bc_scc_high::Float64
  bc_scc_high_low::Float64
  saltmarsh_bc_scc_high_low::Float64
  mangrove_bc_scc_high_low::Float64
  bc_scc_high_high::Float64
  saltmarsh_bc_scc_high_high::Float64
  mangrove_bc_scc_high_high::Float64
  TSM::Float64
  s1::Float64
  rslr_rate::Float64
  LEWE::Float64
  LEWE_initial::Float64
  dike_base::Float64
  dike_base_initial::Float64
  area_below_msl::Float64
  area_below_s1::Float64
  wetted_area::Float64
  wetted_profile_slope::Float64
  wetted_profile_width::Float64
  frac_wetlands::Float64
  frac_saltmarshes::Float64
  frac_mangroves::Float64
  wetlands_width::Float64
  peak_wave_p_50::Float64
  peak_wave_p_90::Float64
  peak_wave_p_95::Float64
  sign_water_h_50::Float64
  sign_water_h_90::Float64
  sign_water_h_95::Float64
  landscape_roughness::Float64
  ramsar_area::Float64
  tidal_range::Float64
  delta::Float64
  ecotourism_benefit::Float64
  ecotourism_benefit_lower::Float64
  ecotourism_benefit_upper::Float64
  saltmarsh_ecotourism_benefit::Float64
  saltmarsh_ecotourism_benefit_lower::Float64
  saltmarsh_ecotourism_benefit_upper::Float64
  mangrove_ecotourism_benefit::Float64
  mangrove_ecotourism_benefit_lower::Float64
  mangrove_ecotourism_benefit_upper::Float64
  expected_annual_damages_avoided_low::Float64
  expected_annual_damages_avoided_med::Float64
  expected_annual_damages_avoided_high::Float64
  expected_people_flooded_avoided_low::Float64
  expected_people_flooded_avoided_med::Float64
  expected_people_flooded_avoided_high::Float64
  total_migration_cf::Float64
  total_migration_low::Float64
  total_migration_med::Float64
  total_migration_high::Float64
  total_migration_assets_cf::Float64
  total_migration_assets_low::Float64
  total_migration_assets_med::Float64
  total_migration_assets_high::Float64
  total_land_loss_low::Float64
  total_land_loss_med::Float64
  total_land_loss_high::Float64
  population_migration_low::Float64
  migration_cost_low::Float64
  land_loss_low::Float64
  population_migration_med::Float64
  migration_cost_med::Float64
  land_loss_med::Float64
  population_migration_high::Float64
  migration_cost_high::Float64
  land_loss_high::Float64
  RC_low::Float64
  RC_med::Float64
  RC_high::Float64
  dike_height_rc_low::Float64
  dike_height_rc_med::Float64
  dike_height_rc_high::Float64
  dike_height_rc_low_initial::Float64
  dike_height_rc_med_initial::Float64
  dike_height_rc_high_initial::Float64
  dike_cost_investment_rc_low::Float64
  dike_cost_investment_rc_med::Float64
  dike_cost_investment_rc_high::Float64
  dike_cost_maintenance_rc_low::Float64
  dike_cost_maintenance_rc_med::Float64
  dike_cost_maintenance_rc_high::Float64
  dike_cost_investment_initial_rc_low::Float64
  dike_cost_investment_initial_rc_med::Float64
  dike_cost_investment_initial_rc_high::Float64
end

mutable struct RESTCOASTData
  area_below_01p0::Float64
  area_below_02p0::Float64
  area_below_10p0::Float64
  area_below_20p0::Float64
  area_below_h100::Float64
  assets_below_01p0::Float64
  assets_below_02p0::Float64
  assets_below_20p0::Float64
  assets_below_10p0::Float64
  assets_below_h100::Float64
  coast_length::Float64
  population_below_01p0::Float64
  population_below_02p0::Float64
  population_below_10p0::Float64
  population_below_20p0::Float64
  population_below_h100::Float64
  expected_people_flooded::Float64
  expected_annual_damages::Float64
  expected_annual_damages_attenuated_low::Float64
  expected_annual_damages_attenuated_med::Float64
  expected_annual_damages_attenuated_high::Float64
  expected_people_flooded_attenuated_low::Float64
  expected_people_flooded_attenuated_med::Float64
  expected_people_flooded_attenuated_high::Float64
  length_protected::Float64
  slr_climate::Float64
  slr_nonclimate::Float64
  rslr::Float64
  protection_level::Float64
  dike_cost_investment::Float64
  dike_cost_investment_initial::Float64
  dike_cost_maintenance::Float64
  dike_height::Float64
  population_migration::Float64
  migration_cost::Float64
  land_loss::Float64
  totalpop::Float64
  relocation_cost::Float64
  saltmarshes_area::Float64
  mangroves_area::Float64
  wetlands_area::Float64
  initial_wetland_area::Float64
  wetlands_actual_loss::Float64
  wetlands_slope::Float64
  blue_carbon_benefit::Float64
  saltmarsh_blue_carbon::Float64
  mangrove_blue_carbon::Float64
  blue_carbon_benefit_low::Float64
  saltmarsh_blue_carbon_low::Float64
  mangrove_blue_carbon_low::Float64
  blue_carbon_benefit_high::Float64
  saltmarsh_blue_carbon_high::Float64
  mangrove_blue_carbon_high::Float64
  bc_scc_mean::Float64
  saltmarsh_bc_scc_mean::Float64
  mangrove_bc_scc_mean::Float64
  bc_scc_mean_low::Float64
  saltmarsh_bc_scc_mean_low::Float64
  mangrove_bc_scc_mean_low::Float64
  bc_scc_mean_high::Float64
  saltmarsh_bc_scc_mean_high::Float64
  mangrove_bc_scc_mean_high::Float64
  bc_scc_high::Float64
  saltmarsh_bc_scc_high::Float64
  mangrove_bc_scc_high::Float64
  bc_scc_high_low::Float64
  saltmarsh_bc_scc_high_low::Float64
  mangrove_bc_scc_high_low::Float64
  bc_scc_high_high::Float64
  saltmarsh_bc_scc_high_high::Float64
  mangrove_bc_scc_high_high::Float64
  s1::Float64
  LEWE::Float64
  dike_base::Float64
  dike_base_initial::Float64
  area_below_msl::Float64
  area_below_s1::Float64
  wetted_area::Float64
  wetted_profile_slope::Float64
  wetted_profile_width::Float64
  wetlands_upper_bound_initial::Float64
  wetlands_width::Float64
  landscape_roughness::Float64
  ecotourism_benefit::Float64
  ecotourism_benefit_lower::Float64
  ecotourism_benefit_upper::Float64
  saltmarsh_ecotourism_benefit::Float64
  saltmarsh_ecotourism_benefit_lower::Float64
  saltmarsh_ecotourism_benefit_upper::Float64
  mangrove_ecotourism_benefit::Float64
  mangrove_ecotourism_benefit_lower::Float64
  mangrove_ecotourism_benefit_upper::Float64
  expected_annual_damages_avoided_low::Float64
  expected_annual_damages_avoided_med::Float64
  expected_annual_damages_avoided_high::Float64
  expected_people_flooded_avoided_low::Float64
  expected_people_flooded_avoided_med::Float64
  expected_people_flooded_avoided_high::Float64
  population_migration_low::Float64
  migration_cost_low::Float64
  land_loss_low::Float64
  population_migration_med::Float64
  migration_cost_med::Float64
  land_loss_med::Float64
  population_migration_high::Float64
  migration_cost_high::Float64
  land_loss_high::Float64
  RC_low::Float64
  RC_med::Float64
  RC_high::Float64
  dike_height_rc_low::Float64
  dike_height_rc_med::Float64
  dike_height_rc_high::Float64
  dike_height_rc_low_initial::Float64
  dike_height_rc_med_initial::Float64
  dike_height_rc_high_initial::Float64
  dike_cost_investment_rc_low::Float64
  dike_cost_investment_rc_med::Float64
  dike_cost_investment_rc_high::Float64
  dike_cost_maintenance_rc_low::Float64
  dike_cost_maintenance_rc_med::Float64
  dike_cost_maintenance_rc_high::Float64
  dike_cost_investment_initial_rc_low::Float64
  dike_cost_investment_initial_rc_med::Float64
  dike_cost_investment_initial_rc_high::Float64
end

#default constructors
RESTCOASTLocalData() = RESTCOASTLocalData(0.0, 0.0, 0.0, "", 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
RESTCOASTData() = RESTCOASTData(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)


# COASTLENGTH INITIALISATION
@inline coastlength(lcm::LocalCoastalImpactModel) = lcm.data.coast_length

@inline function constlength_store(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.coast_length = res
end

# WETTED AREA INITIALIsation
# Step 1: Function to calculate wetted areas for a single local model
function local_wetted_areas_initialization!(lcm::LocalCoastalImpactModel)
  #wetlands boundaries initialization 
  lcm.data.wetlands_lower_bound = 0.0 #MSL
  lcm.data.wetlands_upper_bound = quantile(lcm.surge_model, 0.01) #S1
  #calculate areas below reference levels
  lcm.data.area_below_msl = max(0.0, exposure(lcm, lcm.data.wetlands_lower_bound)[1])
  lcm.data.area_below_s1 = max(0.0, exposure(lcm, lcm.data.wetlands_upper_bound)[1])
  #calculate wetted area between MSL and S1
  lcm.data.wetted_area = lcm.data.area_below_s1 - lcm.data.area_below_msl
  #observed wetlands initialization
  lcm.data.wetlands_area = lcm.data.saltmarshes_area + lcm.data.mangroves_area
  lcm.data.initial_wetland_area = lcm.data.wetlands_area

  #modification of wetted profile when frac wetlands > 1
  if lcm.data.wetlands_area > lcm.data.wetted_area && lcm.data.wetted_area > 0.0
    extra_area = lcm.data.wetlands_area - lcm.data.wetted_area
    add_land_area!(lcm.coastal_plain_model, lcm.data.wetlands_upper_bound, extra_area)
    #recalculate wetted area after modification
    lcm.data.area_below_msl = max(0.0, exposure(lcm, lcm.data.wetlands_lower_bound)[1])
    lcm.data.area_below_s1 = max(0.0, exposure(lcm, lcm.data.wetlands_upper_bound)[1])
    lcm.data.wetted_area = lcm.data.area_below_s1 - lcm.data.area_below_msl
  elseif lcm.data.wetlands_area > 0.0 && lcm.data.wetted_area == 0.0
    extra_area = lcm.data.wetlands_area
    add_land_area_no_existing!(lcm.coastal_plain_model, lcm.data.wetlands_upper_bound, extra_area)
    #recalculate wetted after modification
    lcm.data.area_below_msl = max(0.0, exposure(lcm, lcm.data.wetlands_lower_bound)[1])
    lcm.data.area_below_s1 = max(0.0, exposure(lcm, lcm.data.wetlands_upper_bound)[1])
    lcm.data.wetted_area = lcm.data.area_below_s1 - lcm.data.area_below_msl
  end

  #frac wetlands calculation with updated wetted area
  if lcm.data.wetlands_area <= 0.0
    lcm.data.frac_wetlands = 0.0
    lcm.data.frac_saltmarshes = 0.0
    lcm.data.frac_mangroves = 0.0
    lcm.data.wetted_profile_width = 0.0
    lcm.data.wetted_profile_slope = 0.0
    lcm.data.wetlands_width = 0.0
    lcm.data.wetlands_slope = 0.0
  elseif lcm.data.wetted_area > 0.0
    #capping at 1 to avoid the decimals 
    lcm.data.frac_wetlands = 1.0 #set frac wetlands to 1 (wetlands occupy the entire profile length)
    lcm.data.frac_saltmarshes = lcm.data.saltmarshes_area / lcm.data.wetlands_area
    lcm.data.frac_mangroves = lcm.data.mangroves_area / lcm.data.wetlands_area
    lcm.data.wetted_profile_width = profile_width(lcm.data.wetted_area, lcm.data.coast_length)
    #lcm.data.wetted_profile_slope = max(profile_slope_degrees(lcm.data.wetted_profile_width, lcm), 0.001) #min slope
    lcm.data.wetted_profile_slope = max(profile_slope_degrees(lcm.data.wetted_profile_width, lcm.data.wetlands_upper_bound), 0.001)
    lcm.data.wetlands_width = profile_width(lcm.data.wetlands_area, lcm.data.coast_length)
    #wetlands upper elevation and slope calculation
    if lcm.data.wetlands_area > 0.0 && lcm.data.wetlands_area < lcm.data.wetted_area * (1 - 1e-3) #tolerance
      #wetlands don't fill entire wetted zone - find actual upper elevation
      #lcm.data.wetlands_upper_bound = find_wetlands_upper_elevation(lcm.coastal_plain_model, lcm.data.wetlands_area)
      raw = find_wetlands_upper_elevation(lcm.coastal_plain_model, lcm.data.wetlands_area, lcm.data.wetlands_upper_bound)
      lcm.data.wetlands_upper_bound = clamp(raw, 0.0, lcm.data.wetlands_upper_bound) # clamp to S1
      lcm.data.wetlands_slope = max(profile_slope_degrees(lcm.data.wetlands_width, lcm.data.wetlands_upper_bound), 0.001)
      lcm.data.frac_saltmarshes = lcm.data.saltmarshes_area / lcm.data.wetlands_area
      lcm.data.frac_mangroves = lcm.data.mangroves_area / lcm.data.wetlands_area
      #lcm.data.wetlands_slope = max(rad2deg(atan(lcm.data.wetlands_upper_bound / lcm.data.wetlands_width)), 0.001)
    else
      #wetlands fill entire wetted zone (after profile modification) upper bound remains S1
      lcm.data.wetlands_slope = max(profile_slope_degrees(lcm.data.wetlands_width, lcm.data.wetlands_upper_bound), 0.001)
      lcm.data.frac_saltmarshes = lcm.data.saltmarshes_area / lcm.data.wetlands_area
      lcm.data.frac_mangroves = lcm.data.mangroves_area / lcm.data.wetlands_area
      #lcm.data.wetlands_slope = lcm.data.wetted_profile_slope
    end
  else
    #fallback - should not happen after adjustments but just in case
    @warn "Unexpected: wetlands_area > 0 but wetted_area still 0 after adjustment"
  end

  #store initial values
  lcm.data.wetlands_upper_bound_initial = lcm.data.wetlands_upper_bound
  lcm.data.initial_width = lcm.data.wetlands_width
  lcm.data.saltmarshes_area = lcm.data.wetlands_area * lcm.data.frac_saltmarshes
  lcm.data.mangroves_area = lcm.data.wetlands_area * lcm.data.frac_mangroves
  #lcm.data.landscape_roughness
  return lcm
end

# GETTER FUNCTIONS (for aggregation)
@inline get_area_below_msl(lcm::LocalCoastalImpactModel) = lcm.data.area_below_msl
@inline get_area_below_s1(lcm::LocalCoastalImpactModel) = lcm.data.area_below_s1
@inline get_wetted_area(lcm::LocalCoastalImpactModel) = lcm.data.wetted_area
@inline get_wetlands_area(lcm::LocalCoastalImpactModel) = lcm.data.wetlands_area
@inline get_initial_wetland_area(lcm::LocalCoastalImpactModel) = lcm.data.initial_wetland_area
@inline get_saltmarshes_area(lcm::LocalCoastalImpactModel) = lcm.data.saltmarshes_area
@inline get_mangroves_area(lcm::LocalCoastalImpactModel) = lcm.data.mangroves_area
@inline get_wetlands_upper_bound(lcm::LocalCoastalImpactModel) = lcm.data.wetlands_upper_bound_initial

#weighted getters for widths/slopes (weighted by coast_length where wetlands exist)
@inline function get_wetted_profile_width_weighted(lcm::LocalCoastalImpactModel)
  if lcm.data.wetlands_area > 0.0
    return lcm.data.wetted_profile_width * lcm.data.coast_length, lcm.data.coast_length
  else
    return 0.0, 0.0
  end
end

@inline function get_wetted_profile_slope_weighted(lcm::LocalCoastalImpactModel)
  if lcm.data.wetlands_area > 0.0
    return lcm.data.wetted_profile_slope * lcm.data.coast_length, lcm.data.coast_length
  else
    return 0.0, 0.0
  end
end

@inline function get_wetlands_width_weighted(lcm::LocalCoastalImpactModel)
  if lcm.data.wetlands_area > 0.0
    return lcm.data.wetlands_width * lcm.data.coast_length, lcm.data.coast_length
  else
    return 0.0, 0.0
  end
end

@inline function get_wetlands_slope_weighted(lcm::LocalCoastalImpactModel)
  if lcm.data.wetlands_area > 0.0
    return lcm.data.wetlands_slope * lcm.data.coast_length, lcm.data.coast_length
  else
    return 0.0, 0.0
  end
end

@inline function get_landscape_roughness_weighted(lcm::LocalCoastalImpactModel)
  if lcm.data.wetlands_area > 0.0
    return lcm.data.landscape_roughness * lcm.data.coast_length, lcm.data.coast_length
  else
    return 0.0, 0.0
  end
end

@inline function get_wetlands_upper_bound_weighted(lcm::LocalCoastalImpactModel)
  if lcm.data.wetlands_area > 0.0
    return lcm.data.wetlands_upper_bound_initial * lcm.data.coast_length, lcm.data.coast_length
  else
    return 0.0, 0.0
  end
end


# STORE FUNCTIONS (for aggregation to parent models)
@inline function store_area_below_msl(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.area_below_msl = res
end

@inline function store_area_below_s1(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.area_below_s1 = res
end

@inline function store_wetted_area(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.wetted_area = res
end

@inline function store_wetlands_area(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.wetlands_area = res
end

@inline function store_initial_wetland_area(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.initial_wetland_area = res
end

@inline function store_saltmarshes_area(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.saltmarshes_area = res
end

@inline function store_mangroves_area(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.mangroves_area = res
end


# Weighted store functions (calculate average from sum and total length)
@inline function store_wetted_profile_width(res, model::CIU) where {CIU<:CoastalImpactUnit}
  weighted_sum, total_length = res
  model.data.wetted_profile_width = total_length > 0.0 ? weighted_sum / total_length : 0.0
end

@inline function store_wetted_profile_slope(res, model::CIU) where {CIU<:CoastalImpactUnit}
  weighted_sum, total_length = res
  model.data.wetted_profile_slope = total_length > 0.0 ? weighted_sum / total_length : 0.0
end

@inline function store_wetlands_width(res, model::CIU) where {CIU<:CoastalImpactUnit}
  weighted_sum, total_length = res
  model.data.wetlands_width = total_length > 0.0 ? weighted_sum / total_length : 0.0
end

@inline function store_wetlands_slope(res, model::CIU) where {CIU<:CoastalImpactUnit}
  weighted_sum, total_length = res
  model.data.wetlands_slope = total_length > 0.0 ? weighted_sum / total_length : 0.0
end

@inline function store_landscape_roughness(res, model::CIU) where {CIU<:CoastalImpactUnit}
  weighted_sum, total_length = res
  model.data.landscape_roughness = total_length > 0.0 ? weighted_sum / total_length : 0.0
end

@inline function store_wetlands_upper_bound(res, model::CIU) where {CIU<:CoastalImpactUnit}
  weighted_sum, total_length = res
  model.data.wetlands_upper_bound_initial = total_length > 0.0 ? weighted_sum / total_length : 0.0
end

#custom accumulation function for weighted averages
function accumulate_weighted_average(a::Tuple{Float64,Float64}, b::Tuple{Float64,Float64})
  return (a[1] + b[1], a[2] + b[2])
end

# MAIN WETTED AREAS INITIALIZATION FUNCTION
function wetted_areas_initialization!(global_model)
  @info "=== WETTED AREAS INITIALIZATION ==="
  #calculate values at all local floodplains
  @info "Phase 1: Calculating wetted areas at all local floodplains..."
  local_count = 0
  fp_count = 0
  for (country_id, country_model) in global_model.children
    for (gadm1_id, gadm1_model) in country_model.children
      for (unit_id, unit_model) in gadm1_model.children
        for (local_id, lcm) in unit_model.children
          if isa(lcm, LocalCoastalImpactModel)
            local_count += 1
            if lcm.data.type == "FP"
              local_wetted_areas_initialization!(lcm)
              fp_count += 1
            end
          end
        end
      end
    end
  end

  @info "Calculated wetted areas for $fp_count floodplains out of $local_count local models"

  #aggregate area values up the hierarchy
  @info "Phase 2: Aggregating area values from local to global..."

  #these will sum up through the hierarchy
  apply_accumulate_store(global_model, get_area_below_msl, .+, store_area_below_msl)
  apply_accumulate_store(global_model, get_area_below_s1, .+, store_area_below_s1)
  apply_accumulate_store(global_model, get_wetted_area, .+, store_wetted_area)
  apply_accumulate_store(global_model, get_wetlands_area, .+, store_wetlands_area)
  apply_accumulate_store(global_model, get_initial_wetland_area, .+, store_initial_wetland_area)
  apply_accumulate_store(global_model, get_saltmarshes_area, .+, store_saltmarshes_area)
  apply_accumulate_store(global_model, get_mangroves_area, .+, store_mangroves_area)
  #weighted averages only where wetlands exist
  apply_accumulate_store(global_model, get_wetted_profile_width_weighted, accumulate_weighted_average, store_wetted_profile_width)
  apply_accumulate_store(global_model, get_wetted_profile_slope_weighted, accumulate_weighted_average, store_wetted_profile_slope)
  apply_accumulate_store(global_model, get_wetlands_width_weighted, accumulate_weighted_average, store_wetlands_width)
  apply_accumulate_store(global_model, get_wetlands_slope_weighted, accumulate_weighted_average, store_wetlands_slope)
  apply_accumulate_store(global_model, get_landscape_roughness_weighted, accumulate_weighted_average, store_landscape_roughness)
  apply_accumulate_store(global_model, get_wetlands_upper_bound_weighted, accumulate_weighted_average, store_wetlands_upper_bound)
end

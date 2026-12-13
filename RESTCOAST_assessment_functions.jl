#sensitivity run, one assumption changed at a time (see RESTCOAST_assessment_run_D2_4.jl), "none" is the main analysis
const SENSITIVITY_RUN = get(ENV, "RESTCOAST_SENSITIVITY", "none")
##ATTENUATION COEFFICIENTS (Vafeidis et al. 2019) m per km of wetland width
#"attenuation_observed": the low rates are set to 0.07, the middle of the surge gradients observed by Krauss et al. (2009)
const ATT_SM_LOW = SENSITIVITY_RUN == "attenuation_observed" ? 0.07 : 0.10;
const ATT_MG_LOW = SENSITIVITY_RUN == "attenuation_observed" ? 0.07 : 0.25;
const ATT_SM_MED = 0.20;
const ATT_MG_MED = 0.50;
const ATT_SM_HIGH = 0.26;
const ATT_MG_HIGH = 0.70;
##DEPTH-DAMAGE FUNCTION OF ASSETS d/(d+h): water depth h [m] at which half of the assets are damaged
const ASSET_HALF_DAMAGE_DEPTH = SENSITIVITY_RUN == "damage_depth_0p5" ? 0.5 : SENSITIVITY_RUN == "damage_depth_2" ? 2.0 : 1.0
## exposure
my_exposure(e::Real) = function (lcm::LocalCoastalImpactModel)
  return exposure(lcm, e + lcm.data.rslr)
end

my_exposure_below_h(rp::Real) = function (lcm::LocalCoastalImpactModel)
  return exposure(lcm, quantile(lcm.surge_model, 1 - (1 / rp)))
end

function my_exposure_store_1p0(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.area_below_01p0 = res[1]
  model.data.population_below_01p0 = res[2][1]
  model.data.assets_below_01p0 = res[2][2]
end

function my_exposure_store_2p0(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.area_below_02p0 = res[1]
  model.data.population_below_02p0 = res[2][1]
  model.data.assets_below_02p0 = res[2][2]
end

function my_exposure_store_10p0(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.area_below_10p0 = res[1]
  model.data.population_below_10p0 = res[2][1]
  model.data.assets_below_10p0 = res[2][2]
end

function my_exposure_store_20p0(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.area_below_20p0 = res[1]
  model.data.population_below_20p0 = res[2][1]
  model.data.assets_below_20p0 = res[2][2]
end

function my_exposure_store_h100(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.area_below_h100 = res[1]
  model.data.population_below_h100 = res[2][1]
  model.data.assets_below_h100 = res[2][2]
end

function compute_exposure(global_model)
  apply_accumulate_store_multithread(global_model, my_exposure(1.0), .+, my_exposure_store_1p0, "GADM1")
  apply_accumulate_store_multithread(global_model, my_exposure(2.0), .+, my_exposure_store_2p0, "GADM1")
  apply_accumulate_store_multithread(global_model, my_exposure(10.0), .+, my_exposure_store_10p0, "GADM1")
  apply_accumulate_store_multithread(global_model, my_exposure(20.0), .+, my_exposure_store_20p0, "GADM1")
  apply_accumulate_store_multithread(global_model, my_exposure_below_h(100.0), .+, my_exposure_store_h100, "GADM1")
end

## damages
#
my_expected_damage_bathtub(conf::DIVA_configuration_classic=DIVA_configuration_classic()) = function (lcm::LocalCoastalImpactModel)
  local_population_exposure = exposure(lcm, quantile(lcm.surge_model, 1 - 1 / conf.minimal_exposure_to_compute_exdam_rp), [:population])[1]
  if (local_population_exposure < conf.minimal_exposure_to_compute_exdam)
    return [0.0, 0.0]
  else
    lcm.surge_model = GeneralizedPareto(lcm.surge_model.μ, lcm.surge_model.σ, lcm.surge_model.ξ)
    return expected_damage(lcm, [:population, :assets], [StandardDDF(0.0), StandardDDF(ASSET_HALF_DAMAGE_DEPTH)]; rtol=conf.exdam_rtol)
  end
end
#

function my_expected_damage_bathtub_store(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.expected_people_flooded = res[1]
  model.data.expected_annual_damages = res[2]
end

function compute_damages(global_model, conf::DIVA_configuration_classic=DIVA_configuration_classic())
  apply_accumulate_store_multithread(global_model, my_expected_damage_bathtub(conf), .+, my_expected_damage_bathtub_store, "GADM1")
end

"""
    profile_width(area::Float64, coast_length::Float64)

Calculate profile width from area and coast length.

# Arguments
- `area::Float64`: Area in km²
- `coast_length::Float64`: Coast length in km

# Returns
- `Float64`: Width in kilometers
"""
function profile_width(area::Float64, coast_length::Float64)
  if coast_length <= 0 || area <= 0
    return 0.0
  end
  return area / coast_length
end

"""
    profile_slope_rise(width::Float64, upper_elevation::Float64)

Calculate coastal profile slope as rise/run (dimensionless ratio).

# Arguments
- `width::Float64`: Profile width in kilometers
- `upper_elevation::Float64`: Upper elevation bound in meters

# Returns
- `Float64`: Slope as rise/run (vertical/horizontal), dimensionless
"""
function profile_slope_rise(width::Float64, upper_elevation::Float64)
  if width <= 0 || upper_elevation <= 0
    return 0.0
  end
  width_m = width * 1000  # convert to meters

  if (width_m)^2 <= (upper_elevation)^2
    return 0.0
  end

  horizontal_distance = sqrt((width_m)^2 - (upper_elevation)^2)
  if horizontal_distance <= 0
    return 0.0
  end

  return upper_elevation / horizontal_distance
end

# Convenience method using lcm (uses S1)
function profile_slope_rise(width::Float64, lcm::LocalCoastalImpactModel)
  s1 = quantile(lcm.surge_model, 0.01)
  return profile_slope_rise(width, s1)
end

"""
    profile_slope_degrees(width::Float64, upper_elevation::Float64)

Calculate coastal profile slope in degrees.

# Arguments
- `width::Float64`: Profile width in kilometers
- `upper_elevation::Float64`: Upper elevation bound in meters

# Returns
- `Float64`: Slope angle in degrees
"""
function profile_slope_degrees(width::Float64, upper_elevation::Float64)
  if width <= 0 || upper_elevation <= 0
    return 0.0
  end
  width_m = width * 1000  # convert to meters

  ratio = upper_elevation / width_m
  if abs(ratio) > 1.0
    return 0.0
  end

  slope_radians = asin(ratio)
  if slope_radians <= 0
    return 0.0
  end

  return rad2deg(slope_radians)
end

# method using lcm (uses S1)
function profile_slope_degrees(width::Float64, lcm::LocalCoastalImpactModel)
  s1 = quantile(lcm.surge_model, 0.01)
  return profile_slope_degrees(width, s1)
end

# Conversion functions
function rise_to_degrees(slope_rise_run::Float64)
  if slope_rise_run <= 0
    return 0.0
  end
  return rad2deg(atan(slope_rise_run))
end

function degrees_to_rise(slope_degrees::Float64)
  if slope_degrees <= 0
    return 0.0
  end
  return tan(deg2rad(slope_degrees))
end

"""
    wave_setup(H_s, T_p, h_0; γ=0.78, g=9.81) → H_s_edge

Wave height at the seaward edge of the wetlands: shoaling transformation of the
deepwater significant wave height `H_s` (peak period `T_p`, water depth `h_0`).
Depth-limited by the breaking criterion `γ·h_0`. 
"""
function wave_setup(H_s::Float64, T_p::Float64, h_0::Float64; γ::Float64=0.78, g::Float64=9.81)
  h_0 = max(0.0, h_0)
  K_s = h_0 > 0.0 ? sqrt((g * T_p) / (4 * π * sqrt(g * h_0))) : 0.0   # shoaling coefficient
  return min(H_s * K_s, γ * h_0)                                      # H_s_edge
end

"""
     compute_attenuation_height(lcm, sm_coeff, mg_coeff) → Float64
Surge attenuation (m) from current wetland extent using given coefficients.
"""
function compute_attenuation_height(lcm::LocalCoastalImpactModel, sm_coeff::Float64, mg_coeff::Float64)::Float64
  lcm.data.type != "FP" && return 0.0
  lcm.data.wetlands_area == 0.0 && return 0.0
  mangrove_width = lcm.data.wetlands_width * lcm.data.frac_mangroves
  saltmarsh_width = lcm.data.wetlands_width * lcm.data.frac_saltmarshes
  att = if lcm.data.mangroves_area > 0.0 && lcm.data.saltmarshes_area > 0.0
    mangrove_width * mg_coeff + saltmarsh_width * sm_coeff
  elseif lcm.data.mangroves_area > 0.0
    mangrove_width * mg_coeff
  elseif lcm.data.saltmarshes_area > 0.0
    saltmarsh_width * sm_coeff
  else
    0.0
  end
  return max(0.0, att)
end


#ATTENUATED DAMAGES
"""
    compute_damages_with_attenuation(lcm, sm_coeff, mg_coeff, conf) ==> [people_flooded, annual_damages]

Computes expected flood damages after reducing the surge distribution by the attenuation height provided by current wetlands at the given coefficients.
If wetlands_area == 0, returns unattenuated damages (no attenuation applied).
"""
function compute_damages_with_attenuation(lcm::LocalCoastalImpactModel, sm_coeff::Float64, mg_coeff::Float64, conf::DIVA_configuration_classic=DIVA_configuration_classic())
  #skipfloodplains with negligible population exposure
  local_pop_exp = exposure(lcm, quantile(lcm.surge_model, 1 - 1 / conf.minimal_exposure_to_compute_exdam_rp), [:population])[1]
  if local_pop_exp < conf.minimal_exposure_to_compute_exdam
    return [0.0, 0.0]
  end

  # No wetlands: no attenuation, return unattenuated damages directly
  if lcm.data.wetlands_area == 0.0
    return expected_damage(lcm, [:population, :assets], [StandardDDF(0.0), StandardDDF(ASSET_HALF_DAMAGE_DEPTH)]; rtol=conf.exdam_rtol)
  end

  # Reduce surge µ by wetland attenuation height at given coefficients
  att_height = compute_attenuation_height(lcm, sm_coeff, mg_coeff)
  lcm_att = deepcopy(lcm)
  lcm_att.surge_model = GeneralizedPareto(max(0.0, lcm.surge_model.µ - att_height), lcm.surge_model.σ, lcm.surge_model.ξ)

  return expected_damage(lcm_att, [:population, :assets], [StandardDDF(0.0), StandardDDF(ASSET_HALF_DAMAGE_DEPTH)]; rtol=conf.exdam_rtol)
end

# Store functions — one per level, write into the corresponding struct fields
function store_attenuated_damages_low(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.expected_people_flooded_attenuated_low = res[1]
  model.data.expected_annual_damages_attenuated_low = res[2]
end

function store_attenuated_damages_med(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.expected_people_flooded_attenuated_med = res[1]
  model.data.expected_annual_damages_attenuated_med = res[2]
end

function store_attenuated_damages_high(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.expected_people_flooded_attenuated_high = res[1]
  model.data.expected_annual_damages_attenuated_high = res[2]
end

"""
    compute_attenuated_damages(global_model, conf)

Computes attenuated flood damages at three attenuation levels by calling
compute_damages_with_attenuation with explicit low, medium, and high
coefficients. Results written to _attenuated_low/_med/_high struct fields.
Legacy _attenuated fields kept in sync with the low level.
"""
function compute_attenuated_damages(global_model, conf::DIVA_configuration_classic=DIVA_configuration_classic())
  # Low attenuation: SM=0.10 m/km, MG=0.25 m/km
  apply_accumulate_store_multithread(global_model, lcm -> compute_damages_with_attenuation(lcm, ATT_SM_LOW, ATT_MG_LOW, conf), .+, store_attenuated_damages_low, "GADM1")

  # Medium attenuation: SM=0.20 m/km, MG=0.50 m/km
  apply_accumulate_store_multithread(global_model, lcm -> compute_damages_with_attenuation(lcm, ATT_SM_MED, ATT_MG_MED, conf), .+, store_attenuated_damages_med, "GADM1")

  # High attenuation: SM=0.26 m/km, MG=0.70 m/km
  apply_accumulate_store_multithread(global_model, lcm -> compute_damages_with_attenuation(lcm, ATT_SM_HIGH, ATT_MG_HIGH, conf), .+, store_attenuated_damages_high, "GADM1")
end

# AVOIDED DAMAGES 
#Avoided damages = unattenuated damages − attenuated damages.

function compute_avoided_damages_at_lcm!(lcm::LocalCoastalImpactModel)
  lcm.data.expected_annual_damages_avoided_low = max(0.0, lcm.data.expected_annual_damages - lcm.data.expected_annual_damages_attenuated_low)
  lcm.data.expected_people_flooded_avoided_low = max(0.0, lcm.data.expected_people_flooded - lcm.data.expected_people_flooded_attenuated_low)

  lcm.data.expected_annual_damages_avoided_med = max(0.0, lcm.data.expected_annual_damages - lcm.data.expected_annual_damages_attenuated_med)
  lcm.data.expected_people_flooded_avoided_med = max(0.0, lcm.data.expected_people_flooded - lcm.data.expected_people_flooded_attenuated_med)

  lcm.data.expected_annual_damages_avoided_high = max(0.0, lcm.data.expected_annual_damages - lcm.data.expected_annual_damages_attenuated_high)
  lcm.data.expected_people_flooded_avoided_high = max(0.0, lcm.data.expected_people_flooded - lcm.data.expected_people_flooded_attenuated_high)
end

function extract_avoided_damages(lcm::LocalCoastalImpactModel)
  compute_avoided_damages_at_lcm!(lcm)
  return (lcm.data.expected_people_flooded_avoided_low,
    lcm.data.expected_annual_damages_avoided_low,
    lcm.data.expected_people_flooded_avoided_med,
    lcm.data.expected_annual_damages_avoided_med,
    lcm.data.expected_people_flooded_avoided_high,
    lcm.data.expected_annual_damages_avoided_high)
end

function avoided_damages_store(res, model::CIU) where {CIU<:CoastalImpactUnit}
  model.data.expected_people_flooded_avoided_low = res[1]
  model.data.expected_annual_damages_avoided_low = res[2]
  model.data.expected_people_flooded_avoided_med = res[3]
  model.data.expected_annual_damages_avoided_med = res[4]
  model.data.expected_people_flooded_avoided_high = res[5]
  model.data.expected_annual_damages_avoided_high = res[6]
end

#global wrapper AD
function compute_avoided_damages(global_model)
  apply_accumulate_store_multithread(global_model, extract_avoided_damages, (a, b) -> (a[1] + b[1], a[2] + b[2], a[3] + b[3], a[4] + b[4], a[5] + b[5], a[6] + b[6]), avoided_damages_store, "GADM1")
end

# AVOIDED DAMAGES BY WETLAND TYPE
"""
    avoided_damages_by_wetland_type(lcm) ==> (mangrove_avoided, saltmarsh_avoided)

Splits the avoided damages (medium attenuation) of a floodplain between mangroves and saltmarshes,
in proportion to their contribution to the attenuation height (see compute_attenuation_height).
"""
function avoided_damages_by_wetland_type(lcm::LocalCoastalImpactModel)
  mangrove_att = lcm.data.wetlands_width * lcm.data.frac_mangroves * ATT_MG_MED
  saltmarsh_att = lcm.data.wetlands_width * lcm.data.frac_saltmarshes * ATT_SM_MED
  att_height = mangrove_att + saltmarsh_att
  att_height > 0.0 || return (0.0, 0.0)
  avoided = lcm.data.expected_annual_damages_avoided_med
  return (avoided * mangrove_att / att_height, avoided * saltmarsh_att / att_height)
end

"""
    collect_additional_country_outputs(global_model, metadata) ==> DataFrame

Country values that are not fields of the model data, written to a separate CSV:
- avoided damages (medium attenuation) attributed to mangroves and saltmarshes
- avoided damages (medium attenuation) of the FP units protected by dikes (protection level > 0), for the comparison with the replacement cost
- income per person relative to 2020 as used by the recreation function (recreation-weighted mean over the FP units;
  the SSP growth factors are applied by country, so all FP units of a country share the same value)
metadata = [time, ssp, rcp, quantile, adaptation, migration, wetland_scenario]
"""
function collect_additional_country_outputs(global_model, metadata)
  rows = []
  for (country_id, country) in global_model.children
    mangrove_avoided = 0.0
    saltmarsh_avoided = 0.0
    protected_avoided = 0.0
    recreation = 0.0
    recreation_income_growth = 0.0
    for (_, gadm1) in country.children
      for (_, unit) in gadm1.children
        for (_, lcm) in unit.children
          isa(lcm, LocalCoastalImpactModel) || continue
          lcm.data.type == "FP" || continue
          res = avoided_damages_by_wetland_type(lcm)
          mangrove_avoided += res[1]
          saltmarsh_avoided += res[2]
          if lcm.protection_level > 0
            protected_avoided += lcm.data.expected_annual_damages_avoided_med
          end
          gdp_pc_2020 = get(RECREATION_BASELINE, Int(lcm.id), (0.0, 0.0))[2]
          if gdp_pc_2020 > 0.0
            recreation += lcm.data.ecotourism_benefit
            recreation_income_growth += lcm.data.ecotourism_benefit * lcm.data.recreation_gdp_pc / gdp_pc_2020
          end
        end
      end
    end
    push!(rows, (locationid=country_id, time=metadata[1], ssp=metadata[2], rcp=metadata[3], quantile=metadata[4], adaptation=metadata[5], migration=metadata[6], wetland_scenario=metadata[7], mangrove_expected_annual_damages_avoided_med=mangrove_avoided, saltmarsh_expected_annual_damages_avoided_med=saltmarsh_avoided, protected_expected_annual_damages_avoided_med=protected_avoided, recreation_income_growth_factor=(recreation > 0.0 ? recreation_income_growth / recreation : 1.0)))
  end
  return DataFrame(rows)
end

"""
    collect_floodplain_table(global_model) ==> DataFrame

One row per FP unit, written once for the base year to a separate CSV:
coastline length, population density in the 1-in-100-year floodplain in 2020 (WETLAND_POPDENS_2020), protection level,
wetland areas, expected annual damages, avoided damages and replacement cost (medium attenuation).
Used for the statistics on protected and unprotected coasts and for the wetland area below the density thresholds
of the accommodation scenarios.
"""
function collect_floodplain_table(global_model)
  rows = []
  for (country_id, country) in global_model.children
    for (_, gadm1) in country.children
      for (_, unit) in gadm1.children
        for (_, lcm) in unit.children
          isa(lcm, LocalCoastalImpactModel) || continue
          lcm.data.type == "FP" || continue
          push!(rows, (fpid=lcm.id, locationid=country_id, coast_length=lcm.data.coast_length, population_density_2020=WETLAND_POPDENS_2020[Int(lcm.id)], protection_level=lcm.protection_level, saltmarshes_area=lcm.data.saltmarshes_area, mangroves_area=lcm.data.mangroves_area, expected_annual_damages=lcm.data.expected_annual_damages, expected_annual_damages_avoided_med=lcm.data.expected_annual_damages_avoided_med, RC_med=lcm.data.RC_med))
        end
      end
    end
  end
  return DataFrame(rows)
end

#Function to find Lowest Elevation With Exposure (LEWE)
function find_LEWE(lcm::LocalCoastalImpactModel)
  # LEWE is the lowest elevation where exposure exists (>0)
  sorted_elevations = sort(unique(lcm.coastal_plain_model.elevation)) #sort from lowest to highest

  #iterate to find lowest elevation with exposure
  for elev in sorted_elevations  #from lowest to highest elevation
    local_exposure = exposure(lcm, elev)    # cumulative exposure
    if local_exposure[1] > 0 || sum(local_exposure[2]) > 0
      return elev
    end
  end
  #fallback: no elevation with exposure found - return maximum elevation
  max_elev = maximum(lcm.coastal_plain_model.elevation)
  return max_elev
end

#simple dike positioning rule
function dike_base_position!(lcm::LocalCoastalImpactModel)
  lcm.data.LEWE = find_LEWE(lcm)
  lcm.data.s1 = quantile(lcm.surge_model, 0.01)
  return lcm.data.LEWE
end

###############################################################################################
## Socio-economic development
function adjust_initial_population(pops::Dict, sw_pop::SSPScenarioReader{T1}, year1::Int, year2::Int) where {T1<:SSPType}
  for c in keys(pops)
    if (c != "XXZ")
      pop_gf = ssp_get_growth_factor(sw_pop, "Population", String(c), "SSP2", year1, year2)
      pops[c] = pops[c] * pop_gf
    end
  end
end

my_local_socioeconomic_development(pop_growth_factor, gdp_growth_factor) = function (lcm::LocalCoastalImpactModel)
  multiply_exposure!(lcm.coastal_plain_model, :population, pop_growth_factor)
  multiply_exposure!(lcm.coastal_plain_model, :assets, gdp_growth_factor)
  #pop_growth_factor > 0.0 || error("Invalid SSP population growth factor: $pop_growth_factor")
  lcm.data.recreation_population_50km *= pop_growth_factor
  gdp_per_capita_growth_factor = gdp_growth_factor / pop_growth_factor
  lcm.data.recreation_gdp_pc *= gdp_per_capita_growth_factor
end

my_socioeconomic_development(sw_pop::SSPScenarioReader{T1}, sw_assets::SSPScenarioReader{T2}, ssp::String, year1::Int, year2::Int) where {T1<:SSPType,T2<:SSPType} = function (ccm::ComposedImpactModel{IT1,IT2,DATA,CM}) where {IT1,IT2,DATA,CM}
  if (ccm.level == "COUNTRY")
    if (ccm.id != "XXZ")
      pop_growth_factor = ssp_get_growth_factor(sw_pop, "Population", ccm.id, ssp, year1, year2)
      gdp_growth_factor = ssp_get_growth_factor(sw_assets, "GDP|PPP", ccm.id, ssp, year1, year2)
      ccm.data.totalpop *= pop_growth_factor
      apply(ccm, my_local_socioeconomic_development(pop_growth_factor, gdp_growth_factor))
    end
    return true
  else
    return false
  end
end

function socio_economic_development(global_model, population_scenario, gdp_scenario, ssp, time1, time2)
  apply_break(global_model, my_socioeconomic_development(population_scenario, gdp_scenario, ssp, time1, time2))
end


function get_slr_scenario_index(slr_scenario::SLRScenarioReader, lcm::LocalCoastalImpactModel, slr_cell_indices_fp::Dict{Int,Tuple{Int,Int}}, slr_cell_indices_cls::Dict{Int,Tuple{Int,Int}}, mtlock)
  if (lcm.data.type == "CLS" && !haskey(slr_cell_indices_cls, lcm.id))
    Threads.lock(mtlock) do
      slr_cell_indices_cls[lcm.id] = (lon_index(slr_scenario, lcm.data.lon), lat_index(slr_scenario, lcm.data.lat))
    end
  end

  if (lcm.data.type == "FP" && !haskey(slr_cell_indices_fp, lcm.id))
    Threads.lock(mtlock) do
      slr_cell_indices_fp[lcm.id] = (lon_index(slr_scenario, lcm.data.lon), lat_index(slr_scenario, lcm.data.lat))
    end
  end

  lon_ind = if (lcm.data.type == "CLS")
    slr_cell_indices_cls[lcm.id][1]
  else
    slr_cell_indices_fp[lcm.id][1]
  end

  lat_ind = if (lcm.data.type == "CLS")
    slr_cell_indices_cls[lcm.id][2]
  else
    slr_cell_indices_fp[lcm.id][2]
  end

  return (lon_ind, lat_ind)
end


## SLR + VLM
my_local_slr(slr_scenario::SLRScenarioReader, vlm::Dict, quantile_ind::Int, slr_cell_indices_fp::Dict{Int,Tuple{Int,Int}}, slr_cell_indices_cls::Dict{Int,Tuple{Int,Int}}, time, prev_time, mtlock, slr_reference_2020::Dict{Int,Float64}) = function (lcm::LocalCoastalImpactModel)
  slr_climate_prev = lcm.data.slr_climate
  lon_ind = get_slr_scenario_index(slr_scenario, lcm, slr_cell_indices_fp, slr_cell_indices_cls, mtlock)[1]
  lat_ind = get_slr_scenario_index(slr_scenario, lcm, slr_cell_indices_fp, slr_cell_indices_cls, mtlock)[2]

  raw_slr_climate =
    if get_slr_value_from_grid_cell(slr_scenario, lon_ind, lat_ind, quantile_ind, time) !== missing
      get_slr_value_from_grid_cell(slr_scenario, lon_ind, lat_ind, quantile_ind, time) / 1000
    else
      0.0
    end

  raw_slr_nonclimate = haskey(vlm, lcm.id) ? vlm[lcm.id] : 0.0
  raw_rslr = raw_slr_climate + raw_slr_nonclimate

  #rslr normalization
  if time == 2015
    #keep 2015 at 0
    lcm.data.slr_climate = 0.0
    lcm.data.slr_nonclimate = 0.0
    lcm.data.rslr = 0.0
  elseif time == 2020
    #store the 2020 reference value, then set to 0
    Threads.lock(mtlock) do
      slr_reference_2020[lcm.id] = raw_rslr
    end
    lcm.data.slr_climate = 0.0
    lcm.data.slr_nonclimate = 0.0
    lcm.data.rslr = 0.0
  else
    #subtract 2020 reference from all subsequent years
    ref_value = get(slr_reference_2020, lcm.id, 0.0)
    if raw_rslr != 0.0
      ratio = ref_value / raw_rslr
      lcm.data.slr_climate = raw_slr_climate * (1 - ratio)
      lcm.data.slr_nonclimate = raw_slr_nonclimate * (1 - ratio)
    else
      lcm.data.slr_climate = 0.0
      lcm.data.slr_nonclimate = 0.0
    end
    lcm.data.rslr = raw_rslr - ref_value
  end

  #update surge model and MHWS based on change from previous timestep
  lcm.surge_model = GeneralizedPareto(lcm.surge_model.μ + (lcm.data.rslr - slr_climate_prev), lcm.surge_model.σ, lcm.surge_model.ξ)
  if time != prev_time
    lcm.data.rslr_rate = ((lcm.data.rslr - slr_climate_prev) * 1000) / (time - prev_time)
  else
    lcm.data.rslr_rate = 0.0  # No change in initialization year
  end
end


@inline
function my_slr_store(lcm::LocalCoastalImpactModel)
  # do nothing
end


function my_slr_store(ccm::CIU) where {CIU<:CoastalImpactUnit}
  w_sum_rslr = 0.0
  w_sum_slr_climate = 0.0
  w_sum_slr_nonclimate = 0.0

  for (id, child) in ccm.children
    w_sum_rslr += child.data.rslr * child.data.coast_length
    w_sum_slr_climate += child.data.slr_climate * child.data.coast_length
    w_sum_slr_nonclimate += child.data.slr_nonclimate * child.data.coast_length
  end

  if (ccm.data.coast_length > 0)
    ccm.data.slr_climate = w_sum_slr_climate / ccm.data.coast_length
    ccm.data.slr_nonclimate = w_sum_slr_nonclimate / ccm.data.coast_length
    ccm.data.rslr = w_sum_rslr / ccm.data.coast_length
  end

end


function slr(model, slr_scenario::SLRScenarioReader, vlm, quantile_ind::Int, slr_cell_indices_fp::Dict{Int,Tuple{Int,Int}}, slr_cell_indices_cls::Dict{Int,Tuple{Int,Int}}, time, prev_time, slr_reference_2020::Dict{Int,Float64})
  mtlock = ReentrantLock()
  apply_store_multithread(model, my_local_slr(slr_scenario, vlm, quantile_ind, slr_cell_indices_fp, slr_cell_indices_cls, time, prev_time, mtlock, slr_reference_2020), my_slr_store, "GADM1")
end

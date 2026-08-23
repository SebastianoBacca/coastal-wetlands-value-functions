"""
    function add_land_area!(hspf::HypsometricProfile{Float32}, S1::DT, total_area::DT) where {DT<:Real}

Adds land area to a hypsometric profile, distributed evenly across elevation bands between 0 and S1.
Each elevation band receives an equal share of the area (partial bands receive proportional share).
S1 is inserted as an explicit elevation point if it doesn't already exist.

# Arguments
- `hspf::HypsometricProfile{Float32}`: the hypsometric profile to modify
- `S1::DT`: the upper elevation bound
- `total_area::DT`: the total area to add (in km²)
"""
function add_land_area!(hspf::HypsometricProfile{Float32}, S1::DT, total_area::DT) where {DT<:Real}

    #input validation
    if isnan(total_area) || isinf(total_area) || total_area <= 0
        @warn "Invalid total_area: $(total_area). No land added."
        return hspf
    end

    if isnan(S1) || S1 <= 0
        @warn "Invalid S1: $(S1). No land added."
        return hspf
    end

    #S1 = Float32(S1) avoid floating-point accumulation errors

    #find the starting index (first elevation >= 0)
    idx_start = searchsortedfirst(hspf.elevation, 0.0f0)
    if idx_start > length(hspf.elevation)
        @warn "All elevations are below 0. No land added."
        return hspf
    end

    #check if S1 already exists in the profile
    idx_S1 = searchsortedfirst(hspf.elevation, S1)
    S1_exists = idx_S1 <= length(hspf.elevation) && isapprox(hspf.elevation[idx_S1], S1, atol=1e-6)

    #insert S1 if it doesn't exist
    if !S1_exists && idx_S1 <= length(hspf.elevation)
        # S1 falls between existing points - need to interpolate and insert
        idx_below = idx_S1 - 1

        if idx_below >= 1 && idx_below < length(hspf.elevation)
            elev_below = hspf.elevation[idx_below]
            elev_above = hspf.elevation[idx_S1]

            #linear interpolation factor
            l = (S1 - elev_below) / (elev_above - elev_below)

            #interpolate cumulative area
            area_below = hspf.cumulativeArea[idx_below]
            area_above = hspf.cumulativeArea[idx_S1]
            area_at_S1 = area_below + l * (area_above - area_below)

            #interpolate cumulative exposure
            exposure_below = hspf.cumulativeExposure[idx_below, :]
            exposure_above = hspf.cumulativeExposure[idx_S1, :]
            exposure_at_S1 = exposure_below .+ l .* (exposure_above .- exposure_below)

            #insert the new point
            hspf.elevation = vcat(hspf.elevation[1:idx_below],S1,hspf.elevation[idx_S1:end])
            hspf.cumulativeArea = vcat(hspf.cumulativeArea[1:idx_below],area_at_S1,hspf.cumulativeArea[idx_S1:end])
            hspf.cumulativeExposure = vcat(hspf.cumulativeExposure[1:idx_below, :],reshape(exposure_at_S1, 1, :),hspf.cumulativeExposure[idx_S1:end, :])

            #update idx_S1 to point to the newly inserted S1
            idx_S1 = idx_below + 1
        end
    elseif !S1_exists && idx_S1 > length(hspf.elevation)
        #S1 is above all existing elevations - append it, extrapolate or use the last value
        area_at_S1 = hspf.cumulativeArea[end]
        exposure_at_S1 = hspf.cumulativeExposure[end, :]

        hspf.elevation = vcat(hspf.elevation, S1)
        hspf.cumulativeArea = vcat(hspf.cumulativeArea, area_at_S1)
        hspf.cumulativeExposure = vcat(hspf.cumulativeExposure, reshape(exposure_at_S1, 1, :))

        idx_S1 = length(hspf.elevation)
    end

    #now S1 exists in the profile at idx_S1, recalculate idx_start after potential insertion
    idx_start = searchsortedfirst(hspf.elevation, 0.0f0)

    #count the number of bands between idx_start and idx_S1
    n_bands = idx_S1 - idx_start

    if n_bands <= 0
        @warn "No elevation bands found between 0 and S1=$(S1). No land added."
        return hspf
    end

    #calculate area per band (distributed evenly)
    area_per_band = Float32(total_area) / n_bands

    # Update cumulative areas: add area progressively from idx_start to end, band i is between elevation[i] and elevation[i+1]. After adding area to band i, all cumulative areas at elevation[i+1] and above increase
    for i in (idx_start+1):length(hspf.elevation)
        if i <= idx_S1
            #this point is at or below S1: add proportional cumulative area
            #number of full bands below this point
            bands_below = i - idx_start
            hspf.cumulativeArea[i] += bands_below * area_per_band
        else
            #this point is above S1: add the full total_area
            hspf.cumulativeArea[i] += Float32(total_area)
        end
    end

    return hspf
end

"""
    function add_land_area_no_existing!(hspf::HypsometricProfile{Float32}, S1::DT, total_area::DT; resolution::Float32=0.1f0) where {DT<:Real}

Adds land area to a hypsometric profile when there is no existing area between 0 and S1.
Inserts new elevation points between 0 and S1 at the specified resolution (default 0.1m = 10cm),
then distributes the area evenly across these bands.

S1 is always included as an explicit elevation point to ensure accurate queries at S1.

Create cumulative areas for new points:
elevation[1] = 0 → cumArea = 0
elevation[2] → cumArea = area_per_band
elevation[3] → cumArea = 2 * area_per_band
...
elevation[n_bands+1] = S1 → cumArea = total_area

# Arguments
- `hspf::HypsometricProfile{Float32}`: the hypsometric profile to modify
- `S1::DT`: the upper elevation bound
- `total_area::DT`: the total area to add (in km²)
- `resolution::Float32`: elevation resolution in meters (default: 0.1m = 10cm, matching DEM resolution)
"""
function add_land_area_no_existing!(hspf::HypsometricProfile{Float32}, S1::DT, total_area::DT; resolution::Float32=0.1f0) where {DT<:Real}

    #input validation
    if isnan(total_area) || isinf(total_area) || total_area <= 0
        @warn "Invalid total_area: $(total_area). No land added."
        return hspf
    end

    if isnan(S1) || S1 <= 0
        @warn "Invalid S1: $(S1). No land added."
        return hspf
    end

    S1 = Float32(S1)
    total_area_f32 = Float32(total_area)

    #calculate number of bands based on resolution
    n_bands = max(1, round(Int, S1 / resolution))

    #get number of exposure columns
    n_exposure_cols = size(hspf.cumulativeExposure, 2)

    #find points below 0 (to preserve)
    idx_below_zero_end = searchsortedfirst(hspf.elevation, 0.0f0) - 1

    #preserve elevations and areas below 0
    if idx_below_zero_end >= 1
        preserved_elevations = hspf.elevation[1:idx_below_zero_end]
        preserved_areas = hspf.cumulativeArea[1:idx_below_zero_end]
        preserved_exposure = hspf.cumulativeExposure[1:idx_below_zero_end, :]
    else
        preserved_elevations = Float32[]
        preserved_areas = Float32[]
        preserved_exposure = zeros(eltype(hspf.cumulativeExposure), 0, n_exposure_cols)
    end

    #create new elevation points between 0 and S1: use n_bands intervals, but ensure S1 is exactly the last point
    new_elevations = collect(Float32, range(0.0f0, S1, length=n_bands + 1))
    #force last elevation to be exactly S1 (avoid floating point drift)
    new_elevations[end] = S1

    #area per band (evenly distributed)
    area_per_band = total_area_f32 / n_bands

    #create cumulative areas: elevation[i] has cumArea = (i-1) * area_per_band
    new_cumulative_areas = Float32[(i - 1) * area_per_band for i in 1:(n_bands+1)]
    #ensure last point has exactly total_area (avoid floating point accumulation errors)
    new_cumulative_areas[end] = total_area_f32

    #create zero exposure for new land (no assets on newly added wetted land)
    new_cumulative_exposure = zeros(eltype(hspf.cumulativeExposure), n_bands + 1, n_exposure_cols)

    #find the first existing point strictly above S1
    idx_above_S1 = searchsortedfirst(hspf.elevation, S1)

    #skip any existing points that are approximately equal to S1 or between 0 and S1, we want to find points strictly above S1 to keep
    while idx_above_S1 <= length(hspf.elevation) && hspf.elevation[idx_above_S1] <= S1 + 1e-6
        idx_above_S1 += 1
    end

    #handle points above S1
    if idx_above_S1 <= length(hspf.elevation)
        #there are points above S1 - keep them and add total_area to their cumulative areas
        kept_elevations = hspf.elevation[idx_above_S1:end]
        kept_areas = hspf.cumulativeArea[idx_above_S1:end] .+ total_area_f32
        kept_exposure = hspf.cumulativeExposure[idx_above_S1:end, :]

        #combine: preserved (below 0) + new (0 to S1 inclusive) + kept (above S1)
        hspf.elevation = vcat(preserved_elevations, new_elevations, kept_elevations)
        hspf.cumulativeArea = vcat(preserved_areas, new_cumulative_areas, kept_areas)
        hspf.cumulativeExposure = vcat(preserved_exposure, new_cumulative_exposure, kept_exposure)
    else
        #no points above S1
        hspf.elevation = vcat(preserved_elevations, new_elevations)
        hspf.cumulativeArea = vcat(preserved_areas, new_cumulative_areas)
        hspf.cumulativeExposure = vcat(preserved_exposure, new_cumulative_exposure)
    end

    return hspf
end


#This is the inverse of what exposure() does -> instead of finding area at a given elevation, we find elevation at a given area.
"""
    find_wetlands_upper_elevation(hspf::HypsometricProfile, wetlands_area::Real, s1_upper_bound::Real)

Find the upper elevation that wetlands reach, given their area.
Wetlands always start from MSL (0) and extend upward.
Uses linear interpolation when the exact elevation point doesn't exist in the profile.

# Arguments
- `hspf`: The hypsometric profile
- `wetlands_area`: The wetland area to fit (km²)

# Returns
- Upper elevation where wetlands end
"""
function find_wetlands_upper_elevation(hspf::HypsometricProfile, wetlands_area::Real, s1_upper_bound::Real)
    
    area_at_msl = max(0.0, exposure(hspf, 0.0)[1]) #get cumulative area at MSL (using exposure which handles interpolation)
    target_cumulative = area_at_msl + wetlands_area #target cumulative area we're looking for
    idx = searchsortedfirst(hspf.cumulativeArea, target_cumulative) # Find index where target would be inserted in cumulativeArea
    
    # Case 1: target is exactly at an existing point
    if idx <= length(hspf.cumulativeArea) && isapprox(hspf.cumulativeArea[idx], target_cumulative, atol=1e-6)
        return clamp(Float64(hspf.elevation[idx]), 0.0, s1_upper_bound)
    end
    
    # Case 2: target is below the first point (shouldn't happen if wetlands_area > 0)
    if idx == 1
        return hspf.elevation[1]
    end
    
    # Case 3: target exceeds max area - wetlands reach top of profile
    if idx > length(hspf.cumulativeArea)
        return s1_upper_bound
    end
    
    # Case 4: target falls between two points - linear interpolation
    idx_below = idx - 1
    area_below = hspf.cumulativeArea[idx_below]
    area_above = hspf.cumulativeArea[idx]
    elev_below = hspf.elevation[idx_below]
    elev_above = hspf.elevation[idx]
    
    l = (target_cumulative - area_below) / (area_above - area_below) # Interpolation factor
    result = elev_below + l * (elev_above - elev_below) # Interpolated elevation
    
    return clamp(result, 0.0, s1_upper_bound)
end
# RESTCOAST model construction script
# This file contains ONLY the data loading and model construction code
# Requires: RESTCOAST_types_and_functions.jl to be included first

println("Constructing model: ")
print("reading floodplain data ... ")
@info "reading floodplain data"
hspfs_floodplains = load_hsps_nc(Int32, Float32, "$(ENV["DIVA_DATA"])/project_data/RESTCOAST/hypsometric_profiles/Global_hspfs_floodplains_gadm1_DELTADTMv1p1_GHS_POP_E2015.nc")

@info "reading segment data"
hspfs_segments = load_hsps_nc(Int32, Float32, "$(ENV["DIVA_DATA"])/project_data/RESTCOAST/hypsometric_profiles/Global_hspfs_segments_gadm1_DELTADTMv1p1_GHS_POP_E2015.nc")

# read data floodplains and segments (need especially lon,lat of both)
@info "read floodplain metadata"
#df_floodplain_data = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/RESTCOAST_dataset_wetlands_floodplains.csv"))
#df_floodplain_data = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/RESTCOAST_wet_floodplains_ramsar.csv"))
# coastal database of the floodplains with wetlands (written by RESTCOAST/build_coastal_database.jl) and the
# coastline segments of the published segmentation
df_floodplain_data = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/coastal_database_wetland_floodplains.csv"))
df_segment_data = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/zenodo_segmentation/Global_cls_gadm1.csv"))
rename!(df_segment_data, :length => :coast_length)

# empty fields of the database. A floodplain without land cover has no attenuation coefficient: 0, as in the earlier
# table. The sediment, tide and wave columns are stored in the model but not used by it: -9999 (no value).
df_floodplain_data.attenuation_coefficient = coalesce.(df_floodplain_data.attenuation_coefficient, 0.0)
for column in [:TSM, :mtidalrng, :pp1d_mean, :pp1d_p90, :pp1d_p95, :swh_mean, :swh_p90, :swh_p95]
  df_floodplain_data[!, column] = coalesce.(df_floodplain_data[!, column], -9999.0)
end

# technical stuff
df_floodplain_data = filter(:longitude => x -> !(x == "NA"), df_floodplain_data)
#df_floodplain_data[!, :longitude] = parse.(Float64, df_floodplain_data[!, :longitude]) #if csv floodplains is not preprocessed
#df_floodplain_data[!, :latitude] = parse.(Float64, df_floodplain_data[!, :latitude])

#filter only floodplains with wetlands
println("and filter only profiles with wetlands ... ")
@info "filtering hypsometric profiles to subset"
df_floodplain_count_before = nrow(df_floodplain_data)
df_floodplain_data = filter(row -> (row.saltmarshes_area > 0 || row.mangroves_area > 0), df_floodplain_data)
@info "Floodplains with wetlands: $(nrow(df_floodplain_data)) of $df_floodplain_count_before total floodplains"
valid_fpids = Set(df_floodplain_data.fpid)
hspfs_floodplains_full_count = length(hspfs_floodplains)
hspfs_floodplains = filter(kv -> kv.first in valid_fpids, hspfs_floodplains)
@info "Hypsometric profiles matched: $(length(hspfs_floodplains)) of $(nrow(df_floodplain_data)) floodplains with wetlands"

fp_data = Matrix(transpose(Matrix(df_floodplain_data[:, [:longitude, :latitude]])))
seg_data = Matrix(transpose(Matrix(df_segment_data[:, [:longitude, :latitude]])))
println("done")

print("Attaching surge data ... ")
@info "reading surge data"
df_surges = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/surges/COAST-RP/csv/COAST-RP.csv"))

# technical stuff
surge_data = Matrix(transpose(Matrix(df_surges[:, [:lon, :lat]])))

# and do a sophisticated Nearest Neighbour matching
@info "build surge data NN matching tree"
surge_balltree = BallTree(surge_data, Haversine(6371.0))
@info "do surge data NN matching (floodplains)"
mapping_floodplains = knn(surge_balltree, fp_data, 1)
mapping_segments = knn(surge_balltree, seg_data, 1)

# fit an GEV distribution
y_data = [0.0, 0.5, 0.8, 0.9, 0.96, 0.98, 0.99, 0.996, 0.998, 0.999]
@info "fit surge distributions"
surge_dists = Dict{Int32,Distribution}()
for (i, row) in enumerate(eachrow(df_surges))
  x_data = [row.s0001, row.s0002, row.s0005, row.s0010, row.s0025, row.s0050, row.s0100, row.s0250, row.s0500, row.s1000]
  #using GDP distributions to avoid s0001 to be negative or -Inf as in GEV distr.
  surge_dists[i] = estimate_gp_distribution(x_data, y_data)[1]
  #surge_dists[i] = estimate_gev_distribution(x_data, y_data)[1]
  if surge_dists[i].µ < 0
    surge_dists[i] = GeneralizedPareto(mean(x_data), std(x_data), 0)
  end
end
println("done")

# CONSTRUCT GADM1 MODEL(S)
print("Constructing level layers ... ")
@info "construct gadm1/nuts2 layer"
fp_gadm1 = Dict(df_floodplain_data.fpid .=> collect(zip(df_floodplain_data.id_gadm1, df_floodplain_data.longitude, df_floodplain_data.latitude, df_floodplain_data.coast_length, df_floodplain_data.saltmarshes_area, df_floodplain_data.mangroves_area, df_floodplain_data.protection_level, df_floodplain_data.TSM, df_floodplain_data.deltaid, df_floodplain_data.mtidalrng, df_floodplain_data.pp1d_mean, df_floodplain_data.pp1d_p90, df_floodplain_data.pp1d_p95, df_floodplain_data.swh_mean, df_floodplain_data.swh_p90, df_floodplain_data.swh_p95, df_floodplain_data.attenuation_coefficient, df_floodplain_data.ramsar_area_km2)))
cls_gadm1 = Dict(df_segment_data.clsid .=> collect(zip(df_segment_data.id_gadm1, df_segment_data.longitude, df_segment_data.latitude, df_segment_data.coast_length)))

fp_local_gdpc_df = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/local_gdpc/floodplain_gadm1_localgdpc.csv"))
fp_local_gdpc = Dict(fp_local_gdpc_df.fpid .=> fp_local_gdpc_df.local_gdpc)

cls_local_gdpc_df = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/local_gdpc/segment_gadm1_localgdpc.csv"))
cls_local_gdpc = Dict(cls_local_gdpc_df.clsid .=> cls_local_gdpc_df.local_gdpc)

gadm1_fp_model = Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}}()
for fpid in keys(hspfs_floodplains)
  if haskey(fp_gadm1, fpid)
    fpid_data = fp_gadm1[fpid]

    gadm1id = fpid_data[1]
    if !(haskey(gadm1_fp_model, gadm1id))
      ccm = ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}("FLOODPLAINS", gadm1id, RESTCOASTData(), Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}())
      gadm1_fp_model[gadm1id] = ccm
    end

    index = findfirst(==(fpid), df_floodplain_data.fpid)
    if (index !== nothing)
      gadm1_fp_model[gadm1id].children[fpid] = ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}("FLOODPLAIN", fpid, RESTCOASTData(), Dict{Int32,LocalCoastalImpactModel}())
      gadm1_fp_model[gadm1id].children[fpid].children[fpid] = LocalCoastalImpactModel(fpid, surge_dists[mapping_floodplains[1][index][1]], hspfs_floodplains[fpid], 0.0, RESTCOASTLocalData())
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.lon = fpid_data[2]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.lat = fpid_data[3]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.coast_length = fpid_data[4]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.type = "FP"
      gadm1_fp_model[gadm1id].children[fpid].data.coast_length = fpid_data[4]
      #wetlands areas
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.saltmarshes_area = fpid_data[5]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.mangroves_area = fpid_data[6]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.coastal_city_pl = fpid_data[7]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.TSM = fpid_data[8]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.delta = fpid_data[9]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.tidal_range = fpid_data[10]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.peak_wave_p_50 = fpid_data[11]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.peak_wave_p_90 = fpid_data[12]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.peak_wave_p_95 = fpid_data[13]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.sign_water_h_50 = fpid_data[14]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.sign_water_h_90 = fpid_data[15]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.sign_water_h_95 = fpid_data[16]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.landscape_roughness = fpid_data[17]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.ramsar_area = fpid_data[18]
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.local_gdpc = if haskey(fp_local_gdpc, fpid)
        fp_local_gdpc[fpid]
      else
        0.0
      end
      #baseline covariates for the recreation meta-regression
      recreation_pop, recreation_gdp = get(RECREATION_BASELINE, Int(fpid), (0.0, 0.0))
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.recreation_population_50km = recreation_pop
      gadm1_fp_model[gadm1id].children[fpid].children[fpid].data.recreation_gdp_pc = recreation_gdp
    end
  end
end

gadm1_cls_model = Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}}()
for (clsid, clsid_data) in cls_gadm1
  gadm1id = clsid_data[1]
  if (haskey(hspfs_segments, clsid))
    if !(haskey(gadm1_cls_model, gadm1id))
      ccm = ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}("SEGMENTS", gadm1id, RESTCOASTData(), Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}())
      gadm1_cls_model[gadm1id] = ccm
    end

    index = findfirst(==(clsid), df_segment_data.clsid)
    if (index !== nothing)
      gadm1_cls_model[gadm1id].children[clsid] = ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}("SEGMENT", clsid, RESTCOASTData(), Dict{Int32,LocalCoastalImpactModel}())
      gadm1_cls_model[gadm1id].children[clsid].children[clsid] = LocalCoastalImpactModel(clsid, surge_dists[mapping_segments[1][index][1]], hspfs_segments[clsid], 0.0, RESTCOASTLocalData())
      gadm1_cls_model[gadm1id].children[clsid].children[clsid].data.lon = clsid_data[2]
      gadm1_cls_model[gadm1id].children[clsid].children[clsid].data.lat = clsid_data[3]
      gadm1_cls_model[gadm1id].children[clsid].children[clsid].data.coast_length = clsid_data[4]
      gadm1_cls_model[gadm1id].children[clsid].children[clsid].data.type = "CLS"
      gadm1_cls_model[gadm1id].children[clsid].data.coast_length = clsid_data[4]
      gadm1_cls_model[gadm1id].children[clsid].children[clsid].data.local_gdpc = if haskey(cls_local_gdpc, clsid)
        cls_local_gdpc[clsid]
      else
        0.0
      end
    end
  end
end

gadm1_model = Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}}()
for (gadm1id, gadm1_cls) in gadm1_cls_model
  ccm = ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}("GADM1", gadm1id, RESTCOASTData(), Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}())
  gadm1_model[gadm1id] = ccm
  merge!(gadm1_model[gadm1id].children, gadm1_cls.children)
end

for (gadm1id, gadm1_fp) in gadm1_fp_model
  if !(haskey(gadm1_model, gadm1id))
    ccm = ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}("GADM1", gadm1id, RESTCOASTData(), Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}())
    gadm1_model[gadm1id] = ccm
  end
  merge!(gadm1_model[gadm1id].children, gadm1_fp.children)
end

# CONSTRUCT COUNTRY LAYER
@info "construct country layer"
gadm1_country = Dict(df_floodplain_data.id_gadm1 .=> df_floodplain_data.countryid)
country_model = Dict{String,ComposedImpactModel{String,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}}}()
for (gadm1id, countryid) in gadm1_country
    if (haskey(gadm1_model, gadm1id))
      if !(haskey(country_model, countryid))
        ccm = ComposedImpactModel{String,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}}("COUNTRY", countryid, RESTCOASTData(), Dict{Int32,ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}}())
        country_model[countryid] = ccm
      end
      country_model[countryid].children[gadm1id] = gadm1_model[gadm1id]
      country_model[countryid].data.totalpop = if (haskey(country_pop, countryid))
        country_pop[countryid]
      else
        0.0
      end
    end
end

# CONSTRUCT GLOBAL MODEL
@info "construct global layer"
global_model = ComposedImpactModel{String,String,RESTCOASTData,ComposedImpactModel{String,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,ComposedImpactModel{Int32,Int32,RESTCOASTData,LocalCoastalImpactModel}}}}("GLOBAL", "world", RESTCOASTData(), country_model)

# COMPUTE COASTLENGTHS
@info "compute coastlengths"
apply_accumulate_store(global_model, coastlength, +, constlength_store)
println("done")

# WETTED AREAS INITIALIZATION
wetted_areas_initialization!(global_model)

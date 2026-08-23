using Pkg
using Dates

# Activate environment (checks dependencies)
Pkg.activate("$(ENV["DIVACOASTJL"])")
# Installs missing dependencies
Pkg.instantiate()

# Includes DIVACoast.jl module
include("$(ENV["DIVACOASTJL"])/src/DIVACoast.jl")
using .DIVACoast

using DataFrames
using CSV
using Distances
using NearestNeighbors
using Logging
using GeoArrays

global_logger(DIVALogger(".wetland_assign.log"))

function attach_data(sga_segments, sga_data, df_segments, df_floodplains, column_name)

  @info "copy data"
  sga_segments_copy = empty_copy_from_geo_array(sga_segments)
  df_segments_copy  = copy(df_segments)

  # we throw away these segments which do not have wetland data attached ...
  @info "filter data"
  clsids = sort(view(df_segments,df_segments[:,column_name].>=0, :)[!,:clsid])
  for (k,v) in sga_segments.A.memory
    if v>=0 && insorted(v, clsids)
      sga_segments_copy.A.memory[k]=v
    end
  end

  # ... and collect the coordinates (lon/lat) of the remaining segments
  @info "extract segment and data coordinates"
  coords_segments = map(x -> coords(sga_segments_copy,x[1]), collect(sga_segments_copy.A.memory))
  coords_segments = Matrix(transpose(hcat(first.(coords_segments), last.(coords_segments))))
  clsids = map(x -> x[2], collect(sga_segments_copy.A.memory))

  # read the wetland data (this has only 0/1 where 1 means saltmarsh and 0 means no saltmarsh) - also collect the coordinates of data
  indices_data = map(x -> x[1], collect(sga_data.A.memory))
  coords_data = map(x -> coords(sga_data,x), indices_data)
  coords_data = Matrix(transpose(hcat(first.(coords_data), last.(coords_data))))

  # nearest neighbour mapping of slatmarshes to the segments (we map EVERY single saltmarsh pixel to EXACTLY one segment)
  @info "compute NN searchtree"
  surge_balltree = BallTree(coords_segments, Haversine(6371.0))
  @info "compute NN mapping"
  mapping_data = knn(surge_balltree, coords_data, 1)

  # memory for data areas - first component is the segment ID, second the data area for this segment
  areas = Dict{Int,Float64}()

  # add the areas per segment 
  @info "collect areas"
  for i in 1:size(coords_data,2)
    if (mapping_data[2][i][1]<=20.0)
       clsid = convert(Int32,clsids[mapping_data[1][i][1]])
       sga_data.A.memory[indices_data[i]] = clsid
       if haskey(areas, clsid)
         areas[clsid] += area(sga_data,indices_data[i]) 
       else
         areas[clsid] = area(sga_data,indices_data[i])
       end
    else 
      sga_data.A.memory[indices_data[i]] = -9999
    end
  end

  # add the saltmarsh areas to the segment data frame
  @info "attach areas to dataframe"
  df_segments_copy[!,column_name * "_area"] .= 0.0
  for segment_row in eachrow(df_segments_copy)
    if haskey(areas, segment_row.clsid)
      segment_row[column_name * "_area"] = areas[segment_row.clsid]
    end
  end

  # add up all segment data areas that are part of the same floodplain
  @info "collect areas for floodplains"
  df_floodplain_area_data = combine(groupby(df_segments_copy, [:id_floodplain]), Symbol(column_name * "_area") => sum)
  rename!(df_floodplain_area_data, :id_floodplain => :fpid, Symbol(column_name * "_area_sum") => Symbol(column_name * "_area"))

  # collect all the results in the original data base
  df_segment_data = select(df_segments_copy, [:clsid, Symbol(column_name * "_area")])

  df_segment_data = unique(df_segment_data)

  leftjoin!(df_segments, df_segment_data, on = :clsid)
  transform!(df_segments, Symbol(column_name * "_area") => ByRow(area-> area === missing ? 0.0 : area) => Symbol(column_name * "_area"))
  df_segments[:,Symbol(column_name * "_area")] = convert.(Float64,df_segments[!,Symbol(column_name * "_area")])

  leftjoin!(df_floodplains, df_floodplain_area_data, on = :fpid)
  transform!(df_floodplains, Symbol(column_name * "_area") => ByRow(area-> area === missing ? 0.0 : area) => Symbol(column_name * "_area"))
  df_floodplains[:,Symbol(column_name * "_area")] = convert.(Float64,df_floodplains[!,Symbol(column_name * "_area")])
  save_geotiff_data_complete(sga_data,  column_name * "_assigned.tif", 100)
end


@info "read segments"
sga_segments = empty_geo_array(SparseArrayDOK{Float32,Int32})
read_geotiff_data_complete!(sga_segments, "$(ENV["DIVA_DATA"])/example_Global_3arcsec/tif/Global_merit_coastline_partitioned_gadm1_opencoast_h100_rivers_urban_beaches_saltmarshes_tidalflats_mangroves_corals.tif")

@info "read dataframes"
df_segments = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/example_Global_3arcsec/csv/cls/Global_cls.csv"))
df_floodplains = DataFrame(CSV.File("$(ENV["DIVA_DATA"])/example_Global_3arcsec/csv/floodplain_H100+2m_GADM1_partitioned.csv"))

println("read saltmarsh data")
@info "read saltmarshes"
sga_wetlands = empty_geo_array(SparseArrayDOK{Float32,Int32})
read_geotiff_data_complete!(sga_wetlands, "$(ENV["DIVA_DATA"])/global_saltmarshes/WCMC027_Saltmarsh_v6_1/01_Data/WCMC027_Saltmarshes_Py_v6_1_resampled_3arcsec.tif")
attach_data(sga_segments, sga_wetlands, df_segments, df_floodplains, "saltmarshes")

println("read tidalflat data")
@info "read tidalflats"
sga_wetlands = empty_geo_array(SparseArrayDOK{Float32,Int32})
read_geotiff_data_complete!(sga_wetlands, "$(ENV["DIVA_DATA"])/global_tidal_flats/tif/tidalflats_resampled_3arcsec.tif")
attach_data(sga_segments, sga_wetlands, df_segments, df_floodplains, "tidalflats")

println("read mangrove data")
@info "read mangroves"
sga_wetlands = empty_geo_array(SparseArrayDOK{Float32,Int32})
read_geotiff_data_complete!(sga_wetlands, "$(ENV["DIVA_DATA"])/global_mangrove_watch/tif/gmw_v3_2020_resampled_3arcsec.tif")
attach_data(sga_segments, sga_wetlands, df_segments, df_floodplains, "mangroves")

println("read coralreef data")
@info "read coralreefs"
sga_wetlands = empty_geo_array(SparseArrayDOK{Float32,Int32})
read_geotiff_data_complete!(sga_wetlands, "$(ENV["DIVA_DATA"])/global_coral_reefs/14_001_WCMC008_CoralReefs2018_v4_1/01_Data/WCMC008_CoralReef2018_Py_v4_1_resampled_3arcsec.tif")
attach_data(sga_segments, sga_wetlands, df_segments, df_floodplains, "corals")

@info "save results"
CSV.write("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/floodplain_H100+2m_GADM1_partitioned_including_wetland_area.csv", df_floodplains)
CSV.write("$(ENV["DIVA_DATA"])/project_data/RESTCOAST/csv/cls/Global_cls_including_wetland_area.csv", df_segments)


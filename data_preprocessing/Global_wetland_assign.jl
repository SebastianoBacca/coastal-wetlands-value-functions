#Assign Wetland area per coastline segment and per floodplain.

#run: julia Global_wetland_assign.jl (needs DIVACOASTJL; WETLAND_ASSIGN_RASTERS=0 skips the assigned rasters)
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

#every habitat cell goes to the nearest coastline segment flagged for that habitat within 20 km

# ------------------------------------------------------------------------------------------------ files
# inputs are read from material/data/wetland_assignment and outputs are written to
# material/data/outputs/wetland_assignment; both are resolved relative to this file
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "wetland_assignment"))
const OUTPUT_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "outputs", "wetland_assignment"))

#the coastline as a raster: every coastline cell holds the clsid of its segment
const SEGMENT_RASTER = joinpath(DATA_DIR, "Global_merit_coastline_partitioned_gadm1_opencoast_h100_rivers_urban_beaches_saltmarshes_tidalflats_mangroves_corals.tif")
#segments and floodplains of the published global coastal segmentation (gadm1)
const SEGMENT_TABLE = joinpath(DATA_DIR, "Global_cls_gadm1.csv")
const FLOODPLAIN_TABLE = joinpath(DATA_DIR, "Global_floodplains_H100+2m_gadm1.csv")

#habitat => its map on the 3 arcsec grid
const HABITAT_RASTERS = [
  "saltmarshes" => joinpath(DATA_DIR, "WCMC027_Saltmarshes_Py_v6_1_resampled_3arcsec.tif"),
  "tidalflats" => joinpath(DATA_DIR, "tidalflats_resampled_3arcsec.tif"),
  "mangroves" => joinpath(DATA_DIR, "gmw_v3_2020_resampled_3arcsec.tif"),
  "corals" => joinpath(DATA_DIR, "WCMC008_CoralReef2018_Py_v4_1_resampled_3arcsec.tif"),
]

const FLOODPLAIN_OUTPUT = joinpath(OUTPUT_DIR, "Global_floodplains_H100+2m_GADM1_including_wetland_area.csv")
const SEGMENT_OUTPUT = joinpath(OUTPUT_DIR, "Global_cls_including_wetland_area.csv")

#WETLAND_ASSIGN_RASTERS=0 skips the <habitat>_assigned.tif rasters (slow, not needed for the area tables)
const WRITE_ASSIGNED_RASTERS = get(ENV, "WETLAND_ASSIGN_RASTERS", "1") != "0"

# --------------------------------------------------------------------------------------------- settings
const MAX_DISTANCE_KM = 20.0   # a wetland cell farther than this from every flagged segment stays unassigned
const EARTH_RADIUS_KM = 6371.0
const NOT_ASSIGNED = -9999     # value of an unassigned cell in <habitat>_assigned.tif

# the run takes hours: stop now if a file is missing, not when its turn comes
for path in [SEGMENT_RASTER, SEGMENT_TABLE, FLOODPLAIN_TABLE, last.(HABITAT_RASTERS)...]
  isfile(path) || error("input file not found: $path")
end

mkpath(OUTPUT_DIR)
global_logger(DIVALogger(joinpath(OUTPUT_DIR, ".wetland_assign.log")))

# -------------------------------------------------------------------------------------------- functions
# a raster held as a dictionary cell => value of the cells that have data
function read_raster(path)
  raster = empty_geo_array(SparseArrayDOK{Float32,Int32})
  read_geotiff_data_complete!(raster, path)
  return raster
end

# longitude and latitude of the cell centres as a 2 x n matrix, the layout the search tree takes
function cell_centres(raster, cells)
  centres = map(cell -> coords(raster, cell), cells)
  return Matrix(transpose(hcat(first.(centres), last.(centres))))
end

# the coastline cells of the segments flagged for `habitat` (flag >= 0), as a raster of their own
function flagged_segments(segments, segment_table, habitat)
  flagged_ids = sort(segment_table.clsid[segment_table[:, habitat] .>= 0])
  flagged = empty_copy_from_geo_array(segments)
  for (cell, clsid) in segments.A.memory
    if clsid >= 0 && insorted(clsid, flagged_ids)
      flagged.A.memory[cell] = clsid
    end
  end
  return flagged
end

# adds `column` to `table`: the area `area_of` holds for the `key` of each row, 0 where it holds none
function add_area_column!(table, key, column, area_of)
  column in names(table) && error("the table already has a column $column")
  table[!, column] = [get(area_of, id, 0.0) for id in table[!, key]]
  return table
end

# Assigns the cells of one habitat map to segments and adds the column <habitat>_area (km2) to both tables.
# The cells of `wetland` are overwritten with the clsid they went to, or -9999 where no segment was near.
function attach_data(segments, wetland, segment_table, floodplain_table, habitat)
  area_column = habitat * "_area"

  # segments that are not flagged for this habitat cannot receive its cells
  @info "filter data"
  flagged = flagged_segments(segments, segment_table, habitat)

  # the cell order of the rasters is kept: it decides ties between equally near segments
  @info "extract segment and data coordinates"
  segment_cells = collect(keys(flagged.A.memory))
  segment_ids = collect(values(flagged.A.memory))
  segment_centres = cell_centres(flagged, segment_cells)
  wetland_cells = collect(keys(wetland.A.memory))
  wetland_centres = cell_centres(wetland, wetland_cells)

  # every wetland cell goes to exactly one segment: the one owning the nearest flagged coastline cell
  @info "compute NN searchtree"
  tree = BallTree(segment_centres, Haversine(EARTH_RADIUS_KM))
  @info "compute NN mapping"
  nearest, distance = knn(tree, wetland_centres, 1)

  @info "collect areas"
  area_of_segment = Dict{Int,Float64}()
  for (i, cell) in enumerate(wetland_cells)
    if distance[i][1] <= MAX_DISTANCE_KM
      clsid = convert(Int32, segment_ids[nearest[i][1]])
      wetland.A.memory[cell] = clsid
      area_of_segment[clsid] = get(area_of_segment, clsid, 0.0) + area(wetland, cell)
    else
      wetland.A.memory[cell] = NOT_ASSIGNED
    end
  end

  @info "attach areas to dataframe"
  add_area_column!(segment_table, :clsid, area_column, area_of_segment)

  # count each segment once per floodplain: a segment with several coastline pieces has one row per piece
  @info "collect areas for floodplains"
  once_per_floodplain = unique(segment_table, [:clsid, :id_floodplain])
  floodplain_areas = combine(groupby(once_per_floodplain, :id_floodplain), area_column => sum => :area)
  area_of_floodplain = Dict(floodplain_areas.id_floodplain .=> floodplain_areas.area)
  add_area_column!(floodplain_table, :fpid, area_column, area_of_floodplain)

  WRITE_ASSIGNED_RASTERS && save_geotiff_data_complete(wetland, joinpath(OUTPUT_DIR, habitat * "_assigned.tif"), 100)
end

# -------------------------------------------------------------------------------------------------- run
@info "read segments"
segments = read_raster(SEGMENT_RASTER)

@info "read dataframes"
segment_table = DataFrame(CSV.File(SEGMENT_TABLE))
floodplain_table = DataFrame(CSV.File(FLOODPLAIN_TABLE))

for (habitat, raster_path) in HABITAT_RASTERS
  println("read $habitat data")
  @info "read $habitat"
  attach_data(segments, read_raster(raster_path), segment_table, floodplain_table, habitat)
end

@info "save results"
CSV.write(FLOODPLAIN_OUTPUT, floodplain_table)
CSV.write(SEGMENT_OUTPUT, segment_table)

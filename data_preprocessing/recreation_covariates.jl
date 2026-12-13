#Recreation covariates of every floodplain with saltmarsh or mangrove.
#  pop_50km  people (GHS-POP 2020, 3 arc-seconds) within 50 km of the midpoint of the floodplain coast
#  gdp_pc    GDP per capita (PPP, 2015, 5 arc-minutes) of the midpoint cell; if empty, the mean within 50 km,
#            then within 250 km, then the country value (gdp_pc_source says which)

#run: julia recreation_covariates.jl (needs DIVACOASTJL and DIVA_DATA; DIVA_RASTER_DATA optionally names the folder with the two grids)
using Pkg

# the environment of the DIVACoast library has the packages used here
Pkg.activate(ENV["DIVACOASTJL"])

using ArchGDAL
using CSV
using DataFrames
using Statistics

# ------------------------------------------------------------------------------------------------ files
const PROJECT_DIR = joinpath(ENV["DIVA_DATA"], "project_data", "RESTCOAST")
#The two grids are large or kept only in the full DIVA data: DIVA_RASTER_DATA names a copy of the DIVA data that
#holds them (the workstation copy). Without it they are read from DIVA_DATA.
const RASTER_DIR = get(ENV, "DIVA_RASTER_DATA", ENV["DIVA_DATA"])

#people per cell in 2020 (GHS-POP R2023A)
const POPULATION_GRID = joinpath(RASTER_DIR, "population", "global_human_settlement_layer", "GHS_POP_E2020_GLOBE_R2023A_4326_3ss_V1_0.tif")
#GDP per capita (PPP) in 2015 (Kummu et al., version 2)
const GDP_GRID = joinpath(RASTER_DIR, "gdp", "gridded_gdp", "tif", "GDP_per_capita_PPP_2015_v2.tif")
#GDP per capita of the countries, on the level of the grid: used where no cell with a value lies within 250 km
const COUNTRY_VALUES = joinpath(PROJECT_DIR, "meta_analysis_recreation", "gdp_pc_country_fill.csv")
#saltmarsh and mangrove area of every floodplain, written by wetland_data/Global_wetland_assign.jl
const WETLAND_TABLE = joinpath(PROJECT_DIR, "wetland_data", "wetland_and_floodplain_data", "Global_floodplains_H100+2m_GADM1_including_wetland_area.csv")
#midpoint, coast length and corrected country code of every floodplain (see build_coastal_database.jl)
const FLOODPLAIN_TABLE = joinpath(PROJECT_DIR, "csv", "coastcap", "floodplains_coastcap_v1.csv")

const OUTPUT = joinpath(PROJECT_DIR, "csv", "recreation_meta_regression", "diva_coastal_units.csv")

# --------------------------------------------------------------------------------------------- settings
const POPULATION_RADIUS_KM = 50.0
const GDP_RADII_KM = [50.0, 250.0]     # tried in this order where the cell of the midpoint has no value
const EARTH_RADIUS_KM = 6371.0

for path in [POPULATION_GRID, GDP_GRID, COUNTRY_VALUES, WETLAND_TABLE, FLOODPLAIN_TABLE]
  isfile(path) || error("input file not found: $path")
end

# -------------------------------------------------------------------------------------------- functions
# great-circle distance (km) between two points given in degrees
function distance_km(lon1, lat1, lon2, lat2)
  a = sind((lat2 - lat1) / 2)^2 + cosd(lat1) * cosd(lat2) * sind((lon2 - lon1) / 2)^2
  return 2 * EARTH_RADIUS_KM * asin(sqrt(min(a, 1.0)))
end

# A grid of a GeoTIFF file in longitude and latitude. Columns and rows are counted from 0, from west and from north.
struct Grid
  band
  west::Float64        # longitude of the western edge
  north::Float64       # latitude of the northern edge
  cell::Float64        # size of a cell (degrees)
  columns::Int         # columns in 360 degrees
  rows::Int
end

function Grid(dataset)
  transform = ArchGDAL.getgeotransform(dataset)
  return Grid(ArchGDAL.getband(dataset, 1), transform[1], transform[4], transform[2], round(Int, 360 / transform[2]), ArchGDAL.height(dataset))
end

column_of(grid, longitude) = floor(Int, (longitude - grid.west) / grid.cell)    # may lie outside the grid: see cells_within
row_of(grid, latitude) = clamp(floor(Int, (grid.north - latitude) / grid.cell), 0, grid.rows - 1)
has_value(value) = isfinite(value) && value > 0                                 # sea and land without data are 0 or negative

# Reads a block of cells of a grid. A read from an external disk can fail in passing: it is tried again before
# the run gives up.
function read_block(grid, column, row, n_columns, n_rows; attempts = 5)
  for attempt in 1:attempts
    try
      return ArchGDAL.read(grid.band, column, row, n_columns, n_rows)
    catch failure
      attempt == attempts && rethrow()
      println("  a read of the grid failed, trying again: ", sprint(showerror, failure))
      flush(stdout)
      sleep(10)
    end
  end
end

# value of the cell a point lies in
value_at(grid, longitude, latitude) = Float64(read_block(grid, mod(column_of(grid, longitude), grid.columns), row_of(grid, latitude), 1, 1)[1, 1])

# values of the cells with a value whose centre lies within radius_km of a point
function cells_within(grid, longitude, latitude, radius_km)
  # a box of cells that holds the circle; it is widest at its poleward edge
  half_height = 1.02 * radius_km / 111.0
  half_width = min(half_height / max(cosd(min(abs(latitude) + half_height, 89.9)), 0.001), 180.0)
  rows = row_of(grid, latitude + half_height):row_of(grid, latitude - half_height)
  first_column = column_of(grid, longitude - half_width)
  last_column = min(column_of(grid, longitude + half_width), first_column + grid.columns - 1)

  values = Float64[]
  column = first_column
  while column <= last_column
    # the grid is cyclic in longitude: read up to its eastern edge, then go on from its western edge
    n_columns = min(last_column - column + 1, grid.columns - mod(column, grid.columns))
    block = read_block(grid, mod(column, grid.columns), first(rows), n_columns, length(rows))
    for j in axes(block, 2), i in axes(block, 1)
      has_value(block[i, j]) || continue
      cell_longitude = grid.west + (column + i - 0.5) * grid.cell
      cell_latitude = grid.north - (first(rows) + j - 0.5) * grid.cell
      distance_km(longitude, latitude, cell_longitude, cell_latitude) <= radius_km && push!(values, block[i, j])
    end
    column += n_columns
  end
  return values
end

# GDP per capita of a point and where it comes from
function gdp_per_capita(grid, longitude, latitude, country, country_value)
  value = value_at(grid, longitude, latitude)
  has_value(value) && return value, "point"
  for radius in GDP_RADII_KM
    values = cells_within(grid, longitude, latitude, radius)
    isempty(values) || return mean(values), "disc_$(round(Int, radius))km"
  end
  return get(country_value, country, missing), "country"
end

# -------------------------------------------------------------------------------------------------- run
println("read the floodplains")
floodplains = CSV.read(FLOODPLAIN_TABLE, DataFrame; select = ["fpid", "id_gadm1", "countryid", "longitude", "latitude", "coast_length"], stringtype = String)
wetlands = unique(CSV.read(WETLAND_TABLE, DataFrame; select = ["fpid", "saltmarshes_area", "mangroves_area"]), :fpid)
units = innerjoin(floodplains, wetlands, on = :fpid)
units = units[(units.saltmarshes_area .> 0) .| (units.mangroves_area .> 0), :]
any(ismissing, units.longitude) && error("a floodplain with saltmarsh or mangrove has no midpoint")
sort!(units, :fpid)
units.wetland_km2 = units.saltmarshes_area .+ units.mangroves_area
println("  $(nrow(units)) floodplains with saltmarsh or mangrove")

country_table = CSV.read(COUNTRY_VALUES, DataFrame; stringtype = String)
country_value = Dict(country_table.iso3 .=> country_table.gdp_pc_country)

# neighbouring floodplains read the same parts of the grids: keep them in memory (megabytes)
ArchGDAL.setconfigoption("GDAL_CACHEMAX", "512")

println("GDP per capita")
gdp = ArchGDAL.read(GDP_GRID) do dataset
  grid = Grid(dataset)
  [gdp_per_capita(grid, row.longitude, row.latitude, row.countryid, country_value) for row in eachrow(units)]
end
units.gdp_pc = first.(gdp)
units.gdp_pc_source = last.(gdp)

println("people within $(round(Int, POPULATION_RADIUS_KM)) km")
units.pop_50km = zeros(nrow(units))
ArchGDAL.read(POPULATION_GRID) do dataset
  grid = Grid(dataset)
  for (i, row) in enumerate(eachrow(units))
    units.pop_50km[i] = sum(cells_within(grid, row.longitude, row.latitude, POPULATION_RADIUS_KM); init = 0.0)
    i % 1000 == 0 && (println("  $i of $(nrow(units))"); flush(stdout))
  end
end

# the logarithms the value function is fitted on, and whether the floodplain has all it needs
units.ln_pop_50km = log1p.(units.pop_50km)
units.ln_gdp_pc = [ismissing(value) ? missing : log(value) for value in units.gdp_pc]
units.predictable = [ismissing(value) ? "FALSE" : "TRUE" for value in units.gdp_pc]

mkpath(dirname(OUTPUT))
CSV.write(OUTPUT, units[:, ["fpid", "id_gadm1", "countryid", "longitude", "latitude", "coast_length", "saltmarshes_area", "mangroves_area", "wetland_km2",
                            "pop_50km", "ln_pop_50km", "gdp_pc", "ln_gdp_pc", "gdp_pc_source", "predictable"]])
println("written: $OUTPUT ($(nrow(units)) floodplains)")
println("  GDP per capita from: ", join(["$source $(count(==(source), units.gdp_pc_source))" for source in unique(units.gdp_pc_source)], ", "))
println("  without GDP per capita (country not in the country table): $(count(ismissing, units.gdp_pc))")
println("  without people within $(round(Int, POPULATION_RADIUS_KM)) km: $(count(==(0), units.pop_50km))")

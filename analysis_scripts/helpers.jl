# Shared definitions for the ERL paper analysis.
# Load from any analysis script with `include("helpers.jl")`.

using CSV, DataFrames, Statistics, CairoMakie

# -----------------------------------------------------------------------------
# Figure style
#
# One colour per service, applied consistently in every figure and legend:
#   flood protection = blue, blue carbon = green, recreation = orange.
# Hues come from the Okabe-Ito qualitative palette, which is colour-blind safe.
# The sequential map scales are the matching ColorBrewer ramps, also
# colour-blind safe, truncated at the pale end so that low-value countries stay
# visible against the white country borders.
# -----------------------------------------------------------------------------

const SERVICE_COLOR = Dict(
    :ad  => "#0072B2",   # blue         flood protection (avoided damage)
    :rc  => "#56B4E9",   # sky blue     flood protection (replacement cost)
    :bc  => "#009E73",   # bluish green blue carbon
    :rec => "#E69F00",   # orange       recreation
)

const SERVICE_CMAP_BASE = Dict(
    :ad => :Blues, :rc => :Blues, :bc => :Greens, :rec => :Oranges,
)

"""
    service_colormap(key; lo=0.18)

Sequential colour-blind-safe ramp for a service, truncated at the pale end.
"""
function service_colormap(key::Symbol; lo::Real = 0.18)
    cols = Makie.to_colormap(get(SERVICE_CMAP_BASE, key, :viridis))
    return cols[max(1, round(Int, lo * length(cols))):end]
end

"Font size for maps, which are reproduced at a smaller scale than the charts."
const MAP_FONTSIZE = 30

set_theme!(Theme(
    fontsize = 22,
    Axis     = (titlesize = 24, xlabelsize = 22, ylabelsize = 22,
                xticklabelsize = 20, yticklabelsize = 20),
    Colorbar = (labelsize = 22, ticklabelsize = 20),
    Legend   = (labelsize = 22, titlesize = 22),
))

# -----------------------------------------------------------------------------
# Service definitions
#
# Each Service maps to a (central, low, high) triple of column names in the
# country/global CSV. The low/high columns capture the service's own
# methodological sensitivity axis — attenuation rate for AD/RC, SCC for blue
# carbon, 90% prediction interval for recreation.
# -----------------------------------------------------------------------------

struct Service
    key::Symbol            # short identifier used for filenames
    label::String          # human-readable name (table rows, figure titles)
    central::Symbol        # central-estimate column
    low::Symbol            # low end of methodological sensitivity
    high::Symbol           # high end of methodological sensitivity
    axis::String           # description of the sensitivity axis
end

const SERVICES = [
    Service(:ad,  "Flood protection (AD)",
            :expected_annual_damages_avoided_med,
            :expected_annual_damages_avoided_low,
            :expected_annual_damages_avoided_high,
            "wetland attenuation rate"),
    Service(:rc,  "Flood protection (RC)",
            :RC_med, :RC_low, :RC_high,
            "wetland attenuation rate"),
    Service(:bc,  "Blue carbon",
            :bc_scc_mean, :blue_carbon_benefit, :bc_scc_high,
            "social cost of carbon"),
    Service(:rec, "Recreation",
            :ecotourism_benefit,
            :ecotourism_benefit_lower,
            :ecotourism_benefit_upper,
            "90% prediction interval"),
]

# Human-readable labels for RCP codes as they appear in the CSV (strings).
const RCP_LABELS = Dict(
    126 => "SSP1–2.6",
    245 => "SSP2–4.5",
    585 => "SSP5–8.5",
)

# Human-readable labels for wetland (accommodation) scenarios.
const WETLAND_LABELS = Dict(
    "low"    => "Low accom.",
    "medium" => "Medium accom.",
    "high"   => "High accom.",
)

# -----------------------------------------------------------------------------
# Main-text scenario scope
#
# Main text restricts to:
#   - median SLR quantile (0.5)
#   - single adaptation policy ("Constant flood protection standards")
#   - migration = true  (exclude the migration-off runs)
#   - all three RCPs × all three wetland (accommodation) scenarios
# -----------------------------------------------------------------------------

const MAIN_TEXT_QUANTILE   = 0.5
const MAIN_TEXT_ADAPTATION = "Constant flood protection standards"
const MAIN_TEXT_MIGRATION  = true

"""
    filter_main_text(df; year=nothing)

Restrict to the main-text scenario scope (median SLR, one adaptation policy,
migration = true). If `year` is given, also restrict to that single timestep.
"""
function filter_main_text(df::DataFrame; year::Union{Nothing,Int}=nothing)
    out = filter(:quantile   => ==(MAIN_TEXT_QUANTILE),   df)
    out = filter(:adaptation => ==(MAIN_TEXT_ADAPTATION), out)
    out = filter(:migration  => ==(MAIN_TEXT_MIGRATION),  out)
    isnothing(year) || (out = filter(:time => ==(year), out))
    return out
end

# -----------------------------------------------------------------------------
# File constants — verified against the run script's collect_data call
# -----------------------------------------------------------------------------

"Country identifier column: from collect_data(..., ['locationid', ...])"
const COUNTRY_COL = :locationid

"""
Reference scenario for the §3.2 headline present-day numbers.
RCP is stored as a String in the CSV ("126", "245", "585") because the run
script passes rcp as a string through the scenario tuple.
"""
const REF_RCP     = 245      # SSP2–4.5  (Int64, matches CSV storage type)
const REF_WETLAND = "medium"   # central accommodation scenario

# -----------------------------------------------------------------------------
# Small utilities
# -----------------------------------------------------------------------------

to_billion(x) = x / 1e9
to_million(x) = x / 1e6

"Descending rank vector (1 = largest). Ties broken by encounter order."
function rank_desc(v::AbstractVector)
    p = sortperm(collect(v); rev = true)
    r = similar(p)
    for (i, idx) in enumerate(p)
        r[idx] = i
    end
    return r
end

"""
Model output lives in material/data/, outside the code tree, so that the large
files can be archived on Zenodo separately from the repository.
"""
const DATA_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "model_output"))

"Figures, tables and numerical exports. Only scripts live in the code tree."
const OUTPUT_DIR = normpath(joinpath(@__DIR__, "..", "..", "data", "outputs", "analysis"))

function load_data(name)
    path = joinpath(DATA_DIR, name)
    isfile(path) || error("missing input: $path\n  see README, section Data")
    return CSV.read(path, DataFrame)
end

"""
    safe_value(v)

Coerce missing/NaN to 0.0. Used in pointwise summations where a single bad
row should not poison the aggregate.
"""
safe_value(v) = (ismissing(v) || isnan(v)) ? 0.0 : Float64(v)

"""
    interp_yearly(years, values) -> (yrs, vals)

Linear interpolation from a sparse (e.g., 5-year) time series to yearly
resolution. Endpoints are held constant outside the input range.
The model reports annual values at 5-year steps; the value at year T
represents the annual rate for the period ending T. Interpolating between
points produces smooth visual trajectories without altering the underlying
annual quantities.
"""
function interp_yearly(years::AbstractVector{<:Integer}, values::AbstractVector{<:Real})
    @assert length(years) == length(values)
    @assert issorted(years)
    yrs_out  = collect(minimum(years):maximum(years))
    vals_out = Float64[]
    for y in yrs_out
        if y ≤ years[1]
            push!(vals_out, values[1])
        elseif y ≥ years[end]
            push!(vals_out, values[end])
        else
            idx = searchsortedfirst(years, y)
            y1, y2 = years[idx-1], years[idx]
            v1, v2 = values[idx-1], values[idx]
            t = (y - y1) / (y2 - y1)
            push!(vals_out, v1 + t * (v2 - v1))
        end
    end
    return yrs_out, vals_out
end

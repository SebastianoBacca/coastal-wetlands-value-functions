# Shared definitions for the ERL paper analysis.
# Load from any analysis script with `include("helpers.jl")`.

using CSV, DataFrames, Statistics, CairoMakie

# -----------------------------------------------------------------------------
# Figure style: one colour per service (Okabe-Ito) and matching sequential ramps for the maps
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
Sequential colour ramp of a service, truncated at the pale end.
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
# Service definitions: (central, low, high) column names of each service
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
# Main-text scenario scope: median sea level, constant protection standards, migration on
# -----------------------------------------------------------------------------

const MAIN_TEXT_QUANTILE   = 0.5
const MAIN_TEXT_ADAPTATION = "Constant flood protection standards"
const MAIN_TEXT_MIGRATION  = true

"""
Restrict to the main-text scenario scope and, if `year` is given, to that time step.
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
Reference scenario. RCP is stored as a String in the CSV.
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

"""
Annual real growth of the social cost of carbon after 2020. The model output holds blue carbon at
constant 2020 prices; `load_data` applies `(1 + SCC_GROWTH)^(time - 2020)`.
"""
const SCC_GROWTH = 0.02

"Blue-carbon value fields of the country file (all carbon-price levels and bounds)."
is_blue_carbon_field(col) = occursin("bc_scc", col) || occursin("blue_carbon", col)

function load_data(name)
    path = joinpath(DATA_DIR, name)
    isfile(path) || error("missing input: $path\n  see README, section Data")
    df = CSV.read(path, DataFrame)
    for col in names(df)
        is_blue_carbon_field(col) || continue
        df[!, col] = df[!, col] .* (1 + SCC_GROWTH) .^ (df.time .- 2020)
    end
    return df
end

"""
Coerce missing/NaN to 0.0.
"""
safe_value(v) = (ismissing(v) || isnan(v)) ? 0.0 : Float64(v)

"""
Linear interpolation of a five-year series to yearly resolution.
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

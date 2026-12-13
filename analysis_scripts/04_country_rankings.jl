# Country rankings: top countries per service, rank concordance across services and the share of
# value that moves between countries from 2020 to the cumulative account.

include("helpers.jl")
using CairoMakie

let
    df = load_data("country_2020PPP.csv")
    df = filter_main_text(df; year = 2020)
    df = filter([:rcp, :wetland_scenario] =>
                (r, w) -> r == REF_RCP && w == REF_WETLAND, df)

    # Country-level value per service.
    service_frames = [begin
        g = combine(groupby(df, COUNTRY_COL), s.central => sum => s.key)
        rename!(g, COUNTRY_COL => :country)
        g
    end for s in SERVICES]

    country_values = service_frames[1]
    for g in service_frames[2:end]
        country_values = leftjoin(country_values, g; on = :country)
    end
    for s in SERVICES
        country_values[!, s.key] = coalesce.(country_values[!, s.key], 0.0)
    end

    outdir = OUTPUT_DIR; mkpath(outdir)

    # ---- Top-15 per service ------------------------------------------------
    top_n = 15
    top_tables = DataFrame[]
    for s in SERVICES
        sorted = sort(country_values, s.key; rev = true)
        top = first(sorted[:, [:country, s.key]], top_n)
        rename!(top, s.key => :value_USD)
        top.service .= String(s.key)
        top.rank     = 1:nrow(top)
        push!(top_tables, top[:, [:service, :rank, :country, :value_USD]])
    end
    CSV.write(joinpath(outdir, "top_countries_by_service.csv"), vcat(top_tables...))

    # ---- Pairwise rank-concordance -----------------------------------------
    service_keys = [s.key for s in SERVICES]
    n_svc        = length(service_keys)

    ranks = DataFrame(country = country_values.country)
    for k in service_keys
        ranks[!, k] = rank_desc(country_values[!, k])
    end

    cor_mat = zeros(n_svc, n_svc)
    for i in 1:n_svc, j in 1:n_svc
        cor_mat[i, j] = cor(ranks[!, service_keys[i]], ranks[!, service_keys[j]])
    end

    fig = Figure(size = (1000, 950))
    N   = nrow(ranks)
    for i in 1:n_svc, j in 1:n_svc
        # Service names appear only in the diagonal panels, so the outer axis
        # labels are left blank to avoid repeating them around the matrix.
        ax = Axis(fig[i, j])
        if i == j
            text!(ax, 0.5, 0.5;
                  text = SERVICES[i].label, align = (:center, :center),
                  space = :relative, fontsize = 20)
            hidedecorations!(ax)
        else
            scatter!(ax, ranks[!, service_keys[j]], ranks[!, service_keys[i]];
                     markersize = 4, color = (:steelblue, 0.6))
            lines!(ax, [1, N], [1, N]; linestyle = :dash, color = :grey50)
            text!(ax, 5, N;
                  text = "ρ = $(round(cor_mat[i, j]; digits = 2))",
                  fontsize = 18, align = (:left, :top))
        end
    end
    save(joinpath(outdir, "country_rank_concordance.pdf"), fig; px_per_unit = 3)

    # ---- Discordance -------------------------------------------------------
    rank_mat = Matrix(ranks[:, service_keys])
    gap      = vec(maximum(rank_mat; dims = 2) .- minimum(rank_mat; dims = 2))
    discord  = copy(ranks)
    discord.rank_gap = gap
    sort!(discord, :rank_gap; rev = true)
    CSV.write(joinpath(outdir, "rank_discordance.csv"), discord)

    println("Wrote results/{top_countries_by_service.csv, " *
            "country_rank_concordance.pdf, rank_discordance.csv}")
    println()
    println("Top-10 most discordant countries (largest rank gap across services):")
    show(first(discord, 10); allcols = true)
    println()

    # ---- Shift of country shares, 2020 to the cumulative account -----------
    # Share of a service's value that moves between countries: half the sum of
    # the absolute changes in country shares (reference scenario, flows only).
    all_years = filter_main_text(load_data("country_2020PPP.csv"))
    all_years = filter([:rcp, :wetland_scenario] =>
                       (r, w) -> r == REF_RCP && w == REF_WETLAND, all_years)
    sort!(all_years, [COUNTRY_COL, :time])
    trapezoid(years, values) = sum(diff(years) .* (values[1:end-1] .+ values[2:end]) ./ 2)

    shift_tables = DataFrame[]
    for s in filter(s -> s.key != :rc, SERVICES)
        by_country = combine(groupby(all_years, COUNTRY_COL)) do g
            values = safe_value.(g[!, s.central])
            (value_2020 = values[1], value_cumulative = trapezoid(Float64.(g.time), values))
        end
        rename!(by_country, COUNTRY_COL => :country)
        by_country.share_2020_percent = 100 .* by_country.value_2020 ./ sum(by_country.value_2020)
        by_country.share_cumulative_percent = 100 .* by_country.value_cumulative ./ sum(by_country.value_cumulative)
        by_country.service .= String(s.key)
        by_country.service_shift_percent .= sum(abs.(by_country.share_cumulative_percent .-
                                                    by_country.share_2020_percent)) / 2
        push!(shift_tables, by_country[:, [:service, :country, :share_2020_percent,
                                           :share_cumulative_percent, :service_shift_percent]])
        println("Value moving between countries, $(s.label): ",
                round(by_country.service_shift_percent[1]; digits = 1), "%")
    end
    CSV.write(joinpath(outdir, "country_share_shift.csv"), vcat(shift_tables...))
    println("Wrote results/country_share_shift.csv")
end

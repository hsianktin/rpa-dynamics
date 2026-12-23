# Multi-histone occupancy, log and linear time
# Reads: none. Writes: figs/multi_histone2.pdf and results/binding_simulation.csv.
#

using DifferentialEquations
using Parameters
using CSV
using DataFrames

@with_kw struct ModelParams
    m::Int = 3
    a::Int = 2
    k₊::Float64 = 1.0
    k₋::Float64 = 0.1
    kₐ::Float64 = 0.5
    tspan::Tuple{Float64, Float64} = (0.0, 10.0)
    dt::Float64 = 0.1
    init_state::Vector{Float64} = zeros(length(generate_indices(m)))
end

function generate_indices(m)
    [(l, r) for l in 0:m, r in 0:m if l + r < m]
end

function rho_index_map(m)
    indices = generate_indices(m)
    Dict(idx => i for (i, idx) in enumerate(indices)), indices
end

function binding_ode!(dρ, ρ, p, t)
    @unpack m, a, k₊, k₋, kₐ = p
    map_rho, inv_map = rho_index_map(m)

    ρ_mat = Dict(inv_map[i] => ρ[i] for i in 1:length(ρ))

    num = sum(ρ_mat[(l, r)] for (l, r) in inv_map)
    vac = 1 - sum(a * (m - l - r) * ρ_mat[(l, r)] for (l, r) in inv_map)
    η = vac / (vac + num)  # effective vacancy
    for i in eachindex(ρ)
        l, r = inv_map[i]
        total = l + r
        d = 0.0

        if total == m - 1
            d += kₐ * η^(a - 1) * vac 
            d -= k₋ * ρ_mat[(l, r)]
            for (dl, dr) in [(-1, 0), (0, -1)] # opening (k₋)
                if haskey(ρ_mat, (l + dl, r + dr))
                    d += k₋ * ρ_mat[(l + dl, r + dr)]
                    d -= k₊ * η^a * ρ_mat[(l, r)] # reverse closing (k₊)
                end
            end

        elseif (l, r) == (0, 0)
            d -= 2k₋ * ρ_mat[(l, r)]
            for (dl, dr) in [(1, 0), (0, 1)] # closing (k₊)
                if haskey(ρ_mat, (l + dl, r + dr))
                    d += k₊ * η^a * ρ_mat[(l + dl, r + dr)]
                end
            end

        elseif 0 < total < m - 1
            for (dl, dr) in [(-1, 0), (0, -1)] # opening (k₋)
                if haskey(ρ_mat, (l + dl, r + dr))
                    d += k₋ * ρ_mat[(l + dl, r + dr)]
                    d -= k₊ * η^a * ρ_mat[(l, r)] # reverse closing (k₊)
                end
            end
            for (dl, dr) in [(1, 0), (0, 1)] # closing (k₊)
                if haskey(ρ_mat, (l + dl, r + dr))
                    d += k₊ * η^a * ρ_mat[(l + dl, r + dr)]
                    d -= k₋ * ρ_mat[(l, r)]
                end
            end
        end

        dρ[i] = d
    end

    return nothing
end

function simulate_binding(;p=ModelParams())
    map_rho, inv_map = rho_index_map(p.m)
    ρ₀ = p.init_state === nothing ? zeros(length(inv_map)) : p.init_state

    prob = ODEProblem(binding_ode!, ρ₀, p.tspan, p)
    sol = solve(prob, Tsit5(), saveat=p.tspan[1]:p.dt:p.tspan[2], abstol=1e-12, reltol=1e-12)

    df = DataFrame(time=sol.t)
    for (i, (l, r)) in enumerate(inv_map)
        df[!, "ρ_$(l)_$(r)"] = sol[i, :]
    end

    mkpath(joinpath(@__DIR__,"..","..","results")); CSV.write(joinpath(@__DIR__,"..","..","results","binding_simulation.csv"), df)
    return df
end

# simulate_binding()

# A 0.01 output grid is sufficient for these smooth ODE trajectories while
# avoiding millions of unnecessary allocations during plotting.  Use the
# archived 0.001 grid and output base for the manuscript's multi_histone.pdf.
_dt = "--fig6-manuscript" in ARGS ? 0.001 : 0.01
_out = "--fig6-manuscript" in ARGS ? "figs/multi_histone" : "figs/multi_histone2"
p_multimerc = ModelParams(m=3, a=2, k₊=1.0, k₋=0.1, kₐ=0.5, tspan=(0.0, 100.0),dt=_dt)
p_monomeric = ModelParams(m=1, a=6, k₊=1.0, k₋=1.0 * 0.1^3 * 3, kₐ=0.5, tspan=(0.0, 100.0),dt=_dt)
p_monomer = ModelParams(m=1, a=2, k₊=1.0, k₋=0.1, kₐ=0.5, tspan=(0.0, 100.0),dt=_dt)
df_multimerc = simulate_binding(p=p_multimerc)
df_monomeric = simulate_binding(p=p_monomeric)
df_monomer = simulate_binding(p=p_monomer)

# plot the occupancy
using PGFPlotsX
axis1 = @pgf Axis({
    width = "2.5in",
    height = "2.5in",
    xlabel = "\\large time",
    ylabel = "\\large coverage",
    legend_pos = "south east",
    legend_style = "{draw=none, fill=none}",
    legend_cell_align = "left",
    xmode = "log",
    ymax = 1.1,
    ymin = -0.1,
},
    Plot({color="blue",no_marks},Coordinates(df_multimerc[!, :time][2:end], 
        (
            [sum([
                (p_multimerc.m - l - r) * p_multimerc.a * df_multimerc[i, Symbol("ρ_$(l)_$(r)")] 
                for (l, r) in generate_indices(p_multimerc.m) 
            ]) for i in 1:nrow(df_multimerc)][2:end]
        )
    )
    ),
    Plot({color="black",no_marks},Coordinates(df_monomeric[!, :time][2:end], 
        (
            [sum([
                (p_monomeric.m - l - r) * p_monomeric.a * df_monomeric[i, Symbol("ρ_$(l)_$(r)")] 
                for (l, r) in generate_indices(p_monomeric.m) 
            ]) for i in 1:nrow(df_monomeric)][2:end]
        )
    )
    ),
    Plot({color="green",no_marks},Coordinates(df_monomer[!, :time][2:end], 
        (
            [sum([
                (p_monomer.m - l - r) * p_monomer.a * df_monomer[i, Symbol("ρ_$(l)_$(r)")] 
                for (l, r) in generate_indices(p_monomer.m) 
            ]) for i in 1:nrow(df_monomer)][2:end]
        )
    )),
    Legend(["multimeric", "monomeric", "monomer"]),
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(a)};"
)


# retrieve the last vector of each df as the new init_state
p_multimerc_off = ModelParams(
    m = p_multimerc.m,
    a = p_multimerc.a,
    k₊ = p_multimerc.k₊,
    k₋ = p_multimerc.k₋,
    kₐ = 0.0,
    init_state = df_multimerc[end, 2:end] |> Vector{Float64},
    tspan = (0,200),
    dt = 0.1
)
p_monomeric_off = ModelParams(
    m = p_monomeric.m,
    a = p_monomeric.a,
    k₊ = p_monomeric.k₊,
    k₋ = p_monomeric.k₋,
    kₐ = 0.0,
    init_state = df_monomeric[end, 2:end] |> Vector{Float64},
    tspan = (0,200),
    dt = 0.1
)
p_monomer_off = ModelParams(
    m = p_monomer.m,
    a = p_monomer.a,
    k₊ = p_monomer.k₊,
    k₋ = p_monomer.k₋,
    kₐ = 0.0,
    init_state = df_monomer[end, 2:end] |> Vector{Float64},
    tspan = (0,200),
    dt = 0.1
)

# simulate again
df_multimerc_off = simulate_binding(p=p_multimerc_off)
df_monomeric_off = simulate_binding(p=p_monomeric_off)
df_monomer_off = simulate_binding(p=p_monomer_off)

# plot again
axis2 = @pgf Axis({
    width = "2.5in",
    height = "2.5in",
    xlabel = "\\large time",
    ylabel = "\\large coverage",
    legend_pos = "north west",
    ymax = 1.1,
    ymin = -0.1,
    legend_cell_align = "left",
    # xmode = "log",
    # ymode = "log",
},
    Plot({color="blue",no_marks},Coordinates(df_multimerc_off[!, :time][2:end], 
        (
            [sum([
                (p_multimerc.m - l - r) * p_multimerc.a * df_multimerc_off[i, Symbol("ρ_$(l)_$(r)")] 
                for (l, r) in generate_indices(p_multimerc.m) 
            ]) for i in 1:nrow(df_multimerc_off)][2:end]
        )
    )),
    Plot({color="black",no_marks},Coordinates(df_monomeric_off[!, :time][2:end], 
        (
            [sum([
                (p_monomeric.m - l - r) * p_monomeric.a * df_monomeric_off[i, Symbol("ρ_$(l)_$(r)")] 
                for (l, r) in generate_indices(p_monomeric.m) 
            ]) for i in 1:nrow(df_monomeric_off)][2:end]
        )
    )
    ),
    Plot({color="green",no_marks},Coordinates(df_monomer_off[!, :time][2:end], 
        (
            [sum([
                (p_monomer.m - l - r) * p_monomer.a * df_monomer_off[i, Symbol("ρ_$(l)_$(r)")] 
                for (l, r) in generate_indices(p_monomer.m) 
            ]) for i in 1:nrow(df_monomer_off)][2:end]
        )
    )),
    # Legend(["multimeric", "monomeric", "monomer"]),
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(b)};"
)

# save the figure
axis2["ylabel"] = ""
axis2["yticklabel"] = "\\empty"
gp = @pgf GroupPlot({
    group_style = "{group size=2 by 1, horizontal sep=.1in}",
},
axis1,
axis2)

pgfsave(_out * ".pdf", gp)
pgfsave(_out * ".tex", gp)
gp

# Facilitated exchange with a duty-cycle switch
# Reads: none. Writes: figures/facilitated_exchange.pdf.
#
using DifferentialEquations
using Parameters
using CSV
using DataFrames

# Define parameters for two types of proteins
@with_kw struct TwoTypeParams
    m1::Int = 3       # Type 1: multimer size
    a1::Int = 2       # Footprint per monomer
    k₊1::Float64 = 1.0
    k₋1::Float64 = 0.1
    kₐ1::Float64 = 0.5
    
    m2::Int = 3       # Type 2: multimer size
    a2::Int = 2
    k₊2::Float64 = 1.0
    k₋2::Float64 = 0.1
    kₐ2::Float64 = 0.5
    
    tspan::Tuple{Float64, Float64} = (0.0, 10.0)
    dt::Float64 = 0.1
    init_state1::Vector{Float64} = zeros(generate_indices_num(m1))
    init_state2::Vector{Float64} = zeros(generate_indices_num(m2))
end

# Generate indices for (l,r) states
generate_indices(m) = [(l, r) for l in 0:m for r in 0:m if l + r < m]
generate_indices_num(m) = length(generate_indices(m))

# Helper function to compute derivatives for each type
function compute_derivative!(dρ, ρ, indices, m, a, k₊, k₋, kₐ, η, vac)
    state_map = Dict((l, r) => i for (i, (l, r)) in enumerate(indices))
    
    for (i, (l, r)) in enumerate(indices)
        total = l + r
        d = 0.0
        
        if total == m - 1  # Binding edge
            d += kₐ * η^(a-1) * vac
            d -= k₋ * ρ[i]
            
            # Contributions from (l-1, r) and (l, r-1)
            for (dl, dr) in [(-1, 0), (0, -1)]
                nl, nr = l + dl, r + dr
                if nl ≥ 0 && nr ≥ 0 && (nl + nr) < m
                    j = get(state_map, (nl, nr), 0) # Get index of (nl, nr) state, default to 0
                    if j > 0
                        d += k₋ * ρ[j]
                        d -= k₊ * η^a * ρ[i]
                    end
                end
            end
            
        elseif (l, r) == (0, 0)  # Fully bound
            for (dl, dr) in [(1, 0), (0, 1)]
                j = get(state_map, (dl, dr), 0)
                if j > 0
                    d += k₊ * η^a * ρ[j]
                    d -= k₋ * ρ[i]
                end
            end
            
        else  # Intermediate states
            # Unbinding transitions
            for (dl, dr) in [(-1, 0), (0, -1)]
                nl, nr = l + dl, r + dr
                if nl ≥ 0 && nr ≥ 0 && (nl + nr) < m
                    j = get(state_map, (nl, nr), 0)
                    if j > 0
                        d += k₋ * ρ[j]
                        d -= k₊ * η^a * ρ[i]
                    end
                end
            end
            
            # Binding transitions
            for (dl, dr) in [(1, 0), (0, 1)]
                nl, nr = l + dl, r + dr
                if (nl + nr) < m
                    j = get(state_map, (nl, nr), 0)
                    if j > 0
                        d += k₊ * η^a * ρ[j]
                        d -= k₋ * ρ[i]
                    end
                end
            end
        end
        
        dρ[i] = d
    end
end

# ODE function for two types
function two_type_ode!(dρ, ρ, p, t)
    @unpack m1, a1, k₊1, k₋1, kₐ1, m2, a2, k₊2, k₋2, kₐ2 = p
    
    indices1 = generate_indices(m1)
    indices2 = generate_indices(m2)
    n1 = length(indices1)
    ρ1 = @view ρ[1:n1]
    ρ2 = @view ρ[n1+1:end]
    
    # Calculate total occupied DNA sites
    covered1 = sum(a1*(m1 - l - r) * ρ1[i] for (i, (l, r)) in enumerate(indices1))
    covered2 = sum(a2*(m2 - l - r) * ρ2[i] for (i, (l, r)) in enumerate(indices2))
    vac = 1.0 - (covered1 + covered2)
    sum_rho = sum(ρ1) + sum(ρ2)
    η = sum_rho > 0 ? vac / (vac + sum_rho) : 1.0
    
    # Compute derivatives for each type
    compute_derivative!(@view(dρ[1:n1]), ρ1, indices1, m1, a1, k₊1, k₋1, kₐ1, η, vac)
    compute_derivative!(@view(dρ[n1+1:end]), ρ2, indices2, m2, a2, k₊2, k₋2, kₐ2, η, vac)
end

# Simulation function
function simulate_two_stage(;p::TwoTypeParams, tspan2=p.tspan::Tuple{Float64, Float64})
    # Stage 1: Type 1 only
    p1 = TwoTypeParams(
        m1 = p.m1,
        a1 = p.a1,
        k₊1 = p.k₊1,
        k₋1 = p.k₋1,
        kₐ1 = p.kₐ1,
        init_state1 = p.init_state1,
        m2 = p.m2,
        a2 = p.a2,
        k₊2 = p.k₊2,
        k₋2 = p.k₋2,
        kₐ2 = 0.0,
        init_state2 = p.init_state2,
        tspan = p.tspan,
        dt = p.dt,
    )
    prob1 = ODEProblem(two_type_ode!, vcat(p1.init_state1, p1.init_state2), p1.tspan, p1)
    sol1 = solve(prob1, Tsit5(), saveat=p1.dt)
    
    # Stage 2: Turn off Type 1 binding, enable Type 2
    ρ_final1 = sol1[end][1:generate_indices_num(p1.m1)]
    # `tspan2` is specified relative to the end of stage 1 (the callers
    # below pass (0, 200)).  Convert it to the absolute time axis used by
    # the concatenated trajectory; the previous code added p.tspan[2] to
    # an already absolute interval, shifting stage 2 by an extra 20 units.
    stage1_end = p.tspan[2]
    tspan2_abs = (stage1_end + tspan2[1], stage1_end + tspan2[2])
    p2 = TwoTypeParams(
        m1 = p.m1,
        a1 = p.a1,
        k₊1 = p.k₊1,
        k₋1 = p.k₋1,
        kₐ1 = 0.0,
        init_state1=ρ_final1,
        m2 = p.m2,
        a2 = p.a2,
        k₊2 = p.k₊2,
        k₋2 = p.k₋2,
        kₐ2 = p.kₐ2,
        init_state2 = p.init_state2,
        tspan = tspan2_abs,
        dt = p.dt,
    )
    prob2 = ODEProblem(two_type_ode!, vcat(p2.init_state1, p2.init_state2), p2.tspan, p2)
    sol2 = solve(prob2, Tsit5(), saveat=p2.dt)
    
    # Process results
    process_results(sol1, sol2, p1.m1, p1.a1, p2.m2, p2.a2)
end

function process_results(sol1, sol2, m1, a1, m2, a2)
    # Calculate coverage for each type
    indices1 = generate_indices(m1)
    indices2 = generate_indices(m2)
    
    df1 = DataFrame()
    df1[!, :time] = sol1.t
    df1[!, :coverage1] = [sum(a1*(m1 - l - r) * sol1.u[i][j] for (j, (l, r)) in enumerate(indices1)) for i in 1:length(sol1)]
    df1[!, :coverage2] = [sum(a2*(m2 - l - r) * sol1.u[i][j+length(indices1)] for (j, (l, r)) in enumerate(indices2)) for i in 1:length(sol1)]
    
    df2 = DataFrame()
    df2[!, :time] = sol2.t
    df2[!, :coverage1] = [sum(a1*(m1 - l - r) * sol2.u[i][j] for (j, (l, r)) in enumerate(indices1)) for i in 1:length(sol2)]
    df2[!, :coverage2] = [sum(a2*(m2 - l - r) * sol2.u[i][j+length(indices1)] for (j, (l, r)) in enumerate(indices2)) for i in 1:length(sol2)]
    
    # vertical concatenation
    # Avoid duplicating the boundary sample at the stage transition.
    df = vcat(df1, df2[2:end, :])
    return df
end

# Execute simulation
p = TwoTypeParams(
        m1 = 3,
        a1 = 2,
        k₊1 = 1.0,
        k₋1 = 0.1,
        kₐ1 = 0.5,
        init_state1 = zeros(generate_indices_num(3)),
        m2 = 3,
        a2 = 2,
        k₊2 = 0.0,
        k₋2 = 0.1,
        kₐ2 = 0.5,
        init_state2 = zeros(generate_indices_num(3)),
        tspan = (0.0, 20.0),
        dt = 0.1,
)
df = simulate_two_stage(
    p = p;
    tspan2 = (0.0, 200.0)
)

df_ref = simulate_two_stage(
    p = TwoTypeParams(
        m1 = 1,
        a1 =6,
        k₊1 = 1.0,
        k₋1 = 1 * 0.1^3 * 3,
        kₐ1 = 0.5,
        init_state1 = zeros(1),
        m2 = 1,
        a2 = 6,
        k₊2 = 0.0,
        k₋2 = 1 * 0.1^3 * 3,
        kₐ2 = 0.5,
        init_state2 = zeros(1),
        tspan = (0.0, 20.0),
        dt = 0.1,
    );
    tspan2 = (0.0, 200.0)
)

# plot the coverage
using PGFPlotsX

axis1 = @pgf Axis({
    width = "2.5in",
    height = "2.5in",
    xlabel = "\\large time",
    ylabel = "\\large coverage",
    legend_pos = "south east",
    legend_style = "{draw=none, fill=none, anchor=south east, at={(0.95,0.1)}}",
    legend_cell_align = "left",
    ymax = 1.1,
    ymin = -0.1,
    # xmode = "log",
    },
    Plot({
        color = "blue",
        no_marks,
        # only_marks,
        # "error bars/.cd", "y dir"="both", "y explicit"
    }, Coordinates(df.time, df.coverage1)),
    Plot({
        color = "red",
        no_marks,
        # only_marks,
        # "error bars/.cd", "y dir"="both", "y explicit"
    }, Coordinates(df.time, df.coverage2)),
    Plot({
        color = "black",
        dashed,
    }, Coordinates(df_ref.time, df_ref.coverage1)),
    Legend(["type 1", "type 2", "monomeric"]),
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,1) {(a)};",
)

# sort out the time t >= tspan[2] and coverage1
t_of_interest = df.time[df.time .>= 20.0]
coverage1_of_interest = df.coverage1[df.time .>= 20.0]

# theoretical expectation for the unbinding process
# η^(a1 - 1) * vac * kₐ = ρ * k₋1
# vac = 1 - (m a * ρ)
# η = vac / (vac + ρ) = (1 - (m a * ρ)) / (1 - ((m a - 1) * ρ) )
# assume ρ is known
ρ = coverage1_of_interest[1]/(p.m1 * p.a1)
η = (1 - (p.m1 * p.a1 * ρ)) / (1 - ((p.m1 * p.a1 - 1) * ρ))
# corrected binding rate k₊1
k̃₊1 = p.k₊1 * η^(p.a1)
kₒff1 = minimum([p.m1 * k̃₊1 * (p.k₋1/k̃₊1)^(p.m1), 2/p.m1 *p.k₋1])

# theoretical expectation for the binding process
coverage1_of_interest_expected = coverage1_of_interest[1] .* exp.(-kₒff1 * (t_of_interest .- 20.0))
push!(axis1, @pgf Plot({
    color = "blue",
    dashed,
    thick,
}, Coordinates(t_of_interest, coverage1_of_interest_expected)))
push!(axis1, LegendEntry("prediction"))

df_ref2 = simulate_two_stage(
    p = TwoTypeParams(
        m1 = 3,
        a1 = 2,
        k₊1 = 1.0,
        k₋1 = 0.1,
        kₐ1 = 0.5,
        init_state1 = zeros(generate_indices_num(3)),
        m2 = 1,
        a2 = 6,
        k₊2 = 0.0,
        k₋2 = 0.1 * 0.1^3 * 3,
        kₐ2 = 0.0,
        init_state2 = zeros(1),
        tspan = (0.0, 20.0),
        dt = 0.1,
    );
    tspan2 = (0.0, 200.0)
)

axis2 = @pgf Axis({
    width = "2.5in",
    height = "2.5in",
    xlabel = "\\large time",
    ylabel = "\\large coverage",
    legend_pos = "south east",
    ymax = 1.1,
    ymin = -0.1,
    legend_style = "{draw=none, fill=none, anchor=south east, at={(0.95,0.1)}}",
    legend_cell_align = "left",
    # xmode = "log",
    },
    Plot({
        color = "blue",
        no_marks,
        # only_marks,
        # "error bars/.cd", "y dir"="both", "y explicit"
    }, Coordinates(df_ref2.time, df_ref2.coverage1)),
    Plot({
        color = "purple",
        dashed,
        thick,
        # only_marks,
        # "error bars/.cd", "y dir"="both", "y explicit"
    }, Coordinates(df_ref2.time, df_ref2.coverage2)),
    Legend(["type 1", "blank buffer"]),
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,1) {(b)};",
)
# Interactive display is unavailable in non-GUI batch runs; the group plot
# is written below as PDF/TEX instead.

gp = @pgf PGFPlotsX.GroupPlot(
    {group_style = "{group size=2 by 1, horizontal sep=.1in}"},
    axis1,
    # axis2,
)
axis2["ylabel"] = ""
axis2["yticklabel"] = "\\empty"
push!(gp, axis2)

pgfsave("figures/facilitated_exchange.pdf", gp)
pgfsave("figures/facilitated_exchange.tex", gp)
gp

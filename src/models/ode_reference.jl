# Hydrodynamic ODE reference
# Reads: none. Writes: results/ode_ref/<case>.csv.
#
include(joinpath(@__DIR__, "..", "common.jl"))
using DifferentialEquations, Parameters, CSV, DataFrames, Printf
mkpath("results/ode_ref")

@with_kw struct TwoTypeParams
    m1::Int = 3; a1::Int = 2; k₊1::Float64 = 1.0; k₋1::Float64 = 0.1; kₐ1::Float64 = 0.5
    m2::Int = 3; a2::Int = 2; k₊2::Float64 = 1.0; k₋2::Float64 = 0.1; kₐ2::Float64 = 0.5
    tspan::Tuple{Float64,Float64} = (0.0, 10.0); dt::Float64 = 0.1
    init_state1::Vector{Float64} = Float64[]; init_state2::Vector{Float64} = Float64[]
end

generate_indices(m) = [(l, r) for l in 0:m, r in 0:m if l + r < m]
generate_indices_num(m) = length(generate_indices(m))

function compute_derivative!(dρ, ρ, indices, m, a, k₊, k₋, kₐ, η, vac)
    state_map = Dict((l, r) => i for (i, (l, r)) in enumerate(indices))
    for (i, (l, r)) in enumerate(indices)
        total = l + r
        d = 0.0
        if total == m - 1
            d += kₐ * η^(a-1) * vac
            d -= k₋ * ρ[i]
            for (dl, dr) in [(-1, 0), (0, -1)]
                nl, nr = l + dl, r + dr
                if nl ≥ 0 && nr ≥ 0 && (nl + nr) < m
                    j = get(state_map, (nl, nr), 0)
                    j > 0 && (d += k₋ * ρ[j] - k₊ * η^a * ρ[i])
                end
            end
        elseif (l, r) == (0, 0)
            d -= 2k₋ * ρ[i]
            for (dl, dr) in [(1, 0), (0, 1)]
                j = get(state_map, (dl, dr), 0)
                j > 0 && (d += k₊ * η^a * ρ[j])
            end
        else
            for (dl, dr) in [(-1, 0), (0, -1)]
                nl, nr = l + dl, r + dr
                if nl ≥ 0 && nr ≥ 0 && (nl + nr) < m
                    j = get(state_map, (nl, nr), 0)
                    j > 0 && (d += k₋ * ρ[j] - k₊ * η^a * ρ[i])
                end
            end
            for (dl, dr) in [(1, 0), (0, 1)]
                nl, nr = l + dl, r + dr
                if (nl + nr) < m
                    j = get(state_map, (nl, nr), 0)
                    j > 0 && (d += k₊ * η^a * ρ[j] - k₋ * ρ[i])
                end
            end
        end
        dρ[i] = d
    end
end

function two_type_ode!(dρ, ρ, p, t)
    @unpack m1, a1, k₊1, k₋1, kₐ1, m2, a2, k₊2, k₋2, kₐ2 = p
    indices1 = generate_indices(m1); indices2 = generate_indices(m2)
    n1 = length(indices1)
    ρ1 = @view ρ[1:n1]; ρ2 = @view ρ[n1+1:end]
    covered1 = sum(a1*(m1-l-r)*ρ1[j] for (j,(l,r)) in enumerate(indices1))
    covered2 = sum(a2*(m2-l-r)*ρ2[j] for (j,(l,r)) in enumerate(indices2))
    vac = 1.0 - (covered1 + covered2)
    sum_rho = sum(ρ1) + sum(ρ2)
    η = sum_rho > 0 ? vac / (vac + sum_rho) : 1.0
    compute_derivative!(@view(dρ[1:n1]), ρ1, indices1, m1, a1, k₊1, k₋1, kₐ1, η, vac)
    compute_derivative!(@view(dρ[n1+1:end]), ρ2, indices2, m2, a2, k₊2, k₋2, kₐ2, η, vac)
end

function solve_two_stage(p::TwoTypeParams; tspan2::Tuple{Float64,Float64})
    n1 = generate_indices_num(p.m1); n2 = generate_indices_num(p.m2)
    indices1 = generate_indices(p.m1); indices2 = generate_indices(p.m2)
    # stage 1: type2 binding off
    p1 = TwoTypeParams(p.m1, p.a1, p.k₊1, p.k₋1, p.kₐ1, p.m2, p.a2, p.k₊2, p.k₋2, 0.0, p.tspan, p.dt,
                       isempty(p.init_state1) ? zeros(n1) : p.init_state1,
                       isempty(p.init_state2) ? zeros(n2) : p.init_state2)
    r0 = vcat(p1.init_state1, p1.init_state2)
    prob1 = ODEProblem(two_type_ode!, r0, p1.tspan, p1)
    sol1 = solve(prob1, Tsit5(), saveat=p1.dt, abstol=1e-12, reltol=1e-12)
    # stage 2: type1 binding off, type2 on
    p2 = TwoTypeParams(p.m1, p.a1, p.k₊1, p.k₋1, 0.0, p.m2, p.a2, p.k₊2, p.k₋2, p.kₐ2,
                       tspan2, p.dt, sol1[end][1:n1], zeros(n2))
    prob2 = ODEProblem(two_type_ode!, vcat(p2.init_state1, p2.init_state2), p2.tspan, p2)
    sol2 = solve(prob2, Tsit5(), saveat=p2.dt, abstol=1e-12, reltol=1e-12)
    th1a = [sum(p.a1*(p.m1-l-r)*sol1.u[i][j] for (j,(l,r)) in enumerate(indices1)) for i in 1:length(sol1)]
    th2a = [sum(p.a2*(p.m2-l-r)*sol1.u[i][j+n1] for (j,(l,r)) in enumerate(indices2)) for i in 1:length(sol1)]
    th1b = [sum(p.a1*(p.m1-l-r)*sol2.u[i][j] for (j,(l,r)) in enumerate(indices1)) for i in 1:length(sol2)]
    th2b = [sum(p.a2*(p.m2-l-r)*sol2.u[i][j+n1] for (j,(l,r)) in enumerate(indices2)) for i in 1:length(sol2)]
    df = DataFrame(t=vcat(sol1.t, sol2.t[2:end]), theta1=vcat(th1a, th1b[2:end]), theta2=vcat(th2a, th2b[2:end]))
    return df
end


# ============ Fig 8b: full timeline (binding 0-100, dissociation 100-300) ============
function one_type_ode!(dρ, ρ, p, t)
    (m, a, k₊, k₋, kₐ) = p
    inv_map = generate_indices(m)
    n = length(inv_map)
    num = sum(ρ)
    cov = sum(a * (m - l - r) * ρ[j] for (j, (l, r)) in enumerate(inv_map))
    vac = 1.0 - cov
    η = vac / (vac + num)
    for i in 1:n
        l, r = inv_map[i]
        total = l + r
        d = 0.0
        if total == m - 1
            d += kₐ * η^(a-1) * vac - k₋ * ρ[i]
            for (dl, dr) in [(-1,0),(0,-1)]
                (l+dl, r+dr) in inv_map && (d += k₋ * ρ[findfirst(==((l+dl,r+dr)), inv_map)] - k₊ * η^a * ρ[i])
            end
        elseif (l, r) == (0, 0)
            d -= 2k₋ * ρ[i]
            for (dl, dr) in [(1,0),(0,1)]
                (dl, dr) in inv_map && (d += k₊ * η^a * ρ[findfirst(==((dl,dr)), inv_map)])
            end
        else
            for (dl, dr) in [(-1,0),(0,-1)]
                (l+dl, r+dr) in inv_map && (d += k₋ * ρ[findfirst(==((l+dl,r+dr)), inv_map)] - k₊ * η^a * ρ[i])
            end
            for (dl, dr) in [(1,0),(0,1)]
                (l+dl, r+dr) in inv_map && (d += k₊ * η^a * ρ[findfirst(==((l+dl,r+dr)), inv_map)] - k₋ * ρ[i])
            end
        end
        dρ[i] = d
    end
end

function solve1_full(m, a, k₊, k₋, kₐ1, kₐ2, tbind, ttot, dt)
    inv_map = generate_indices(m)
    # binding phase
    prob1 = ODEProblem(one_type_ode!, zeros(length(inv_map)), (0.0, tbind), (m, a, k₊, k₋, kₐ1))
    sol1 = solve(prob1, Tsit5(), saveat=0.0:dt:tbind, abstol=1e-12, reltol=1e-12)
    # dissociation phase from end of binding
    prob2 = ODEProblem(one_type_ode!, sol1[end], (tbind, ttot), (m, a, k₊, k₋, kₐ2))
    sol2 = solve(prob2, Tsit5(), saveat=tbind:dt:ttot, abstol=1e-12, reltol=1e-12)
    th = vcat([sum(a*(m-l-r)*sol1.u[i][j] for (j,(l,r)) in enumerate(inv_map)) for i in 1:length(sol1)],
              [sum(a*(m-l-r)*sol2.u[i][j] for (j,(l,r)) in enumerate(inv_map)) for i in 2:length(sol2)])
    t = vcat(sol1.t, sol2.t[2:end])
    return t, th
end

for (name, m, a, km) in [("trimer", 3, 2, 0.1), ("monomeric", 1, 6, 1.0*0.1^3*3), ("monomer", 1, 2, 0.1)]
    t, th = solve1_full(m, a, 1.0, km, 0.5, 0.0, 100.0, 300.0, 0.1)
    CSV.write("results/ode_ref/fig8b_$name.csv", DataFrame(t=t, theta1=th))
    println("fig8b_$name (full): first=$(round(th[1],digits=4)) @100=$(round(th[findlast(x->x<=100.0,t)],digits=4)) last=$(round(th[end],digits=4))")
end
# ---- Fig 9a: both trimers ----
p = TwoTypeParams(m1=3,a1=2,k₊1=1.0,k₋1=0.1,kₐ1=0.5,m2=3,a2=2,k₊2=1.0,k₋2=0.1,kₐ2=0.5,tspan=(0.,20.),dt=0.1)
df = solve_two_stage(p; tspan2=(20.,220.))
CSV.write("results/ode_ref/fig9a.csv", df)
println("fig9a last theta1=$(round(df.theta1[end],digits=4)) theta2=$(round(df.theta2[end],digits=4))")

# ---- Fig 9a_ref: effective monomers (m=1, a=6, km=0.003) ----
km = 1.0 * 0.1^3 * 3
p_ref = TwoTypeParams(m1=1,a1=6,k₊1=1.0,k₋1=km,kₐ1=0.5,m2=1,a2=6,k₊2=1.0,k₋2=km,kₐ2=0.5,tspan=(0.,20.),dt=0.1)
df_ref = solve_two_stage(p_ref; tspan2=(20.,220.))
CSV.write("results/ode_ref/fig9a_ref.csv", df_ref)
println("fig9a_ref last theta1=$(round(df_ref.theta1[end],digits=4)) theta2=$(round(df_ref.theta2[end],digits=4))")

# ---- Fig 9b: type1 trimer, type2 blank buffer ----
km2b = 0.1 * 0.1^3 * 3
p_b = TwoTypeParams(m1=3,a1=2,k₊1=1.0,k₋1=0.1,kₐ1=0.5,m2=1,a2=6,k₊2=1.0,k₋2=km2b,kₐ2=0.0,tspan=(0.,20.),dt=0.1)
df_b = solve_two_stage(p_b; tspan2=(20.,220.))
CSV.write("results/ode_ref/fig9b.csv", df_b)
println("fig9b last theta1=$(round(df_b.theta1[end],digits=4)) theta2=$(round(df_b.theta2[end],digits=4))")

CSV.write("results/ode_ref/fig9b_ref2.csv", df_b)
println("fig9b_ref2 = same as fig9b (blank buffer)")

println("ALL ODE REFS DONE")
# ODE reference for the fig8a conditions
# Reads: none. Writes: results/ode_ref/fig8a_*.csv.
#
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))
using DifferentialEquations, Parameters, CSV, DataFrames, Printf
include(joinpath(ROOT, "src", "models", "ode_reference.jl"))

# fig8a: binding only, t=0→100, using a grid that starts at 1e-3
# Use denser early grid: log-spaced from 1e-3 to 1, then linear 0.05 to 100
grid = vcat(10.0.^(-3.0:0.1:0.0), 0.05:0.05:100.0)

for (name, m, a, km) in [("trimer", 3, 2, 0.1), ("monomeric", 1, 6, 1.0*0.1^3*3), ("monomer", 1, 2, 0.1)]
    inv_map = generate_indices(m)
    prob = ODEProblem(one_type_ode!, zeros(length(inv_map)), (0.0, 100.0), (m, a, 1.0, km, 0.5))
    sol = solve(prob, Tsit5(), saveat=grid, abstol=1e-12, reltol=1e-12)
    th = [sum(a*(m-l-r)*sol.u[i][j] for (j,(l,r)) in enumerate(inv_map)) for i in 1:length(sol)]
    df = DataFrame(t=sol.t, theta1=th)
    CSV.write("results/ode_ref/fig8a_$name.csv", df)
    println("fig8a_$name: first t=$(sol.t[1]) last t=$(sol.t[end]) npts=$(length(sol.t))")
end
println("DONE")
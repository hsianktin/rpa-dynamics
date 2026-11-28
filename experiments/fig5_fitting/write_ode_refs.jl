# Write the hydrodynamic ODE references used by Figs. 8 and 9.
# Reads: none. Writes: results/ode_ref/<case>.csv.
#
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))
using DifferentialEquations, Parameters, CSV, DataFrames, Printf
include(joinpath(ROOT, "src", "models", "ode_reference.jl"))
cd(ROOT)
mkpath("results/ode_ref")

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
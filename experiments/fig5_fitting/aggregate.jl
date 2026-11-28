# Aggregate per-seed CSVs into mean and sd
# Reads: results/gillespie/<case>/seed_*.csv. Writes: aggregated.csv.
#
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))
using DataFrames, CSV, Printf, Statistics

OUT = "results/gillespie"
cases = ["fig8a_trimer", "fig8a_monomeric", "fig8a_monomer",
         "fig8b_trimer", "fig8b_monomeric", "fig8b_monomer",
         "fig9a", "fig9a_ref", "fig9b", "fig9b_ref2"]

for c in cases
    dir = "$OUT/$c"
    files = filter(f -> startswith(f, "seed_") && endswith(f, ".csv"), readdir(dir))
    length(files) == 0 && continue
    println("$c: $(length(files)) seeds")
    # read all CSVs, align by time
    dfs = [CSV.read("$dir/$f", DataFrame) for f in files]
    t = dfs[1].t
    n = length(t)
    th1 = zeros(n, length(files))
    th2 = zeros(n, length(files))
    for (j, df) in enumerate(dfs)
        th1[:, j] = df.theta1
        th2[:, j] = df.theta2
    end
    # mean and std
    m1 = mean(th1, dims=2)[:, 1]
    s1 = std(th1, dims=2)[:, 1]
    m2 = mean(th2, dims=2)[:, 1]
    s2 = std(th2, dims=2)[:, 1]
    # export
    outdf = DataFrame(t=t, theta1=m1, theta1_std=s1, theta2=m2, theta2_std=s2)
    CSV.write("$OUT/$c/aggregated.csv", outdf)
    println("  -> $c: theta1[last] = $(round(m1[end], digits=4)) ± $(round(s1[end], digits=4))")
end

println("\nDone. Aggregated CSVs in $OUT/*/aggregated.csv")
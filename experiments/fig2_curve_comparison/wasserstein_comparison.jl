using CSV, DataFrames
using ExactOptimalTransport
using PGFPlotsX
using LinearAlgebra
using Distances
using ExactOptimalTransport
using Tulip

"""
    wasserstein2_squared(X, Y)

Compute the squared 2-Wasserstein distance between two empirical distributions
represented by point clouds X (n₁×d) and Y (n₂×d).
"""
function W₂²(X::Matrix{<:Real}, Y::Matrix{<:Real})
    n₁, d₁ = size(X)
    n₂, d₂ = size(Y)
    @assert d₁ == d₂ "Dimensions must match"

    # Uniform weights
    μ = fill(1/n₁, n₁)
    ν = fill(1/n₂, n₂)

    # Cost matrix: pairwise squared Euclidean distances
    C = pairwise(SqEuclidean(), X', Y'; dims=2)

    # Compute the optimal transport cost
    W₂² = emd2(μ, ν, C, Tulip.Optimizer())

    return W₂²  # This is the squared 2-Wasserstein distance
end

function W₂²_array(X::Vector, Y::Vector)
    n₁ = length(X)
    n₂ = length(Y)

    # Ensure all vectors have the same dimension
    d = length(X[1])
    @assert all(length(x) == d for x in X) "All vectors in X must have the same dimension"
    @assert all(length(y) == d for y in Y) "All vectors in Y must have the same dimension"

    # Uniform weights
    μ = fill(1/n₁, n₁)
    ν = fill(1/n₂, n₂)

    # Cost matrix: pairwise squared Euclidean distances
    C = [sum((X[i] .- Y[j]).^2) for i in 1:n₁, j in 1:n₂]

    # Compute the optimal transport cost
    W₂² = emd2(μ, ν, C, Tulip.Optimizer())

    return W₂²  # This is the squared 2-Wasserstein distance
end

kinetic_simu_path = "data_simu/rsa_plot_landscape_reduced_control.csv.gz"
reduced_simu_path = "data_simu/reduced_markov_plot_landscape_reduced_test.csv.gz"
ode_simu_path = "data_simu/reduced_ode_plot_landscape_reduced_test.csv.gz"

kinetic_simulation = CSV.read(kinetic_simu_path,
                DataFrame)
reduced_simulation = CSV.read(reduced_simu_path,
                DataFrame)
ode_simulation = CSV.read(ode_simu_path,
                DataFrame)

# ode_simulation.v_close = parse.(Float64, ode_simulation.v_close)
# fix reduced_simulation
# iterate over rows
for row in 1:nrow(reduced_simulation)
    id = reduced_simulation.Id[row]
    if id == 0.0
        for col in 11:ncol(reduced_simulation)
            reduced_simulation[row, col] = reduced_simulation[row, col] 
        end
    elseif id == 1.0
        for col in 11:ncol(reduced_simulation)
            reduced_simulation[row, col] = reduced_simulation[row, col] 
        end
    end
end



# match the two dataframes according to :k_on, :k_off, :v_open, :v_close

# groupby :k_on, :k_off, :v_open, :v_close
kinetic_gdf = groupby(kinetic_simulation, [:k_on, :k_off, :v_open, :v_close])
reduced_gdf = groupby(reduced_simulation, [:k_on, :k_off, :v_open, :v_close])
ode_gdf = groupby(ode_simulation, [:k_on, :k_off, :v_open, :v_close])

# match the groups of kinetic_gdf and reduced_gdf with the same :k_on, :k_off, :v_open, :v_close

# Create a dictionary to map keys to groups in reduced_gdf
reduced_dict = Dict{Tuple, DataFrame}()
for group in reduced_gdf
    key = (group.k_on[1], group.k_off[1], group.v_open[1], group.v_close[1])
    reduced_dict[key] = group
end

ode_dict = Dict{Tuple, DataFrame}()
for group in ode_gdf
    key = (group.k_on[1], group.k_off[1], group.v_open[1], group.v_close[1])
    ode_dict[key] = group
end

# Iterate over groups in kinetic_gdf and find matching groups in reduced_gdf
matched_groups = []
for group in kinetic_gdf
    key = (group.k_on[1], group.k_off[1], group.v_open[1], group.v_close[1])
    if haskey(reduced_dict, key)
        push!(matched_groups, (group, reduced_dict[key]))
    end
end

matched_group_ode = []
for group in kinetic_gdf
    @show key = (group.k_on[1], group.k_off[1], group.v_open[1], group.v_close[1])
    if haskey(ode_dict, key)
        push!(matched_group_ode, (group, ode_dict[key]))
    end
end

# matched_groups now contains pairs of matched groups
matched_groups[1][1]
matched_group_ode[1][2]

result_df = DataFrame(
    k_on = Float64[],
    k_off = Float64[],
    v_open = Float64[],
    v_close = Float64[],
    W₂² = Float64[]
)

result_df_ode = DataFrame(
    k_on = Float64[],
    k_off = Float64[],
    v_open = Float64[],
    v_close = Float64[],
    W₂² = Float64[]
)
using Distances
using Statistics
using Plots 
using Tulip
using ProgressMeter
if !isfile("data_simu/wasserstein_distance.csv")
 for (id, matched_group) in enumerate(matched_groups)    
        key = (matched_group[1].k_on[1], matched_group[1].k_off[1], matched_group[1].v_open[1], matched_group[1].v_close[1])
        @show id
        kinetic_group = matched_group[1]
        reduced_group = matched_group[2]
        X_ts = []
        for col in 11:ncol(kinetic_group)
            X_t = []
            for row in 1:2:nrow(kinetic_group)
                push!(X_t, (kinetic_group[row, col], kinetic_group[row+1, col]))
            end
            push!(X_ts, X_t)
        end
        Y_ts = []
        for col in 11:ncol(reduced_group)
            Y_t = []
            for row in 1:2:nrow(reduced_group)
                push!(Y_t, (reduced_group[row, col], reduced_group[row+1, col]))
            end
            push!(Y_ts, Y_t)
        end
        X_ts = X_ts[1:360]
        Y_ts = Y_ts[1:360]

        # compute the wasserstein distance between X_ts and Y_ts
        W₂²s = []
        for (X_t, Y_t) in zip(X_ts, Y_ts)
            push!(W₂²s, W₂²_array(X_t, Y_t))
        end
        push!(result_df, (key..., mean(W₂²s)))

        # also plot the curves
        X1_ts = [[X_t[i][1]  for X_t in X_ts] for i in 1:length(X_ts[1])]
        X2_ts = [[X_t[i][2]  for X_t in X_ts] for i in 1:length(X_ts[1])]
        Y1_ts = [[Y_t[i][1]  for Y_t in Y_ts] for i in 1:length(Y_ts[1])]
        Y2_ts = [[Y_t[i][2]  for Y_t in Y_ts] for i in 1:length(Y_ts[1])]

        # for X1, plot dark blue, X2, light blue, Y1, dark red, Y2, light red
        p = @pgf Axis(
            {
                title = "Sample trajectories of RPA-DNA binding dynamics",
                xlabel = "time",
                ylabel = "fraction of occupancy",
                legend_pos = "north west",
                legend_style = "{draw=none}",
                legend_cell_align = "left",
            },
        )

        # Define colors and linestyles
        colors = ["blue", "red", "blue!50!white", "red!50!white"]
        linestyles = ["solid", "solid", "dash dot", "dash dot"]

        # Loop to add each set of data
        for i in 1:minimum([length(X1_ts), length(Y1_ts),10])
            push!(p, @pgf Plot({color = colors[1], mark_options = "{solid, fill=none}"}, Coordinates(5:5:1800, X1_ts[i])))
            push!(p, @pgf Plot({color = colors[2], mark_options = "{solid, fill=none}"}, Coordinates(5:5:1800, X2_ts[i])))
            push!(p, @pgf Plot({color = colors[3], mark_options = "{dashe, fill=none}"}, Coordinates(5:5:1800, Y1_ts[i])))
            push!(p, @pgf Plot({color = colors[4], mark_options = "{dashe, fill=none}"}, Coordinates(5:5:1800, Y2_ts[i])))
        end

        # Option to disable the legend
        # p.legend_style = nothing

        # pgfsave("figs/individual_curves_full_vs_reduced_$(key).pgf", p)
        # pgfsave("figs/individual_curves_full_vs_reduced_$(key).pdf", p)
        # pgfsave("figs/individual_curves_full_vs_reduced_$(key).svg", p)

        pgfsave("figs/individual_curves_full_vs_reduced_k1_$(key[1])_k2_$(key[2])_v1_$(key[3])_v2_$(key[4]).png", p)
    end
    CSV.write("data_simu/wasserstein_distance.csv", result_df)
else
    result_df = CSV.read("data_simu/wasserstein_distance.csv", DataFrame)
end


if !isfile("data_simu/wasserstein_distance_ode.csv")
    @showprogress for matched_group in matched_group_ode
        key = (matched_group[1].k_on[1], matched_group[1].k_off[1], matched_group[1].v_open[1], matched_group[1].v_close[1])
        kinetic_group = matched_group[1]
        reduced_group = matched_group[2]
        X_ts = []
        for col in 11:ncol(kinetic_group)
            X_t = []
            for row in 1:2:nrow(kinetic_group)
                push!(X_t, (kinetic_group[row, col], kinetic_group[row+1, col]))
            end
            push!(X_ts, X_t)
        end
        Y_ts = []
        for col in 11:ncol(reduced_group)
            Y_t = []
            for row in 1:2:nrow(reduced_group)
                # the order of states stored in the ODE data seems to be reversed
                push!(Y_t, (reduced_group[row+1, col], reduced_group[row, col]))
            end
            push!(Y_ts, Y_t)
        end
        X_ts = X_ts[1:360]
        Y_ts = Y_ts[1:360]
        
        # compute the wasserstein distance between X_ts and Y_ts
        W₂²s = []
        for (X_t, Y_t) in zip(X_ts, Y_ts)
            push!(W₂²s, W₂²_array(X_t, Y_t))
        end
        push!(result_df_ode, (key..., mean(W₂²s)))
        
        # also plot the curves
        X1_ts = [[X_t[i][1]  for X_t in X_ts] for i in 1:length(X_ts[1])]
        X2_ts = [[X_t[i][2]  for X_t in X_ts] for i in 1:length(X_ts[1])]
        Y1_ts = [[Y_t[i][1]  for Y_t in Y_ts] for i in 1:length(Y_ts[1])]
        Y2_ts = [[Y_t[i][2]  for Y_t in Y_ts] for i in 1:length(Y_ts[1])]
        
        # for X1, plot dark blue, X2, light blue, Y1, dark red, Y2, light red
        # p = @pgf Axis(
        #     {
        #         title = "Sample trajectories of RPA-DNA binding dynamics",
        #         xlabel = "time",
        #         ylabel = "fraction of occupancy",
        #         legend_pos = "north west",
        #         legend_style = "{draw=none}",
        #         legend_cell_align = "left",
        #     },
        # )
        
        # # Define colors and linestyles
        # colors = ["blue", "red", "blue!50!white", "red!50!white"]
        # linestyles = ["solid", "solid", "dash dot", "dash dot"]
        
        # # Loop to add each set of data
        # for i in 1:minimum([length(X1_ts),10])
        #     push!(p, @pgf Plot({color = colors[1], dashed}, Coordinates(5:5:1800, X1_ts[i])))
        #     push!(p, @pgf Plot({color = colors[2], dashed}, Coordinates(5:5:1800, X2_ts[i])))
        #     if i == 1
        #     push!(p, @pgf Plot({color = colors[3], no_marks, ultra_thick}, Coordinates(5:5:1800, Y1_ts[i])))
        #     push!(p, @pgf Plot({color = colors[4], no_marks, ultra_thick}, Coordinates(5:5:1800, Y2_ts[i])))
        #     end
        # end
        
        # # Option to disable the legend
        # # p.legend_style = nothing
        
        # # pgfsave("figs/individual_curves_full_vs_ode_$(key).pgf", p)
        # # pgfsave("figs/individual_curves_full_vs_ode_$(key).pdf", p)
        # pgfsave("figs/individual_curves_full_vs_ode_k1_$(key[1])_k2_$(key[2])_v1_$(key[3])_v2_$(key[4]).png", p)
    end
    CSV.write("data_simu/wasserstein_distance_ode.csv", result_df_ode)
else 
    result_df_ode = CSV.read("data_simu/wasserstein_distance_ode.csv", DataFrame)
end


# combine the two data frames by finding the common keys except for the last column
result_df = innerjoin(result_df, result_df_ode, on=[:k_on, :k_off, :v_open, :v_close],makeunique=true)

# rename the last column of the combined data frame
rename!(result_df, :W₂² => :W₂²_markov, :W₂²_1 => :W₂²_ode)

result_df
# save to a csv file
CSV.write("data_simu/wasserstein_distance_combined.csv", result_df)

# draw a sample plot 
# sample parameter 0.0001, 0.0001, 0.0001, 0.001
# find matched_group with the same parameters
begin
    key = (0.0001, 0.001, 0.0001, 0.001)
    matched_group = findfirst(x -> (x[1].k_on[1], x[1].k_off[1], x[1].v_open[1], x[1].v_close[1]) == key, matched_groups)
    matched_ode = findfirst(x -> (x[1].k_on[1], x[1].k_off[1], x[1].v_open[1], x[1].v_close[1]) == key, matched_group_ode)
    id_in_result_df = findfirst(x -> (result_df.k_on[x], result_df.k_off[x], result_df.v_open[x], result_df.v_close[x]) == key, 1:nrow(result_df))
    matched_group = matched_groups[matched_group]
    matched_group_ode1 = matched_group_ode[matched_ode]
    kinetic_group = matched_group[1]
    reduced_group = matched_group[2]
    ode_group = matched_group_ode1[2]
    X_ts = []
    for col in 11:ncol(kinetic_group)
        X_t = []
        for row in 1:2:nrow(kinetic_group)
            push!(X_t, (kinetic_group[row, col], kinetic_group[row+1, col]))
        end
        push!(X_ts, X_t)
    end
    Y_ts = []
    for col in 11:ncol(reduced_group)
        Y_t = []
        for row in 1:2:nrow(reduced_group)
            push!(Y_t, (reduced_group[row, col], reduced_group[row+1, col]))
        end
        push!(Y_ts, Y_t)
    end
    ODE_ts = []
    for col in 11:ncol(ode_group)
        ODE_t = []
        for row in 1:2:nrow(ode_group)
            push!(ODE_t, (ode_group[row, col], ode_group[row+1, col]))
        end
        push!(ODE_ts, ODE_t)
    end
    X_ts = X_ts[1:360]
    Y_ts = Y_ts[1:360]
    ODE_ts = ODE_ts[1:360]

    # also plot the curves
    X1_ts = [[X_t[i][2]  for X_t in X_ts] for i in 1:length(X_ts[1])]
    X2_ts = [[X_t[i][1]  for X_t in X_ts] for i in 1:length(X_ts[1])]
    Y1_ts = [[Y_t[i][2]  for Y_t in Y_ts] for i in 1:length(Y_ts[1])]
    Y2_ts = [[Y_t[i][1]  for Y_t in Y_ts] for i in 1:length(Y_ts[1])]
    ODE1_ts = [[ODE_t[i][1]  for ODE_t in ODE_ts] for i in 1:length(ODE_ts[1])]
    ODE2_ts = [[ODE_t[i][2]  for ODE_t in ODE_ts] for i in 1:length(ODE_ts[1])]

    plt1 = @pgf Axis(
        {
            width="4in",
            height="3in",
            # title = "Sample trajectories of RPA-DNA binding dynamics",
            xlabel = "time",
            ylabel = "fraction of occupancy",
            legend_pos = "south east",
            legend_style = "{draw=none,fill=none}",
            legend_cell_align = "left",
            # enlarge y limits for legend to fit
            ymin = -0.1,
            # ymax = 0.5,
        },
    )

    # Define colors and linestyles
    colors = ["red", "blue", "red!50!white", "blue!50!white"]

    # Loop to add each set of data
    for i in 1:10
        push!(plt1, @pgf Plot({color = colors[1],only_marks,mark="o", mark_size="1pt", mark_repeat=5}, Coordinates(5:5:1800, X1_ts[i])))
        push!(plt1, @pgf Plot({color = colors[2],only_marks,mark="o", mark_size="1pt", mark_repeat=5}, Coordinates(5:5:1800, X2_ts[i])))
        push!(plt1, @pgf Plot({color = colors[3], thick, dashed}, Coordinates(5:5:1800, Y1_ts[i])))
        push!(plt1, @pgf Plot({color = colors[4], thick, dashed}, Coordinates(5:5:1800, Y2_ts[i])))
        if i == 1
            push!(plt1, @pgf Plot({color = colors[3], no_marks, ultra_thick}, Coordinates(5:5:1800, ODE1_ts[i])))
            push!(plt1, @pgf Plot({color = colors[4], no_marks, ultra_thick}, Coordinates(5:5:1800, ODE2_ts[i])))
        end
    end
    plt1
    push!(plt1, LegendEntry("20nt, full model"))
    push!(plt1, LegendEntry("30nt, full model"))
    push!(plt1, LegendEntry("20nt, reduced model"))
    push!(plt1, LegendEntry("30nt, reduced model"))
    push!(plt1, LegendEntry("20nt, ODE model"))
    push!(plt1, LegendEntry("30nt, ODE model"))
    pgfsave("figs/curve_comparison.pgf", plt1)
    pgfsave("figs/curve_comparison.pdf", plt1)
    pgfsave("figs/curve_comparison.svg", plt1)
    @info "saved plot to figs/curve_comparison.pdf"
    # retrieve the wasserstein distance from result_df
    @info "W²₂(reduced, full) = $(result_df.W₂²_markov[id_in_result_df])"
    @info "W²₂(ODE, full) = $(result_df.W₂²_ode[id_in_result_df])"
    @info "key = $key" 
    @info "result_df[id_in_result_df] = $(result_df[id_in_result_df, :])"
end

# now we plot the wasserstein distance heatmap
# the x-axis would be result_df.v_open, y-axis would be result_df.v_close
# the color would be result_df.W₂²_markov and result_df.W₂²_ode, in two subpanels of a groupplot

# necessary computation for using matrixplot
xmin = minimum(result_df.v_open) |> log10
xmax = maximum(result_df.v_open) |> log10
xstep = (xmax - xmin) / (length(unique(result_df.v_open)) - 1)
xmin_set = xmin - xstep/2
xmax_set = xmax + xstep/2
ymin = minimum(result_df.v_close) |> log10
ymax = maximum(result_df.v_close) |> log10
ystep = (ymax - ymin) / (length(unique(result_df.v_close)) - 1)
ymin_set = ymin - ystep/2
ymax_set = ymax + ystep/2

plt1 = @pgf Axis(
    {
        width="2.5in",
        height="2.5in",
        # xmode = "log",
        # ymode = "log",
        ylabel = "20nt-to-30nt rate \$k_2\$ (log scale)",
        xlabel = "30nt-to-20nt rate \$k_{-2}\$ (log scale)",
        title = "\$W_2^2\$ (full, reduced)",
        colormap_name = "hot",
        # colorbar,
        xmin=xmin_set,xmax=xmax_set,
        ymin=ymin_set,ymax=ymax_set,
        view = "{0}{90}",
        point_meta_min=0.0,
        point_meta_max=0.004,
        colorbar_style = "{
        ticklabel style={/pgf/number format/fixed, /pgf/number format/fixed zerofill, /pgf/number format/precision=0},
        scaled ticks=true,        
        width=0.1in, xshift=-0.1in}",
    },
    Plot3(
        {
            "matrix plot*",
            shader="flat",
            no_marks,
            # compute number of rows and columns
            "mesh/cols"=length(unique(result_df.v_open)),
            "mesh/rows"=length(unique(result_df.v_close)),
        },
        Table(log10.(result_df.v_open), log10.(result_df.v_close), result_df.W₂²_markov)
    ),
    Plot(
        {
            color="red",
            no_marks,
            thick,
            dashed
        },
        Coordinates(
            xmin - xstep:0.1:xmax + xstep,
            [-4 for _ in xmin - xstep:0.1:xmax + xstep]
        )

    )
)
push!(plt1,   @pgf  "\\node[anchor=north west, color=black] at (rel axis cs:0,1) {\\large (a)};"
)

plt2 = @pgf Axis(
    {
        width="2.5in",
        height="2.5in",
        # xmode = "log",
        # ymode = "log",
        # ylabel = "20nt-to-30nt rate \$k_2\$ (log scale)",
        xlabel = "30nt-to-20nt rate \$k_{-2}\$ (log scale)",
        # ylabel_style = "{yshift=-0.07in}",
        # remove y tick label 
        yticklabels = "",
        title = "\$W_2^2\$ (full, ODE)",
        colormap_name = "hot",
        colorbar,
        xmin=xmin_set,xmax=xmax_set,
        ymin=ymin_set,ymax=ymax_set,
        view = "{0}{90}",
        point_meta_min=0.0,
        point_meta_max=0.004,
        colorbar_style = "{ylabel={squared Wasserstein distance},
        ticklabel style={/pgf/number format/fixed, /pgf/number format/fixed zerofill, /pgf/number format/precision=0},
        scaled ticks=true,
        width=0.1in, xshift=-0.1in}",
    },
    Plot3(
        {
            "matrix plot*",
            shader="flat",
            no_marks,
            # compute number of rows and columns
            "mesh/cols"=length(unique(result_df.v_open)),
            "mesh/rows"=length(unique(result_df.v_close)),
        },
        Table(log10.(result_df.v_open), log10.(result_df.v_close), result_df.W₂²_ode)
    ),
    Plot(
        {
            color="red",
            no_marks,
            thick,
            dashed
        },
        Coordinates(
            xmin - xstep:0.1:xmax + xstep,
            [-4 for _ in xmin - xstep:0.1:xmax + xstep]
        )

    )

)

push!(plt2,   @pgf  "\\node[anchor=north west, color=black] at (rel axis cs:0,1) {\\large (b)};"
)
plt2
# pgfsave("test.tex", plt2)

# combine the two plots into a groupplot
pgf = @pgf GroupPlot(
    {
        group_style = "{group size=2 by 1, horizontal sep=.2in}",
        width="2.5in",
        height="2.5in",
    },
    plt1,
    plt2
)
pgfsave("figs/wasserstein_distance_heatmap.pgf", pgf)
pgfsave("figs/wasserstein_distance_heatmap.pdf", pgf)
pgfsave("figs/wasserstein_distance_heatmap.svg", pgf)
@info "saved plot to figs/wasserstein_distance_heatmap.pdf"
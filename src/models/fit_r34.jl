# Fit machinery for the wild-type constrained fit: data loading, model
# traces, loss, optimisation and CSV writing. Called by experiments/fig5_fitting/fit.jl.
#
# ──────────────────────── Experimental Data Initialization ──────────────────────── #

function initialize(exp_label)
    global exp_dict = Dict{String,Array{String,1}}()
    mainpath = "./"

    if exp_label == "wt_15mM_salt"
        global exp_data_base = [("wt",0),("wt",1),("wt",4),("wt",10),("wt",25),("wt",50)]
        global folds = [0,1,4,10,25]
    elseif exp_label == "wt_150mM_salt"
        global exp_data_base = [("lwt",0),("lwt",1),("lwt",4),("lwt",10),("lwt",25),("lwt",50)]
        global folds = [0,1,4,10,25]
    else
        global exp_data_base = [("lwt",0),("lwt",0.1),("lwt",0.4),("lwt",1.0),("lwt",2.5)]
        global folds = [0,1,4,10,25]
    end

    function salt_concentration(type)
        type == "wt" ? "15mM salt" : "150mM salt"
    end

    function exp_dict_inject(tuple::Tuple)
        type, concentration = tuple
        datapath = "$(mainpath)/data_exp/exp_data_$(type)$(concentration)/"
        fig_label = "$(salt_concentration(type)) yRPA 0.1nM to $(concentration)nM"
        exp_dict["$(convert(Float64,concentration))"] = [datapath, fig_label]
    end

    exp_dict_inject.(exp_data_base)
end

function access_trace_statistics(datapath::String)
    X, T = [], []
    for fname in readdir(datapath)
        f = open("$datapath/$fname", "r")
        length_file = countlines(f)
        seekstart(f)
        X_temp = [parse(Float64, readline(f)) for _ in 1:length_file]
        T_temp = [5*i for i in 1:length(X_temp)]
        push!(X, X_temp[1:481])
        push!(T, T_temp[1:481])
        close(f)
    end
    X = [x ./ mean(@view x[355:358]) for x in X]
    time_course = T[1]
    μ_X = [mean(x[i] for x in X) for i in 1:length(time_course)]
    return (time_course, μ_X)
end

# ──────────────────────── Model Parameters ──────────────────────── #

@with_kw struct Params
    kₐ::Float64
    k₁₂::Float64
    k_d::Float64
    k₂₁::Float64
    α::Float64
    β::Float64
end

a₁, a₂ = 20.0, 30.0
δa = a₂ - a₁

# ──────────────────────── System Simulation ──────────────────────── #

function simulate_model(fold, p::Params)
    function sys!(du, u, _, t)
        η0 = 1 - a₁*u[1] - a₂*u[2]
        ρ = u[1] + u[2]
        η = η0 / (η0 + ρ)
        du[1] = p.kₐ * η0 * η^(a₁ - 1) + p.k₂₁ * u[2] - (p.k_d + p.k₁₂ * η^δa) * u[1]
        du[2] = p.k₁₂ * η^δa * u[1] - p.k₂₁ * u[2]
    end

    function sys2!(du, u, _, t)
        η0 = 1 - a₁*u[1] - a₂*u[2]
        ρ = u[1] + u[2]
        η = η0 / (η0 + ρ)
        du[1] = p.kₐ * fold * η0 * η^(a₁ - 1) + p.k₂₁ * u[2] - (p.k_d + p.k₁₂ * η^δa) * u[1]
        du[2] = p.k₁₂ * η^δa * u[1] - p.k₂₁ * u[2]
    end

    tsteps1 = 0.0:5.0:1800.0
    tsteps2 = 1800.0:5.0:2400.0

    prob1 = ODEProblem(sys!, [0.0, 0.0], (0.0, 1800.0))
    sol1 = solve(prob1, saveat=tsteps1, reltol=1e-8, abstol=1e-10)

    prob2 = ODEProblem(sys2!, sol1.u[end], (1800.0, 2400.0))
    sol2 = solve(prob2, saveat=tsteps2, reltol=1e-8, abstol=1e-10)

    us = vcat(sol1.u, sol2.u[2:end])
    ext = [(u[1]*p.β*a₁ + u[2]*p.β*a₂ + 1 - u[1] - u[2]) for u in us]
    return [e / mean(@view ext[355:358]) for e in ext]
end


function simulate_model_full(fold, p::Params)
    function sys!(du, u, _, t)
        η0 = 1 - a₁*u[1] - a₂*u[2]
        ρ = u[1] + u[2]
        η = η0 / (η0 + ρ)
        du[1] = p.kₐ * η0 * η^(a₁ - 1) + p.k₂₁ * u[2] - (p.k_d + p.k₁₂ * η^δa) * u[1]
        du[2] = p.k₁₂ * η^δa * u[1] - p.k₂₁ * u[2]
    end

    function sys2!(du, u, _, t)
        η0 = 1 - a₁*u[1] - a₂*u[2]
        ρ = u[1] + u[2]
        η = η0 / (η0 + ρ)
        du[1] = p.kₐ * fold * η0 * η^(a₁ - 1) + p.k₂₁ * u[2] - (p.k_d + p.k₁₂ * η^δa) * u[1]
        du[2] = p.k₁₂ * η^δa * u[1] - p.k₂₁ * u[2]
    end

    tsteps1 = 0.0:5.0:1800.0
    tsteps2 = 1800.0:5.0:2400.0

    prob1 = ODEProblem(sys!, [0.0, 0.0], (0.0, 1800.0))
    sol1 = solve(prob1, saveat=tsteps1, reltol=1e-8, abstol=1e-10)

    prob2 = ODEProblem(sys2!, sol1.u[end], (1800.0, 2400.0))
    sol2 = solve(prob2, saveat=tsteps2, reltol=1e-8, abstol=1e-10)

    us = vcat(sol1.u, sol2.u[2:end])
    return us
end

# ──────────────────────── Loss Function for Fitting ──────────────────────── #

function model_loss(pvec)
    p = Params(kₐ=10.0^pvec[1], k₁₂=10.0^pvec[2], k_d=10.0^pvec[3], k₂₁=10.0^pvec[4], α=pvec[5], β=pvec[6])
    total = 0.0
    for (i, fold) in enumerate(folds)
        model = simulate_model(fold, p)
        total += mean((model[350:end] .- Xs[i][350:end]).^2)
    end
    return total
end

using PGFPlotsX
function plot(pvec)
    p = Params(kₐ=10.0^pvec[1], k₁₂=10.0^pvec[2], k_d=10.0^pvec[3], k₂₁=10.0^pvec[4], α=pvec[5], β=pvec[6])
    results = simulate_model.(folds, Ref(p))
    d = @pgf Axis({
        width = "2.5in",
        height = "2.5in",
        xlabel = "\\large time (s)",
        ylabel = "\\large relative extension",

    },
    Plot({color="red!20!white",no_marks,dashed, very_thick, mark="o"},Coordinates(Ts[1][350:end], results[1][350:end])),
    Plot({color="red!40!white",no_marks,dashed, very_thick, mark = "*"},Coordinates(Ts[2][350:end], results[2][350:end])),
    Plot({color="red!60!white",no_marks,dashed, very_thick, mark = "square"},Coordinates(Ts[3][350:end], results[3][350:end])),
    Plot({color="red!80!white", no_marks,dashed, very_thick,mark = "square*"},Coordinates(Ts[4][350:end], results[4][350:end])),
    Plot({color="red!100!white",no_marks,dashed, very_thick, mark = "pentagon"},Coordinates(Ts[5][350:end], results[5][350:end])),
    Plot({color="blue!10!white",mark_repeat=10, mark="o"},Coordinates(Ts[1][350:end], Xs[1][350:end])),
    Plot({color="blue!30!white",mark_repeat=10, mark = "*"},Coordinates(Ts[2][350:end], Xs[2][350:end])),
    Plot({color="blue!50!white",mark_repeat=10, mark = "square"},Coordinates(Ts[3][350:end], Xs[3][350:end])),
    Plot({color="blue!70!white",mark_repeat=10, mark = "square*"},Coordinates(Ts[4][350:end], Xs[4][350:end])),
    Plot({color="blue!90!white",mark_repeat=10, mark = "pentagon"},Coordinates(Ts[5][350:end], Xs[5][350:end])),

    )
    return d
end

# ──────────────────────── Fitting Execution ──────────────────────── #

# 1. Load experimental data
exp_label = "wt_150mM_salt"
initialize(exp_label)

Xs, Ts = [], []
for fold in folds
    entry = exp_dict["$(Float64(fold))"]
    T, X = access_trace_statistics(entry[1])
    push!(Ts, T)
    push!(Xs, X)
end

# 2. Optimize parameters
initial = [-5, -3, -6, -3, 2.0, 1.5]
lower = [-7, -7, -7, -7, 0.1, 0.1]
upper = [1, 1, 1.0, 1.0, 10.0, 10.0]

model_loss(initial)
iter_counter = 0  # global counter to throttle plotting

using Optim

# Initialize iteration counter
iter_counter = 0

# Define the callback function
function optimization_callback(trace)
    global iter_counter += 1
    if iter_counter % 5 == 0  # Plot every 5 iterations
        latest_state = trace[end]  # Get the latest state
        pvec = latest_state.metadata["x"]  # Extract current parameters
        fval = latest_state.value  # Current loss value
        println("Plotting at iteration $iter_counter, current loss = $(round(fval, digits=5))")
        plot(pvec)

    end
    return false  # Return true to stop optimization early if needed
end

# Define optimization options
opt_options = Optim.Options(
    show_trace = true,
    iterations = 200,
    callback = optimization_callback,
    store_trace = true,       # Enable trace storage
    extended_trace = true     # Enable extended trace to access metadata
)

initial = [log10(6e-6), log10(2e-5), log10(4e-5), log10(8e-4), 3.6, 1.0]
# Perform optimization
res = optimize(
    model_loss,
    lower,
    upper,
    initial,
    Fminbox(),
    opt_options
)

@info "Best parameters:" res.minimizer
@info "Minimum loss:" res.minimum


plt = plot(res.minimizer)
res.minimizer
pgfsave("./figs/fitting_$(exp_label).tex", plt)

plta = plot(initial)
push!(plta, @pgf raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(a)};")

pltb = plot(res.minimizer)
push!(pltb, @pgf raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(b)};")
pltb["ylabel"] = ""
pltb["yticklabels"] = "\\empty"

grp = @pgf GroupPlot(
    {group_style = "{group size=2 by 1, horizontal sep=.2in}"},
    plta,
    pltb
)

pgfsave("figs/fitting_$(exp_label).pdf", grp)
pgfsave("figs/fitting_$(exp_label).tex", grp)

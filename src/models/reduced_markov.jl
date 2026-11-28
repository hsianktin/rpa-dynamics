# Reduced Markov model
# Reads: CLI only. Writes: banks and CSV under the stem passed on the command line.
#
a₁ = 20
a₂ = 30
L = 5000
# Paras= [
#     "0.001",
#     "0.001",
#     "0.001",
#     "0.001",
#     "1",
#     "5000",
#     "1800.0",
#     "0.0",
#     "100",
#     "landscape",
#     "reduced_test_x",
#     "none",
#     "10.0",
#     "5"
# ]
Paras = ARGS
using DelimitedFiles
using Parameters 
# k₁, k₂, k₋₁, k₋₂ are the parameters 
@with_kw struct Params
    k₁ = 0.0001
    k₂ = 0.1
    k₋₁ = 0.0001
    k₋₂ = 0.1
    L = 5000
end
# set a dummy Paras when length(ARGS) == 0
if length(ARGS) == 0
    Paras = ["0.0001", "0.0001", "0.1", "0.1", "1", "5000", "1800.0", "0.0", "100", "landscape", "reduced_test_x", "none", "10.0", "5"]
end

k_on = parse(Float64,Paras[1])
k_off = parse(Float64,Paras[2])
v_open = parse(Float64,Paras[3])
v_close = parse(Float64,Paras[4])
fold = parse(Float64,Paras[5])
L = parse(Int64,Paras[6])
T1 = parse(Float64,Paras[7])
T2 = parse(Float64,Paras[8])
N_repeat = parse(Int64,Paras[9])
exp_label = Paras[10]
if exp_label == "''"
    exp_label = ""
end
simu_label = Paras[11]
gaps_type = Paras[12]

D1 = D2 = parse(Float64,Paras[13]) # DUMMY VARAIBLES
saveid = "$(exp_label)_$(simu_label)"
if length(Paras) == 14
    dt = parse(Float64,Paras[14])
else
    dt = 1.0
end

params = Params(k₁=k_on, k₂=v_close, k₋₁=k_off, k₋₂=v_open, L=L)
params′ = Params(k₁=k_on * fold, k₂=v_close, k₋₁=k_off, k₋₂=v_open, L=L)
## Auxiliary functions
R(n₁, n₂; params=Params()) = (params.L - a₁ * n₁ - a₂ * n₂)
ρ̃(n₁, n₂; params=Params()) = 1 - (R(n₁, n₂; params=params) / (R(n₁, n₂; params=params)+ (n₁ + n₂)))

## Transition rates r1: (n₁, n₂) → (n₁ + 1, n₂)
r₁(n₁, n₂; params=Params()) = params.k₁ * (1-ρ̃(n₁, n₂; params=params))^(a₁ - 1) * R(n₁, n₂; params=params)
## Transition rates r2: (n₁, n₂) → (n₁ - 1, n₂ + 1)
r₂(n₁, n₂; params=Params()) = params.k₂ * (1-ρ̃(n₁, n₂; params=params))^(a₂ - a₁) * n₁
## Transition rates r₋₁: (n₁, n₂) → (n₁ - 1, n₂)
r₋₁(n₁, n₂; params=Params()) = params.k₋₁ * n₁
## Transition rates r₋₂: (n₁, n₂) → (n₁ + 1, n₂ - 1)
r₋₂(n₁, n₂; params=Params()) = params.k₋₂ * n₂

## Stochastic simulation using Gillespie algorithm

using Random

function gillespie_simulation!(params::Params, 
            T::Float64;
            n₁_history = [0], 
            n₂_history = [0], 
            t_history = [0.0])
    # Initial conditions
    t₀ = t_history[end]
    n₁, n₂ = n₁_history[end], n₂_history[end]
    Δt = 0.0

    while true
        rates = [
            r₁(n₁, n₂; params=params),
            r₂(n₁, n₂; params=params),
            r₋₁(n₁, n₂; params=params),
            r₋₂(n₁, n₂; params=params)
        ]

        Λ = sum(rates)
        if Λ == 0
            break
        end

        # Time until the next reaction
        τ = -log(rand()) / Λ
        Δt + τ > T && break          # the next reaction lies beyond the horizon
        Δt += τ

        # Selecting the next reaction
        reaction_cumsum = cumsum(rates) / Λ
        rand_val = rand()
        reaction_index = findfirst(≥(rand_val), reaction_cumsum)

        # Update states
        if reaction_index == 1
            n₁ += 1
        elseif reaction_index == 2
            n₁ -= 1
            n₂ += 1
        elseif reaction_index == 3
            n₁ -= 1
        elseif reaction_index == 4
            n₂ -= 1
            n₁ += 1
        end

        # Enforce the constraint a₁ * n₁ + a₂ * n₂ <= L
        if a₁ * n₁ + a₂ * n₂ > params.L
            if reaction_index == 1
                n₁ -= 1
            elseif reaction_index == 2
                n₁ += 1
                n₂ -= 1
            end
        end

        push!(n₁_history, n₁)
        push!(n₂_history, n₂)
        push!(t_history, t₀ + Δt)
    end
    # Append the state at the horizon.  No reaction beyond T is ever applied,
    # so the history already ends at the last true state.
    push!(n₁_history, n₁)
    push!(n₂_history, n₂)
    push!(t_history, t₀ + T)
    # return t_history, n₁_history, n₂_history
end

function align_trajectory_to_time_grid(x_history,t_history; dt=1)
    time_grid = collect(0:dt:t_history[end])
    x_aligned = zeros(length(time_grid))
    for i in eachindex(x_history)
        t = ceil(Int, t_history[i]/dt)
        x_aligned[t+1:end] .= x_history[i]
    end
    return x_aligned, time_grid
end

# Script section: only runs when this file is executed directly, never on include.
if abspath(PROGRAM_FILE) == abspath(@__FILE__)
if !isfile("data_simu/reduced_markov_plot_$saveid.csv")
    paras = [k_on,k_off,v_open,v_close,fold,L,T1,T2,D1] # assuming D1=D2
    paras = [convert(Float64,x) for x in paras]
    function simulation(T1, T2)
        Time = [0.0]
        state_1 = [0]
        state_2 = [0]
        gillespie_simulation!(params, T1; 
        n₁_history=state_2, # they are swapped due to different nomenclature in the original code
        n₂_history=state_1, 
        t_history=Time)
        gillespie_simulation!(params′, T2; 
        n₁_history=state_2, 
        n₂_history=state_1, 
        t_history=Time)
        state_1_ongrid = align_trajectory_to_time_grid(state_1 .* (a₂ / params.L), Time; dt=dt)[1]
        state_2_ongrid = align_trajectory_to_time_grid(state_2 .* (a₁ / params.L), Time; dt=dt)[1]
        storaged_data_line_1 = [paras;[0.0];state_1_ongrid]'
        storaged_data_line_2 = [paras;[1.0];state_2_ongrid]'
        f = open("data_simu/reduced_markov_plot_$saveid.csv","a")
            writedlm(f,storaged_data_line_1,",")
            writedlm(f,storaged_data_line_2,",")
        close(f)
    end
    function run_flow(N_repeat)
        for _ ∈ 1:N_repeat
            simulation(T1,T2)
        end
    end
    run_flow(N_repeat)
end
end  # PROGRAM_FILE guard

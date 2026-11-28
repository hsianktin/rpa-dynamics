# Reduced-model bank for the Fig.3 landscape.
# Reads: command-line arguments (see below). Writes: data_simu/<label>_<simu>.csv.
#
# Arguments, in order:
#   k_on k_off v_open v_close fold L T1 T2 N_repeat exp_label simu_label gaps D1 dt
#
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))
using DelimitedFiles
include(joinpath(ROOT, "src", "models", "reduced_markov.jl"))

const DEFAULTS = ["0.0001", "0.0001", "0.1", "0.1", "1", "5000", "1800.0", "0.0",
                  "100", "landscape", "reduced_test_x", "none", "10.0", "5"]
const ARGS_LIST = isempty(ARGS) ? DEFAULTS : ARGS

k_on = parse(Float64, ARGS_LIST[1])
k_off = parse(Float64, ARGS_LIST[2])
v_open = parse(Float64, ARGS_LIST[3])
v_close = parse(Float64, ARGS_LIST[4])
fold = parse(Float64, ARGS_LIST[5])
L = parse(Int64, ARGS_LIST[6])
T1 = parse(Float64, ARGS_LIST[7])
T2 = parse(Float64, ARGS_LIST[8])
N_repeat = parse(Int64, ARGS_LIST[9])
exp_label = ARGS_LIST[10] == "''" ? "" : ARGS_LIST[10]
simu_label = ARGS_LIST[11]
saveid = "$(exp_label)_$(simu_label)"
dt = length(ARGS_LIST) >= 14 ? parse(Float64, ARGS_LIST[14]) : 1.0
D1 = D2 = length(ARGS_LIST) >= 13 ? parse(Float64, ARGS_LIST[13]) : 10.0  # dummy, unused

params = Params(kₐ=k_on, k₁₂=v_close, k_d=k_off, k₂₁=v_open, L=L)
params′ = Params(kₐ=k_on * fold, k₁₂=v_close, k_d=k_off, k₂₁=v_open, L=L)

cd(ROOT)
mkpath("data_simu")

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

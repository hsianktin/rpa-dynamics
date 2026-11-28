@info "initializing..."
using Distributed
using DataFrames
using CSV

access_convergence = !isempty(ARGS) && ARGS[1] == "--access-convergence"
binding_accessibility = !isempty(ARGS) && ARGS[1] == "--binding-accessibility"
addprocs((access_convergence || binding_accessibility) ? 4 : 8) # determined by the number of processors (cores)
# addprocs([("ryzen.lan",12)])
@everywhere begin
    using ProgressMeter
end
@info "workers initialized."

# Fig.4 diffusion convergence: reuse the validated accessibility simulator and
# the same resumable progress_pmap dispatch as the ordinary diffusion sweep.
if access_convergence || binding_accessibility
    using JSON
    using SHA
    root = @__DIR__
    output = length(ARGS) > 1 ? abspath(ARGS[2]) : joinpath(root,"results/diffusion/fig4_D_convergence")
    mkpath(joinpath(output,"banks"))
    heatmap_scan = "--heatmap" in ARGS
    paths = length(ARGS) > 2 ? parse(Int,ARGS[3]) : 100
    refine_missing = binding_accessibility && ("--refine-missing" in ARGS)
    if binding_accessibility
        diffusion_grid = [1.0]
        representative_rates = [1e-3]
        binding_grid = 10.0 .^ collect(-6:0.5:-2)
        executable = joinpath(output,"sim_access")
        source = joinpath(root,"src/spatial/sim_access_1s.cpp")
        run(`g++ -O3 -fopenmp $source -o $executable`)
        source_hash = bytes2hex(SHA.sha256(read(source)))
        binary_hash = bytes2hex(SHA.sha256(read(executable)))
        inputs = DataFrame(k12=Float64[],D=Float64[],stem=String[],paths=Int[],seed=Int[],k_on=Float64[],k_off=Float64[],k21=Float64[])
    else
        minimum_log_D = length(ARGS) > 3 ? parse(Float64,ARGS[4]) : -4.0
        diffusion_grid = 10.0 .^ collect(minimum_log_D:0.25:2)
        representative_rates = heatmap_scan ? 10.0 .^ collect(-4:0.5:0) : [1e-4,1e-2,1.0]
        executable = joinpath(root,"src/spatial/sim_access_1s_stream")
        inputs = DataFrame(k12=Float64[],D=Float64[],stem=String[],paths=Int[],seed=Int[])
    end
    commands = Cmd[]
    function completed_access(stem,D,k12,seed; ka=1e-4,kd=1e-3,k21=1e-6)
        metadata = stem*".access.json"
        isfile(metadata) && isfile(stem*".bin") || return false
        m = JSON.parsefile(metadata); p = m["parameters"]
        if binding_accessibility && m["status"]=="complete"
            @assert get(m,"simulator_source_sha256","")==source_hash "binding simulator source changed; use a new output directory"
            @assert get(m,"simulator_binary_sha256","")==binary_hash "binding simulator binary changed; use a new output directory"
        end
        return m["status"]=="complete" && m["durable_count"]==p["reps"] &&
            m["L"]==5000 && m["dt"]==1 && p["ic"]==0 && p["reps"]>=paths &&
            isapprox(p["D"],D;rtol=1e-12) && isapprox(p["k12"],k12;rtol=1e-12) &&
            isapprox(p["k21"],k21;rtol=1e-12) && p["seed"]==seed &&
            (!binding_accessibility || (isapprox(p["k_on"],ka;rtol=1e-12) && isapprox(p["k_off"],kd;rtol=1e-12))) &&
            filesize(stem*".bin")==p["reps"]*1801*6*sizeof(Int16)
    end
    if refine_missing
        @assert isfile(joinpath(output,"inputs.csv")) "binding accessibility pilot inputs.csv is required"
        pilot_inputs = CSV.read(joinpath(output,"inputs.csv"),DataFrame)
        @assert nrow(pilot_inputs)==81 "expected the 81-cell binding accessibility pilot"
        backup = joinpath(output,"inputs.csv.pilot")
        isfile(backup) || cp(joinpath(output,"inputs.csv"),backup)
        refined_inputs = similar(inputs,0)
        zero_rows = Int[]
        zero_stems = Set{String}()
        for (idx,row) in enumerate(eachrow(pilot_inputs))
            bank = reshape(reinterpret(Int16,read(row.stem*".bin")),(6,1801,row.paths))
            @assert all(bank .>= 0) && all(bank[1,:,:] .== 20 .* bank[2,:,:] .+ 30 .* bank[3,:,:])
            @assert all(bank[1,:,:] .<= 5000) && all(bank[:,1,:] .== [0,0,0,4991,4981,4971])
            @assert all(bank[4,:,:] .>= bank[5,:,:]) && all(bank[5,:,:] .>= bank[6,:,:])
            if sum(bank[6,end,:]) == 0
                push!(zero_rows,idx)
                stem = row.stem*"_refined$(paths)"
                seed = 600000001 + idx*100000
                push!(zero_stems,stem)
                push!(refined_inputs,(row.k12,row.D,stem,paths,seed,row.k_on,row.k_off,row.k21))
                D0,k120,k210,ka0,kd0 = row.D,row.k12,row.k21,row.k_on,row.k_off
                cmd = Cmd(`$executable $D0 0 $k120 $k210 $paths $stem $seed $ka0 $kd0`;dir=root)
                push!(commands,addenv(cmd,"OMP_NUM_THREADS"=>"1","OMP_DYNAMIC"=>"FALSE"))
            else
                push!(refined_inputs,(row.k12,row.D,row.stem,row.paths,row.seed,row.k_on,row.k_off,row.k21))
            end
        end
        @info "Binding accessibility refinement" pilot_cells=nrow(pilot_inputs) zero_endpoint_cells=length(zero_rows) refinement_paths=paths
        progress_pmap(run,commands;progress=Progress(length(commands),desc="binding refinement",showspeed=true))
        for row in eachrow(refined_inputs)
            bank = reshape(reinterpret(Int16,read(row.stem*".bin")),(6,1801,row.paths))
            @assert all(bank .>= 0) && all(bank[1,:,:] .== 20 .* bank[2,:,:] .+ 30 .* bank[3,:,:])
            @assert all(bank[1,:,:] .<= 5000) && all(bank[:,1,:] .== [0,0,0,4991,4981,4971])
            @assert all(bank[4,:,:] .>= bank[5,:,:]) && all(bank[5,:,:] .>= bank[6,:,:])
            if row.stem in zero_stems
                metadata = Dict("status"=>"complete","durable_count"=>row.paths,"L"=>5000,"dt"=>1,
                    "parameters"=>Dict("D"=>row.D,"ic"=>0,"k12"=>row.k12,"k21"=>row.k21,"reps"=>row.paths,"seed"=>row.seed,"k_on"=>row.k_on,"k_off"=>row.k_off),
                    "simulator_source_sha256"=>source_hash,"simulator_binary_sha256"=>binary_hash)
                open(row.stem*".access.json","w") do io; JSON.print(io,metadata,2); end
            end
        end
        CSV.write(joinpath(output,"inputs.csv"),refined_inputs)
        @info "Binding accessibility refinement complete" zero_endpoint_cells=length(zero_rows) refined_paths=paths remaining_commands=length(commands)
        exit()
    end
    previous_path = joinpath(root,"results/diffusion/fig4_D_convergence/inputs.csv")
    previous = isfile(previous_path) ? CSV.read(previous_path,DataFrame) : similar(inputs,0)
    for (j,D) in enumerate(diffusion_grid), (i,k12) in enumerate(representative_rates), (q,ka) in enumerate(binding_accessibility ? binding_grid : [1e-4])
      for (r,kd) in enumerate(binding_accessibility ? binding_grid : [1e-3])
        stem = binding_accessibility ? joinpath(output,"banks","D_$(j)_rate_$(i)_kon_$(q)_koff_$(r)") : joinpath(output,"banks","D_$(j)_rate_$(i)")
        seed = binding_accessibility ? 400000000+j*1000000+i*10000+q*100+r : 200000001+j*100000+i*10000
        bank_paths = paths
        for old in eachrow(binding_accessibility ? similar(previous,0) : previous)
            isapprox(old.D,D;rtol=1e-12) && isapprox(old.k12,k12;rtol=1e-12) || continue
            (!binding_accessibility || (isapprox(old.k_on,ka;rtol=1e-12) && isapprox(old.k_off,kd;rtol=1e-12) && isapprox(old.k21,1e-4;rtol=1e-12))) || continue
            if old.paths>=bank_paths && completed_access(old.stem,D,k12,old.seed;ka=ka,kd=kd,k21=binding_accessibility ? 1e-4 : 1e-6)
                stem=old.stem;seed=old.seed;bank_paths=old.paths
            end
        end
        for (oldD,tree) in (binding_accessibility ? Tuple{Float64,String}[] : [(1e-4,"grid_D0p0001"),(1.0,"grid_D1"),(100.0,"grid_D100")])
            isapprox(D,oldD;rtol=1e-12) || continue
            index = round(Int,2*(log10(k12)+4))
            candidate = joinpath(root,"results/diffusion",tree,"fig4","rate_i"*lpad(index,2,'0'))
            metadata = candidate*".access.json"
            if isfile(metadata)
                oldseed = JSON.parsefile(metadata)["parameters"]["seed"]
                oldpaths = JSON.parsefile(metadata)["parameters"]["reps"]
                if oldpaths>=bank_paths && completed_access(candidate,D,k12,oldseed;ka=ka,kd=kd,k21=1e-6)
                    stem=candidate; seed=oldseed;bank_paths=oldpaths
                end
            end
        end
        if binding_accessibility
            push!(inputs,(k12,D,stem,bank_paths,seed,ka,kd,1e-4))
        else
            push!(inputs,(k12,D,stem,bank_paths,seed))
        end
        if !completed_access(stem,D,k12,seed;ka=ka,kd=kd,k21=binding_accessibility ? 1e-4 : 1e-6)
            cmd = binding_accessibility ? Cmd(`$executable $D 0 $k12 1e-4 $paths $stem $seed $ka $kd`;dir=root) : Cmd(`$executable $D 0 $k12 1e-6 $paths $stem $seed`;dir=root)
            push!(commands,addenv(cmd,"OMP_NUM_THREADS"=>"1","OMP_DYNAMIC"=>"FALSE"))
        end
      end
    end
    CSV.write(joinpath(output,"inputs.csv"),inputs)
    @info "Fig.4 D convergence" rate_points=length(representative_rates) diffusion_points=length(diffusion_grid) reused=nrow(inputs)-length(commands) new=length(commands)
    progress_pmap(run,commands;progress=Progress(length(commands),desc="Fig.4 diffusion sweep",showspeed=true))
    for row in eachrow(inputs)
        bank = reshape(reinterpret(Int16,read(row.stem*".bin")),(6,1801,row.paths))
        @assert all(bank .>= 0) && all(bank[1,:,:] .== 20 .* bank[2,:,:] .+ 30 .* bank[3,:,:])
        @assert all(bank[1,:,:] .<= 5000) && all(bank[:,1,:] .== [0,0,0,4991,4981,4971])
        @assert all(bank[4,:,:] .>= bank[5,:,:]) && all(bank[5,:,:] .>= bank[6,:,:])
        if binding_accessibility
            metadata = Dict("status"=>"complete","durable_count"=>row.paths,"L"=>5000,"dt"=>1,
                "parameters"=>Dict("D"=>row.D,"ic"=>0,"k12"=>row.k12,"k21"=>row.k21,"reps"=>row.paths,"seed"=>row.seed,"k_on"=>row.k_on,"k_off"=>row.k_off),
                "simulator_source_sha256"=>source_hash,"simulator_binary_sha256"=>binary_hash)
            open(row.stem*".access.json","w") do io; JSON.print(io,metadata,2); end
        end
    end
    open(joinpath(output,"parameters.json"),"w") do io
        JSON.print(io,Dict("D"=>diffusion_grid,"k12"=>representative_rates,"k21"=>(binding_accessibility ? 1e-4 : 1e-6),
            "k_on"=>(binding_accessibility ? binding_grid : [1e-4]),"k_off"=>(binding_accessibility ? binding_grid : [1e-3]),
            "ka"=>(binding_accessibility ? binding_grid : 1e-4),"kd"=>(binding_accessibility ? binding_grid : 1e-3),"L"=>5000,"a1"=>20,"a2"=>30,"minimum_paths"=>paths,
            "initial"=>"empty","time_grid"=>"0:1:1800","validation"=>"PASS",
            "accessibility_tolerance"=>0.05,"coverage_rms_tolerance"=>0.005),2)
    end
    rmprocs(workers())
    plotter = joinpath(root,"gap_accessibility_analysis_k2_scanning.jl")
    plot_command = `julia --project=$root $plotter --convergence $output`
    run(binding_accessibility ? `$plot_command --heatmap --binding-plane` : (heatmap_scan ? `$plot_command --heatmap` : plot_command))
    exit()
end

function simu_fname(exp_label,simu_label,count)
    return "$simupath/rsa_plot_$(exp_label)_$(simu_label)_$count.csv"
end


L = 5000

simupath = "$(pwd())/data_simu"
# initialize
if length(ARGS) == 1
    exp_label = ARGS[1]
else
    exp_label="landscape"
end

simu_label = "diffusion_scanning"
gaps_type = "none"
figpath = "./figs"
k_ons = [10.0^i for i in -4:1:-4]
k_offs = [10.0^i for i in -3:1:-3]
v_opens = [10.0^i for i in -6:0.5:-6]
v_closes = [10.0^i for i in -2:0.5:-2]
folds = [1]
Ls = [L]
T1 = 1800.0
T2 = 0.0
N = 100
Ds = [10.0^x for x in -6:1:0] # diffusion rate (nucleotide^2) per second
cmds = Array{Cmd,1}()
count = 0

for k_on in k_ons
    for k_off in k_offs
        # k_off = k_on*K_D
        for v_open in v_opens
            # for K_d in K_D
                # v_close = K_d*v_open
            for v_close in v_closes
                # push!(df,(k_on,k_off,v_open,v_close))
                for L in Ls
                    for fold in folds
                        for D in Ds
                            global count += 1
                            if !isfile(simu_fname(exp_label,simu_label,count))
                                cmd=`julia simu_base.jl $k_on $k_off $v_open $v_close $fold $L $T1 $T2 $N $(exp_label) $(simu_label)_$count $gaps_type $D 5`
                                push!(cmds,cmd)
                            end
                        end
                    end
                end
            end
        else
            @assert completed_access(row.stem,row.D,row.k12,row.seed;k21=row.k21)
        end
        @assert completed_access(row.stem,row.D,row.k12,row.seed;ka=binding_accessibility ? row.k_on : 1e-4,kd=binding_accessibility ? row.k_off : 1e-3,k21=row.k21)
        @assert JSON.parsefile(row.stem*".access.json")["parameters"]["reps"]==row.paths
    end
end
# end
println("command length: $(length(cmds))")
# use distributed storage for parallel execution.
# randomize cmds for better speed estimates
using Random
cmds = shuffle(cmds)
progress_pmap(run,cmds; 
progress=Progress(length(cmds),desc="running for the landscape", 
        showspeed=true, color=:white)
        )
try # clear old data
rm("$simupath/rsa_plot_$(exp_label)_$(simu_label).csv")
@info "old data deleted and removed"
catch
@info "no old data detected, saving..."
end

# first print header to rsa_plot_$(exp_label)_$(simu_label).csv
cols = [
    "k_on",
    "k_off",
    "v_open",
    "v_close",
    "fold",
    "L",
    "T1",
    "T2",
    "D1",
    "Id",
]

dt = 5
ts = [string(i) for i in 0:dt:2400] 
cols = [cols; ts]
# concatenate the columns by ","
header = join(cols, ",")
# write the header to the file
open("$simupath/rsa_plot_$(exp_label)_$(simu_label).csv","a") do output
    println(output,header)
end
for i in 1:count
    try
        open("$simupath/rsa_plot_$(exp_label)_$(simu_label)_$i.csv","r") do input
            open("$simupath/rsa_plot_$(exp_label)_$(simu_label).csv","a") do output
                n = countlines(input)
                record = 0
                seekstart(input)
                for k in 1:n
                    line = readline(input)
                    println(output,line)
                    record = record + 1
                end
                # println(record)
            end
        end
    catch
    end
end
for i in 1:count
    try
        rm("$simupath/rsa_plot_$(exp_label)_$(simu_label)_$i.csv")
    catch
    end
end
for i in 1:count
    try
        open("$simupath/rsa_$(gaps_type)_gaps_$(exp_label)_$(simu_label)_$i.csv","r") do input
            open("$simupath/rsa_$(gaps_type)_gaps_$(exp_label)_$(simu_label).csv","a") do output
                n = countlines(input)
                record = 0
                seekstart(input)
                for k in 1:n
                    line = readline(input)
                    println(output,line)
                    record = record + 1
                end
                # println(record)
            end
        end
    catch
    end
end
for i in 1:count
try
    rm("$simupath/rsa_$(gaps_type)_gaps_$(exp_label)_$(simu_label)_$i.csv")
catch
end
end

## Read the CSV file and recompress it, delete the original file
using DataFrames, CSV
df = CSV.read("$simupath/rsa_plot_$(exp_label)_$(simu_label).csv", DataFrame)
CSV.write("$simupath/rsa_plot_$(exp_label)_$(simu_label).csv.gz",df; compress=true)
rm("$simupath/rsa_plot_$(exp_label)_$(simu_label).csv")


# when completed, send a notification
# to my email address
# using ssmtp -t 
# to send email
email_addr = "xiangting.li@ucla.edu"
email_body = """
From: Automata <$(email_addr)>
To: Xiangting <$(email_addr)>
Subject: RSA landscape simulation completed

A total of  $(count) simulations have been completed.
The results are saved in $(simupath)/rsa_plot_$(exp_label)_$(simu_label).csv

Automata
"""

# save email body to a file
open("email_body_$(exp_label)_$(simu_label).txt","w") do f
    println(f,email_body)
end
# send email
run(pipeline(`ssmtp -t`, stdin = "email_body_$(exp_label)_$(simu_label).txt"))
# remove email body file
rm("email_body_$(exp_label)_$(simu_label).txt")

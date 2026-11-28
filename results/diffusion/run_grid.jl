# One long-lived Julia process owns a streaming experiment run.
using JSON,SHA,Printf,DelimitedFiles,Statistics
include(joinpath(@__DIR__,"production_reduced.jl"))
include(joinpath(@__DIR__,"experiment_metric.jl"))
include(joinpath(@__DIR__,"experiment_plot.jl"))
hashfile(p)=open(io->bytes2hex(sha256(io)),p)
savejson(p,x)=atomic_write(io->JSON.print(io,x,2),p)
function check_bank(x,c)
    @assert all(x[:,:,1].==20 .* x[:,:,2].+30 .* x[:,:,3])
    @assert all(x[:,:,1].<=c["L"]) && all(x[:,:,1:3].>=0)
    @assert all(x[:,1,2].==c["initial_n1"]) && all(x[:,1,3].==c["initial_n2"])
end
function verified_process(cmd)
    process=run(cmd;wait=false);pid=getpid(process)
    before=read(ignorestatus(Cmd(["ps","-p",string(pid),"-o","pid=,stat=,pcpu=,rss=,args="])),String)
    println("PROCESS_START pid=",pid," ps=",strip(before));flush(stdout)
    wait(process)
    after=read(ignorestatus(Cmd(["ps","-p",string(pid),"-o","pid=,stat=,args="])),String)
    println("PROCESS_EXIT pid=",pid," code=",process.exitcode," ps=",repr(strip(after)));flush(stdout)
    success(process)||error("external process failed: $cmd")
end
function main_grid(configpath;migrate=false)
    started=time()
    configpath=abspath(configpath);c=JSON.parsefile(configpath)
    out=joinpath(dirname(configpath),"out");mkpath(out)
    lock=open(joinpath(out,"run.lock"),"a")
    ccall(:flock,Cint,(Cint,Cint),Base.fd(lock),2)==0||error("cannot acquire run lock")
    try
        gate=IOBuffer()
        open(joinpath(out,"run.log"),"a+") do log
            seekend(log);start=position(log)
            try
                redirect_stdout(log) do; selftest() end
            catch e
                println(log,"SELFTEST FAIL: ",sprint(showerror,e));flush(log);rethrow()
            end
            flush(log);seek(log,start);write(gate,read(log))
        end
        gate_text=String(take!(gate));print(gate_text);flush(stdout)
        for k in ("L","paths","initial_n1","initial_n2");@assert c[k] isa Integer end
        @assert c["L"]>0 && c["paths"]>0 && c["dt"]>0 && c["T"]>0 && c["D"]>=0
        @assert min(c["initial_n1"],c["initial_n2"])>=0 && 20c["initial_n1"]+30c["initial_n2"]<=c["L"]
        frames=round(Int,c["T"]/c["dt"])+1;@assert isapprox((frames-1)*c["dt"],c["T"])
        @assert get(c,"metric_stride",1)==1 "published grid must use all model frames"
        axes=get(c,"axes",nothing)
        if axes===nothing
            names=haskey(c,"kon_grid") ? ("k_on","k_off") : ("k12","k21")
            keys=haskey(c,"kon_grid") ? ("kon_grid","koff_grid") : ("k12_grid","k21_grid")
            axes=[Dict("name"=>names[i],"values"=>c[keys[i]]) for i in 1:2]
        end
        @assert length(axes)==2 && axes[1]["name"]!=axes[2]["name"]
        defaults=Dict("k12"=>get(c,"k12",1e-3),"k21"=>get(c,"k21",1e-4),"k_on"=>get(c,"k_on",1e-4),"k_off"=>get(c,"k_off",1e-3))
        for axis in axes
            @assert haskey(defaults,axis["name"]) && !isempty(axis["values"]) && all(x->isfinite(x)&&x>0,axis["values"])
        end
        axis1,axis2=(axis["values"] for axis in axes)
        extended=any(axis["name"] in ("k_on","k_off") for axis in axes)
        header=join([axis["name"] for axis in axes],",")*(extended ? ",D,W2_markov,W2_ode,mean_coverage" : ",W2_markov,W2_ode")
        existing=joinpath(@__DIR__,"production/fig3_D100_dt1_i1_reduced.bin")
        regression=joinpath(out,"defaults_regression")
        run_reduced(3.162277660168379e-6,0.0001,4000,regression,75010000)
        sha_old=hashfile(existing);sha_new=hashfile(regression*".bin")
        sha_old==sha_new||error("FATAL default bank regression FAIL")
        savejson(joinpath(out,"default_regression.json"),Dict("status"=>"PASS","existing"=>existing,"rerun"=>regression*".bin","existing_sha256"=>sha_old,"rerun_sha256"=>sha_new))
        println("DEFAULT_REGRESSION PASS sha256=",sha_new);flush(stdout)
        src=joinpath(ROOT,"src/spatial/sim_hazard_1s.cpp");exe=joinpath(out,"sim_hazard")
        sourcefiles=[src,SOURCE,@__FILE__,joinpath(@__DIR__,"production_reduced.jl"),joinpath(@__DIR__,"wasserstein_metric.jl"),joinpath(@__DIR__,"experiment_metric.jl"),joinpath(@__DIR__,"experiment_plot.jl")]
        sources=Dict(p=>hashfile(p) for p in sourcefiles)
        identity=Dict("schema"=>"julia-grid-v1","config_sha256"=>hashfile(configpath),"sources"=>sources,"parameters"=>c)
        idpath=joinpath(out,"experiment_identity.json")
        legacy_config_hash=nothing
        if isfile(idpath)
            old=JSON.parsefile(idpath)
            if get(old,"schema","")!="julia-grid-v1"
                migrate||error("legacy Python identity requires explicit --migrate-python validation")
                @assert old["parameters"]==c
                legacy_config_hash=old["config_sha256"]
                @assert old["cpp_sha256"]==hashfile(src) && old["reduced_source_sha256"]==SOURCE_SHA256
                @assert hashfile(exe)==old["binary_sha256"]
                atomic_write(io->write(io,read(idpath)),idpath*".python_archive")
                println("MIGRATION validated Python config, core source and binary identities")
            else
                if old!=identity
                    migrate||error("resume config/source identity mismatch")
                    @assert old["parameters"]==c && old["config_sha256"]==identity["config_sha256"]
                    for (file,sha) in old["sources"]
                        file==(@__FILE__) && continue
                        @assert sources[file]==sha "execution migration changed model/metric source"
                    end
                    atomic_write(io->write(io,read(idpath)),idpath*".serial_archive")
                    println("MIGRATION verified scheduling-only driver change")
                end
            end
        elseif any(endswith(p,".bin") && !(p in ("defaults_regression.bin","defaults_regression_reduced.bin")) for p in readdir(out))
            error("orphan banks without experiment provenance")
        end
        grid=[merge(copy(defaults),Dict(axes[1]["name"]=>a,axes[2]["name"]=>b)) for a in axis1 for b in axis2]
        command=Cmd(["g++","-O3","-fopenmp","-DLATTICE=$(c["L"])","-DNSNAP=$frames","-DSNAP_DT=$(c["dt"])","-DINITIAL_N1=$(c["initial_n1"])","-DINITIAL_N2=$(c["initial_n2"])",src,"-o",exe])
        verified_process(command)
        provenance=joinpath(out,"binary.json")
        if isfile(provenance)
            @assert JSON.parsefile(provenance)["binary_sha256"]==hashfile(exe) "rebuilt binary hash mismatch"
        end
        savejson(provenance,Dict("source_sha256"=>hashfile(src),"binary_sha256"=>hashfile(exe),"command"=>string(command)))
        savejson(idpath,identity)
        slots=get(c,"slots",4);@assert 1<=slots<=4 && Threads.nthreads()>=slots "Julia threads must cover configured slots (1..4)"
        rows=Vector{Vector{Float64}}(undef,length(grid))
        jobs=Channel{Int}(length(grid))
        for pos in eachindex(grid);put!(jobs,pos) end
        close(jobs)
        @sync for slot in 1:slots
        Threads.@spawn for pos in jobs
            parameters=grid[pos]
            k12,k21,kon,koff=(parameters[key] for key in ("k12","k21","k_on","k_off"))
            cell_started=time()
            idx=pos-1;stem=joinpath(out,@sprintf("cell_%03d",idx));meta=stem*".json";redstem=stem*"_reduced"
            if isfile(meta)
                m=JSON.parsefile(meta);@assert m["status"]=="complete" && m["config_sha256"] in (hashfile(configpath),legacy_config_hash)
                for (file,key) in [(stem*".bin","full_sha256"),(redstem*".bin","reduced_sha256"),(redstem*"_ode.csv","ode_sha256"),(stem*".csv","metric_sha256")]
                    hashfile(file)==m[key]||error("resume artifact hash mismatch: $file")
                end
                @assert get(m,"k_on",1e-4)==kon && get(m,"k_off",1e-3)==koff
                @assert m["k12"]==k12 && m["k21"]==k21 && m["source_sha256"]==SOURCE_SHA256
                @assert m["cpp_sha256"]==hashfile(src) && m["binary_sha256"]==hashfile(exe)
                metric=readdlm(stem*"_metric.csv",',',Float64;skipstart=1);@assert size(metric,1)==frames
                @assert metric[:,1]==collect(0:frames-1).*c["dt"]
                rm=JSON.parsefile(redstem*"_run.json");@assert rm["seed_start"]==c["reduced_seed_start"]+idx*c["paths"]
                full=permutedims(reshape(reinterpret(Int16,read(stem*".bin")),5,frames,c["paths"]),(3,2,1))
                reduced=reshape(reinterpret(Int16,read(redstem*".bin")),c["paths"],frames,3)
                check_bank(full,c);check_bank(reduced,c)
                if m["config_sha256"]!=hashfile(configpath)
                    atomic_write(io->write(io,read(meta)),meta*".python_archive")
                    m["config_sha256"]=hashfile(configpath);savejson(meta,m)
                end
                rows[pos]=vec(readdlm(stem*".csv",',',Float64;skipstart=1))
                println("RESUME validated cell ",pos);flush(stdout);continue
            end
            df=split(strip(read(Cmd(["df","-Pk",out]),String)),'\n')
            parse(Int,split(df[end])[4])>4*1024^2||error("free disk below 4 GiB")
            tmp=stem*".tmp";seed=c["seed_start"]+idx*c["paths"]
            cmd=Cmd([exe,string(c["D"]),"1",string(k12),string(k21),string(c["paths"]),tmp,string(seed),string(kon),string(koff)])
            verified_process(addenv(cmd,"OMP_NUM_THREADS"=>"1"))
            full=permutedims(reshape(reinterpret(Int16,read(tmp*".bin")),5,frames,c["paths"]),(3,2,1));check_bank(full,c)
            reduced,ode=run_reduced(Float64(k12),Float64(k21),c["paths"],redstem,c["reduced_seed_start"]+idx*c["paths"]-1;capacity=c["L"],horizon=c["T"],spacing=c["dt"],initial1=c["initial_n1"],initial2=c["initial_n2"],kon=kon,koff=koff)
            check_bank(reduced,c)
            elapsed=@elapsed values=bank_w2_series(full,reduced,ode,c["L"],c["dt"])
            @assert all(isfinite,values)
            atomic_write(stem*"_metric.csv") do io
                println(io,"t,W2_markov,W2_ode")
                for j in 1:frames;println(io,(j-1)*c["dt"],",",values[j,1],",",values[j,2]) end
            end
            coverage=mean(full[:,:,1])/c["L"]
            row=Float64[parameters[axis["name"]] for axis in axes]
            append!(row,extended ? [c["D"],mean(values[:,1]),mean(values[:,2]),coverage] : [mean(values[:,1]),mean(values[:,2])])
            atomic_write(stem*".csv") do io;println(io,header);println(io,join(row,',')) end
            mv(tmp*".bin",stem*".bin";force=true);mv(tmp*"_totals.csv",stem*"_totals.csv";force=true)
            m=Dict("status"=>"complete","k_on"=>kon,"k_off"=>koff,"mean_coverage"=>coverage,"k12"=>k12,"k21"=>k21,"full_sha256"=>hashfile(stem*".bin"),"reduced_sha256"=>hashfile(redstem*".bin"),"ode_sha256"=>hashfile(redstem*"_ode.csv"),"metric_sha256"=>hashfile(stem*".csv"),"config_sha256"=>hashfile(configpath),"source_sha256"=>SOURCE_SHA256,"cpp_sha256"=>hashfile(src),"binary_sha256"=>hashfile(exe),"metric_frames"=>frames,"metric_wall_seconds"=>elapsed,"cell_wall_seconds"=>time()-cell_started,"slot"=>slot,"full_seed_start"=>seed,"L"=>c["L"],"T"=>c["T"],"dt"=>c["dt"],"D"=>c["D"],"paths"=>c["paths"])
            savejson(meta,m);rows[pos]=row
            println("CELL ",pos,"/",length(grid)," PASS metric_seconds=",elapsed);flush(stdout)
            full=nothing;reduced=nothing;ode=nothing
        end
        end
        atomic_write(joinpath(out,"heatmap.csv")) do io
            println(io,"# ",replace(strip(gate_text),'\n'=>"; ")," ; mean W2 squared; metric_frames=",frames)
            println(io,header)
            for row in rows;println(io,join(row,',')) end
        end
        atomic_write(io->write(io,read(joinpath(out,"heatmap.csv"))),joinpath(out,"w2_heatmap.csv"))
        render_grid(joinpath(out,"heatmap.csv"),out;condition=get(c,"condition_overlay","none"),diffusion=c["D"])
        savejson(joinpath(out,"COMPLETE.json"),Dict("status"=>"PASS","cells"=>length(rows),"wall_seconds"=>time()-started,"metric_frames"=>frames,"csv_sha256"=>hashfile(joinpath(out,"heatmap.csv"))))
    finally
        close(lock)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    main_grid(ARGS[1];migrate=any(x->x in ("--migrate-python","--migrate-execution"),ARGS))
end

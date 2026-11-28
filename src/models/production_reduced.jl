# Reduced-model production runs
# CLI: k12 k21 paths stem seed [L T dt [n1 n2]]. Writes <stem>_*.bin/_csv and a run manifest.
#
include(joinpath(@__DIR__, "..", "common.jl"))
# Shared reduced-model driver. Original five-argument CLI remains supported.
using Random, Printf, SHA, JSON

const SOURCE=joinpath(ROOT,"reduced_markov_base.jl")
const SOURCE_SHA256=bytes2hex(sha256(read(SOURCE)))
const SOURCE_TAG="reduced_markov_base.jl@"*SOURCE_SHA256
durable(io)=(flush(io);ccall(:fsync,Cint,(Cint,),Base.fd(io)))
function atomic_write(writer,path)
    tmp=path*".tmp.$(getpid())"
    open(tmp,"w") do io;writer(io);durable(io) end
    mv(tmp,path;force=true)
end
# Load the one source of rates and updates, with zero requested trajectories.
saved_args=copy(ARGS)
empty!(ARGS);append!(ARGS,["0.0001","0.001","0.001","0.0001","1","5000","1800.0","0.0","0","production","load_only","none","0.01","1"])
mkpath(joinpath(ROOT,"results","diffusion","production_reduced_work","data_simu"))
cd(joinpath(ROOT,"results","diffusion","production_reduced_work")) do
    include(SOURCE)
end
empty!(ARGS);append!(ARGS,saved_args)
function selftest()
    testmod=Module(:ReferenceReactionTest)
    for name in (:Params, :r₁, :r₂, :r₋₁, :r₋₂, :a₁, :a₂)
        Core.eval(testmod, :(const $name = $(getfield(Main,name))))
    end
    Core.eval(testmod, :(draws=Float64[]))
    Core.eval(testmod, :(scripted_rand()=popfirst!(draws)))
    source=read(SOURCE,String)
    firstidx=findfirst("function gillespie_simulation!",source).start
    lastidx=findfirst("function align_trajectory_to_time_grid",source).start-1
    Base.include_string(testmod,replace(source[firstidx:lastidx],"rand()"=>"scripted_rand()"),SOURCE)
    simulate=getfield(testmod,:gillespie_simulation!); draws=getfield(testmod,:draws)
    p=Params(k₁=0.,k₂=0.,k₋₁=0.,k₋₂=1.,L=200)
    append!(draws,[exp(-0.2),0.5,exp(-2.),0.5])
    x,y,t=[3],[2],[0.]
    Base.invokelatest(simulate,p,1.;n₁_history=x,n₂_history=y,t_history=t)
    @assert (x[2],y[2])==(4,1) "contraction did not preserve particle"
    println("SELFTEST contraction PASS")
    empty!(draws)
    p=Params(k₁=1e6,k₂=0.,k₋₁=0.,k₋₂=1.,L=200)
    total=r₁(8,1;params=p)+r₋₂(8,1;params=p)
    append!(draws,[exp(-total*0.1),0.,exp(-total*0.1),1-eps(),0.,0.5])
    x,y,t=[8],[1],[0.]
    Base.invokelatest(simulate,p,0.25;n₁_history=x,n₂_history=y,t_history=t)
    @assert (x[2],y[2])==(8,1) "overcapacity adsorption was not rolled back"
    @assert (x[3],y[3])==(9,0) && t[3]>t[2] "simulation froze after rollback"
    println("SELFTEST capacity rollback and continuation PASS")
    p=Params(k₁=1e-4,k₂=1e-6,k₋₁=1e-3,k₋₂=1e-6,L=200)
    for n1 in 0:10, n2 in 0:6
        20n1+30n2>200 && continue
        rates=(r₁(n1,n2;params=p),r₂(n1,n2;params=p),r₋₁(n1,n2;params=p),r₋₂(n1,n2;params=p))
        @assert all(isfinite,rates) && all(>=(0),rates) && sum(rates)>0
    end
    println("SELFTEST valid-state rates nonzero PASS")
end
function reduced_ode(params,times,initial1,initial2;step=0.05)
    function drift(x)
        n1,n2=x
        @assert min(n1,n2)>=-1e-10 && 20n1+30n2<=params.L+1e-8
        on=r₁(n1,n2;params=params); expand=r₂(n1,n2;params=params)
        off=r₋₁(n1,n2;params=params); contract=r₋₂(n1,n2;params=params)
        [on-expand-off+contract,expand-contract]
    end
    x=Float64[initial1,initial2];t=0.;out=zeros(length(times),2)
    for (j,target) in enumerate(times)
        while t<target
            h=min(step,target-t)
            k1=drift(x);k2=drift(x+h/2*k1);k3=drift(x+h/2*k2);k4=drift(x+h*k3)
            x += h/6*(k1+2k2+2k3+k4);t=min(target,t+h)
        end
        out[j,:]=x
    end
    out
end
# Manuscript Eq. (hydro_SDE) multiplied by L: chemical Langevin equation of the same four channels,
# Euler-Maruyama with reflection into {n1>=0, n2>=0, a1 n1 + a2 n2 <= L}. Returns counts and reflections.
# reflection=:normal mirrors across the face (the manuscript); :cla mirrors along the drift at the face,
# gamma=mu/|mu|, the constrained Langevin approximation of Anderson, Higham, Leite & Williams (2019).
function reduced_sde(params,times,initial1,initial2;step=0.05,rng=Random.default_rng(),reflection=:normal)
    @assert reflection in (:normal,:cla)
    nrm=[a₁,a₂]/hypot(a₁,a₂)
    function clip!(x)
        x[1]=max(x[1],0.);x[2]=max(x[2],0.)
        excess=a₁*x[1]+a₂*x[2]-params.L
        excess>0&&(x[1]=max(x[1]-excess/a₁,0.);x[2]=(params.L-a₁*x[1])/a₂)
    end
    function reflect(x)
        hits=0
        for _ in 1:8
            inside=true
            if x[1]<0;x[1]=-x[1];inside=false end
            if x[2]<0;x[2]=-x[2];inside=false end
            excess=(a₁*x[1]+a₂*x[2]-params.L)/hypot(a₁,a₂)
            if excess>0;x.-=2excess*nrm;inside=false end
            inside&&break;hits+=1
        end
        clip!(x)
        hits
    end
    # Drift at a boundary point; zero beyond the jamming face, where the rates are undefined.
    function drift(y1,y2)
        a₁*y1+a₂*y2>params.L*(1+1e-12)&&return (0.,0.)
        on=r₁(y1,y2;params=params); expand=r₂(y1,y2;params=params)
        off=r₋₁(y1,y2;params=params); contract=r₋₂(y1,y2;params=params)
        (on-expand-off+contract,expand-contract)
    end
    # Symmetrized Euler for oblique reflection (Bossy, Gobet & Talay 2004, as used by AHLW): an overshoot
    # of depth d past a face with inward normal n is mirrored along gamma, x += 2d gamma/(gamma.n).
    # Where the drift has no inward component (the corner n1=n2=0 for the n2 face) it falls back to n.
    function reflect_cla(x)
        hits=0
        for _ in 1:8
            if x[2]<0
                n=(0.,1.);depth=-x[2];b=(max(x[1],0.),0.)
            elseif x[1]<0
                n=(1.,0.);depth=-x[1];b=(0.,x[2])
            else
                excess=a₁*x[1]+a₂*x[2]-params.L
                excess<=0&&break
                c=hypot(a₁,a₂);n=(-a₁/c,-a₂/c);depth=excess/c;b=(max(x[1]-a₁*excess/c^2,0.),max(x[2]-a₂*excess/c^2,0.))
            end
            g=drift(b...);inward=g[1]*n[1]+g[2]*n[2]
            inward<=1e-9*hypot(g...)&&(g=n;inward=1.)
            x[1]+=2depth/inward*g[1];x[2]+=2depth/inward*g[2];hits+=1
        end
        clip!(x)
        hits
    end
    bounce=reflection==:cla ? reflect_cla : reflect
    x=Float64[initial1,initial2];t=0.;out=zeros(length(times),2);hits=0
    for (j,target) in enumerate(times)
        while t<target
            h=min(step,target-t)
            on=r₁(x[1],x[2];params=params); expand=r₂(x[1],x[2];params=params)
            off=r₋₁(x[1],x[2];params=params); contract=r₋₂(x[1],x[2];params=params)
            w1=sqrt(h*max(on+off,0.))*randn(rng); w2=sqrt(h*max(expand+contract,0.))*randn(rng)
            x[1]+=h*(on-expand-off+contract)+w1-w2; x[2]+=h*(expand-contract)+w2
            hits+=bounce(x);t=min(target,t+h)
        end
        out[j,:]=x
    end
    out,hits
end
function run_reduced(k12,k21,paths,stem,base;capacity=5000,horizon=1800.,spacing=1.,initial1=0,initial2=0,kon=1e-4,koff=1e-3)
    stem=abspath(stem);horizon=Float64(horizon);spacing=Float64(spacing)
    @assert paths>0 && horizon>0 && spacing>0 && isapprox(horizon/spacing,round(horizon/spacing);atol=1e-9)
    @assert min(initial1,initial2)>=0 && 20initial1+30initial2<=capacity
    times=collect(0.:spacing:horizon)
    params=Params(k₁=kon,k₂=k12,k₋₁=koff,k₋₂=k21,L=capacity)
    time_identity=capacity==5000&&horizon==1800&&spacing==1 ? "0:1:1800" : "0:$spacing:$horizon"
    identity=join([string(k12),string(k21),string(paths),string(base+1),string(capacity),time_identity,"covered,N1,N2",SOURCE_SHA256],"\n")
    if initial1!=0||initial2!=0;identity*="\ninitial=$initial1,$initial2" end
    if kon!=1e-4 || koff!=1e-3; identity*="\nkon=$kon,koff=$koff" end
    pathdir=stem*"_paths";mkpath(pathdir);config=stem*"_config.txt"
    if isfile(config)
        read(config,String)==identity||error("reduced resume physical inputs/layout/seeds/source mismatch")
    else
        any(endswith(f,".bin") for f in readdir(pathdir))&&error("existing paths without provenance")
        atomic_write(io->write(io,identity),config)
    end
    function one(seed)
        Random.seed!(seed)
        a=[initial1];b=[initial2];tt=[0.]
        gillespie_simulation!(params,horizon;n₁_history=a,n₂_history=b,t_history=tt)
        out=zeros(Int16,length(times),3);idx=1
        for (j,target) in enumerate(times)
            while idx<length(tt)&&tt[idx+1]<=target;idx+=1 end
            out[j,1]=20a[idx]+30b[idx];out[j,2]=a[idx];out[j,3]=b[idx]
        end
        out
    end
    manifest=stem*"_manifest.csv";started=time()
    open(manifest,"a") do mio
        if stat(manifest).size==0;println(mio,"path,seed,status");durable(mio) end
        for r in 1:paths
            final=joinpath(pathdir,@sprintf("path_%06d.bin",r))
            if !isfile(final)
                atomic_write(io->write(io,one(base+r)),final)
                println(mio,r,",",base+r,",complete");durable(mio)
            end
        end
    end
    bank=zeros(Int16,paths,length(times),3)
    for r in 1:paths
        raw=reinterpret(Int16,read(joinpath(pathdir,@sprintf("path_%06d.bin",r))))
        length(raw)==length(times)*3||error("invalid path bank size at path $r")
        bank[r,:,:].=reshape(raw,(length(times),3))
    end
    atomic_write(io->write(io,bank),stem*".bin")
    # Refresh the explicit alias after atomic replacement of the bank inode.
    alias=stem*"_reduced.bin"
    if isfile(alias)
        read(alias)==read(stem*".bin")||error("existing reduced alias mismatch")
    else
        hardlink(stem*".bin",alias)
    end
    atomic_write(stem*"_timing.csv") do io
        if kon==1e-4 && koff==1e-3
            println(io,"k12,k21,paths,threads,wall_seconds,implementation")
            println(io,k12,",",k21,",",paths,",",Threads.nthreads(),",",time()-started,",Julia unchanged reduced_markov_base.jl")
        else
            println(io,"k_on,k_off,k12,k21,paths,threads,wall_seconds,implementation")
            println(io,kon,",",koff,",",k12,",",k21,",",paths,",",Threads.nthreads(),",",time()-started,",Julia unchanged reduced_markov_base.jl")
        end
    end
    metadata=Dict("status"=>"complete","paths"=>paths,"seed_start"=>base+1,"L"=>capacity,"format_version"=>3,"dt"=>spacing,"snapshot_count"=>length(times),"channels"=>["covered","N1","N2"],"times"=>time_identity,"k12"=>k12,"k21"=>k21,"k_on"=>kon,"k_off"=>koff,"D"=>nothing,"figure"=>"unspecified","scope"=>"production","implementation"=>"Julia eta-power","source"=>"reduced_markov_base.jl","source_identity"=>SOURCE_TAG,"source_sha256"=>SOURCE_SHA256,"manifest"=>manifest,"initial_n1"=>initial1,"initial_n2"=>initial2)
    ode=reduced_ode(params,times,initial1,initial2)
    atomic_write(stem*"_ode.csv") do io
        println(io,"t,n1,n2")
        for j in eachindex(times);println(io,times[j],",",ode[j,1],",",ode[j,2]) end
    end
    atomic_write(io->JSON.print(io,metadata),stem*"_run.json")
    bank,ode
end
if abspath(PROGRAM_FILE)==@__FILE__
    if ARGS==["--self-test"]
        try selftest() catch e;println(stderr,"SELFTEST FAIL: ",sprint(showerror,e));rethrow() end
    else
        let
        positional=String[]; rates=Dict{String,Float64}()
        i=1
        while i<=length(ARGS)
            arg=ARGS[i]
            if arg in ("--kon","--koff")
                haskey(rates,arg) && error("duplicate rate flag: $arg")
                i<length(ARGS) || error("missing rate value: $arg")
                rates[arg]=parse(Float64,ARGS[i+1]);i+=2
            elseif startswith(arg,"--")
                error("unknown flag: $arg")
            else
                push!(positional,arg);i+=1
            end
        end
        nbase=length(positional)
        nbase in (5,8,10) || error("k12 k21 paths stem seed [L T dt [n1 n2]] [--kon value] [--koff value] | --self-test; positional arities: 5,8,10")
        all(x->isfinite(x)&&x>=0,values(rates)) || error("rates must be finite and nonnegative")
        selftest()
        k12,k21=parse.(Float64,positional[1:2]);paths=parse(Int,positional[3]);stem=positional[4];base=parse(Int,positional[5])
        capacity=nbase>=8 ? parse(Int,positional[6]) : 5000
        horizon=nbase>=8 ? parse(Float64,positional[7]) : 1800.
        spacing=nbase>=8 ? parse(Float64,positional[8]) : 1.
        initial1=nbase==10 ? parse(Int,positional[9]) : 0
        initial2=nbase==10 ? parse(Int,positional[10]) : 0
        kon=get(rates,"--kon",1e-4);koff=get(rates,"--koff",1e-3)
        run_reduced(k12,k21,paths,stem,base;capacity,horizon,spacing,initial1,initial2,kon,koff)
        end
    end
end

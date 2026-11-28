# Constrained fit to the wild-type traces
# Reads: data_exp, sources/publications/.../para_fitted.csv. Writes: results/fitting/.
#
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))
using Statistics, DelimitedFiles, DifferentialEquations, Parameters, Optim

# The corrected R3.4 fit is deliberately an explicit command-line branch.  The
# historical script below is retained for reproducibility, but must not run
# before (or overwrite) the corrected fit.
if ("--r34" in ARGS || "--r34-constrained" in ARGS || "--r34-fixed-extension" in ARGS || "--r34-baseline" in ARGS)
    using SHA, JSON, Dates, Random

    const R34_ROOT = ROOT
    const R34_BASELINE = "--r34-baseline" in ARGS
    const R34_PARAMETER_CONVENTION = "released_short1_long2_k12_gt_k21_v1"
    const R34_ARCHIVED_PROTOCOL = "--archived-protocol" in ARGS
    const R34_HISTORICAL_SAMPLING = R34_ARCHIVED_PROTOCOL || R34_BASELINE || "--historical-sampling" in ARGS
    const R34_SHORT_EXTENSION_REFERENCE = R34_ARCHIVED_PROTOCOL ? 3.6 : 2.4
    const R34_LONG_EXTENSION_REFERENCE = R34_ARCHIVED_PROTOCOL ? 1.0 : 1.5
    const R34_FIXED_EXTENSION = R34_BASELINE || "--r34-fixed-extension" in ARGS
    const R34_START_FROM = let j=findfirst(==("--start-from"),ARGS)
        j===nothing ? nothing : abspath(ARGS[j+1])
    end
    const R34_LATE_GUARD = "--protect-late" in ARGS
    const R34_LATE_WEIGHT = let j=findfirst(==("--late-weight"),ARGS)
        j===nothing ? 1.0 : parse(Float64,ARGS[j+1])
    end
    @assert isfinite(R34_LATE_WEIGHT) && R34_LATE_WEIGHT>=1
    const R34_LATE_WEIGHT_SUFFIX = R34_LATE_WEIGHT==1 ? "" : "_latew"*replace(string(R34_LATE_WEIGHT),"."=>"p")
    const R34_SMOOTH_EXCHANGE = "--smooth-exchange" in ARGS
    @assert !("--r34-reverse-conversion" in ARGS && "--r34-forward-conversion" in ARGS)
    const R34_REVERSE = "--r34-reverse-conversion" in ARGS
    const R34_ORDER_LABEL = R34_REVERSE ? "k21 > k12" : "k12 > k21"
    const R34_REFERENCE_FACTOR = let j=findfirst(==("--reference-factor"),ARGS)
        j===nothing ? nothing : parse(Float64,ARGS[j+1])
    end
    @assert R34_REFERENCE_FACTOR===nothing || R34_REFERENCE_FACTOR>1
    const R34_EXTENSION_FRACTION = let j=findfirst(==("--extension-fraction"),ARGS)
        j===nothing ? nothing : parse(Float64,ARGS[j+1])
    end
    @assert R34_EXTENSION_FRACTION===nothing || 0<R34_EXTENSION_FRACTION<1
    const R34_SHORT_EXTENSION_LO=R34_EXTENSION_FRACTION===nothing ? 0.1 : 2.4*(1-R34_EXTENSION_FRACTION)
    const R34_SHORT_EXTENSION_HI=R34_EXTENSION_FRACTION===nothing ? 10.0 : 2.4*(1+R34_EXTENSION_FRACTION)
    const R34_LONG_EXTENSION_LO=R34_EXTENSION_FRACTION===nothing ? 0.1 : 1.5*(1-R34_EXTENSION_FRACTION)
    const R34_LONG_EXTENSION_HI=R34_EXTENSION_FRACTION===nothing ? 10.0 : 1.5*(1+R34_EXTENSION_FRACTION)
    const R34_EXTENSION_SUFFIX=R34_EXTENSION_FRACTION===nothing ? "" : "_ext"*string(round(Int,100*R34_EXTENSION_FRACTION))*"pct"
    const R34_ARCHIVED_REFERENCE = R34_ARCHIVED_PROTOCOL || "--archived-reference" in ARGS
    const R34_RATE_REFERENCE = let
        values, names = readdlm(joinpath(ROOT,"sources","publications","ding_publication_simulation","para_fitted.csv"), ',', header=true)
        column(name) = findfirst(==(name),vec(names))
        row = findfirst(==("wt_150mM_salt"),values[:,column("exp_label")])
        R34_ARCHIVED_REFERENCE ? [6e-6,2e-5,4e-5,8e-4] : Float64[values[row,column(name)] for name in ("k_on","v_close","k_off","v_open")]
    end
    const R34_RATE_LOWER=R34_REFERENCE_FACTOR===nothing ? fill(1e-7,4) : R34_RATE_REFERENCE ./ R34_REFERENCE_FACTOR
    const R34_RATE_UPPER=R34_REFERENCE_FACTOR===nothing ? fill(10.0,4) : R34_RATE_REFERENCE .* R34_REFERENCE_FACTOR
    const R34_WINDOW_SUFFIX=R34_REFERENCE_FACTOR===nothing ? "" : "_ref"*string(Int(R34_REFERENCE_FACTOR))

    const R34_INCLUDE50_SUFFIX = "--include50" in ARGS ? "_with50" : ""
    const R34_WEIGHT50=let j=findfirst(==("--weight50"),ARGS)
        j===nothing ? 1.0 : parse(Float64,ARGS[j+1])
    end
    @assert isfinite(R34_WEIGHT50) && 0<R34_WEIGHT50<=1
    const R34_WEIGHT_SUFFIX=R34_WEIGHT50==1.0 ? "" : "_w50_"*replace(string(R34_WEIGHT50),"."=>"p")
    r34_condition_weight(fold)=fold==50 ? R34_WEIGHT50 : 1.0
    const R34_AT_EXCHANGE="--normalize-at-exchange" in ARGS
    @assert !R34_ARCHIVED_PROTOCOL || (!R34_AT_EXCHANGE && R34_FIXED_EXTENSION && R34_REVERSE)
    const R34_NORMALIZATION_SUFFIX=R34_AT_EXCHANGE ? "_norm1800" : ""
    const R34_CONSTRAINED = R34_FIXED_EXTENSION || !("--unconstrained-rates" in ARGS)
    const R34_OUT = joinpath(R34_ROOT, "results", "fitting", (R34_BASELINE ? "ding_released_baseline" : (R34_FIXED_EXTENSION ? (R34_REVERSE ? "fixed_extension_reverse" : "fixed_extension") : (R34_CONSTRAINED ? (R34_REVERSE ? "constrained_reverse" : "constrained") : "")))*R34_WINDOW_SUFFIX*R34_INCLUDE50_SUFFIX*R34_EXTENSION_SUFFIX*R34_WEIGHT_SUFFIX*R34_NORMALIZATION_SUFFIX*(R34_ARCHIVED_PROTOCOL ? "_archivedprotocol" : (R34_ARCHIVED_REFERENCE ? "_archivedref" : "_releasedref"))*(R34_HISTORICAL_SAMPLING && !R34_ARCHIVED_PROTOCOL ? "_historicalsampling" : "")*(R34_SMOOTH_EXCHANGE ? "_smooth_exchange" : "")*R34_LATE_WEIGHT_SUFFIX*(R34_LATE_GUARD ? "_lateguard" : "")*(R34_START_FROM===nothing ? "" : "_restart"))
    const R34_FOLDS = "--include50" in ARGS ? [0,1,4,10,25,50] : [0,1,4,10,25]
    const R34_N = 481
    const R34_REF = R34_AT_EXCHANGE ? (360:360) : (355:358)
    const R34_LATE = 350:R34_N
    const R34_T = collect(5.0:5.0:2405.0)

    function r34_hash(path)
        bytes2hex(sha256(read(path)))
    end

    function r34_read_data(folds=R34_FOLDS)
        @assert R34_T[355] == 1775.0 && R34_T[358] == 1790.0
        means = Vector{Vector{Float64}}()
        sems = Vector{Vector{Float64}}()
        trace_matrices = Matrix{Float64}[]
        counts = Int[]
        for fold in folds
            dir = joinpath(R34_ROOT, "data_exp", "exp_data_lwt$(fold)")
            files = sort(filter(f -> isfile(joinpath(dir, f)), readdir(dir)))
            traces = Vector{Vector{Float64}}()
            for file in files
                vals = parse.(Float64, readlines(joinpath(dir, file)))
                @assert length(vals) >= R34_N "$(file) has fewer than $(R34_N) samples"
                x = vals[1:R34_N]
                z = mean(@view x[R34_REF])
                @assert isfinite(z) && z != 0.0
                push!(traces, x ./ z)
            end
            @assert !isempty(traces) "no traces found in $(dir)"
            μ = [mean(x[i] for x in traces) for i in 1:R34_N]
            se = [std([x[i] for x in traces]; corrected=true) / sqrt(length(traces)) for i in 1:R34_N]
            push!(means, μ)
            push!(sems, se)
            push!(trace_matrices, reduce(hcat, traces)')
            push!(counts, length(traces))
        end
        (means, sems, counts, trace_matrices)
    end

    # This is the same kinetic ODE as the original fit.  Only its physical
    # sampling times and the extension observable are corrected below.
    function r34_rhs!(du,u,p,adsorption_factor)
        η0 = 1 - 20.0*u[1] - 30.0*u[2]
        ρ = u[1] + u[2]
        η = η0 / (η0 + ρ)
        du[1] = p[1] * adsorption_factor * η0 * η^19.0 + p[4] * u[2] - (p[3] + p[2] * η^10.0) * u[1]
        du[2] = p[2] * η^10.0 * u[1] - p[4] * u[2]
    end
    function r34_pretreatment(p)
        rhs! = (du,u,q,t) -> r34_rhs!(du,u,p,1.0)
        solve(ODEProblem(rhs!,[0.0,0.0],(0.0,1800.0)),saveat=0.0:5.0:1800.0,reltol=1e-8,abstol=1e-10)
    end
    # A first-order exchange kernel changes the bath multiplier continuously
    # from 1 to fold. tau=0 retains the instantaneous-exchange model.
    r34_exchange_multiplier(elapsed,fold,tau) = tau<=0 ? Float64(fold) : 1+(fold-1)*(-expm1(-max(elapsed,0.0)/tau))
    function r34_states(fold,p;pre=nothing,exchange_tau=0.0)
        sol1=pre===nothing ? r34_pretreatment(p) : pre
        rhs! = (du,u,q,t) -> r34_rhs!(du,u,p,r34_exchange_multiplier(t-1800.0,fold,exchange_tau))
        endtime=R34_HISTORICAL_SAMPLING ? 2400.0 : 2405.0
        sol2=solve(ODEProblem(rhs!,sol1.u[end],(1800.0,endtime)),saveat=1805.0:5.0:endtime,reltol=1e-8,abstol=1e-10)
        states=vcat(R34_HISTORICAL_SAMPLING ? sol1.u : sol1.u[2:end],sol2.u)
        @assert length(states)==R34_N
        states
    end
    function r34_trace(fold,pvec;pre=nothing)
        states=r34_states(fold,10.0 .^ pvec[1:4];pre=pre,exchange_tau=length(pvec)>6 ? pvec[7] : 0.0)
        raw=[r34_observable(u[1],u[2],pvec[5],pvec[6]) for u in states]
        z=mean(@view raw[R34_REF])
        @assert isfinite(z) && z!=0.0
        raw ./ z
    end

    function r34_observable(u1,u2,short_extension,long_extension;archived=R34_ARCHIVED_PROTOCOL)
        archived ? 1.0+(20.0*long_extension-1.0)*u1+(30.0*long_extension-1.0)*u2 : 1.0+(short_extension-1.0)*20.0*u1+(long_extension-1.0)*30.0*u2
    end

    const R34_ORIGINAL_TRACES = Ref{Any}(nothing)
    r34_time_weights() = [t>=2220.0 ? R34_LATE_WEIGHT : 1.0 for t in R34_T[R34_LATE]]
    function r34_loss(pvec, data)
        means = data[1]
        pre=r34_pretreatment(10.0 .^ pvec[1:4])
        weights=r34_time_weights()
        base_loss=sum(r34_condition_weight(fold)*sum(weights .* (r34_trace(fold, pvec;pre=pre)[R34_LATE] .- means[i][R34_LATE]).^2)/sum(weights)
            for (i, fold) in enumerate(R34_FOLDS))
        if R34_LATE_GUARD
            if R34_ORIGINAL_TRACES[]===nothing
                ref=vcat(log10.(R34_RATE_REFERENCE),[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
                R34_ORIGINAL_TRACES[]=[r34_trace(f,ref) for f in R34_FOLDS]
            end
            late=findall(>=(2220.0),R34_T)
            for (i,f) in enumerate(R34_FOLDS)
                target=mean((R34_ORIGINAL_TRACES[][i][late].-means[i][late]).^2)
                actual=mean((r34_trace(f,pvec;pre=pre)[late].-means[i][late]).^2)
                base_loss+=1e4*max(actual-target,0.0)^2/max(target,1e-12)
            end
        end
        base_loss
    end

    function r34_write_csv(path, header, rows)
        open(path, "w") do io
            println(io, join(header, ","))
            for row in rows
                println(io, join(string.(row), ","))
            end
        end
    end

    function r34_fit(data, start, lower, upper; iterations=200)
        optimize(p -> r34_loss(p, data), lower, upper, start, Fminbox(LBFGS()),
                 Optim.Options(iterations=iterations, show_trace=false, store_trace=false))
    end

    function r34_bootstrap_data(rng, traces)
        means = Vector{Vector{Float64}}()
        sems = Vector{Vector{Float64}}()
        counts = Int[]
        sampled = Vector{Matrix{Float64}}()
        for matrix in traces
            n = size(matrix, 1)
            indices = rand(rng, 1:n, n)
            draw = matrix[indices, :]
            μ = vec(mean(draw; dims=1))
            se = [std(draw[:, i]; corrected=true) / sqrt(n) for i in 1:R34_N]
            push!(means, μ); push!(sems, se); push!(counts, n); push!(sampled, draw)
        end
        (means, sems, counts, sampled)
    end

    function r34_interior_start(p, lower, upper)
        ε = 1e-6
        [clamp(p[i], lower[i] + ε, upper[i] - ε) for i in eachindex(p)]
    end

    function r34_quantile(values, q)
        quantile(filter(isfinite, values), q)
    end

    # Constrained coordinates enforce the selected conversion ordering and beta_20 > alpha_30
    # without changing the kinetic ODE or observable. Logistic differences are
    # finite in the optimizer, so the inequalities are strict.
    r34_sigmoid(x) = inv(1 + exp(-x))
    r34_rate_order(p)=R34_REVERSE ? p[4]>p[2] : p[2]>p[4]
    function r34_constrained_physical(q)
        tau = R34_SMOOTH_EXCHANGE ? 10.0^q[end] : nothing
        q = R34_SMOOTH_EXCHANGE ? q[1:end-1] : q
        if R34_FIXED_EXTENSION
            logka, logbase, logkd, dr = q
            beta, da = R34_LONG_EXTENSION_REFERENCE, nothing
        else
            logka, logbase, logkd, beta, dr, da = q
        end
        small=10.0^logbase
        large_index=R34_REVERSE ? 4 : 2
        large_lo=max(small,R34_RATE_LOWER[large_index])
        large_hi=R34_RATE_UPPER[large_index]
        large=large_lo+(large_hi-large_lo)*r34_sigmoid(dr)
        k12,k21=R34_REVERSE ? (small,large) : (large,small)
        alpha_lo=max(beta,R34_SHORT_EXTENSION_LO)
        alpha=R34_FIXED_EXTENSION ? R34_SHORT_EXTENSION_REFERENCE : alpha_lo+(R34_SHORT_EXTENSION_HI-alpha_lo)*r34_sigmoid(da)
        physical = [logka,log10(k12),logkd,log10(k21),alpha,beta]
        R34_SMOOTH_EXCHANGE ? vcat(physical,tau) : physical
    end
    function r34_logit_fraction(x)
        x <= 0.0 && return -30.0
        x >= 1.0 && return 30.0
        log(x / (1.0 - x))
    end
    function r34_constrained_start(p)
        @assert r34_rate_order(p) && p[5]>p[6]
        small,large=minmax(10.0^p[2],10.0^p[4])
        beta,alpha=p[6],p[5]
        large_index=R34_REVERSE ? 4 : 2
        large_lo=max(small,R34_RATE_LOWER[large_index])
        dr=r34_logit_fraction((large-large_lo)/(R34_RATE_UPPER[large_index]-large_lo))
        alpha_lo=max(beta,R34_SHORT_EXTENSION_LO)
        da=r34_logit_fraction((alpha-alpha_lo)/(R34_SHORT_EXTENSION_HI-alpha_lo))
        q = R34_FIXED_EXTENSION ? [p[1],log10(small),p[3],dr] : [p[1],log10(small),p[3],beta,dr,da]
        R34_SMOOTH_EXCHANGE ? vcat(q,log10(length(p)>6 ? p[7] : 60.0)) : q
    end

    function r34_ordered_bootstrap(data,pbest,lower,upper,n)
        path=joinpath(R34_OUT,"bootstrap_results.csv")
        header=["replicate","loss","converged","iterations","log10_ka","log10_k12","log10_kd","log10_k21","beta_20","alpha_30"]
        R34_SMOOTH_EXCHANGE && push!(header,"exchange_tau_s")
        existing=isfile(path) ? readlines(path)[2:end] : String[]
        @assert length(existing)<=n
        rng=MersenneTwister(20261028)
        draws=[r34_bootstrap_data(rng,data[4]) for _ in 1:n]
        done=Set(parse(Int,split(line,',')[1]) for line in existing)
        io_lock=ReentrantLock()
        isfile(path) || r34_write_csv(path,header,Any[])
        Threads.@threads :dynamic for b in 1:n
            b in done && continue
            draw=draws[b]
            q=r34_interior_start(r34_constrained_start(pbest),lower,upper)
            res=optimize(q -> r34_loss(r34_constrained_physical(q),draw),lower,upper,q,Fminbox(LBFGS()),Optim.Options(iterations=100,show_trace=false))
            x=r34_constrained_physical(res.minimizer)
            if R34_SMOOTH_EXCHANGE
                reference=vcat(log10.(R34_RATE_REFERENCE),[2.4,1.5,pbest[7]])
                q2=r34_interior_start(r34_constrained_start(reference),lower,upper)
                res2=optimize(q -> r34_loss(r34_constrained_physical(q),draw),lower,upper,q2,Fminbox(LBFGS()),Optim.Options(iterations=100,show_trace=false))
                if res2.minimum<res.minimum
                    res=res2
                    x=r34_constrained_physical(res.minimizer)
                end
            end
            @assert r34_rate_order(x) && x[5]>x[6]
            @assert !R34_FIXED_EXTENSION || (x[5]==2.4 && x[6]==1.5)
            lock(io_lock) do
              open(path,"a") do io
                println(io,join(Any[b,res.minimum,Optim.converged(res),Optim.iterations(res),x...],","))
                flush(io)
            end
            println("ordered bootstrap $b/$n loss=$(res.minimum) converged=$(Optim.converged(res))")
            flush(stdout)
            end
        end
        rows=sort([split(l,',') for l in readlines(path)[2:end]];by=r->parse(Int,r[1]))
        @assert [parse(Int,r[1]) for r in rows]==collect(1:n)
        names=["ka","k12","kd","k21","beta_20","alpha_30"]
        R34_SMOOTH_EXCHANGE && push!(names,"exchange_tau_s")
        intervals=Dict{String,Any}()
        physical_lower=vcat(R34_RATE_LOWER,[R34_SHORT_EXTENSION_LO,R34_LONG_EXTENSION_LO],R34_SMOOTH_EXCHANGE ? [1.0] : Float64[])
        physical_upper=vcat(R34_RATE_UPPER,[R34_SHORT_EXTENSION_HI,R34_LONG_EXTENSION_HI],R34_SMOOTH_EXCHANGE ? [300.0] : Float64[])
        for i in eachindex(names)
            vals=[parse(Float64,r[i+4]) for r in rows]
            i<=4 && (vals=10.0 .^ vals)
            intervals[names[i]]=Dict("p2_5"=>quantile(vals,0.025),"p97_5"=>quantile(vals,0.975),
                "lower_bound_fraction"=>mean(vals .<= physical_lower[i]*(1+1e-4)),
                "upper_bound_fraction"=>mean(vals .>= physical_upper[i]*(1-1e-4)),"fixed"=>(R34_FIXED_EXTENSION && i in (5,6)))
        end
        result=Dict("requested"=>n,"completed"=>length(rows),"converged"=>count(r -> parse(Bool,r[3]),rows),
            "seed"=>20261028,"fit_folds"=>R34_FOLDS,"condition_weights"=>Dict(string(f)=>r34_condition_weight(f) for f in R34_FOLDS),"intervals"=>intervals,"method"=>"whole-strand percentile bootstrap under the fitted model, objective and parameter bounds", "starts_per_replicate"=>(R34_SMOOTH_EXCHANGE ? 2 : 1), "late_weight"=>R34_LATE_WEIGHT, "smooth_exchange"=>R34_SMOOTH_EXCHANGE, "extension_fraction"=>R34_EXTENSION_FRACTION, "point_fit_sha256"=>r34_hash(joinpath(R34_OUT,"fit_summary.json")),
            "rate_lower"=>R34_RATE_LOWER,"rate_upper"=>R34_RATE_UPPER,"script_sha256"=>r34_hash(@__FILE__))
        open(joinpath(R34_OUT,"bootstrap_summary.json"),"w") do io
            JSON.print(io,result,2)
            println(io)
        end
        r34_write_csv(joinpath(R34_OUT,"uncertainty.csv"),["parameter","p2_5","p97_5","lower_bound_fraction","upper_bound_fraction","fixed"],
            [Any[name,intervals[name]["p2_5"],intervals[name]["p97_5"],intervals[name]["lower_bound_fraction"],intervals[name]["upper_bound_fraction"],intervals[name]["fixed"]] for name in names])
        println("FIXED_EXTENSION_BOOTSTRAP PASS completed=$(length(rows)) converged=$(result["converged"])")
    end

    function r34_verify_ding_baseline()
        @assert R34_HISTORICAL_SAMPLING && !R34_ARCHIVED_PROTOCOL && !R34_AT_EXCHANGE && !R34_ARCHIVED_REFERENCE
        baseline=joinpath(R34_ROOT,"results", "fitting","ding_released_baseline")
        manifest=JSON.parsefile(joinpath(baseline,"input_manifest.json"))
        @assert manifest["source_parameter_file_sha256"]==r34_hash(joinpath(R34_ROOT,"sources","publications","ding_publication_simulation","para_fitted.csv"))
        @assert manifest["rates"]==R34_RATE_REFERENCE
        @assert manifest["parameter_convention"]==R34_PARAMETER_CONVENTION
        @assert R34_RATE_REFERENCE[2]>R34_RATE_REFERENCE[4] && !R34_REVERSE
        @assert manifest["beta_20"]==R34_SHORT_EXTENSION_REFERENCE && manifest["alpha_30"]==R34_LONG_EXTENSION_REFERENCE
        table,columns=readdlm(joinpath(baseline,"predictions.csv"),',',header=true)
        p=vcat(log10.(R34_RATE_REFERENCE),[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
        data=r34_read_data()
        for (i,f) in enumerate(R34_FOLDS)
            modelcol=findfirst(==("model_fit_fold$f"),vec(columns))
            datacol=findfirst(==("data_fold$f"),vec(columns))
            @assert maximum(abs.(r34_trace(f,p).-Float64.(table[:,modelcol])))<1e-10
            @assert maximum(abs.(data[1][i].-Float64.(table[:,datacol])))<1e-12
        end
        println("Verified corrected Ding baseline, parameter source, observable, sampling, normalization and five conditions.")
    end
    function r34_run_constrained()
        if "--verify-ding-baseline" in ARGS
            r34_verify_ding_baseline()
        end
        mkpath(R34_OUT)
        data = r34_read_data()
        means, sems, counts, traces = data
        lower = R34_FIXED_EXTENSION ? [-7.0, -7.0, -7.0, -30.0] : [-7.0, -7.0, -7.0, R34_LONG_EXTENSION_LO, -30.0, -30.0]
        upper = R34_FIXED_EXTENSION ? [1.0, 1.0, 1.0, 30.0] : [1.0, 1.0, 1.0, min(R34_LONG_EXTENSION_HI,R34_SHORT_EXTENSION_HI), 30.0, 30.0]
        if R34_REFERENCE_FACTOR!==nothing
            small_index = R34_REVERSE ? 2 : 4
            large_index = R34_REVERSE ? 4 : 2
            @assert R34_RATE_LOWER[small_index] < R34_RATE_UPPER[large_index] "Selected rate ordering is incompatible with the reference bounds"
            lower=R34_FIXED_EXTENSION ? [log10(R34_RATE_LOWER[1]),log10(R34_RATE_LOWER[small_index]),log10(R34_RATE_LOWER[3]),-30.0] : [log10(R34_RATE_LOWER[1]),log10(R34_RATE_LOWER[small_index]),log10(R34_RATE_LOWER[3]),R34_LONG_EXTENSION_LO,-30.0,-30.0]
            upper=R34_FIXED_EXTENSION ? [log10(R34_RATE_UPPER[1]),log10(min(R34_RATE_UPPER[2],R34_RATE_UPPER[4])),log10(R34_RATE_UPPER[3]),30.0] : [log10(R34_RATE_UPPER[1]),log10(min(R34_RATE_UPPER[2],R34_RATE_UPPER[4])),log10(R34_RATE_UPPER[3]),min(R34_LONG_EXTENSION_HI,R34_SHORT_EXTENSION_HI),30.0,30.0]
        end
        if R34_SMOOTH_EXCHANGE
            append!(lower,[0.0])
            append!(upper,[log10(300.0)])
        end
        if "--bootstrap-only" in ARGS
            @assert !R34_LATE_GUARD "Bootstrap of the late-error penalty is not supported"
            j=findfirst(==("--bootstrap"),ARGS)
            n=j===nothing ? 100 : parse(Int,ARGS[j+1])
            pbest=Float64.(JSON.parsefile(joinpath(R34_OUT,"fit_summary.json"))["vector_log10_rates_then_coefficients"])
            r34_ordered_bootstrap(data,pbest,lower,upper,n)
            return
        end
        starts_phys = [
            [log10(5.6234e-6), log10(2.0e-3), log10(4.216965e-5), log10(7.49894e-4), 2.4, 1.5],
            [log10(4.0e-6), log10(5.0e-3), log10(8.0e-5), log10(5.0e-4), 3.0, 1.0],
            [log10(8.0e-6), log10(1.0e-3), log10(2.0e-5), log10(2.0e-4), 5.0, 2.0],
        ]
        if R34_REVERSE
            starts_phys=[
                [log10(5.6234e-6),log10(1.7783e-5),log10(4.216965e-5),log10(7.49894e-4),2.4,1.5],
                [log10(4e-6),log10(5e-4),log10(8e-5),log10(5e-3),2.4,1.5],
                [log10(8e-6),log10(2e-4),log10(2e-5),log10(1e-3),2.4,1.5]]
        end
        if R34_REFERENCE_FACTOR!==nothing
            reference=vcat(log10.(R34_RATE_REFERENCE),[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
            starts_phys=[copy(reference) for _ in 1:3]
            for (p,scale) in zip(starts_phys,(1.0,1.3,0.75))
                p[1]+=log10(scale)
                p[3]-=log10(scale)
            end
        end
        if !R34_FIXED_EXTENSION && R34_EXTENSION_FRACTION!==nothing
            starts_phys[2][5]*=1.05; starts_phys[2][6]*=0.95
            starts_phys[3][5]*=0.95; starts_phys[3][6]*=1.05
        end
        if false && R34_REFERENCE_FACTOR!==nothing && R34_REFERENCE_FACTOR>=100 && !R34_FIXED_EXTENSION && R34_EXTENSION_FRACTION==0.2 && ("--include50" in ARGS)
            warm=joinpath(R34_ROOT,"results", "fitting","constrained_reverse_ref10_with50_ext20pct","fit_summary.json")
            if isfile(warm)
                p=Float64.(JSON.parsefile(warm)["vector_log10_rates_then_coefficients"])
                p[6]=clamp(p[6],R34_LONG_EXTENSION_LO+1e-4,R34_LONG_EXTENSION_HI-1e-4)
                push!(starts_phys,p)
            end
        end
        if R34_START_FROM!==nothing
            saved=JSON.parsefile(R34_START_FROM)
            if !R34_ARCHIVED_REFERENCE
                @assert get(saved,"parameter_convention",nothing)==R34_PARAMETER_CONVENTION "Restart parameters use a different mode/rate convention"
            end
            reference=Float64.(saved["vector_log10_rates_then_coefficients"][1:6])
            rates=10.0 .^ reference[1:4]
            @assert all(R34_RATE_LOWER .<= rates) && all(rates .<= R34_RATE_UPPER) && r34_rate_order(reference)
            starts_phys=[copy(reference) for _ in 1:3]
            # Perturb only into the original box. The bounds remain centred on
            # the archived reference, rather than on the restart estimates.
            starts_phys[2][1]=min(reference[1]+0.03,log10(R34_RATE_UPPER[1])-1e-6)
            starts_phys[3][1]=max(reference[1]-0.03,log10(R34_RATE_LOWER[1])+1e-6)
        end
        if R34_SMOOTH_EXCHANGE
            starts_phys = [vcat(p,tau) for (p,tau) in zip(starts_phys,(30.0,60.0,120.0))]
        end
        if R34_SMOOTH_EXCHANGE && R34_LATE_WEIGHT>1 && !R34_ARCHIVED_PROTOCOL
            warm=joinpath(R34_ROOT,"results", "fitting","fixed_extension_ref10_norm1800_physicalref_smooth_exchange","fit_summary.json")
            if R34_FIXED_EXTENSION && isfile(warm)
                p=Float64.(JSON.parsefile(warm)["vector_log10_rates_then_coefficients"])
                rates=10.0 .^ p[1:4]
                if all(R34_RATE_LOWER .<= rates) && all(rates .<= R34_RATE_UPPER) && r34_rate_order(p)
                    push!(starts_phys,p)
                end
            end
        end
        starts = [r34_constrained_start(p) for p in starts_phys]
        results = Any[]
        for (i, start) in enumerate(starts)
            println("R3.4 constrained fit start $(i)/$(length(starts))")
            res = optimize(q -> r34_loss(r34_constrained_physical(q), data), lower, upper, start,
                           Fminbox(LBFGS()), Optim.Options(iterations=400, show_trace=false))
            push!(results, res)
            println("  loss=$(res.minimum), converged=$(Optim.converged(res)), iterations=$(Optim.iterations(res))")
            # Save each completed start immediately, including its actual physical vector.
            checkpoint_rows=Any[Any[j,join(r34_constrained_physical(starts[j]),";"),join(r34_constrained_physical(r.minimizer),";"),r.minimum,Optim.converged(r),Optim.iterations(r)] for (j,r) in enumerate(results)]
            r34_write_csv(joinpath(R34_OUT,"fit_progress.csv"),["start_index","initial_physical_vector","final_physical_vector","loss","converged","iterations"],checkpoint_rows)
            flush(stdout)

        end
        best = results[argmin([r.minimum for r in results])]
        pbest = r34_constrained_physical(best.minimizer)
        @assert r34_rate_order(pbest) && pbest[5] > pbest[6]
        start_rows = Any[]
        for (i, (q, res)) in enumerate(zip(starts, results))
            p = r34_constrained_physical(res.minimizer)
            push!(start_rows, Any[i, join(r34_constrained_physical(q), ";"), join(p, ";"), res.minimum,
                                  Optim.converged(res), Optim.iterations(res), r34_rate_order(p), p[5] > p[6]])
        end
        r34_write_csv(joinpath(R34_OUT, "fit_starts.csv"),
            ["start_index", "initial_physical_vector", "final_physical_vector", "loss", "converged", "iterations", "conversion_order_satisfied", "beta20_gt_alpha30"], start_rows)
        reference = vcat(R34_RATE_REFERENCE,[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
        r34_write_csv(joinpath(R34_OUT, "parameter_comparison.csv"),
            ["parameter", "reference_initial", "constrained_fitted_value", "representation"],
            [["ka", reference[1], 10.0^pbest[1], "rate"], ["k12", reference[2], 10.0^pbest[2], "rate"],
             ["kd", reference[3], 10.0^pbest[3], "rate"], ["k21", reference[4], 10.0^pbest[4], "rate"],
             ["beta_20", reference[5], pbest[5], "coefficient"], ["alpha_30", reference[6], pbest[6], "coefficient"]])
        if R34_SMOOTH_EXCHANGE
            open(joinpath(R34_OUT,"parameter_comparison.csv"),"a") do io
                println(io,"exchange_tau_s,0.0,$(pbest[7]),exchange_time")
            end
        end
        preds = [r34_trace(fold, pbest) for fold in R34_FOLDS]
        refs = [r34_trace(fold, [log10(reference[1]), log10(reference[2]), log10(reference[3]), log10(reference[4]), reference[5], reference[6]]) for fold in R34_FOLDS]
        rows=Any[]
        for i in 1:R34_N
            row=Any[R34_T[i]]
            for j in eachindex(R34_FOLDS)
                append!(row,Any[means[j][i],sems[j][i],preds[j][i],refs[j][i]])
            end
            push!(rows,row)
        end
        header=["time_s"]
        for fold in R34_FOLDS
            append!(header,["data_fold$(fold)","sem_fold$(fold)","model_fit_fold$(fold)","model_reference_fold$(fold)"])
        end
        r34_write_csv(joinpath(R34_OUT,"predictions.csv"),header,rows)
        r34_write_csv(joinpath(R34_OUT,"condition_errors.csv"),["fold","weight","reference_mse","optimized_mse"],
            [Any[fold,r34_condition_weight(fold),mean((refs[j][R34_LATE].-means[j][R34_LATE]).^2),mean((preds[j][R34_LATE].-means[j][R34_LATE]).^2)] for (j,fold) in enumerate(R34_FOLDS)])
        summary = Dict("unweighted_loss"=>sum(mean((preds[j][R34_LATE].-means[j][R34_LATE]).^2) for j in eachindex(R34_FOLDS)),"displayed_conditions_loss"=>sum(mean((preds[j][R34_LATE].-means[j][R34_LATE]).^2) for (j,f) in enumerate(R34_FOLDS) if f<=25),"normalization_times_s"=>collect(R34_T[R34_REF]),"extension_fraction"=>R34_EXTENSION_FRACTION,"beta20_bounds"=>[R34_SHORT_EXTENSION_LO,R34_SHORT_EXTENSION_HI],"alpha30_bounds"=>[R34_LONG_EXTENSION_LO,R34_LONG_EXTENSION_HI],"fixed_extension"=>R34_FIXED_EXTENSION, "script_sha256"=>r34_hash(@__FILE__), "status"=>"constrained_point_fit", "loss"=>best.minimum, "converged"=>Optim.converged(best), "iterations"=>Optim.iterations(best),
            "parameter_names"=>["ka", "k12", "kd", "k21", "beta_20", "alpha_30"], "vector_log10_rates_then_coefficients"=>pbest,
            "reference_factor"=>R34_REFERENCE_FACTOR, "rate_lower"=>R34_RATE_LOWER, "rate_upper"=>R34_RATE_UPPER, "rates"=>Dict("ka"=>10.0^pbest[1], "k12"=>10.0^pbest[2], "kd"=>10.0^pbest[3], "k21"=>10.0^pbest[4]),
            "beta_20"=>pbest[5], "alpha_30"=>pbest[6], "conversion_order"=>R34_ORDER_LABEL, "constraints"=>Dict("conversion_order_satisfied"=>r34_rate_order(pbest), "beta20_gt_alpha30"=>pbest[5] > pbest[6]),
            "reference_parameters"=>Dict("ka"=>reference[1], "k12"=>reference[2], "kd"=>reference[3], "k21"=>reference[4], "beta_20"=>reference[5], "alpha_30"=>reference[6]),
            "fit_folds"=>R34_FOLDS,"display_folds"=>[0,1,4,10,25],"condition_weights"=>Dict(string(f)=>r34_condition_weight(f) for f in R34_FOLDS),"objective"=>"sum of weighted condition-specific mean squared errors over 1750..2405 s")
        summary["parameter_convention"] = R34_ARCHIVED_PROTOCOL ? "archived_fig6_reproduction" : (R34_REVERSE ? "exploratory_short1_long2_k12_lt_k21_v1" : R34_PARAMETER_CONVENTION)
        summary["state_1_footprint_nt"] = 20
        summary["state_2_footprint_nt"] = 30
        summary["start_from"] = R34_START_FROM
        summary["start_from_sha256"] = R34_START_FROM===nothing ? nothing : r34_hash(R34_START_FROM)
        summary["historical_sampling"] = R34_HISTORICAL_SAMPLING
        summary["baseline_verified"] = "--verify-ding-baseline" in ARGS
        summary["reference_parameter_file_sha256"] = r34_hash(joinpath(R34_ROOT,"sources","publications","ding_publication_simulation","para_fitted.csv"))
        summary["reference_parameter_source_url"] = "https://github.com/hsianktin/RPA_model/blob/e3271e4307d5f4395582ccb3199c1b4dbe11d14e/figs/para_fitted.csv"
        summary["archived_protocol"] = R34_ARCHIVED_PROTOCOL
        summary["model_sample_times_s"] = R34_HISTORICAL_SAMPLING ? collect(0.0:5.0:2400.0) : R34_T
        summary["observable"] = R34_ARCHIVED_PROTOCOL ? "1+(20beta-1)rho1+(30beta-1)rho2, beta=1, alpha unused" : "1+20(beta20-1)rho1+30(alpha30-1)rho2"
        summary["reference_source"] = R34_ARCHIVED_PROTOCOL ? "Exact archived Fig.6(a) parameters, observable, normalization and model-time sampling" : R34_ARCHIVED_REFERENCE ? "Archived Fig.6(a) reproduced from fit.jl initial rates, extension formula separately updated" : "Exact CSV values assigned to released-code direction k12=v_close and k21=v_open, alpha30 and beta20"
        summary["protect_late"] = R34_LATE_GUARD
        summary["late_guard_penalty"] = R34_LATE_GUARD ? "1e4*sum(max(late_mse-reference_late_mse,0)^2/reference_late_mse)" : nothing
        summary["late_weight"] = R34_LATE_WEIGHT
        summary["late_weight_window_s"] = [2220.0,2405.0]
        summary["objective"] = "sum of condition-specific time-weighted mean squared residuals over 1750..2405 s"
        summary["smooth_exchange"] = R34_SMOOTH_EXCHANGE
        if R34_SMOOTH_EXCHANGE
            summary["exchange_tau_s"] = pbest[7]
            summary["exchange_tau_bounds_s"] = [1.0,300.0]
            summary["exchange_multiplier"] = "1+(fold-1)*(1-exp(-(t-1800)/tau)) for t>=1800"
            push!(summary["parameter_names"],"exchange_tau_s")
        end
        open(joinpath(R34_OUT, "fit_summary.json"), "w") do io; JSON.print(io, summary, 2); println(io); end
        manifest = Dict("mode"=>"constrained R3.4 point fit", "fixed_extension"=>R34_FIXED_EXTENSION, "script"=>abspath(@__FILE__), "script_sha256"=>r34_hash(@__FILE__),
            "data_root"=>joinpath(R34_ROOT, "data_exp"), "folds"=>R34_FOLDS,"strand_counts"=>counts,"condition_weights"=>Dict(string(f)=>r34_condition_weight(f) for f in R34_FOLDS),"display_folds"=>[0,1,4,10,25],
            "objective_window_s"=>[1750.0, 2405.0], "normalization_times_s"=>collect(R34_T[R34_REF]),
            "observable"=>"1+(beta_20-1)*20*rho1+(alpha_30-1)*30*rho2",
            "constraints"=>[R34_ORDER_LABEL, "beta_20 > alpha_30"],
            "reference_factor"=>R34_REFERENCE_FACTOR, "rate_lower"=>R34_RATE_LOWER, "rate_upper"=>R34_RATE_UPPER, "beta20_bounds"=>[R34_SHORT_EXTENSION_LO,R34_SHORT_EXTENSION_HI],"alpha30_bounds"=>[R34_LONG_EXTENSION_LO,R34_LONG_EXTENSION_HI],
            "reference_source"=>(R34_ARCHIVED_PROTOCOL ? "Exact archived Fig.6(a) protocol" : R34_ARCHIVED_REFERENCE ? "Archived Fig.6(a) reproduced from fit.jl initial rates, extension formula separately updated" : "sources/publications/ding_publication_simulation/para_fitted.csv"))
        manifest["parameter_convention"] = summary["parameter_convention"]
        manifest["start_from"] = R34_START_FROM
        manifest["start_from_sha256"] = R34_START_FROM===nothing ? nothing : r34_hash(R34_START_FROM)
        manifest["historical_sampling"] = R34_HISTORICAL_SAMPLING
        manifest["baseline_verified"] = "--verify-ding-baseline" in ARGS
        manifest["reference_parameter_file_sha256"] = summary["reference_parameter_file_sha256"]
        manifest["reference_parameter_source_url"] = summary["reference_parameter_source_url"]
        manifest["archived_protocol"] = R34_ARCHIVED_PROTOCOL
        manifest["model_sample_times_s"] = R34_HISTORICAL_SAMPLING ? collect(0.0:5.0:2400.0) : R34_T
        manifest["observable"] = summary["observable"]
        manifest["protect_late"] = R34_LATE_GUARD
        manifest["late_weight"] = R34_LATE_WEIGHT
        manifest["late_weight_window_s"] = [2220.0,2405.0]
        manifest["smooth_exchange"] = R34_SMOOTH_EXCHANGE
        manifest["exchange_tau_bounds_s"] = R34_SMOOTH_EXCHANGE ? [1.0,300.0] : nothing
        open(joinpath(R34_OUT, "input_manifest.json"), "w") do io; JSON.print(io, manifest, 2); println(io); end
        open(joinpath(R34_OUT, "diagnostics.md"), "w") do io
            println(io, "# Constrained R3.4 fit\n")
            println(io, "Conversion ordering: ", R34_ORDER_LABEL, ". ", R34_FIXED_EXTENSION ? (R34_ARCHIVED_PROTOCOL ? "Archived observable fixed at beta=1, alpha unused." : "Extension factors are fixed at beta_20=2.4 and alpha_30=1.5.") : "Extension factors satisfy beta_20 > alpha_30.")
            println(io, "Reference source: ", R34_ARCHIVED_REFERENCE ? "archived Fig.6(a) rate values with k21>k12" : "released simulation mapping k12=v_close, k21=v_open")
            println(io, "\nPoint-fit loss=$(best.minimum), converged=$(Optim.converged(best)), iterations=$(Optim.iterations(best)).")
        end
        println("R3.4 constrained outputs written to $(R34_OUT)")
    end

    function r34_run()
        mkpath(R34_OUT)
        data = r34_read_data()
        means, sems, counts, traces = data
        @assert isapprox(r34_observable(0.0, 0.0, 2.4, 1.5), 1.0)
        @assert isapprox(r34_observable(1.0/20.0, 0.0, 2.4, 1.5), 2.4)
        @assert isapprox(r34_observable(0.0, 1.0/30.0, 2.4, 1.5), 1.5)
        lower = [-7.0, -7.0, -7.0, -7.0, 0.1, 0.1]
        upper = [1.0, 1.0, 1.0, 1.0, 10.0, 10.0]
        starts = [
            [log10(5.6234e-6), log10(1.7783e-5), log10(4.216965e-5), log10(7.49894e-4), 2.4, 1.5],
            [log10(3.5e-6), log10(2.8e-5), log10(7.0e-5), log10(4.5e-4), 2.0, 1.8],
            [log10(1.0e-5), log10(8.0e-6), log10(2.0e-5), log10(1.5e-3), 3.0, 1.2],
        ]
        results = Any[]
        for (i, start) in enumerate(starts)
            println("R3.4 fit start $(i)/$(length(starts))")
            res = r34_fit(data, start, lower, upper; iterations=200)
            push!(results, res)
            println("  loss=$(res.minimum), converged=$(Optim.converged(res)), iterations=$(Optim.iterations(res))")
        end
        best_i = argmin([r.minimum for r in results])
        best = results[best_i]
        pbest = best.minimizer

        rows = Any[]
        for (i, (start, res)) in enumerate(zip(starts, results))
            push!(rows, Any[i, join(start, ";"), join(res.minimizer, ";"), res.minimum,
                           Optim.converged(res), Optim.iterations(res)])
        end
        r34_write_csv(joinpath(R34_OUT, "fit_starts.csv"),
                      ["start_index", "initial_vector", "final_vector", "loss", "converged", "iterations"], rows)
        reference = vcat(R34_RATE_REFERENCE,[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
        r34_write_csv(joinpath(R34_OUT, "parameter_comparison.csv"),
                      ["parameter", "reference_initial", "fitted_value", "representation"],
                      [["ka", reference[1], 10.0^pbest[1], "rate"],
                       ["k12", reference[2], 10.0^pbest[2], "rate"],
                       ["kd", reference[3], 10.0^pbest[3], "rate"],
                       ["k21", reference[4], 10.0^pbest[4], "rate"],
                       ["beta_20", reference[5], pbest[5], "coefficient"],
                       ["alpha_30", reference[6], pbest[6], "coefficient"]])

        pred_rows = Any[]
        preds = [r34_trace(fold, pbest) for fold in R34_FOLDS]
        reference_pvec = vcat(log10.(R34_RATE_REFERENCE),[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
        refs = [r34_trace(fold, reference_pvec) for fold in R34_FOLDS]
        for i in 1:R34_N
            push!(pred_rows, Any[R34_T[i], means[1][i], sems[1][i], preds[1][i], refs[1][i],
                                 means[2][i], sems[2][i], preds[2][i], refs[2][i],
                                 means[3][i], sems[3][i], preds[3][i], refs[3][i],
                                 means[4][i], sems[4][i], preds[4][i], refs[4][i],
                                 means[5][i], sems[5][i], preds[5][i], refs[5][i]])
        end
        r34_write_csv(joinpath(R34_OUT, "predictions.csv"),
                      ["time_s", "data_fold0", "sem_fold0", "model_fit_fold0", "model_reference_fold0", "data_fold1", "sem_fold1", "model_fit_fold1", "model_reference_fold1", "data_fold4", "sem_fold4", "model_fit_fold4", "model_reference_fold4", "data_fold10", "sem_fold10", "model_fit_fold10", "model_reference_fold10", "data_fold25", "sem_fold25", "model_fit_fold25", "model_reference_fold25"], pred_rows)

        sensitivity_rows = Any[]
        for (label, lo_s, hi_s) in [
                ("beta_upper_5", lower, [1.0, 1.0, 1.0, 1.0, 10.0, 5.0]),
                ("beta_upper_20", lower, [1.0, 1.0, 1.0, 1.0, 10.0, 20.0]),
                ("kd_lower_1e-8", [-7.0, -7.0, -8.0, -7.0, 0.1, 0.1], upper)]
            start_s = r34_interior_start(pbest, lo_s, hi_s)
            res_s = r34_fit(data, start_s, lo_s, hi_s; iterations=100)
            push!(sensitivity_rows, Any[label, res_s.minimum, Optim.converged(res_s), Optim.iterations(res_s), res_s.minimizer...])
        end
        r34_write_csv(joinpath(R34_OUT, "bound_sensitivity.csv"),
                      ["case", "loss", "converged", "iterations", "log10_ka", "log10_k12", "log10_kd", "log10_k21", "beta_20", "alpha_30"], sensitivity_rows)

        bootstrap_n = begin
            j = findfirst(==("--bootstrap"), ARGS)
            j === nothing ? 0 : (j == length(ARGS) ? error("--bootstrap requires a count") : parse(Int, ARGS[j+1]))
        end
        bootstrap_summary = Dict{String,Any}("requested"=>bootstrap_n, "completed"=>0,
            "seed"=>20261028, "status"=>(bootstrap_n > 0 ? "running" : "not_requested"))
        if bootstrap_n > 0
            bootpath = joinpath(R34_OUT, "bootstrap_results.csv")
            header = ["replicate", "loss", "converged", "iterations", "log10_ka", "log10_k12", "log10_kd", "log10_k21", "beta_20", "alpha_30", "bound_lower", "bound_upper"]
            existing = isfile(bootpath) ? max(countlines(bootpath) - 1, 0) : 0
            existing >= bootstrap_n || (!isfile(bootpath) && r34_write_csv(bootpath, header, Any[]))
            rng = MersenneTwister(20261028)
            vectors = Vector{Vector{Float64}}()
            bound_lower = Vector{Vector{Bool}}()
            bound_upper = Vector{Vector{Bool}}()
            if existing > 0
                lines = readlines(bootpath)[2:end]
                for line in lines[1:min(existing, length(lines))]
                    fields = split(line, ',')
                    push!(vectors, parse.(Float64, fields[5:10]))
                    push!(bound_lower, parse.(Bool, split(fields[11], ';')))
                    push!(bound_upper, parse.(Bool, split(fields[12], ';')))
                end
            end
            if existing < bootstrap_n
                open(bootpath, existing == 0 ? "w" : "a") do io
                    existing == 0 && println(io, join(header, ","))
                    for b in 1:bootstrap_n
                        draw = r34_bootstrap_data(rng, traces)
                        b <= existing && continue
                        start_b = r34_interior_start(pbest, lower, upper)
                        res_b = r34_fit(draw, start_b, lower, upper; iterations=100)
                        x = collect(res_b.minimizer)
                        lo = [x[i] <= lower[i]+1e-6 for i in 1:6]
                        hi = [x[i] >= upper[i]-1e-6 for i in 1:6]
                        println(io, join(Any[b, res_b.minimum, Optim.converged(res_b), Optim.iterations(res_b), x..., join(lo, ';'), join(hi, ';')], ","))
                        flush(io)
                        push!(vectors, x); push!(bound_lower, lo); push!(bound_upper, hi)
                        println("bootstrap $(b)/$(bootstrap_n): loss=$(res_b.minimum), converged=$(Optim.converged(res_b))")
                    end
                end
            end
            # Resumable files are authoritative; summarize all completed rows.
            bootstrap_summary["completed"] = length(vectors)
            bootstrap_summary["status"] = length(vectors) == bootstrap_n ? "complete" : "partial"
            names = ["ka", "k12", "kd", "k21", "beta_20", "alpha_30"]
            intervals = Dict{String,Any}()
            for i in 1:6
                vals = [v[i] for v in vectors]
                interior = [j for j in eachindex(vals) if !bound_lower[j][i] && !bound_upper[j][i]]
                ivals = vals[interior]
                intervals[names[i]] = Dict("p2_5" => r34_quantile(vals, 0.025),
                                           "p97_5" => r34_quantile(vals, 0.975),
                                           "interior_p2_5" => isempty(ivals) ? nothing : r34_quantile(ivals, 0.025),
                                           "interior_p97_5" => isempty(ivals) ? nothing : r34_quantile(ivals, 0.975),
                                           "interior_count" => length(ivals), "total_count" => length(vals),
                                           "lower_bound_fraction" => mean([bound_lower[j][i] for j in eachindex(vals)]),
                                           "upper_bound_fraction" => mean([bound_upper[j][i] for j in eachindex(vals)]),
                                           "interpretation" => "main percentiles include all completed constrained fits; interior-only percentiles are diagnostic; bound contacts remain unresolved")
            end
            bootstrap_summary["intervals"] = intervals
            bootstrap_summary["optimizer"] = "Fminbox(LBFGS()), up to 100 iterations, interior-clamped point-fit warm start"
            bootstrap_summary["parameter_units"] = "first four columns are log10 rates; coefficients are direct values"
            open(joinpath(R34_OUT, "bootstrap_summary.json"), "w") do io
                JSON.print(io, bootstrap_summary, 2); println(io)
            end
            uncertainty_rows = Any[]
            for (i, name) in enumerate(names)
                qlo = intervals[name]["p2_5"]; qhi = intervals[name]["p97_5"]
                ilo = intervals[name]["interior_p2_5"]; ihi = intervals[name]["interior_p97_5"]
                if i <= 4
                    qlo = 10.0^qlo; qhi = 10.0^qhi
                    ilo = ilo === nothing ? nothing : 10.0^ilo
                    ihi = ihi === nothing ? nothing : 10.0^ihi
                end
                push!(uncertainty_rows, Any[name, qlo, qhi, ilo, ihi,
                    intervals[name]["lower_bound_fraction"], intervals[name]["upper_bound_fraction"]])
            end
            r34_write_csv(joinpath(R34_OUT, "uncertainty.csv"),
                ["parameter", "p2_5_all", "p97_5_all", "p2_5_interior", "p97_5_interior", "lower_bound_fraction", "upper_bound_fraction"], uncertainty_rows)
        end

        manifest = Dict(
            "script" => abspath(@__FILE__), "script_sha256" => r34_hash(@__FILE__),
            "data_root" => joinpath(R34_ROOT, "data_exp"), "folds" => R34_FOLDS,
            "strand_counts" => counts, "samples_per_strand" => R34_N,
            "experimental_times_s" => [5.0, 2405.0],
            "normalization_indices_1based" => collect(R34_REF),
            "normalization_times_s" => collect(R34_T[R34_REF]),
            "objective_indices_1based" => [350, R34_N], "objective_window_s" => [1750.0, 2405.0],
            "switch_time_s" => 1800.0, "observable" => "1+(beta_20-1)*20*rho1+(alpha_30-1)*30*rho2",
            "fold_mapping" => Dict("0"=>"10 pM to 0 pM", "1"=>"10 pM to 10 pM", "4"=>"10 pM to 40 pM", "10"=>"10 pM to 100 pM", "25"=>"10 pM to 250 pM"),
            "rate_mapping" => Dict("ka"=>"k1", "k12"=>"k2", "kd"=>"k_minus_1", "k21"=>"k_minus_2"),
            "source_reference" => "sources/publications/ding_publication_simulation/para_fitted.csv (not used as an optimum)",
            "reference_sha256" => r34_hash(joinpath(R34_ROOT, "figs", "para_fitted.csv")))
        open(joinpath(R34_OUT, "input_manifest.json"), "w") do io
            JSON.print(io, manifest, 2); println(io)
        end
        summary = Dict(
            "status" => bootstrap_n > 0 ? "point_fit_with_bootstrap" : "pilot_point_fit", "best_start" => best_i, "loss" => best.minimum,
            "converged" => Optim.converged(best), "iterations" => Optim.iterations(best),
            "parameter_names" => ["ka", "k12", "kd", "k21", "beta_20", "alpha_30"],
            "vector_log10_rates_then_coefficients" => collect(pbest),
            "rates" => Dict("ka"=>10.0^pbest[1], "k12"=>10.0^pbest[2], "kd"=>10.0^pbest[3], "k21"=>10.0^pbest[4]),
            "beta_20" => pbest[5], "alpha_30" => pbest[6],
            "observable_checks" => Dict("free"=>r34_observable(0.0, 0.0, pbest[5], pbest[6]),
                                        "full_short"=>r34_observable(1.0/20.0, 0.0, pbest[5], pbest[6]),
                                        "full_long"=>r34_observable(0.0, 1.0/30.0, pbest[5], pbest[6]),
                                        "alpha_active_loss_delta"=>r34_loss([pbest[1],pbest[2],pbest[3],pbest[4],pbest[5]+0.01,pbest[6]], data)-best.minimum,
                                        "beta_active_loss_delta"=>r34_loss([pbest[1],pbest[2],pbest[3],pbest[4],pbest[5],pbest[6]-0.01], data)-best.minimum),
            "bound_hits" => Dict("ka" => pbest[1] <= lower[1]+1e-6 || pbest[1] >= upper[1]-1e-6,
                                  "k12" => pbest[2] <= lower[2]+1e-6 || pbest[2] >= upper[2]-1e-6,
                                  "kd" => pbest[3] <= lower[3]+1e-6 || pbest[3] >= upper[3]-1e-6,
                                  "k21" => pbest[4] <= lower[4]+1e-6 || pbest[4] >= upper[4]-1e-6,
                                  "beta_20" => pbest[5] <= lower[5]+1e-6 || pbest[5] >= upper[5]-1e-6,
                                  "alpha_30" => pbest[6] <= lower[6]+1e-6 || pbest[6] >= upper[6]-1e-6),
            "bounds" => Dict("log10_rates"=>[-7.0,1.0], "coefficients"=>[0.1,10.0]),
            "optimizer" => "Fminbox(LBFGS())", "bootstrap" => bootstrap_summary,
            "uncertainty_status" => (bootstrap_n > 0 ? "conditional bootstrap percentiles; bound contacts unresolved" : "not estimated in pilot; use --bootstrap N"),
            "objective" => "summed mean squared error over indices 350:end for folds 0,1,4,10,25")
        open(joinpath(R34_OUT, "fit_summary.json"), "w") do io
            JSON.print(io, summary, 2); println(io)
        end
        open(joinpath(R34_OUT, "diagnostics.md"), "w") do io
            println(io, "# Corrected R3.4 fit diagnostics\n")
            println(io, "The fit uses the same kinetic ODE as the historical script, with model samples aligned to experimental physical times 5:5:2405 s. The phase switch is at 1800 s; the second phase contributes 1805:5:2405 s.")
            println(io, "\nEach strand is normalized by its own mean at 1775, 1780, 1785, and 1790 s (rows 355:358), then strand means are formed. The objective is the summed MSE over rows 350:end (1750:2405 s) for folds 0, 1, 4, 10, and 25.")
            println(io, "\nThe observable is `1 + (beta_20-1)*20*rho1 + (alpha_30-1)*30*rho2`, where state 1 is the short rod and state 2 is the long rod. Both coefficients are active; this removes the historical unused-alpha/wrong-vacancy ambiguity.")
            println(io, "\nObservable checks at the fitted coefficients: free=$(r34_observable(0.0, 0.0, pbest[5], pbest[6])), full-short=$(r34_observable(1.0/20.0, 0.0, pbest[5], pbest[6])), full-long=$(r34_observable(0.0, 1.0/30.0, pbest[5], pbest[6])).")
            println(io, "The fitted parameters at a bound are reported explicitly in `fit_summary.json`; a bound hit indicates that this late-window objective does not identify that parameter within the selected search range, not a justified uncertainty interval.")
            println(io, bootstrap_n > 0 ? "\nBootstrap uncertainty summaries are in `bootstrap_summary.json`; percentiles include all completed constrained fits, with convergence recorded in `bootstrap_results.csv`, bound fractions and interior-only diagnostics reported separately." : "\nNo uncertainty interval is reported by this pilot. Use `--bootstrap N` for whole-strand bootstrap uncertainty.")
            println(io, "\nStrand counts by fold $(R34_FOLDS): $(counts). Best start: $(best_i); loss: $(best.minimum); converged: $(Optim.converged(best)).")
        end
        println("R3.4 outputs written to $(R34_OUT)")
    end
    if "--r34-model-checks" in ARGS
        @assert !R34_ARCHIVED_PROTOCOL && !R34_REVERSE
        @assert R34_RATE_REFERENCE==[5.62341325190349e-6,0.0007498942093324566,4.2169650342858236e-5,1.778279410038923e-5]
        p=vcat(log10.(R34_RATE_REFERENCE),[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
        restored=r34_constrained_physical(r34_constrained_start(p))
        @assert maximum(abs.(p.-restored))<1e-10
        @assert r34_rate_order(restored)
        @assert r34_observable(0.0,0.0,p[5],p[6])==1.0
        @assert isapprox(r34_observable(1/20,0.0,p[5],p[6]),2.4)
        @assert isapprox(r34_observable(0.0,1/30,p[5],p[6]),1.5)
        du=zeros(2)
        r34_rhs!(du,[1/5000,0.0],[0.0,R34_RATE_REFERENCE[2],0.0,0.0],1.0)
        @assert du[1]<0<du[2] && abs(sum(du))<1e-16
        r34_rhs!(du,[0.0,1/5000],[0.0,0.0,0.0,R34_RATE_REFERENCE[4]],1.0)
        @assert du[2]<0<du[1] && abs(sum(du))<1e-16
        "--verify-ding-baseline" in ARGS && r34_verify_ding_baseline()
        println("Released-code convention checks passed: exact rates, 20-to-30 and 30-to-20 reactions, coefficient roles, coverage limits and constrained coordinates.")
    elseif R34_BASELINE || "--mode-specific-baseline" in ARGS
        @assert R34_HISTORICAL_SAMPLING && !R34_AT_EXCHANGE && !R34_SMOOTH_EXCHANGE
        ding_reference=R34_BASELINE || "--ding-reference" in ARGS
        slow_expansion=ding_reference
        @assert ding_reference || R34_ARCHIVED_PROTOCOL
        @assert !slow_expansion || ding_reference
        out=joinpath(R34_ROOT,"results", "fitting",R34_BASELINE ? "ding_released_baseline" : (slow_expansion ? "ding_slow_expansion_baseline" : (ding_reference ? "ding_reference_baseline" : "mode_specific_baseline")))
        mkpath(out)
        means,sems,counts,_=r34_read_data()
        rates=R34_RATE_REFERENCE
        alpha,beta=R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE
        old_rates=[6e-6,2e-5,4e-5,8e-4]
        old_alpha,old_beta=3.6,1.0
        if ding_reference
            values,names=readdlm(joinpath(R34_ROOT,"sources","publications","ding_publication_simulation","para_fitted.csv"),',',header=true)
            column(name)=findfirst(==(name),vec(names))
            row=findfirst(==("wt_150mM_salt"),values[:,column("exp_label")])
            rates=Float64[values[row,column(name)] for name in ("k_on","v_close","k_off","v_open")]
            @assert rates[2]>rates[4]
            alpha=Float64(values[row,column("β")])
            beta=Float64(values[row,column("α")])
        end
        pre=r34_pretreatment(rates)
        old_pre=ding_reference ? r34_pretreatment(old_rates) : pre
        old_predictions=Vector{Vector{Float64}}()
        new_predictions=Vector{Vector{Float64}}()
        for f in R34_FOLDS
            states=r34_states(f,rates;pre=pre)
            old_states=ding_reference ? r34_states(f,old_rates;pre=old_pre) : states
            oldraw=[r34_observable(u[1],u[2],old_alpha,old_beta;archived=true) for u in old_states]
            newraw=[r34_observable(u[1],u[2],alpha,beta;archived=false) for u in states]
            push!(old_predictions,oldraw./mean(oldraw[R34_REF]))
            push!(new_predictions,newraw./mean(newraw[R34_REF]))
        end
        @assert r34_observable(0.0,0.0,alpha,beta;archived=false)==1.0
        @assert isapprox(r34_observable(1/20,0.0,alpha,beta;archived=false),alpha)
        @assert isapprox(r34_observable(0.0,1/30,alpha,beta;archived=false),beta)
        source=read(joinpath(R34_ROOT,"figs","fitting_wt_150mM_salt.tex"),String)
        plots=collect(eachmatch(r"\\addplot\[(.*?)\]\s*coordinates\s*\{(.*?)\}\s*;"s,source))
        checks=Any[]
        for (i,f) in enumerate(R34_FOLDS)
            archived=[parse(Float64,m.captures[2]) for m in eachmatch(r"\(([^,]+),([^\)]+)\)",plots[i].captures[2])]
            observed=[parse(Float64,m.captures[2]) for m in eachmatch(r"\(([^,]+),([^\)]+)\)",plots[i+5].captures[2])]
            error=maximum(abs.(old_predictions[i][R34_LATE].-archived))
            dataerror=maximum(abs.(means[i][R34_LATE].-observed))
            @assert error<2e-11 && dataerror<1e-13
            push!(checks,[f,error,dataerror])
        end
        header=["time_s"]
        for f in R34_FOLDS
            append!(header,["data_fold$f","sem_fold$f","model_reference_fold$f","model_fit_fold$f"])
        end
        rows=[[R34_T[j];reduce(vcat,[[means[i][j],sems[i][j],old_predictions[i][j],new_predictions[i][j]] for i in eachindex(R34_FOLDS)])] for j in eachindex(R34_T)]
        r34_write_csv(joinpath(out,"predictions.csv"),header,rows)
        r34_write_csv(joinpath(out,"parameters.csv"),["parameter","value"],collect(zip(["ka","k12","kd","k21","beta_20","alpha_30"],vcat(rates,[alpha,beta]))))
        r34_write_csv(joinpath(out,"archived_reproduction_check.csv"),["fold","model_max_abs_error","data_max_abs_error"],checks)
        metadata=Dict("rates"=>rates,"beta_20"=>alpha,"alpha_30"=>beta,"fit_performed"=>false,"normalization_indices"=>collect(R34_REF),"model_times_s"=>collect(0.0:5.0:2400.0),"plotted_times_s"=>R34_T,"folds"=>R34_FOLDS,"strand_counts"=>counts,"original_observable"=>"1+(20beta-1)rho1+(30beta-1)rho2","corrected_observable"=>"1+20(beta20-1)rho1+30(alpha30-1)rho2","reference_source"=>"Exact archived Fig.6(a) parameter vector","script_sha256"=>r34_hash(@__FILE__))
        metadata["reference_source"]=ding_reference ? "Ding et al paper-linked code, publication-era commit e3271e4307d5f4395582ccb3199c1b4dbe11d14e, sources/publications/ding_publication_simulation/para_fitted.csv, wt_150mM_salt" : "Exact archived Fig.6(a) parameter vector"
        metadata["source_parameter_file_sha256"]=r34_hash(joinpath(R34_ROOT,"sources","publications","ding_publication_simulation","para_fitted.csv"))
        metadata["source_url"]="https://github.com/hsianktin/RPA_model/blob/e3271e4307d5f4395582ccb3199c1b4dbe11d14e/figs/para_fitted.csv"
        metadata["parameter_convention"]=R34_BASELINE ? R34_PARAMETER_CONVENTION : (ding_reference ? R34_PARAMETER_CONVENTION : "archived_parameter_observable_correction")
        metadata["alpha_30"]=beta
        metadata["beta_20"]=alpha
        metadata["slow_expansion_assignment"]=slow_expansion
        metadata["rate_assignment"]=R34_BASELINE ? "Released simulation code direction: v_close=k12=7.498942093324566e-4 (20 to 30), v_open=k21=1.778279410038923e-5 (30 to 20)" : "Archived parameter protocol"
        metadata["archived_comparison_rates"]=old_rates
        metadata["archived_comparison_alpha_unused"]=old_alpha
        metadata["archived_comparison_beta"]=old_beta
        open(joinpath(out,"input_manifest.json"),"w") do io
            JSON.print(io,metadata,2)
        end
        println("Mode-specific baseline written to ",out,". All archived reference and observable endpoint checks passed.")
        for (i,f) in enumerate(R34_FOLDS)
            println("fold=",f," original final=",old_predictions[i][end]," corrected final=",new_predictions[i][end])
        end
    elseif "--archived-protocol-checks" in ARGS
        @assert R34_ARCHIVED_PROTOCOL
        text=read(joinpath(R34_ROOT,"figs","fitting_wt_150mM_salt.tex"),String)
        plots=collect(eachmatch(r"\\addplot\[(.*?)\]\s*coordinates\s*\{(.*?)\}\s*;"s,text))
        p=vcat(log10.(R34_RATE_REFERENCE),[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
        data=r34_read_data()
        errors=Any[]
        for (i,f) in enumerate(R34_FOLDS)
            archived=[parse(Float64,m.captures[2]) for m in eachmatch(r"\(([^,]+),([^\)]+)\)",plots[i].captures[2])]
            measured=[parse(Float64,m.captures[2]) for m in eachmatch(r"\(([^,]+),([^\)]+)\)",plots[i+5].captures[2])]
            error=maximum(abs.(r34_trace(f,p)[R34_LATE].-archived))
            dataerror=maximum(abs.(data[1][i][R34_LATE].-measured))
            @assert error<2e-11 && dataerror<1e-13
            push!(errors,[f,error,dataerror])
            println("Exact archived protocol check: fold=",f," model maximum error=",error," data maximum error=",dataerror)
        end
        mkpath(R34_OUT)
        r34_write_csv(joinpath(R34_OUT,"archived_reproduction_check.csv"),["fold","model_max_abs_error","data_max_abs_error"],errors)
    elseif "--exchange-checks" in ARGS
        p=vcat(log10.(R34_RATE_REFERENCE),[R34_SHORT_EXTENSION_REFERENCE,R34_LONG_EXTENSION_REFERENCE])
        @assert r34_exchange_multiplier(0.0,25,60.0)==1.0
        @assert isapprox(r34_exchange_multiplier(6000.0,25,60.0),25.0)
        @assert isapprox(r34_exchange_multiplier(60.0,25,60.0),1+24*(1-exp(-1)))
        @assert all(0<=r34_exchange_multiplier(t,0,60.0)<=1 for t in 0:10:600)
        @assert maximum(abs.(r34_trace(1,p).-r34_trace(1,vcat(p,60.0))))<1e-12
        pre=r34_pretreatment(R34_RATE_REFERENCE)
        @assert r34_states(25,R34_RATE_REFERENCE;pre=pre)==r34_states(25,R34_RATE_REFERENCE;pre=pre,exchange_tau=0.0)
        @assert maximum(abs.(r34_trace(25,p)[1:360].-r34_trace(25,vcat(p,60.0))[1:360]))<1e-12
        println("Exchange checks passed: initial and final concentrations, washout, unchanged 1-fold, instantaneous limit, identical pretreatment")
    elseif "--reference-only" in ARGS
        raw, names = readdlm(joinpath(R34_ROOT,"sources","publications","ding_publication_simulation","para_fitted.csv"), ',', header=true)
        row = findfirst(==("wt_150mM_salt"),raw[:,findfirst(==("exp_label"),vec(names))])
        value(name) = Float64(raw[row,findfirst(==(name),vec(names))])
        rates = [value("k_on"),value("v_close"),value("k_off"),value("v_open")]
        alpha, beta = value("β"), value("α")
        pvec = vcat(log10.(rates),[alpha,beta])
        out = joinpath(R34_ROOT,"results", "fitting","original_physical_reference"*R34_NORMALIZATION_SUFFIX)
        mkpath(out)
        means,sems,counts,_ = r34_read_data()
        pre = r34_pretreatment(rates)
        predictions = [r34_trace(f,pvec;pre=pre) for f in R34_FOLDS]
        header = ["time_s"]
        for f in R34_FOLDS
            append!(header,["data_fold$f","sem_fold$f","model_reference_fold$f","model_fit_fold$f"])
        end
        rows = [[R34_T[j]; reduce(vcat,[[means[i][j],sems[i][j],predictions[i][j],predictions[i][j]] for i in eachindex(R34_FOLDS)])] for j in eachindex(R34_T)]
        r34_write_csv(joinpath(out,"predictions.csv"),header,rows)
        r34_write_csv(joinpath(out,"parameters.csv"),["parameter","value"],collect(zip(["ka","k12","kd","k21","beta_20","alpha_30"],vcat(rates,[alpha,beta]))))
        r34_write_csv(joinpath(out,"condition_errors.csv"),["fold","strands","mse","predicted_final","observed_final"],[(f,counts[i],mean((predictions[i][R34_LATE].-means[i][R34_LATE]).^2),predictions[i][end],means[i][end]) for (i,f) in enumerate(R34_FOLDS)])
        threshold = maximum([rates[1]*20^3,(rates[3]+rates[2])*20^2,rates[4]*20^3/30])/pi^2
        println("Original physical reference: ",vcat(rates,[alpha,beta]))
        println("Density-independent c=1 crossover D = ",threshold)
        println("Predictions written to ",out)
    else
        R34_CONSTRAINED ? r34_run_constrained() : r34_run()
    end

    exit()
end

# Archived code is retained for reproduction, but is never the implicit default.
if !("--legacy-original-fit" in ARGS)
    println("Use --r34-baseline for the released-code baseline, or --r34-fixed-extension --reference-factor 3 --historical-sampling for fitting. Archived fitting requires --legacy-original-fit.")
    exit(isempty(ARGS) ? 0 : 1)
end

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
    k₁::Float64
    k₂::Float64
    k₋₁::Float64
    k₋₂::Float64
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
        du[1] = p.k₁ * η0 * η^(a₁ - 1) + p.k₋₂ * u[2] - (p.k₋₁ + p.k₂ * η^δa) * u[1]
        du[2] = p.k₂ * η^δa * u[1] - p.k₋₂ * u[2]
    end

    function sys2!(du, u, _, t)
        η0 = 1 - a₁*u[1] - a₂*u[2]
        ρ = u[1] + u[2]
        η = η0 / (η0 + ρ)
        du[1] = p.k₁ * fold * η0 * η^(a₁ - 1) + p.k₋₂ * u[2] - (p.k₋₁ + p.k₂ * η^δa) * u[1]
        du[2] = p.k₂ * η^δa * u[1] - p.k₋₂ * u[2]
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
        du[1] = p.k₁ * η0 * η^(a₁ - 1) + p.k₋₂ * u[2] - (p.k₋₁ + p.k₂ * η^δa) * u[1]
        du[2] = p.k₂ * η^δa * u[1] - p.k₋₂ * u[2]
    end

    function sys2!(du, u, _, t)
        η0 = 1 - a₁*u[1] - a₂*u[2]
        ρ = u[1] + u[2]
        η = η0 / (η0 + ρ)
        du[1] = p.k₁ * fold * η0 * η^(a₁ - 1) + p.k₋₂ * u[2] - (p.k₋₁ + p.k₂ * η^δa) * u[1]
        du[2] = p.k₂ * η^δa * u[1] - p.k₋₂ * u[2]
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
    p = Params(k₁=10.0^pvec[1], k₂=10.0^pvec[2], k₋₁=10.0^pvec[3], k₋₂=10.0^pvec[4], α=pvec[5], β=pvec[6])
    total = 0.0
    for (i, fold) in enumerate(folds)
        model = simulate_model(fold, p)
        total += mean((model[350:end] .- Xs[i][350:end]).^2)
    end
    return total
end

using PGFPlotsX
function plot(pvec)
    p = Params(k₁=10.0^pvec[1], k₂=10.0^pvec[2], k₋₁=10.0^pvec[3], k₋₂=10.0^pvec[4], α=pvec[5], β=pvec[6])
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

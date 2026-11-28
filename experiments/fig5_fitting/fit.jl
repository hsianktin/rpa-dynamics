# Constrained fit to the wild-type traces
# Reads: data_exp, sources/publications/.../para_fitted.csv. Writes: results/fitting/.
#
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))
using Statistics, DelimitedFiles, DifferentialEquations, Parameters, Optim

include(joinpath(ROOT, "src", "models", "fit_r34.jl"))

# The corrected R3.4 fit is deliberately an explicit command-line branch.  The
# historical script below is retained for reproducibility, but must not run
# before (or overwrite) the corrected fit.
if ("--r34" in ARGS || "--r34-constrained" in ARGS || "--r34-fixed-extension" in ARGS || "--r34-baseline" in ARGS)
    include(joinpath(ROOT, "src", "models", "fit_options.jl"))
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


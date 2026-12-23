# Curve comparisons for figure 5
# Reads: results/gillespie/*/aggregated.csv and results/ode_ref. Writes: figs/.
#
include(joinpath(@__DIR__, "..", "common.jl"))
using PGFPlotsX, CSV, DataFrames, Printf, Statistics, JSON
mkpath("figs")

mc = Dict()
ode = Dict()
for c in ["fig8a_trimer","fig8a_monomeric","fig8a_monomer","fig8b_trimer","fig8b_monomeric","fig8b_monomer","fig9a","fig9a_ref","fig9b","fig9b_ref2"]
    mc[c] = CSV.read("results/gillespie/$c/aggregated.csv", DataFrame)
    ode[c] = CSV.read("results/ode_ref/$c.csv", DataFrame)
end

# MC overlay: ONLY vertical error bars (no marks, no line)
function mc_errbar!(ax, mcdf, coltheta, col; skip0=false, errstep=40,
                    selected_indices=nothing, mark_means=false)
    mask = skip0 ? (mcdf.t .> 0) : trues(length(mcdf.t))
    t = mcdf.t[mask]; m = mcdf[!, coltheta][mask]; s = mcdf[!, Symbol(string(coltheta)*"_std")][mask]
    ii = selected_indices === nothing ? (1:errstep:length(t)) : selected_indices
    push!(ax, @pgf Plot({color=col, "forget plot", no_marks, "draw=none",
          "error bars/.cd", "y dir=both", "y explicit", "error bar style" = "{line width=1pt}"},
         Table({x="x", y="y", "y error=e"}, [:x => t[ii], :y => m[ii], :e => s[ii]])))
    if mark_means
        push!(ax, @pgf Plot({color=col, "forget plot", only_marks, mark="*", mark_size="0.9pt"},
             Table({x="x", y="y"}, [:x => t[ii], :y => m[ii]])))
    end
    return ax
end

# ===== R3.4 response material: dense Fig. 8(a) validation =====
function _linear_interp(x, y, xq)
    j = searchsortedlast(x, xq)
    j <= 0 && return y[1]
    j >= length(x) && return y[end]
    x0, x1 = x[j], x[j + 1]
    y[j] + (xq - x0) * (y[j + 1] - y[j]) / (x1 - x0)
end

function _r34_selected_indices(t; lo=0.05, hi=100.0, count=32, logarithmic=true)
    available=findall((t .>= lo) .& (t .<= hi))
    isempty(available) && return Int[]
    targets=logarithmic ? exp.(range(log(lo),log(hi),length=count)) : range(lo,hi,length=count)
    sort!(unique([available[argmin(abs.(t[available] .- q))] for q in targets]))
end

function render_r34_validation(; include_detachment=false)
    outdir = "archive/fitting_figures"
    mkpath(outdir)
    cases = [
        (key="fig8a_trimer", label="trimeric", color="black", style=:solid,
         parameters="L=10000;D=10;P=24;m=3;a=2;k_a=0.5;k_p=1;k_m=0.1"),
        (key="fig8a_monomeric", label="effective segment", color="red", style=:solid,
         parameters="L=10000;D=10;P=24;m=1;a=6;k_d=0.003"),
        (key="fig8a_monomer", label="monomeric", color="gray", style=:dashed,
         parameters="L=10000;D=10;P=24;m=1;a=2;k_d=0.1")]

    # Use the recorded MC times for all comparisons; interpolate only the ODE reference.
    validation = DataFrame(case=String[], t=Float64[], mc_mean=Float64[], mc_sd=Float64[],
                           mc_sem=Float64[], ode=Float64[], residual=Float64[],
                           residual_sd=Float64[], abs_residual=Float64[])
    summary = DataFrame(case=String[], transition_points=Int[], transition_mae=Float64[],
                        transition_rmse=Float64[], transition_max_abs=Float64[],
                        full_mae=Float64[], full_rmse=Float64[], full_max_abs=Float64[])
    for c in cases
        m = mc[c.key]; o = ode[c.key]
        # Association starts from empty DNA; do not extrapolate the first
        # positive-time ODE row back to a nonzero initial coverage.
        oy = [q==0 ? 0.0 : _linear_interp(o.t, o.theta1, q) for q in m.t]
        res = m.theta1 .- oy
        append!(validation, DataFrame(case=fill(c.label, nrow(m)), t=m.t,
            mc_mean=m.theta1, mc_sd=m.theta1_std, mc_sem=m.theta1_std ./ sqrt(24),
            ode=oy, residual=res, residual_sd=m.theta1_std, abs_residual=abs.(res)))
        mask = (m.t .>= 0.1) .& (m.t .<= 3.0)
        push!(summary, (c.label, count(mask), mean(abs.(res[mask])),
                        sqrt(mean(res[mask].^2)), maximum(abs.(res[mask])),
                        mean(abs.(res)), sqrt(mean(res.^2)), maximum(abs.(res))))
    end
    CSV.write(joinpath(outdir, "validation_window.csv"), validation)
    CSV.write(joinpath(outdir, "validation_summary.csv"), summary)

    panel_width = include_detachment ? "2.1in" : "3.0in"
    panel_height = include_detachment ? panel_width : "2.55in"
    ax_full = @pgf Axis({width=panel_width, height=panel_height, "scale only axis"=include_detachment, xlabel=raw"time $t$ (s)",
        ylabel="\\large coverage", ymin=-0.02, ymax=1.02, xmode="log",
        xmin=0.05, xmax=100, legend_pos="south east",
        legend_style=include_detachment ? "{draw=none, fill=none, font=\\scriptsize}" : "{draw=none, fill=none, font=\\footnotesize}"})
    ax_zoom = @pgf Axis({width=panel_width, height=panel_height, "scale only axis"=include_detachment, xlabel=raw"time $t$ (s)",
        ylabel="\\large coverage", ymin=-0.02, ymax=1.02, xmin=0.1, xmax=3.0,
        legend_pos="south east", legend_style="{draw=none, fill=none, font=\\footnotesize}"})
    for c in cases
        m, o = mc[c.key], ode[c.key]
        if c.style == :dashed
            push!(ax_full, @pgf Plot({color=c.color, thick, dashed, no_marks}, Coordinates(o.t, o.theta1)))
            push!(ax_zoom, @pgf Plot({color=c.color, thick, dashed, no_marks}, Coordinates(o.t, o.theta1)))
        else
            push!(ax_full, @pgf Plot({color=c.color, thick, no_marks}, Coordinates(o.t, o.theta1)))
            push!(ax_zoom, @pgf Plot({color=c.color, thick, no_marks}, Coordinates(o.t, o.theta1)))
        end
        plotted_t = m.t[m.t .> 0]
        inds = _r34_selected_indices(plotted_t)
        dense = _r34_selected_indices(plotted_t;lo=0.1,hi=3.0,count=16,logarithmic=false)
        mc_errbar!(ax_full, m, :theta1, c.color, skip0=true,
                   selected_indices=inds, mark_means=true)
        mc_errbar!(ax_zoom, m, :theta1, c.color, skip0=true,
                   selected_indices=dense, mark_means=true)
    end
    push!(ax_full, Legend(include_detachment ? ["trimeric", "effective segment", "monomeric"] :
                          ["trimeric ODE / MC", "effective-segment ODE / MC", "monomeric ODE / MC"]))
    push!(ax_full, raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(a)};")
    push!(ax_zoom, raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(b)};")
    ax_zoom["ylabel"] = ""; ax_zoom["yticklabel"] = "\\empty"
    panels = include_detachment ? Any[ax_full] : Any[ax_full, ax_zoom]
    if include_detachment
        ax_detach = @pgf Axis({width=panel_width, height=panel_height, "scale only axis",
            xlabel=raw"time $t$ (s)", ymin=-0.02, ymax=1.02,
            xmin=100, "yticklabel"=raw"\empty"})
        for c in cases
            key = replace(c.key, "fig8a"=>"fig8b")
            m, o = mc[key], ode[key]
            opts = @pgf {color=c.color, thick, no_marks}
            c.style == :dashed && (opts["dashed"]=nothing)
            push!(ax_detach, Plot(opts, Coordinates(o.t, o.theta1)))
            mc_errbar!(ax_detach, m, :theta1, c.color, errstep=80, mark_means=true)
        end
        push!(ax_detach, raw"\node[anchor=north east, font=\fontsize{12}{14}\selectfont] at (rel axis cs:1,.98) {(b)};")
        push!(panels, ax_detach)
    end
    panel_sep = include_detachment ? ".28in" : ".12in"
    layout = "{group size=$(length(panels)) by 1, horizontal sep=$panel_sep}"
    gp = @pgf GroupPlot({group_style=layout}, panels...)
    base = include_detachment ? "figures/multisegment_validation" : joinpath(outdir,"fig8a_dense_validation")
    pgfsave(base * ".pdf", gp)
    pgfsave(base * ".pgf", gp)
    pgfsave(base * ".tex", gp)
    run(`pdftoppm -singlefile -png -r 180 $(base * ".pdf") $base`)
    run(`pdftocairo -svg $(base * ".pdf") $(base * ".svg")`)
    println("r34 validation saved: $(base).pdf")
    println(summary)
    return nothing
end

function render_r34_fitting(; inputdir="results/fitting", outputbase="archive/fitting_figures/fig6_refit", optimized_title="Optimized parameters",plotted_folds=[0,1,4,10,25],panel_width="3.05in",panel_height="2.55in",ymax=1.60,reference_only=false,manuscript_style=false,fit_only=false,panel_specs=nothing)
    df = CSV.read(joinpath(inputdir,"predictions.csv"), DataFrame)
    df = df[df.time_s .>= 1750, :]
    x = manuscript_style ? df.time_s : (df.time_s .- 1800) ./ 60
    folds = plotted_folds
    colors = ["black", "blue!75!black", "orange!90!black", "teal!85!black", "violet", "red!75!black"]
    selected = sort(unique(vcat(collect(1:(manuscript_style ? 10 : 4):nrow(df)),findall(t -> t in (1775.0,1780.0,1785.0,1790.0,1800.0),df.time_s),nrow(df))))
    axes = Any[]
    metrics = DataFrame(fold=Int[], reference_mse=Float64[], optimized_mse=Float64[])
    panels = [("a", "reference", "Original parameters"),
                                 ("b", "fit", optimized_title)]
    fit_only && (panels=[("a","fit",optimized_title)])
    panel_specs!==nothing && (panels=panel_specs)
    panels=reference_only ? panels[1:1] : panels
    for (panel, kind, title) in panels
        ax = @pgf Axis({width=panel_width, height=panel_height, title=manuscript_style ? "" : title,
            xlabel=manuscript_style ? raw"\large time (s)" : "time after concentration exchange (min)", ylabel=manuscript_style ? raw"\large relative extension" : "relative extension",
            xmin=minimum(x), xmax=maximum(x), ymin=0.85, ymax=ymax,
            legend_pos="north west", legend_columns=2,
            legend_style="{draw=none,fill=none,font=\\scriptsize}",
            legend_cell_align="left"})
        if manuscript_style
            ax["ytick"]=collect(1.0:0.2:floor(ymax/0.2)*0.2)
            ax["xtick"]=[1800,2000,2200,2400]
            ax["xticklabel"]=raw"\pgfmathprintnumber[1000 sep={}]{\tick}"
            ax["legend style"]="draw=none,fill=none,font=\tiny,at={(.04,.84)},anchor=north west"
        end
        push!(ax, manuscript_style ? raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:0,.98) {(" * panel * ")};" : raw"\node[anchor=north east] at (rel axis cs:1,.98) {(" * panel * ")};")
        for (i,(fold, color)) in enumerate(zip(folds, colors))
            y = df[!, Symbol("data_fold$(fold)")]
            se = df[!, Symbol("sem_fold$(fold)")]
            model = df[!, Symbol("model_$(kind)_fold$(fold)")]
            modelopts=@pgf {color=color, thick, no_marks}
            datacolor=color
            marker="*"
            if manuscript_style
                modelopts["color"]="red!$(20i)!white"
                modelopts["dashed"]=nothing
                modelopts["very thick"]=nothing
                modelopts["forget plot"]=nothing
                datacolor="blue!$(20i-10)!white"
                marker=["o","*","square","square*","pentagon"][i]
                push!(ax,@pgf Plot({color=datacolor,no_marks,"forget plot"},Coordinates(x,y)))
            end
            push!(ax, Plot(modelopts, Coordinates(x, model)))
            sdcolumn=Symbol("model_sd_$(kind)_fold$(fold)")
            if sdcolumn in propertynames(df)
                inds=1:20:nrow(df)
                push!(ax,@pgf Plot({color=modelopts["color"],only_marks,mark="none","forget plot",
                    "error bars/.cd","y dir=both","y explicit","error bar style"="{line width=.35pt}"},
                    Table({x="x",y="y","y error=e"},[:x=>x[inds],:y=>model[inds],:e=>df[inds,sdcolumn]])))
            end
            kind == "reference" && !manuscript_style && push!(ax, LegendEntry("$(fold)-fold"))
            push!(ax, @pgf Plot({color=datacolor, only_marks, mark=marker, mark_size=manuscript_style ? "1.1pt" : "0.7pt",
                "forget plot", "error bars/.cd", "y dir=both", "y explicit",
                "error bar style"="{line width=.4pt}"},
                Table({x="x",y="y","y error=e"},
                    [:x=>x[selected], :y=>y[selected], :e=>se[selected]])))
            if kind == "reference"
                fit = df[!, Symbol("model_fit_fold$(fold)")]
                push!(metrics, (fold, mean((y .- model).^2), mean((y .- fit).^2)))
            end
        end
        panel != panels[1][1] && (ax["ylabel"]=""; ax["yticklabel"]=raw"\empty")
        push!(axes, ax)
    end
    sep=manuscript_style ? ".2in" : ".15in"
    gp = @pgf GroupPlot({group_style="{group size=" * string(length(panels)) * " by 1,horizontal sep=" * sep * "}"}, axes...)
    base = outputbase
    for ext in ["tex", "pdf", "pgf"]
        pgfsave(base * "." * ext, gp)
    end
    run(`pdftoppm -singlefile -png -r 180 $(base * ".pdf") $base`)
    run(`pdftocairo -svg $(base * ".pdf") $(base * ".svg")`)
    CSV.write(joinpath(inputdir,"comparison_errors.csv"), metrics)
    println("R3.4 fitting figure saved: $(base).pdf")
    println(metrics)
end

function render_r34_reference_holdout(;csvpath="results/fitting/heldout_50x_predictions.csv",outputbase="archive/fitting_figures/fig6_reference_holdout_50x",title="50-fold extension data (not fitted)",case_specs=nothing)
    d=CSV.read(csvpath,DataFrame)
    d=d[d.time_s .>=1750,:]
    obs=d[d.case .=="reference",:]
    x=(obs.time_s .-1800)./60
    ax=@pgf Axis({width="5.8in",height="3.1in",xlabel="time after concentration exchange (min)",ylabel="relative extension",legend_pos="north west",legend_style="{draw=none,fill=white,font=\\scriptsize}",title=title})
    specs=case_specs===nothing ? [("reference","original reference","black",false),("reference_factor3","threefold bounds","blue!75!black",false),("reference_factor10","tenfold bounds","orange!90!black",true),("fixed_wide","wide bounds","red!75!black",false)] : case_specs
    for (name,label,color,dash) in specs
        v=d[d.case .==name,:]
        opts=@pgf {color=color,thick,no_marks}
        dash && (opts["dashed"]=nothing)
        push!(ax,Plot(opts,Coordinates((v.time_s .-1800)./60,v.predicted_extension)))
        push!(ax,LegendEntry(label))
    end
    ii=sort(unique(vcat(collect(1:4:nrow(obs)),findall(t -> t in (1775.0,1780.0,1785.0,1790.0,1800.0),obs.time_s),nrow(obs))))
    push!(ax,@pgf Plot({color="gray!70!black",only_marks,mark="*",mark_size=".8pt","error bars/.cd","y dir=both","y explicit","error bar style"="{line width=.4pt}"},Table({x="x",y="y","y error=e"},[:x=>x[ii],:y=>obs.mean_extension[ii],:e=>obs.sem_extension[ii]])))
    push!(ax,LegendEntry("experiment (mean ± SE)"))
    base=outputbase
    for ext in ("pdf","pgf","tex");pgfsave(base*"."*ext,ax) end
    run(`pdftoppm -singlefile -png -r 180 $(base*".pdf") $base`)
    println("REFERENCE_HOLDOUT_FIGURE PASS ",base)
end

if any(flag in ARGS for flag in ("--r34-si-fitting","--r34-released-fitting","--r34-ding-corrected-fitting"))
    released=!("--r34-si-fitting" in ARGS)
    fitprefix=released ? "fixed_extension_ref3_releasedref" : "fixed_extension_reverse_ref3_siref"
    smoothdir="results/fitting/"*fitprefix*"_historicalsampling_smooth_exchange_latew3p0"
    instantdir="results/fitting/"*fitprefix*"_historicalsampling_latew3p0"
    convention=released ? "released_short1_long2_k12_gt_k21_v1" : "si_short1_long2_k12_lt_k21_v1"
    baselinedir=released ? "results/fitting/ding_released_baseline" : "results/fitting/ding_slow_expansion_baseline"
    comparisonname=released ? "released_ref3_comparison" : "si_ref3_comparison"
    figurename="fig6_"*comparisonname
    baseline_meta=JSON.parsefile(joinpath(baselinedir,"input_manifest.json"))
    @assert baseline_meta["parameter_convention"]==convention
    for dir in (smoothdir,instantdir)
        metadata=JSON.parsefile(joinpath(dir,"fit_summary.json"))
        @assert metadata["parameter_convention"]==convention
        @assert metadata["reference_parameters"]["k12"]==baseline_meta["rates"][2]
        @assert metadata["reference_parameters"]["k21"]==baseline_meta["rates"][4]
        @assert (released ? metadata["rates"]["k12"]>metadata["rates"]["k21"] : metadata["rates"]["k12"]<metadata["rates"]["k21"])
        @assert metadata["alpha_30"]==1.5 && metadata["beta_20"]==2.4
        @assert metadata["model_sample_times_s"]==baseline_meta["model_times_s"]
    end
    a=CSV.read(joinpath(smoothdir,"predictions.csv"),DataFrame)
    b=CSV.read(joinpath(instantdir,"predictions.csv"),DataFrame)
    baseline=CSV.read(joinpath(baselinedir,"predictions.csv"),DataFrame)
    @assert a.time_s==b.time_s==baseline.time_s
    comparison=copy(a)
    for f in (0,1,4,10,25)
        @assert a[!,Symbol("data_fold$f")]==b[!,Symbol("data_fold$f")]==baseline[!,Symbol("data_fold$f")]
        @assert a[!,Symbol("sem_fold$f")]==b[!,Symbol("sem_fold$f")]==baseline[!,Symbol("sem_fold$f")]
        @assert maximum(abs.(a[!,Symbol("model_reference_fold$f")].-baseline[!,Symbol("model_fit_fold$f")]))<1e-10
        @assert maximum(abs.(b[!,Symbol("model_reference_fold$f")].-baseline[!,Symbol("model_fit_fold$f")]))<1e-10
        comparison[!,Symbol("model_instant_fold$f")]=b[!,Symbol("model_fit_fold$f")]
    end
    inputdir="results/fitting/"*comparisonname
    original_simulation="--r34-original-simulation" in ARGS
    if original_simulation
        diagnostics=DataFrame(assignment=String[],fold=Int[],replicates=Int[],endpoint=Float64[],mse=Float64[])
        for assignment in ("si_mapped","released_csv"), f in (0,1,4,10,25)
            path="sources/publications/ding_publication_simulation/data_simu/rsa_plot_$(assignment)_fold$f.csv"
            bank=Matrix(CSV.read(path,DataFrame;header=false))
            @assert size(bank)==(200,2411) "Incomplete original simulation: $path"
            @assert all(bank[1:2:end,10].==0) && all(bank[2:2:end,10].==1)
            @assert all(bank[:,9].==0) "Original simulation must use D=0"
            expected_open=assignment=="si_mapped" ? 0.0007498942093324566 : 1.778279410038923e-5
            expected_close=assignment=="si_mapped" ? 1.778279410038923e-5 : 0.0007498942093324566
            @assert all(bank[:,3].==expected_open) && all(bank[:,4].==expected_close)
            # Original output contains site coverage, with long mode first.
            extension=1 .+ 0.5 .* bank[1:2:end,11:end] .+ 1.4 .* bank[2:2:end,11:end]
            # Match the historical ODE sample times and its four normalization samples.
            sampled=extension[:,1:5:2401]
            normalizer=mean(sampled[:,355:358])
            normalized=sampled./normalizer
            mu=vec(mean(normalized;dims=1))
            sd=vec(std(normalized;dims=1))
            matched=assignment==(released ? "released_csv" : "si_mapped")
            tag=matched ? "original" : "alternate"
            comparison[!,Symbol("model_$(tag)_fold$f")]=mu
            comparison[!,Symbol("model_sd_$(tag)_fold$f")]=sd
            simulation_window=comparison.time_s.>=1750
            push!(diagnostics,(assignment,f,100,last(mu),mean((mu[simulation_window].-comparison[simulation_window,Symbol("data_fold$f")]).^2)))
        end
        inputdir="results/fitting/"*comparisonname*"_with_original"
        mkpath(inputdir)
        CSV.write(joinpath(inputdir,"original_simulation_diagnostics.csv"),diagnostics)
        println(diagnostics)
    end
    mkpath(inputdir)
    CSV.write(joinpath(inputdir,"predictions.csv"),comparison)
    ordering=released ? "k12>k21" : "k12<k21"
    write(joinpath(inputdir,"comparison_cases.txt"),"(a) 150 mM mean-field reference, convention=$convention\n(b) Threefold-bounded direct fit with instantaneous exchange\n(c) Threefold-bounded independently optimized fit with shared exchange timescale\nAll use the same corrected mode-specific coverage observable, alpha30=1.5 beta20=2.4, $ordering, baseline normalization and time sampling, and five conditions 0/1/4/10/25. Both fits use identical threefold late-stage residual weighting.\n")
    if original_simulation
        open(joinpath(inputdir,"comparison_cases.txt"),"a") do io
            println(io,"(d) Unmodified publication-era simulation engine with physical rates matched to panel (a), convention=$convention, D=0, 100 independent paths per condition. Red bars are ensemble standard deviations. Blue bars are experimental standard errors. No fitting or exchange smoothing in (d).")
            println(io,"The alternate diagnostic panel exchanges the expansion and contraction rates. The released convention preserves the raw published parameter CSV and transition functions.")
            println(io,"Original driver sampling and event overshoot are preserved. Original 1-s samples at 0:5:2400 are plotted against historical labels 5:5:2405. The ensemble mean is normalized by the mean at physical times 1770,1775,1780,1785 s, matching panel (a). This differs slightly from the released evaluation script's two-point normalization.")
        end
    end
    panels=[("a","reference","Mean-field reference"),("b","instant","Direct fit"),("c","fit","Fit with gradual exchange")]
    original_simulation && push!(panels,("d","original","Original simulation, matched rates"))
    render_r34_fitting(inputdir=inputdir,outputbase=(released && !original_simulation ? "figures/rpa_extension_fits" : "archive/fitting_figures/"*figurename*(original_simulation ? "_with_original" : "")),plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=released ? 1.50 : 1.60,manuscript_style=true,panel_specs=panels)
    if original_simulation
        render_r34_fitting(inputdir=inputdir,outputbase="archive/fitting_figures/"*figurename*"_rate_check",plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=1.60,manuscript_style=true,panel_specs=[("a","original","Matched rate assignment"),("b","alternate","Exchanged conversion rates")])
    end
    window=comparison[comparison.time_s.>=1750,:]
    late=window.time_s.>=2220
    weights=ifelse.(late,3.0,1.0)
    metrics=DataFrame(fold=Int[],case=String[],mse=Float64[],late_mse=Float64[],weighted_mse=Float64[])
    for f in (0,1,4,10,25),kind in ("reference","fit","instant")
        squared_residuals=(window[!,Symbol("data_fold$f")].-window[!,Symbol("model_$(kind)_fold$f")]).^2
        push!(metrics,(f,kind,mean(squared_residuals),mean(squared_residuals[late]),sum(weights.*squared_residuals)/sum(weights)))
    end
    CSV.write(joinpath(inputdir,"comparison_errors.csv"),metrics)
    withtau=CSV.read(joinpath(smoothdir,"parameter_comparison.csv"),DataFrame)
    withouttau=CSV.read(joinpath(instantdir,"parameter_comparison.csv"),DataFrame)
    parameters=DataFrame(parameter=String[],reference=Float64[],with_tau=Float64[],without_tau=Float64[])
    for r in eachrow(withtau)
        ix=findfirst(==(r.parameter),withouttau.parameter)
        value=ix===nothing ? 0.0 : withouttau.constrained_fitted_value[ix]
        push!(parameters,(r.parameter,r.reference_initial,r.constrained_fitted_value,value))
    end
    CSV.write(joinpath(inputdir,"parameter_comparison.csv"),parameters)
    println(metrics)
    exit()
elseif "--r34-diffusion-comparison" in ARGS
    original=CSV.read("results/fitting/ding_released_baseline/predictions.csv",DataFrame)
    parameters=CSV.read("results/fitting/ding_released_baseline/parameters.csv",DataFrame)
    p=Dict(row.parameter=>row.value for row in eachrow(parameters))
    @assert p["k12"]==0.0007498942093324566 && p["k21"]==1.778279410038923e-5
    diffusion=CSV.read("results/fitting/diffusion_check/released_parameters/predictions.csv",DataFrame)
    @assert original.time_s==diffusion.time_s
    comparison=DataFrame(time_s=original.time_s)
    for f in (0,1,4,10,25)
        comparison[!,Symbol("data_fold$f")]=original[!,Symbol("data_fold$f")]
        comparison[!,Symbol("sem_fold$f")]=original[!,Symbol("sem_fold$f")]
        # Baseline outputs retain the archived calculation in model_reference.
        # model_fit contains the corrected physical reference prediction.
        comparison[!,Symbol("model_ode_fold$f")]=original[!,Symbol("model_fit_fold$f")]
        comparison[!,Symbol("model_diffusionless_fold$f")]=diffusion[!,Symbol("model_D0_fold$f")]
        comparison[!,Symbol("model_sd_diffusionless_fold$f")]=diffusion[!,Symbol("sd_D0_fold$f")]
        comparison[!,Symbol("model_fast_fold$f")]=diffusion[!,Symbol("model_D100_fold$f")]
        comparison[!,Symbol("model_sd_fast_fold$f")]=diffusion[!,Symbol("sd_D100_fold$f")]
    end
    inputdir="results/fitting/diffusion_check/released_parameters/comparison"
    mkpath(inputdir)
    CSV.write(joinpath(inputdir,"predictions.csv"),comparison)
    render_r34_fitting(inputdir=inputdir,outputbase="archive/fitting_figures/fig6_diffusion_comparison",plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=1.50,manuscript_style=true,panel_specs=[("a","diffusionless","Spatial simulation without diffusion"),("b","ode","Mean-field ODE"),("c","fast","Spatial simulation with fast diffusion")])
    exit()
elseif "--r34-baseline" in ARGS || "--r34-mode-specific-baseline" in ARGS

    ding_reference="--r34-baseline" in ARGS || "--ding-reference" in ARGS
    slow_expansion="--si-slow-expansion" in ARGS
    baseline_only="--r34-baseline" in ARGS || "--baseline-only" in ARGS
    inputdir=slow_expansion ? "results/fitting/ding_slow_expansion_baseline" : (ding_reference ? "results/fitting/ding_released_baseline" : "results/fitting/mode_specific_baseline")
    d=CSV.read(joinpath(inputdir,"predictions.csv"),DataFrame)
    d=d[d.time_s.>=1750,:]
    maxima=[maximum(d[!,Symbol("model_$(kind)_fold$f")]) for kind in (baseline_only ? ("fit",) : ("reference","fit")) for f in (0,1,4,10,25)]
    append!(maxima,[maximum(d[!,Symbol("data_fold$f")].+d[!,Symbol("sem_fold$f")]) for f in (0,1,4,10,25)])
    top=max(1.45,ceil(10*(maximum(maxima)+0.03))/10)
    render_r34_fitting(inputdir=inputdir,outputbase=slow_expansion ? "archive/fitting_figures/fig6_ding_slow_expansion_baseline" : (ding_reference ? "archive/fitting_figures/fig6_ding_released_baseline" : "archive/fitting_figures/fig6_mode_specific_baseline"),plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=top,manuscript_style=true,panel_specs=baseline_only ? [("a","fit","Baseline")] : [("a","reference","Archived baseline"),("b","fit","Corrected extension baseline")])
    errors=CSV.read(joinpath(inputdir,"comparison_errors.csv"),DataFrame)
    rename!(errors,:reference_mse=>:archived_mse,:optimized_mse=>:corrected_mse)
    CSV.write(joinpath(inputdir,"comparison_errors.csv"),errors)
    exit()
elseif "--r34-archived-baseline-tau-comparison" in ARGS

    archived_protocol="--archived-protocol" in ARGS
    restart="--restart" in ARGS
    smoothdir=archived_protocol ? "results/fitting/fixed_extension_reverse_ref3_archivedprotocol_smooth_exchange_latew3p0" : "results/fitting/fixed_extension_ref3_physicalref_smooth_exchange_latew3p0"
    instantdir=archived_protocol ? "results/fitting/fixed_extension_reverse_ref3_archivedprotocol_latew3p0" : "results/fitting/fixed_extension_ref3_physicalref_latew3p0"
    restart && (smoothdir*="_restart"; instantdir*="_restart")
    a=CSV.read(joinpath(smoothdir,"predictions.csv"),DataFrame)
    b=CSV.read(joinpath(instantdir,"predictions.csv"),DataFrame)
    a=a[a.time_s.>=1750,:]
    b=b[b.time_s.>=1750,:]
    @assert a.time_s==b.time_s
    comparison=copy(a)
    source="figs/fitting_wt_150mM_salt.tex"
    plots=collect(eachmatch(r"\\addplot\[(.*?)\]\s*coordinates\s*\{(.*?)\}\s*;"s,read(source,String)))
    @assert length(plots)==20
    archived=DataFrame(fold=Int[],time_s=Float64[],model_reference=Float64[],experiment=Float64[])
    for (i,f) in enumerate((0,1,4,10,25))
        points=[(parse(Float64,m.captures[1]),parse(Float64,m.captures[2])) for m in eachmatch(r"\(([^,]+),([^\)]+)\)",plots[i].captures[2])]
        observed=[(parse(Float64,m.captures[1]),parse(Float64,m.captures[2])) for m in eachmatch(r"\(([^,]+),([^\)]+)\)",plots[i+5].captures[2])]
        @assert first.(points)==a.time_s==first.(observed)
        @assert maximum(abs.(last.(observed).-a[!,Symbol("data_fold$f")]))<1e-13
        @assert a[!,Symbol("data_fold$f")]==b[!,Symbol("data_fold$f")]
        @assert a[!,Symbol("sem_fold$f")]==b[!,Symbol("sem_fold$f")]
        archived_protocol && @assert maximum(abs.(a[!,Symbol("model_reference_fold$f")].-last.(points)))<2e-11
        comparison[!,Symbol("model_reference_fold$f")]=last.(points)
        comparison[!,Symbol("model_instant_fold$f")]=b[!,Symbol("model_fit_fold$f")]
        for ((t,p),(_,y)) in zip(points,observed)
            push!(archived,(f,t,p,y))
        end
    end
    inputdir=(archived_protocol ? "results/fitting/archived_protocol_tau_comparison" : "results/fitting/archived_baseline_tau_comparison")*(restart ? "_restart" : "")
    mkpath(inputdir)
    CSV.write(joinpath(inputdir,"predictions.csv"),comparison)
    CSV.write(joinpath(inputdir,"archived_fig6a.csv"),archived)
    write(joinpath(inputdir,"comparison_cases.txt"),"(a) Exact archived Fig.6(a) curves from figs/fitting_wt_150mM_salt.tex\n(b) Threefold-bounded refit with gradual exchange\n(c) Independently optimized threefold-bounded instantaneous-exchange refit\nExperimental traces and per-strand pre-exchange normalization at 1775..1790 s are identical across panels. Panel (a) retains the archived extension observable. Panels (b,c) use the coverage-based extension observable and fixed alpha=2.4 beta=1.5. Rate bounds in (b,c) are centred on the stored original simulation-fit reference.\n")
    if archived_protocol
        write(joinpath(inputdir,"comparison_cases.txt"),"(a) Exact archived Fig.6(a) reference\n(b) Threefold-bounded refit of the same model with a fitted exchange timescale\n(c) Threefold-bounded refit of the same model with instantaneous exchange\nAll retain the archived ODE, extension observable 1+(20beta-1)rho1+(30beta-1)rho2 with beta=1 and alpha unused, pre-exchange normalization, experimental means and model-time sampling. Rate bounds are centred on the exact archived Fig.6(a) starting rates. Both refits weight residuals from 2220 s threefold. Standard errors are added to the experimental means.\n")
    end
    render_r34_fitting(inputdir=inputdir,outputbase=(archived_protocol ? "archive/fitting_figures/fig6_archived_protocol_ref3_tau_comparison" : "archive/fitting_figures/fig6_archived_baseline_ref3_tau_comparison")*(restart ? "_restart" : ""),plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=1.45,manuscript_style=true,panel_specs=[("a","reference","Archived Fig.6(a)"),("b","fit","Threefold bounds with exchange"),("c","instant","Threefold bounds without exchange")])
    exit()
elseif "--r34-reference-tau-comparison" in ARGS

    smoothdir="results/fitting/fixed_extension_ref3_norm1800_physicalref_smooth_exchange_latew3p0"
    instantdir="results/fitting/fixed_extension_ref3_norm1800_physicalref_latew3p0"
    a=CSV.read(joinpath(smoothdir,"predictions.csv"),DataFrame)
    b=CSV.read(joinpath(instantdir,"predictions.csv"),DataFrame)
    @assert a.time_s==b.time_s
    comparison=copy(a)
    for f in (0,1,4,10,25)
        @assert a[!,Symbol("data_fold$f")]==b[!,Symbol("data_fold$f")]
        @assert a[!,Symbol("sem_fold$f")]==b[!,Symbol("sem_fold$f")]
        @assert maximum(abs.(a[!,Symbol("model_reference_fold$f")].-b[!,Symbol("model_reference_fold$f")]))<1e-12
        comparison[!,Symbol("model_instant_fold$f")]=b[!,Symbol("model_fit_fold$f")]
    end
    inputdir="results/fitting/reference_tau_comparison"
    mkpath(inputdir)
    CSV.write(joinpath(inputdir,"predictions.csv"),comparison)
    write(joinpath(inputdir,"comparison_cases.txt"),"(a) Stored simulation-fit reference, instantaneous exchange\n(b) Threefold bounds, gradual exchange\n(c) Threefold bounds, independently refitted instantaneous exchange\nAll use the same coverage-based extension formula, fixed alpha=2.4 beta=1.5, exchange-time normalization, five conditions and late-stage weighting.\n")
    render_r34_fitting(inputdir=inputdir,outputbase="archive/fitting_figures/fig6_reference_ref3_tau_comparison",plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=1.45,manuscript_style=true,panel_specs=[("a","reference","Reference"),("b","fit","Threefold bounds with exchange"),("c","instant","Threefold bounds without exchange")])
    exit()
elseif "--r34-tight-reference-refits" in ARGS

    a=CSV.read("results/fitting/fixed_extension_ref3_norm1800_physicalref_smooth_exchange_latew3p0/predictions.csv",DataFrame)
    b=CSV.read("results/fitting/fixed_extension_ref5_norm1800_physicalref_smooth_exchange_latew3p0/predictions.csv",DataFrame)
    @assert a.time_s==b.time_s
    comparison=copy(a)
    for f in (0,1,4,10,25)
        @assert a[!,Symbol("data_fold$f")]==b[!,Symbol("data_fold$f")]
        @assert a[!,Symbol("sem_fold$f")]==b[!,Symbol("sem_fold$f")]
        comparison[!,Symbol("model_reference_fold$f")]=a[!,Symbol("model_fit_fold$f")]
        comparison[!,Symbol("model_fit_fold$f")]=b[!,Symbol("model_fit_fold$f")]
    end
    inputdir="results/fitting/tight_reference_comparison"
    mkpath(inputdir)
    CSV.write(joinpath(inputdir,"predictions.csv"),comparison)
    write(joinpath(inputdir,"comparison_cases.txt"),"Panel (a), reference columns: threefold bounds\nPanel (b), fit columns: fivefold bounds\nBoth use the stored original simulation-fit reference, fixed extension factors and gradual exchange.\n")
    render_r34_fitting(inputdir=inputdir,outputbase="archive/fitting_figures/fig6_refit_physical_ref3_ref5_smooth",plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=1.45,manuscript_style=true)
    exit()
elseif "--r34-archived-reference-refit" in ARGS

    render_r34_fitting(inputdir="results/fitting/constrained_reverse_ref100_ext20pct_norm1800_archivedref_smooth_exchange_latew3p0",outputbase="archive/fitting_figures/fig6_refit_archived_rates",fit_only=true,plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=1.45,manuscript_style=true)
    exit()
elseif "--r34-response-final" in ARGS

    render_r34_fitting(inputdir="results/fitting/constrained_ref100_ext20pct_norm1800_physicalref_smooth_exchange_latew3p0",outputbase="archive/fitting_figures/fig6_response_final",plotted_folds=[0,1,4,10,25],panel_width="2.5in",panel_height="2.5in",ymax=1.45,manuscript_style=true)
    exit()
elseif "--r34-smooth-exchange-late-relaxed-fit" in ARGS

    render_r34_fitting(inputdir="results/fitting/constrained_ref100_ext20pct_norm1800_physicalref_smooth_exchange_latew3p0",outputbase="archive/fitting_figures/fig6_refit_smooth_exchange_late_relaxed",optimized_title="Late-weighted fit, variable extension factors",plotted_folds=[0,1,4,10,25],panel_width="3.4in",panel_height="2.9in",ymax=1.60)
    exit()
elseif "--r34-smooth-exchange-late-fit" in ARGS

    render_r34_fitting(inputdir="results/fitting/fixed_extension_ref100_norm1800_physicalref_smooth_exchange_latew3p0"*("--protect-late" in ARGS ? "_lateguard" : ""),outputbase="archive/fitting_figures/fig6_refit_smooth_exchange_late_weighted"*("--protect-late" in ARGS ? "_guarded" : ""),optimized_title="Gradual exchange, late-weighted fit",plotted_folds=[0,1,4,10,25],panel_width="3.4in",panel_height="2.9in",ymax=1.60)
    exit()
elseif "--r34-smooth-exchange-fit" in ARGS

    render_r34_fitting(inputdir="results/fitting/fixed_extension_ref10_norm1800_physicalref_smooth_exchange",outputbase="archive/fitting_figures/fig6_refit_smooth_exchange",optimized_title="Refitted rates with gradual exchange",plotted_folds=[0,1,4,10,25],panel_width="3.4in",panel_height="2.9in",ymax=1.60)
    exit()
elseif "--r34-physical-reference-fixed-fit" in ARGS

    render_r34_fitting(inputdir="results/fitting/fixed_extension_ref10_norm1800_physicalref",outputbase="archive/fitting_figures/fig6_refit_physical_reference_fixed_extension",optimized_title="Refitted rates, fixed extension factors",plotted_folds=[0,1,4,10,25],panel_width="3.4in",panel_height="2.9in",ymax=1.60)
    exit()
elseif "--r34-physical-reference-fit" in ARGS

    render_r34_fitting(inputdir="results/fitting/constrained_ref10_ext20pct_norm1800_physicalref",outputbase="archive/fitting_figures/fig6_refit_physical_reference_five_conditions",optimized_title="Refitted parameters",plotted_folds=[0,1,4,10,25],panel_width="3.4in",panel_height="2.9in",ymax=1.60)
    exit()
elseif "--r34-original-reference" in ARGS

    render_r34_fitting(inputdir="results/fitting/original_physical_reference_norm1800",outputbase="archive/fitting_figures/fig6_original_physical_reference",plotted_folds=[0,1,4,10,25,50],panel_width="4.5in",panel_height="3.3in",ymax=1.75,reference_only=true)
    exit()
elseif "--r34-manuscript" in ARGS

    render_r34_validation(include_detachment=true)
    exit()
elseif "--fig5-manuscript" in ARGS

    # Fig. 5 manuscript panel: archived reference versus the constrained
    # wild-type fit.  Inputs are shipped under results/fitting/constrained_releasedref.
    render_r34_fitting(inputdir="results/fitting/constrained_releasedref",
        outputbase="figs/fitting_wt_150mM_salt", plotted_folds=[0,1,4,10,25],
        panel_width="2.4in", panel_height="2.5in", ymax=1.45,
        manuscript_style=true,
        panel_specs=[("a","reference","Archived reference"), ("b","fit","Optimized fit")])
    exit()
elseif "--r34-reference-holdout" in ARGS
    render_r34_reference_holdout()
    exit()
elseif "--r34-all-conditions" in ARGS
    for factor in (10,100)
        render_r34_fitting(inputdir="results/fitting/constrained_reverse_ref$(factor)_with50_ext20pct_w50_0p25_norm1800",outputbase="archive/fitting_figures/fig6_all_conditions_ref$(factor)_norm1800",optimized_title="Refitted ($(factor)-fold bounds)",plotted_folds=[0,1,4,10,25,50],panel_width="3.4in",panel_height="2.9in",ymax=1.75)
    end
    exit()
elseif "--r34-exchange-normalization" in ARGS
    for factor in (10,100)
        render_r34_fitting(inputdir="results/fitting/constrained_reverse_ref$(factor)_with50_ext20pct_w50_0p25_norm1800",outputbase="archive/fitting_figures/fig6_ref$(factor)_weight025_norm1800",optimized_title="Normalized at exchange")
    end
    exit()
elseif "--r34-weight50-controls" in ARGS
    for (w,suffix,label) in [(0.5,"_w50_0p5","0p5"),(0.25,"_w50_0p25","0p25")]
        render_r34_fitting(inputdir="results/fitting/constrained_reverse_ref10_with50_ext20pct"*suffix,outputbase="archive/fitting_figures/fig6_ref10_weight50_"*label,optimized_title="50-fold weight: $(w)")
    end
    render_r34_reference_holdout(csvpath="results/fitting/weight50_25x_predictions.csv",outputbase="archive/fitting_figures/fig6_weight50_controls_25x",title="25-fold extension: tenfold versus 100-fold bounds",case_specs=[("reference","10-fold bounds, weight 1","black",false),("weight0p5_ref10","10-fold bounds, weight 0.5","blue!75!black",true),("weight0p25_ref10","10-fold bounds, weight 0.25","orange!90!black",false),("weight0p25","100-fold bounds, weight 0.25","red!75!black",true)])
    exit()
elseif "--r34-weight50-comparison" in ARGS
    for (w,suffix,label) in [(1.0,"","1"),(0.5,"_w50_0p5","0p5"),(0.25,"_w50_0p25","0p25")]
        render_r34_fitting(inputdir="results/fitting/constrained_reverse_ref100_with50_ext20pct"*suffix,outputbase="archive/fitting_figures/fig6_ref100_weight50_"*label,optimized_title="50-fold weight: $(w)")
    end
    render_r34_reference_holdout(csvpath="results/fitting/weight50_25x_predictions.csv",outputbase="archive/fitting_figures/fig6_weight50_25x_comparison",title="25-fold extension: range and weight comparison",case_specs=[("reference","10-fold bounds, weight 1","black",false),("weight1","100-fold bounds, weight 1","blue!75!black",false),("weight0p5","100-fold bounds, weight 0.5","orange!90!black",true),("weight0p25","100-fold bounds, weight 0.25","red!75!black",false)])
    exit()
elseif "--r34-relaxed-extension-fitting" in ARGS || "--r34-extension-25x" in ARGS
    if "--r34-relaxed-extension-fitting" in ARGS
    for factor in (5,10)
        render_r34_fitting(inputdir="results/fitting/constrained_reverse_ref$(factor)_with50_ext20pct",outputbase="archive/fitting_figures/fig6_refit_ref$(factor)_relaxed_extension",optimized_title="$(factor)-fold bounds, variable factors")
        render_r34_fitting(inputdir="results/fitting/fixed_extension_reverse_ref$(factor)_with50",outputbase="archive/fitting_figures/fig6_refit_ref$(factor)_fixed_extension",optimized_title="$(factor)-fold bounds, fixed factors")
    end
    end
    render_r34_reference_holdout(csvpath="results/fitting/extension_relaxation_25x_predictions.csv",outputbase="archive/fitting_figures/fig6_extension_relaxation_25x",title="25-fold extension comparison",case_specs=[("reference","original reference","black",false),("fixed3","threefold bounds, fixed factors","blue!75!black",false),("fixed10","tenfold bounds, fixed factors","orange!90!black",true),("variable10","tenfold bounds, variable factors","red!75!black",false)])
    exit()
elseif "--r34-six-condition-fitting" in ARGS
    render_r34_fitting(inputdir="results/fitting/fixed_extension_reverse_ref3_with50", outputbase="archive/fitting_figures/fig6_refit_six_conditions", optimized_title="Fit to all six conditions")
    exit()
elseif "--r34-reference-window-fitting" in ARGS
    for factor in (3,10)
        render_r34_fitting(inputdir="results/fitting/fixed_extension_reverse_ref$(factor)", outputbase="archive/fitting_figures/fig6_refit_reference$(factor)", optimized_title=(factor==3 ? "Threefold reference bounds" : "Tenfold reference bounds"))
    end
    exit()
elseif "--r34-reverse-conversion-fitting" in ARGS
    render_r34_fitting(inputdir="results/fitting/fixed_extension_reverse", outputbase="archive/fitting_figures/fig6_refit_fixed_extension_reverse", optimized_title=raw"Optimized rates ($k_{21}>k_{12}$)")
    exit()
elseif "--r34-fixed-extension-fitting" in ARGS
    render_r34_fitting(inputdir="results/fitting/fixed_extension", outputbase="archive/fitting_figures/fig6_refit_fixed_extension", optimized_title=raw"Optimized rates ($\alpha=2.4,\ \beta=1.5$)")
    exit()
elseif "--r34-constrained-fitting" in ARGS
    render_r34_fitting(inputdir="results/fitting/constrained", outputbase="archive/fitting_figures/fig6_refit_constrained")
    exit()
elseif "--r34-fitting" in ARGS
    render_r34_fitting()
    exit()
elseif "--r34" in ARGS
    render_r34_validation()
    exit()
end

# ===== Fig 8 =====
ax1 = @pgf Axis({
    width="2.5in", height="2.5in",
    xlabel="\\large time", ylabel="\\large coverage",
    legend_pos="south east", legend_style="{draw=none, fill=none, font=\\footnotesize}",
    legend_cell_align="left", xmode="log", xmin=1e-3, ymax=1.1, ymin=-0.1
})
push!(ax1, @pgf Plot({color="black", thick, no_marks}, Coordinates(ode["fig8a_trimer"].t, ode["fig8a_trimer"].theta1)))
mc_errbar!(ax1, mc["fig8a_trimer"], :theta1, "black", skip0=true, errstep=50)
push!(ax1, @pgf Plot({color="red", no_marks}, Coordinates(ode["fig8a_monomeric"].t, ode["fig8a_monomeric"].theta1)))
mc_errbar!(ax1, mc["fig8a_monomeric"], :theta1, "red", skip0=true, errstep=50)
push!(ax1, @pgf Plot({color="gray", thick, dashed, no_marks}, Coordinates(ode["fig8a_monomer"].t, ode["fig8a_monomer"].theta1)))
mc_errbar!(ax1, mc["fig8a_monomer"], :theta1, "gray", skip0=true, errstep=50)
push!(ax1, @pgf Legend(["trimeric", "effective segment", "monomeric"]))
push!(ax1, raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(a)};")

ax2 = @pgf Axis({
    width="2.5in", height="2.5in",
    xlabel="\\large time", ylabel="\\large coverage",
    legend_pos="north west",
    xmin=100, ymax=1.1, ymin=-0.1, legend_cell_align="left"
})
push!(ax2, @pgf Plot({color="black", thick, no_marks}, Coordinates(ode["fig8b_trimer"].t, ode["fig8b_trimer"].theta1)))
mc_errbar!(ax2, mc["fig8b_trimer"], :theta1, "black", errstep=80)
push!(ax2, @pgf Plot({color="red", no_marks}, Coordinates(ode["fig8b_monomeric"].t, ode["fig8b_monomeric"].theta1)))
mc_errbar!(ax2, mc["fig8b_monomeric"], :theta1, "red", errstep=80)
push!(ax2, @pgf Plot({color="gray", thick, no_marks}, Coordinates(ode["fig8b_monomer"].t, ode["fig8b_monomer"].theta1)))
mc_errbar!(ax2, mc["fig8b_monomer"], :theta1, "gray", errstep=80)
# no legend in (b), matching historical
push!(ax2, raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(b)};")
ax2["ylabel"] = ""; ax2["yticklabel"] = "\\empty"
gp8 = @pgf GroupPlot({group_style="{group size=2 by 1, horizontal sep=.1in}"}, ax1, ax2)
pgfsave("figs/fig8_mc_vs_ode.pdf", gp8)
pgfsave("figs/fig8_mc_vs_ode.tex", gp8)
println("fig8 saved")

# ===== Fig 9 =====
ax3 = @pgf Axis({
    width="2.5in", height="2.5in",
    xlabel="\\large time", ylabel="\\large coverage",
    legend_pos="south east", legend_style="{draw=none, fill=none, font=\\footnotesize, yshift=0.1in}",
    legend_cell_align="left", ymax=1.1, ymin=-0.1
})
push!(ax3, @pgf Plot({color="blue", no_marks}, Coordinates(ode["fig9a"].t, ode["fig9a"].theta1)))
push!(ax3, @pgf Plot({color="red", no_marks}, Coordinates(ode["fig9a"].t, ode["fig9a"].theta2)))
push!(ax3, @pgf Plot({color="black", no_marks}, Coordinates(ode["fig9a_ref"].t, ode["fig9a_ref"].theta1)))
mc_errbar!(ax3, mc["fig9a"], :theta1, "blue", errstep=40)
mc_errbar!(ax3, mc["fig9a"], :theta2, "red", errstep=40)
mc_errbar!(ax3, mc["fig9a_ref"], :theta1, "black", errstep=40)
push!(ax3, @pgf Legend(["type 1", "type 2", "monomeric"]))

p9 = (m1=3, a1=2, k₊1=1.0, k₋1=0.1)
th20 = mc["fig9a"].theta1[mc["fig9a"].t .== 20.0][1]
ρ = th20 / (p9.m1 * p9.a1)
ηv = (1 - p9.m1*p9.a1*ρ) / (1 - (p9.m1*p9.a1 - 1)*ρ)
k̃₊1 = p9.k₊1 * ηv^(p9.a1)
kₒff = minimum([p9.m1 * k̃₊1 * (p9.k₋1/k̃₊1)^(p9.m1), 2/p9.m1 * p9.k₋1])
println("prediction: theta20=$(round(th20,digits=4)) eta=$(round(ηv,digits=4)) k_off=$(round(kₒff,digits=5))")
t_pred = collect(20.0:0.1:220.0)
pred = th20 .* exp.(-kₒff .* (t_pred .- 20.0))
push!(ax3, @pgf Plot({color="blue", dashed, thick}, Coordinates(t_pred, pred)))
push!(ax3, LegendEntry("prediction"))
push!(ax3, raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,1) {(a)};")

ax4 = @pgf Axis({
    width="2.5in", height="2.5in",
    xlabel="\\large time", ylabel="\\large coverage",
    legend_pos="north east", legend_style="{draw=none, fill=none, font=\\footnotesize}",
    legend_cell_align="left", ymax=1.1, ymin=-0.1
})
push!(ax4, @pgf Plot({color="blue", no_marks}, Coordinates(ode["fig9b"].t, ode["fig9b"].theta1)))
mc_errbar!(ax4, mc["fig9b"], :theta1, "blue", errstep=40)
push!(ax4, @pgf Plot({color="purple", dashed, thick}, Coordinates(ode["fig9b_ref2"].t, ode["fig9b_ref2"].theta2)))
push!(ax4, @pgf Legend(["type 1", "blank buffer"]))
push!(ax4, raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,1) {(b)};")
ax4["ylabel"] = ""; ax4["yticklabel"] = "\\empty"
gp9 = @pgf GroupPlot({group_style="{group size=2 by 1, horizontal sep=.1in}"}, ax3, ax4)
pgfsave("figs/fig9_mc_vs_ode.pdf", gp9)
pgfsave("figs/fig9_mc_vs_ode.tex", gp9)
println("fig9 saved")
println("DONE")

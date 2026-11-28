# Accessibility analysis and heatmaps
# Reads: inputs.csv and banks. Writes: endpoint/dynamics/timecourse/heatmap CSVs and PDFs.
#
include(joinpath(@__DIR__, "..", "..", "src", "common.jl"))
using CSV,DataFrames, Statistics
using PGFPlotsX

# Optional D-convergence analysis.  This branch consumes full-model banks
# prepared by the existing diffusion/accessibility infrastructure and leaves
# the original Fig.4 plotting path unchanged when no flag is supplied.
const L_CONV = 5000
const T_CONV = 1800
const PROBES = (10, 20, 30)

function read_bank(path, paths, T)
    endswith(path, ".bin") || (path *= ".bin")
    x = reshape(reinterpret(Int16, read(path)), (6, T + 1, paths))
    size(x, 1) == 6 || error("expected six-channel C-order accessibility bank")
    x
end

function exact_a(g, n, a, L)
    m = g + n
    (g < a || m < a - 1) && return 0.0
    z = float(g)
    for j in 1:(a - 1); z *= (g - j) / (m - j + 1); end
    z / L
end

function analyse(inp, outdir; binding_plane = false)
    for required in (:k_on, :k_off, :k21)
        required in propertynames(inp) || (inp[!, required] = fill(required == :k_on ? 1e-4 : required == :k_off ? 1e-3 : 1e-6, nrow(inp)))
    end
    endpoint = DataFrame(k12=Float64[], D=Float64[], k_on=Float64[], k_off=Float64[], k21=Float64[], probe=Int[], plug_rel=Float64[], plug_se=Float64[], exact_rel=Float64[], exact_se=Float64[], ci_lo=Float64[], ci_hi=Float64[],paths=Int[],positive_paths=Int[],actual_mean=Float64[],plugin_mean=Float64[],exact_mean=Float64[])
    dyn = DataFrame(k12=Float64[], D=Float64[], rms_short=Float64[], rms_short_se=Float64[], rms_long=Float64[], rms_long_se=Float64[], rms_coverage=Float64[], rms_coverage_se=Float64[], rms_A10=Float64[], rms_A20=Float64[], rms_A30=Float64[])
    time_rows = DataFrame(k12=Float64[], D=Float64[], t=Int[], coverage=Float64[], short=Float64[], long=Float64[], A10=Float64[], A20=Float64[], A30=Float64[])
    if binding_plane
        # Binding-plane inputs have one bank per (k_on,k_off) point at fixed D,
        # k12 and k21.  Do not coalesce rows by k12/D: those are intentionally
        # duplicate coordinates in this plane.
        for row in eachrow(inp)
            x = read_bank(row.stem, row.paths, T_CONV); npaths = row.paths
            vals = Float64.(x[:,T_CONV+1,:]); g = L_CONV .- vals[1,:]; n = vals[2,:] .+ vals[3,:]; m = g .+ n
            r = g ./ L_CONV
            for (j,a) in enumerate(PROBES)
                actual = vals[3+j,:] ./ L_CONV; actual_mean = mean(actual)
                plug = mean(r) * (mean(g) / mean(m))^(a-1); exact = [exact_a(g[i], n[i], a, L_CONV) for i in eachindex(g)]
                if actual_mean == 0
                    push!(endpoint, (row.k12,row.D,row.k_on,row.k_off,row.k21,a,NaN,NaN,NaN,NaN,NaN,NaN,npaths,0,actual_mean,plug,mean(exact))); continue
                end
                mp = plug / actual_mean - 1; me = mean(exact) / actual_mean - 1
                influence = (exact .- (1 + me) .* actual) ./ mean(actual)
                se = std(influence; corrected=true) / sqrt(npaths)
                dg=plug*(a/mean(g)-(a-1)/mean(m)); dn=-plug*(a-1)/mean(m)
                plug_influence=(dg.*(g.-mean(g)).+dn.*(n.-mean(n)).-(1+mp).*(actual.-mean(actual)))./actual_mean
                plugse=std(plug_influence;corrected=true)/sqrt(npaths)
                push!(endpoint, (row.k12,row.D,row.k_on,row.k_off,row.k21,a,mp,plugse,me,se,me-1.96se,me+1.96se,npaths,count(>(0),actual),actual_mean,plug,mean(exact)))
            end
        end
    else
    for k12 in sort(unique(inp.k12))
        rows = sort(inp[inp.k12 .== k12, :],:D); refrow = rows[argmax(rows.D), :]; ref = read_bank(refrow.stem, refrow.paths, T_CONV)
        refmean = dropdims(mean(ref;dims=3);dims=3)
        refvar = dropdims(var(ref;dims=3);dims=3)
        for row in eachrow(rows)
            x = read_bank(row.stem, row.paths, T_CONV); npaths = row.paths; D = row.D
            for t in 1:(T_CONV+1)
                vals = Float64.(x[:,t,:]); cov = mean(vals[1,:]) / L_CONV
                push!(time_rows, (k12,D,t-1,cov,20mean(vals[2,:])/L_CONV,30mean(vals[3,:])/L_CONV,mean(vals[4,:])/L_CONV,mean(vals[5,:])/L_CONV,mean(vals[6,:])/L_CONV))
            end
            # Endpoint accessibility: compare both the plug-in formula and the
            # exact finite-sector conditional mean with the measured bank.
            t = T_CONV + 1; vals = Float64.(x[:,t,:]); g = L_CONV .- vals[1,:]; n = vals[2,:] .+ vals[3,:]; m = g .+ n
            r = g ./ L_CONV
            for (j,a) in enumerate(PROBES)
                actual = vals[3+j,:] ./ L_CONV; plug = mean(r) * (mean(g) / mean(m))^(a-1); exact = [exact_a(g[i], n[i], a, L_CONV) for i in eachindex(g)]
                mp = plug / mean(actual) - 1; me = mean(exact) / mean(actual) - 1
                influence = (exact .- (1 + me) .* actual) ./ mean(actual)
                se = std(influence; corrected=true) / sqrt(npaths)
                # Delta method for the original nonlinear mean-count formula.
                dg=plug*(a/mean(g)-(a-1)/mean(m)); dn=-plug*(a-1)/mean(m)
                plug_influence=(dg.*(g.-mean(g)).+dn.*(n.-mean(n)).-(1+mp).*(actual.-mean(actual)))./mean(actual)
                plugse=std(plug_influence;corrected=true)/sqrt(npaths)
                push!(endpoint, (k12,D,row.k_on,row.k_off,row.k21,a,mp,plugse,me,se,me-1.96se,me+1.96se,npaths,count(>(0),actual),mean(actual),plug,mean(exact)))
            end
            # Reference-relative dynamics, not a claim about the reduced model.
            avg = dropdims(mean(x;dims=3);dims=3)
            variance = dropdims(var(x;dims=3);dims=3)
            diff = avg .- refmean
            uncertainty = variance ./ npaths .+ refvar ./ refrow.paths
            # Account for overlapping seed ranges when banks reuse RNG seeds.
            if :seed in propertynames(inp) && row.stem != refrow.stem
                lo=max(row.seed,refrow.seed); hi=min(row.seed+npaths-1,refrow.seed+refrow.paths-1)
                if hi > lo
                    ix=(lo-row.seed+1):(hi-row.seed+1); ir=(lo-refrow.seed+1):(hi-refrow.seed+1)
                    a=Float64.(x[:,:,ix]); b=Float64.(ref[:,:,ir])
                    covariance=dropdims(sum((a.-mean(a;dims=3)).*(b.-mean(b;dims=3));dims=3);dims=3)./(length(ix)-1)
                    uncertainty .-= (2length(ix)/(npaths*refrow.paths)).*covariance
                end
            end
            row.stem == refrow.stem && fill!(uncertainty,0)
            scale(c) = c == 1 ? L_CONV : c == 2 ? L_CONV/20 : c == 3 ? L_CONV/30 : L_CONV
            rms(c) = sqrt(mean(diff[c,:].^2))/scale(c)
            se_rms(c) = sqrt(mean(max.(uncertainty[c,:],0)))/scale(c)
            push!(dyn, (k12,D,rms(2),se_rms(2),rms(3),se_rms(3),rms(1),se_rms(1),rms(4),rms(5),rms(6)))
        end
    end
    end
    CSV.write(joinpath(outdir,"endpoint.csv"), endpoint); CSV.write(joinpath(outdir,"dynamics.csv"), dyn); CSV.write(joinpath(outdir,"timecourse.csv"), time_rows)
    return endpoint, dyn, time_rows
end

if !isempty(ARGS) && ARGS[1] == "--convergence"
    outdir = abspath(ARGS[2]); mkpath(outdir); inp = CSV.read(joinpath(outdir, "inputs.csv"), DataFrame)
    endpoint, dyn, time_rows = analyse(inp, outdir; binding_plane = "--binding-plane" in ARGS)
    function savefig(ax, stem)
        pgfsave(joinpath(outdir,stem*".pdf"), ax); pgfsave(joinpath(outdir,stem*".tex"), ax)
        pgfsave(joinpath(outdir,stem*".pgf"), ax)
        run(`pdftocairo -svg $(joinpath(outdir,stem*".pdf")) $(joinpath(outdir,stem*".svg"))`)
    end
    heatmap_mode = "--heatmap" in ARGS
    if heatmap_mode
        # Heatmap values are absolute relative errors at t=1800.  The shared
        # published colour range is log10(error) in [-3,-1]; values outside
        # that range are deliberately saturated at the colour limits.
        reference=read(joinpath(ROOT,"results/diffusion/grid_D0p1/fig3/plot/heatmap_D0p1_log_cmapB_ticks.jl"),String)
        cmap=match(r"colormap\s*=\s*\"([^\"]+)\"",reference).captures[1]
        heat = DataFrame(k12=Float64[],D=Float64[],k_on=Float64[],k_off=Float64[],k21=Float64[],probe=Int[],plug_abs_log=Float64[],exact_abs_log=Float64[],exact_ci_covers_zero=Bool[])
        for row in eachrow(endpoint)
            push!(heat,(row.k12,row.D,row.k_on,row.k_off,row.k21,row.probe,clamp(log10(max(abs(row.plug_rel),1e-3)),-3.,-1.),clamp(log10(max(abs(row.exact_rel),1e-3)),-3.,-1.),row.ci_lo <= 0 <= row.ci_hi))
        end
        CSV.write(joinpath(outdir,"heatmap_values.csv"),heat)
        function heat_group(field::Symbol, stem::String, label::String;annotated=false)
            gp=@pgf GroupPlot({group_style="{group size=3 by 1,horizontal sep=1.0cm}"})
            for a in PROBES
                q=heat[heat.probe .== a,:]
                xcol = binding_plane ? :k_on : :D; ycol = binding_plane ? :k_off : :k12
                q=sort(q,[ycol,xcol]); nd=length(unique(q[!,xcol])); nk=length(unique(q[!,ycol]))
                @assert nrow(q)==nd*nk
                xd=sort(unique(log10.(q[!,xcol]))); yk=sort(unique(log10.(q[!,ycol])))
                dx=minimum(diff(xd));dy=minimum(diff(yk))
                xlabel_text = binding_plane ? raw"$k_{\rm a}$" : raw"$D$"
                ylabel_text = a == first(PROBES) ? (binding_plane ? raw"$k_{\rm d}$" : raw"$k_{12}$") : ""
                xticks=binding_plane ? collect(-6:-2) : [-4,-2,0,2]
                yticks=binding_plane ? collect(-6:-2) : collect(-4:0)
                tick_values(v)="{"*join(v,",")*"}"
                tick_labels(v)="{"*join([raw"$10^{"*string(k)*raw"}$" for k in v],",")*"}"
                ax=@pgf Axis({width="3.3in",height="2.8in",title=raw"$a="*string(a)*raw"$",
                    xlabel=xlabel_text,ylabel=ylabel_text,view="{0}{90}",
                    xmin=first(xd)-dx/2,xmax=last(xd)+dx/2,ymin=first(yk)-dy/2,ymax=last(yk)+dy/2,
                    xtick=tick_values(xticks),xticklabels=tick_labels(xticks),
                    ytick=tick_values(yticks),yticklabels=tick_labels(yticks),
                    colormap=cmap,point_meta_min=-3,point_meta_max=-1})
                if a==last(PROBES)
                    ax["colorbar"]=nothing
                    ax["colorbar style"]="{ylabel={absolute relative error},ytick={-3,-2,-1},yticklabels={\$10^{-3}\$,\$10^{-2}\$,\$10^{-1}\$},width=0.12in}"
                end
                # Keep cell coordinates finite; undefined relative errors are
                # missing colour metadata, not holes in the rectangular mesh.
                cells=DataFrame(x=log10.(q[!,xcol]),y=log10.(q[!,ycol]),z=zeros(nrow(q)),error=q[!,field])
                push!(ax,@pgf Plot3({"matrix plot*",shader="flat",no_marks,forget_plot,"point meta"="explicit","mesh/cols"=>nd,"mesh/rows"=>nk},Table({x="x",y="y",z="z",meta="error"},cells)))
                if binding_plane
                    coverage=sort(endpoint[endpoint.probe .== a,:],[ycol,xcol])
                    for (flag,symbol,label) in ((coverage.positive_paths .== 0,"x","0 detections"),((coverage.positive_paths .> 0).&(coverage.positive_paths .< 10),"o","fewer than 10 detections"))
                        if any(flag)
                            push!(ax,@pgf Plot({only_marks,mark=symbol,mark_size="2pt",black,thick},Coordinates(cells.x[flag],cells.y[flag])))
                            if a==30
                                push!(ax,LegendEntry(label))
                                ax["legend style"]="{at={(0.5,-0.28)},anchor=north,font=\\scriptsize,draw=none}"
                            end
                        end
                    end
                end
                if annotated
                    ky=collect(range(first(yk)-dy/2,last(yk)+dy/2;length=300))
                    bare(k)=max(1e-4*20^3,(1e-3+k)*20^2,1e-6*20^3/30)/pi^2
                    criterion=log10.(10 .* bare.(10.0 .^ ky))
                    push!(ax,@pgf Plot({black,thick,dashed,no_marks,"preaction"="{draw=white,line width=2pt}"},Coordinates(criterion,ky)))
                    if a==20;push!(ax,LegendEntry(raw"$D=10B_{\rm bare}(k_{12})$"));end
                    push!(ax,@pgf Plot({black,thick,densely_dotted,no_marks,"preaction"="{draw=white,line width=2pt}"},Coordinates([first(xd)-dx/2,last(xd)+dx/2],[-3.,-3.])))
                    if a==20
                        push!(ax,LegendEntry(raw"$k_{12}=10^{-3}$"))
                        ax["legend style"]="{at={(0.5,-0.28)},anchor=north,legend columns=2,font=\\scriptsize,draw=none}"
                    end
                end
                push!(gp,ax)
            end
            savefig(gp,stem)
            open(joinpath(outdir,stem*"_README.md"),"w") do io
                println(io,"$label heatmaps use t=1800 and denominator equal to measured full-model accessibility.")
                println(io,"Colours show log10(abs(relative error)), clipped to [-3,-1] (absolute error 0.1% to 10%).")
                annotated && println(io,"Dashed curve: D=10 B_bare(k12), an illustrative margin-10 contour, not a fitted accessibility-error boundary. Dotted line: k12=1e-3, the crossover between terms in the bare envelope. B_bare=max(0.8,0.4+400 k12,2.6667e-4)/pi^2.")
            end
        end
        prefix = binding_plane ? "binding_" : ""
        heat_group(:plug_abs_log,prefix*"accessibility_error_heatmap_plugin","Mean-count plug-in")
        heat_group(:exact_abs_log,prefix*"accessibility_error_heatmap_exact","Exact finite-sector conditional mean")
        if !binding_plane
            heat_group(:plug_abs_log,"accessibility_error_heatmap_plugin_annotated","Mean-count plug-in";annotated=true)
            heat_group(:exact_abs_log,"accessibility_error_heatmap_exact_annotated","Exact finite-sector conditional mean";annotated=true)
        end
        open(joinpath(outdir,"heatmap_results.md"),"w") do io
            println(io,"# Relative accessibility-error heatmaps")
            if binding_plane
                println(io,"Binding plane: D=",first(inp.D),", k12=",first(inp.k12),", k21=",first(inp.k21),"; axes are k_a (horizontal) and k_d (vertical).")
            else
                println(io,"Grid: ",length(unique(inp.k12))," k12 values by ",length(unique(inp.D))," diffusion values; ",nrow(endpoint)," probe comparisons. All other physical parameters are recorded in parameters.json; banks start from an empty lattice.")
            end
            println(io,"Trajectory counts are recorded per cell in inputs.csv (",minimum(inp.paths)," to ",maximum(inp.paths),"). Small colour variations can reflect sampling noise; signed errors and standard errors remain in endpoint.csv.")
            println(io,"The grids use the simulated k12 and D points directly; no interpolation is applied. Each panel is one probe footprint (10, 20, 30).")
            println(io,"Colour is log10(abs(A_approx/A_full - 1)), clipped to [-3,-1]. The denominator is the measured full-model accessibility at t=1800.")
            println(io,"The plug-in heatmap uses the original mean-count formula; the companion uses the exact finite-sector conditional mean. Exact-CI zero coverage is recorded in heatmap_values.csv.")
            zero_cells = count(isnan, heat.plug_abs_log)
            zero_cells > 0 && println(io,"Unestimated relative errors with zero endpoint detections: ",zero_cells," (NaN in the table and crosses in the map; no artificial denominator or zero error is assigned).")
            binding_plane && println(io,"Crosses mark zero endpoint detections; open circles mark fewer than 10 positive trajectories. These are sampling limitations, not absent grid points. Per-cell path counts, positive-trajectory counts, and unnormalised means are retained in endpoint.csv. The estimated relative-error map must not be called complete while zero-detection cells remain.")
        end
        exit()
    end
    colors=("blue","red!75!black","green!50!black")
    function rate_title(k)
        e=round(log10(k);digits=2)
        exponent=isinteger(e) ? string(Int(e)) : string(e)
        raw"$k_{12}=10^{"*exponent*raw"}$"
    end
    exactgroup=@pgf GroupPlot({group_style="{group size=3 by 1,horizontal sep=1.1cm}"})
    pluggroup=@pgf GroupPlot({group_style="{group size=3 by 1,horizontal sep=1.1cm}"})
    for k12 in sort(unique(inp.k12))
        d = endpoint[endpoint.k12 .== k12, :]
        ylabel = k12==minimum(inp.k12) ? "relative accessibility error" : ""
        ax = @pgf Axis({width="3.4in",height="2.8in",xmode="log",xlabel=raw"$D$",ylabel=ylabel,title=rate_title(k12),legend_pos="north east"})
        plugax = @pgf Axis({width="3.4in",height="2.8in",xmode="log",xlabel=raw"$D$",ylabel=ylabel,title=rate_title(k12),legend_pos="north east"})
        for (j,a) in enumerate(PROBES)
            q = sort(d[d.probe .== a, :],:D)
            table=DataFrame(x=q.D,y=q.exact_rel,e=1.96 .* q.exact_se)
            push!(ax, @pgf Plot({color=colors[j],no_marks, "error bars/.cd", "y dir"="both", "y explicit"}, Table({x="x",y="y","y error"="e"},table)))
            push!(ax,LegendEntry(raw"$a="*string(a)*raw"$"))
            plugtable=DataFrame(x=q.D,y=q.plug_rel,e=1.96 .* q.plug_se)
            push!(plugax,@pgf Plot({color=colors[j],no_marks,"error bars/.cd","y dir"="both","y explicit"},Table({x="x",y="y","y error"="e"},plugtable)))
            push!(plugax,LegendEntry(raw"$a="*string(a)*raw"$"))
        end
        for axis in (ax,plugax), bound in (-.05,.05)
            push!(axis,@pgf Plot({black,dashed,forget_plot},Coordinates(collect(extrema(d.D)),[bound,bound])))
        end
        push!(exactgroup,ax);push!(pluggroup,plugax)
    end
    savefig(exactgroup,"accessibility_convergence")
    savefig(pluggroup,"accessibility_plugin_convergence")
    dyngroup=@pgf GroupPlot({group_style="{group size=3 by 1,horizontal sep=1.1cm}"})
    for k12 in sort(unique(dyn.k12))
        q = dyn[dyn.k12 .== k12, :]; q=q[q.D .< maximum(q.D),:]
        ylabel = k12==minimum(dyn.k12) ? "RMS difference from "*raw"$D="*string(maximum(dyn.D))*raw"$" : ""
        ax = @pgf Axis({width="3.4in",height="2.8in",xmode="log",xlabel=raw"$D$",ylabel=ylabel,title=rate_title(k12),legend_pos="north east"})
        for (j,(column,label)) in enumerate(((:rms_short,"short rods"),(:rms_long,"long rods"),(:rms_coverage,"total coverage")))
            push!(ax,@pgf Plot({color=colors[j],no_marks},Coordinates(q.D,q[!,column])))
            push!(ax,LegendEntry(label))
        end
        push!(ax,@pgf Plot({black,dashed,forget_plot},Coordinates(collect(extrema(q.D)),[.005,.005])))
        push!(dyngroup,ax)
    end
    savefig(dyngroup,"dynamics_convergence")
    open(joinpath(outdir,"results.md"),"w") do io
        println(io,"# D-convergence analysis")
        println(io,"\nParameters: L=5000, a_short=20, a_long=30, ka=1e-4, kd=1e-3, k21=1e-6; empty initial lattice; representative k12=1e-4,1e-2,1. Diffusion grid and trajectory counts are recorded per bank in inputs.csv. This analysis compares ensemble means, not full distributional convergence.")
        println(io,"\nEndpoint accessibility errors are exact finite-sector conditional means divided by measured full-model means. Dynamics are RMS differences from the largest tested D; they are reference-relative convergence diagnostics, not reduced-model error bounds.")
        println(io,"\nThe Dmax row is excluded from dynamics pass/fail because its reference difference is identically zero. Accessibility is independently tested against conditional equilibrium even at Dmax. A 5% accessibility threshold requires the pointwise 95% CI for exact relative error to lie inside [-0.05,0.05] at a candidate D and every larger point. These intervals are not simultaneous confidence bands.")
        println(io,"\nDynamics use the full 0:1:1800 time interval. Both species must have RMS occupied-fraction differences <= 0.005 from Dmax; *_se columns report the RMS of pointwise mean standard errors (sampling noise), not a confidence interval for the RMS statistic. An observed threshold at the last nonreference point alone has no larger independent D check.")
        for k12 in sort(unique(endpoint.k12))
            println(io,"\n## k12 = ",k12)
            for a in PROBES
                q=sort(endpoint[(endpoint.k12 .== k12) .& (endpoint.probe .== a),:],:D); ok=Int[]
                for tolerance in (.05,.10)
                    empty!(ok)
                    for i in 1:max(0,nrow(q)-1)
                        all(q.ci_lo[i:end] .>= -tolerance) && all(q.ci_hi[i:end] .<= tolerance) && push!(ok,i)
                    end
                    println(io,"- probe ",a," (",100tolerance,"% tolerance): ",isempty(ok) ? "no stable threshold resolved with these pointwise CIs" : "first passing D = "*string(q.D[first(ok)]))
                end
            end
            q=sort(dyn[dyn.k12 .== k12,:],:D); ok=Int[]
            for i in 1:max(0,nrow(q)-1)
                all(q.rms_short[i:end-1] .<= .005) && all(q.rms_long[i:end-1] .<= .005) && push!(ok,i)
            end
            println(io,"- occupied-fraction dynamics: ",isempty(ok) ? "no tested D has both species RMS <= 0.005" : "first passing D = "*string(q.D[first(ok)]))
        end
    end
    exit()
end
simu_label = "k2_scanning"
exp_label = "landscape"
gaps_type = "cumulative"
L = 5000
gaps_path = "data_simu/rsa_$(gaps_type)_gaps_$(exp_label)_$(simu_label).csv.gz"
if isfile(gaps_path)
    @info "reading gaps file at $gaps_path..."
    # The cumulative-gap bank is a plain CSV despite its historical `.gz`
    # suffix.  The plot only uses metadata and the terminal snapshot; selecting
    # those columns avoids materialising the unused 0:1799 snapshots.
    gap_columns = ["k_on", "k_off", "v_open", "v_close", "fold", "L", "T1", "T2", "D1", "gapsize", "1800"]
    df = CSV.read(gaps_path, DataFrame; select=gap_columns)
    @assert all(isapprox.(df.L, L; atol=0, rtol=0)) "gap bank contains L != $L"
    @assert all(isapprox.(df.D1, 0.01; atol=0, rtol=1e-12)) "gap bank contains D != 0.01"
else
    @error "gaps file not found"
end
l = 30

# we are only interested in the gaps in the last 10 seconds of simulation
# corresponding to last 10 columns of each df 
# also, we are interested in gapsize==l
# filtered_df = filter(row -> row.gapsize == l, df)

# group by :k_on, :k_off, :v_open, :v_close, :D1 
gdf = groupby(df, [:k_on, :k_off, :v_open, :v_close, :D1, :gapsize])

result_df = combine(gdf,
    [Symbol("1800")] => (x -> (mean_acc=mean(x/L), std_acc=std(x/L)))
    => AsTable
)

result_df

plot_columns = ["k_on", "k_off", "v_open", "v_close", "L", "D1", "Id", "1800"]
plot_df = CSV.read("data_simu/rsa_plot_landscape_k2_scanning.csv.gz", DataFrame; select=plot_columns)
@assert all(isapprox.(plot_df.L, L; atol=0, rtol=0)) "coverage bank contains L != $L"
@assert all(isapprox.(plot_df.D1, 0.01; atol=0, rtol=1e-12)) "coverage bank contains D != 0.01"
gdf = groupby(plot_df, [:k_on, :k_off, :v_open, :v_close, :D1])
terminal_df = DataFrame(
    k_on = Float64[],
    k_off = Float64[],
    v_open = Float64[],
    v_close = Float64[],
    D1 = Float64[],
    n1 = Float64[],
    n2 = Float64[],
    c1 = Float64[],
    c2 = Float64[],
    r = Float64[]
)
l1 = 30
l2 = 20
for sub_df in gdf
    sub_df = sub_df[:, ["k_on", "k_off", "v_open", "v_close", "D1","Id", "1800"]]
    for row in 1:2:nrow(sub_df)
        k_on = sub_df[row, "k_on"]
        k_off = sub_df[row, "k_off"]
        v_open = sub_df[row, "v_open"]
        v_close = sub_df[row, "v_close"]
        D1 = sub_df[row, "D1"]
        if sub_df[row, "Id"] == 0.0
            c1 = sub_df[row, "1800"] # coverage of mode 1
            n1 = c1/l1
            c2 = sub_df[row+1, "1800"] # coverage of mode 2
            n2 = c2/l2
            r = 1 - c1 - c2
            push!(terminal_df, (k_on, k_off, v_open, v_close, D1, n1, n2, c1, c2, r))
        end
    end
end

result_df2 = terminal_df |> (df -> groupby(df, [:k_on, :k_off, :v_open, :v_close, :D1])) |> 
    (df -> combine(df, 
        [:n1, :n2, :r ] => (
        (n1,n2,r) -> (n1=mean(n1), n2=mean(n2), r=mean(r))
        ) => AsTable
    )
)

result_df3 = terminal_df = DataFrame(
    k_on = Float64[],
    k_off = Float64[],
    v_open = Float64[],
    v_close = Float64[],
    gapsize = Float64[],
    D1 = Float64[],
    n1 = Float64[],
    n2 = Float64[],
    r = Float64[],
    acc = Float64[]
)
for l in 1:(l1+l2)
    for row in eachrow(result_df2)
        acc = (row.r ./ (row.n1 + row.n2 + row.r)).^(l-1) .* row.r
        push!(result_df3, (row.k_on, row.k_off, row.v_open, row.v_close, l, row.D1, row.n1, row.n2, row.r, acc))
    end
end



# join result and result_df2
result_df = leftjoin(result_df, result_df3, on=[:k_on, :k_off, :v_open, :v_close, :D1, :gapsize])

# group by :gapsize 
gdf = groupby(result_df, [:gapsize])
using PGFPlotsX

# select sub_df with gap size == 10, 20, 30, respectively
sub_df10 = filter(row -> row.gapsize == 10, result_df)
sub_df20 = filter(row -> row.gapsize == 20, result_df)
sub_df30 = filter(row -> row.gapsize == 30, result_df)

# plot acc vs mean_acc ± std_acc as a function of v_close 
axis10 = @pgf Axis(
    {
        width = "2.5in",
        height = "2.5in",
        xlabel = raw"$k_{12}$ (s$^{-1}$)",
        ylabel = "\\Large accessibility",
        legend_pos = "north east",
        legend_style = "{draw=none,fill=none}",
        legend_cell_align = "left",
        xmode = "log",
        # ymin= 0,
        # ymax=0.5,
        ymax=1,
        ymin=10^-3,
        ymode = "log"
    },
    Plot(
        {color = "black",dashed},
        Coordinates(sub_df10.v_close, sub_df10.acc)
    ),
    Plot(
        {color = "black", mark = "square", only_marks, "error bars/.cd", "y dir"="both", "y explicit"},
        Table({
         x = "x",
         y = "y",
         "y error" = "y_error"   
        },
        ["x" => sub_df10.v_close, "y" => sub_df10.mean_acc, "y_error" => sub_df10.std_acc])
    ),
    # Legend(["fast diffusion limit", "simulation"]),
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(a)};",
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont, draw] at (rel axis cs:.1,.2) {$a=10$};"
)

axis20 = @pgf Axis(
    {
        width = "2.5in",
        height = "2.5in",
        xlabel = raw"$k_{12}$ (s$^{-1}$)",
        ylabel = "\\Large accessibility",
        legend_pos = "north east",
        legend_style = "{draw=none,fill=none}",
        legend_cell_align = "left",
        xmode = "log",
        # ymin= 0,
        # ymax=0.5,
        ymax=1,
        ymin=10^-3,

        ymode = "log"
    },
    Plot(
        {color = "black",dashed},
        Coordinates(sub_df20.v_close, sub_df20.acc)
    ),
    Plot(
        {color = "black", mark = "square", only_marks, "error bars/.cd", "y dir"="both", "y explicit"},
        Table({
         x = "x",
         y = "y",
         "y error" = "y_error"   
        },
        ["x" => sub_df20.v_close, "y" => sub_df20.mean_acc, "y_error" => sub_df20.std_acc])
    ),
    # Legend(["fast diffusion limit", "simulation"]),
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(b)};",
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont, draw] at (rel axis cs:.1,.2) {$a=20$};"
)

axis30 = @pgf Axis(
    {
        width = "2.5in",
        height = "2.5in",
        xlabel = raw"$k_{12}$ (s$^{-1}$)",
        ylabel = "\\Large accessibility",
        legend_pos = "north east",
        legend_style = "{draw=none}",
        legend_cell_align = "left",
        xmode = "log",
        # ymin= 0,
        # ymax=0.5,
        ymax=1,
        ymin=10^-3,
        ymode = "log"
    },
    Plot(
        {color = "black",dashed},
        Coordinates(sub_df30.v_close, sub_df30.acc)
    ),
    Plot(
        {color = "black", mark = "square", only_marks, "error bars/.cd", "y dir"="both", "y explicit"},
        Table({
         x = "x",
         y = "y",
         "y error" = "y_error"   
        },
        ["x" => sub_df30.v_close, "y" => sub_df30.mean_acc, "y_error" => sub_df30.std_acc])
    ),
    Legend(["fast diffusion limit", "simulation"]),
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont] at (rel axis cs:.0,.98) {(c)};",
    raw"\node[anchor=north west, font=\fontsize{12}{14}\selectfont, draw] at (rel axis cs:.1,.2) {$a=30$};"
)

gp = @pgf GroupPlot({
    group_style = "{group size=3 by 1, horizontal sep=.2in}",
    
},
axis10,
)
axis20["ylabel"] = ""
axis20["yticklabels"] = "\\empty"
axis30["ylabel"] = ""
axis30["yticklabels"] = "\\empty"
push!(gp, axis20)
push!(gp, axis30)


pgfsave("figures/probe_accessibility.pdf", gp)
pgfsave("figures/probe_accessibility.tex", gp)

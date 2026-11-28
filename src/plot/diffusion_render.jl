# Renders for figures 2 and 3
# Reads: results/diffusion. Writes: figs/. Asserts input hashes before plotting.
#
include(joinpath(@__DIR__, "..", "common.jl"))

# Reuse the existing Fig.3 cmapB builder; only inputs, per-panel colour limits,
# and output location change. Plotting and PDF/SVG/PGF rendering are Julia.
using CSV,DataFrames,PGFPlotsX,SHA,Printf
function render_grid(csvfile,output;condition="none",diffusion=nothing)
csvpath=abspath(csvfile); outdir=abspath(output); mkpath(joinpath(outdir,"figs"))
d=CSV.read(csvpath,DataFrame;comment="#")
kon_plane = (:k_on in propertynames(d)) || (:kon in propertynames(d))
xcol = kon_plane ? ((:k_on in propertynames(d)) ? d.k_on : d.kon) : d.k21
ycol = kon_plane ? ((:k_off in propertynames(d)) ? d.k_off : d.koff) : d.k12
global result_df=DataFrame(v_open=xcol,v_close=ycol,W₂²_markov=d.W2_markov,W₂²_ode=d.W2_ode)
# The shared matrix-plot builder expects x to vary fastest within each row.
sort!(result_df,[:v_close,:v_open])
# Each panel uses its observed range; expand a flat panel by 1e-6 in log10.
markov_log=log10.(max.(d.W2_markov,1e-12)); ode_log=log10.(max.(d.W2_ode,1e-12))
markov_lo=minimum(markov_log); markov_hi=maximum(markov_log); markov_hi>markov_lo || (markov_hi=markov_lo+1e-6)
ode_lo=minimum(ode_log); ode_hi=maximum(ode_log); ode_hi>ode_lo || (ode_hi=ode_lo+1e-6)
# Plane-wide plotting metadata belongs beside the figure, never in cell rows.
ranges_buffer=IOBuffer()
let io=ranges_buffer
    println(io,"panel,W2_log10_min,W2_log10_max")
    println(io,"markov,",markov_lo,",",markov_hi)
    println(io,"ode,",ode_lo,",",ode_hi)
end
ranges_text=String(take!(ranges_buffer))
ranges_path=joinpath(outdir,"plot_ranges.csv")
if !isfile(ranges_path) || read(ranges_path,String)!=ranges_text
    write(ranges_path,ranges_text)
end
source=read(joinpath(DIFFUSION_RESULTS,"grid_D0p1/fig3/plot/heatmap_D0p1_log_cmapB_ticks.jl"),String)
source=replace(source,"horizontal sep=.08in"=>"horizontal sep=1.0in")
# Retain all half-decade labels with sufficient width and smaller tick text.
source=replace(source,"width=\"2.5in\""=>"width=\"3.0in\"")
source=replace(source,"view = \"{0}{90}\","=>"view = \"{0}{90}\",\n        ticklabel_style = "*repr(raw"{font=\scriptsize}")*",")
source=replace(source,"point_meta_min=-5.2"=>"point_meta_min=$markov_lo";count=1)
source=replace(source,"point_meta_max=-2.5"=>"point_meta_max=$markov_hi";count=1)
# The second panel's point metadata occurs after the first panel's block.
source=replace(source,"point_meta_min=-5.2"=>"point_meta_min=$ode_lo";count=1)
source=replace(source,"point_meta_max=-2.5"=>"point_meta_max=$ode_hi";count=1)
function color_ticks(lo,hi)
    vals=hi-lo >= 1 ? collect(ceil(Int,lo):floor(Int,hi)) : [lo,(lo+hi)/2,hi]
    (join(string.(vals),","),join([@sprintf("%.3g",10.0^v) for v in vals],","))
end
markov_tickvals,markov_ticks=color_ticks(markov_lo,markov_hi)
ode_tickvals,ode_ticks=color_ticks(ode_lo,ode_hi)
source=replace(source,"# colorbar,"=>"colorbar,";count=1)
source=replace(source,"colorbar_style = \"{\n        ticklabel style="=>"colorbar_style = \"{ytick={$markov_tickvals}, yticklabels={$markov_ticks},\n        ticklabel style=";count=1)
source=replace(source,"colorbar_style = \"{ylabel={squared Wasserstein distance}, ytick={-5,-4,-3}, yticklabels={\\\$10^{-5}\\\$,\\\$10^{-4}\\\$,\\\$10^{-3}\\\$},"=>"colorbar_style = \"{ylabel={squared Wasserstein distance}, ytick={$ode_tickvals}, yticklabels={$ode_ticks},")
axis_x=sort(unique(log10.(xcol))); axis_y=sort(unique(log10.(ycol)))
axis_xs=join(string.(axis_x),","); axis_ys=join(string.(axis_y),",")
# Replace entire option lines. repr escapes TeX dollars/backslashes for the
# generated Julia source, rather than appending to an existing TeX list.
axis_labels(ticks)=[raw"$10^{"*@sprintf("%g",v)*raw"}$" for v in ticks]
xlabels=axis_labels(axis_x); ylabels=axis_labels(axis_y)
source=replace(source,r"(?m)^\s*xtick\s*=.*$"=>"        xtick = "*repr("{"*axis_xs*"}")*",")
source=replace(source,r"(?m)^\s*xticklabels\s*=.*$"=>"        xticklabels = "*repr("{"*join(xlabels,",")*"}")*",")
source=replace(source,r"(?m)^\s*ytick\s*=.*$"=>"        ytick = "*repr("{"*axis_ys*"}")*",")
source=replace(source,r"(?m)^\s*yticklabels\s*=.*$"=>"        ytick = "*repr("{"*axis_ys*"}")*",\n        yticklabels = "*repr("{"*join(ylabels,",")*"}")*",")
if kon_plane
    source=replace(source,
        "20nt-to-30nt rate "*repr(raw"$k_{12}$")[2:end-1]=>"unbinding rate "*repr(raw"$k_{\rm off}$")[2:end-1],
        "30nt-to-20nt rate "*repr(raw"$k_{21}$")[2:end-1]=>"binding rate "*repr(raw"$k_{\rm on}$")[2:end-1])
end
# R#3.3 overlay is explicit experiment metadata, never inferred as validity at D0.
@assert condition in ("none","r33","unsatisfiable")
if condition!="r33"
    source=replace(source,"[-4.0, -4.0, ymin_set]"=>"[NaN, NaN, NaN]")
end
if condition=="r33"; @assert diffusion==0.1 end
if condition=="unsatisfiable"
    @assert diffusion==0
    annotation = raw"\node[anchor=south,fill=white,fill opacity=0.85,text opacity=1,align=center,font=\scriptsize] at (rel axis cs:0.5,0.03) {Sufficient condition\\unsatisfiable at D=0};"
    extra="push!(plt1, @pgf "*repr(annotation)*")\n"*"push!(plt2, @pgf "*repr(annotation)*")\n"
    source=replace(source,"# combine the two plots into a groupplot"=>extra*"# combine the two plots into a groupplot")
end
cd(outdir) do
    include_string(Main,source,"shared_cmapB_heatmap.jl")
end
pgfpath=joinpath(outdir,"figs","wasserstein_distance_heatmap_log_cmapB_ticks.pgf")
pgftext=read(pgfpath,String)
function braced_option(text,key)
    m=findfirst(key*"=",text); m===nothing && error("PGF missing $key")
    start=last(m)+1
    while start<=lastindex(text) && isspace(text[start]);start+=1 end
    text[start]=='{' || error("PGF $key is not braced")
    depth=0
    for j in start:lastindex(text)
        text[j]=='{' && (depth+=1)
        text[j]=='}' && (depth-=1)
        if depth==0; return text[start+1:j-1] end
    end
    error("PGF unterminated $key")
end
function parse_ticks(text,key,expected)
    raw=strip(braced_option(text,key))
    while startswith(raw,"{") && endswith(raw,"}");raw=strip(raw[2:end-1]) end
    entries=strip.(split(raw,',';keepempty=true))
    @assert length(entries)==length(expected) "PGF $key count mismatch: $raw"
    @assert all(!isempty,entries) "PGF $key has empty entries: $raw"
    ticks=parse.(Float64,entries)
    @assert length(unique(ticks))==length(ticks) "PGF $key has duplicates: $raw"
    @assert ticks≈expected "PGF $key differs from intended ticks: $raw"
    ticks
end
function parse_labels(text,key,expected)
    raw=strip(braced_option(text,key))
    # PGFPlotsX wraps an explicitly braced option with one additional pair.
    while startswith(raw,"{") && endswith(raw,"}");raw=strip(raw[2:end-1]) end
    items=String[];depth=0;start=firstindex(raw)
    for j in eachindex(raw)
        raw[j]=='{' && (depth+=1)
        raw[j]=='}' && (depth-=1)
        @assert depth>=0 "PGF label has residual closing brace"
        if raw[j]==',' && depth==0
            push!(items,strip(raw[start:prevind(raw,j)]));start=nextind(raw,j)
        end
    end
    @assert depth==0 "PGF label braces unbalanced"
    push!(items,strip(raw[start:end]))
    @assert length(items)==length(expected) && all(!isempty,items)
    @assert length(unique(items))==length(items)
    @assert items==expected "PGF labels differ: $items"
    items
end
panels=split(pgftext,"\\nextgroupplot")[2:end]
@assert length(panels)==2 "PGF must contain two panel axes"
parsed_color=Vector{Float64}[]
for (panel,expected) in zip(panels,(markov_tickvals,ode_tickvals))
    style=braced_option(panel,"colorbar style")
    push!(parsed_color,parse_ticks(style,"ytick",parse.(Float64,split(expected,','))))
    @assert !isempty(braced_option(style,"yticklabels")) "PGF colourbar labels missing"
    # Remove the style before checking the axis's own ytick option.
    axis=replace(panel,"colorbar style="*"{"*style*"}"=>"")
    parse_ticks(axis,"xtick",axis_x); parse_ticks(axis,"ytick",axis_y)
    parse_labels(axis,"xticklabels",xlabels); parse_labels(axis,"yticklabels",ylabels)
    if kon_plane
        @assert occursin(raw"$k_{\rm on}$",braced_option(axis,"xlabel"))
        @assert occursin(raw"$k_{\rm off}$",pgftext)
    end
end
println("PGF_TICKS PASS markov=",parsed_color[1]," ode=",parsed_color[2]," x=",axis_x," y=",axis_y)
open(joinpath(outdir,"caption.txt"),"w") do io
    print(io,kon_plane ? "Binding/unbinding-rate plane; time-averaged W2 squared from Julia emd2 + Tulip. Markov panel colour range is [$(markov_lo),$(markov_hi)] in log10(W2²); ODE panel range is [$(ode_lo),$(ode_hi)]. " : "L=200, T=10000 s, dt=5 s, 1000 paths; time-averaged W2 squared from Julia emd2 + Tulip. Markov panel colour range is [$(markov_lo),$(markov_hi)] in log10(W2²); ODE panel range is [$(ode_lo),$(ode_hi)]. ")
    print(io,"Axis ticks use powers of ten derived from every grid value; no labels were thinned. ")
    if condition=="r33"
        println(io,"D=0.1: the red thick dashed L shows the R#3.3 sufficient-condition guide at k21=1e-3 and k12=1e-4 (a=a2-a1=10). It is a sufficient-condition guide, not a necessary boundary.")
    elseif condition=="unsatisfiable"
        println(io,"D=0: the sufficient condition is unsatisfiable everywhere because its left side is zero and its right side is positive. No validity boundary or satisfiable region is drawn.")
    else
        println(io,"No sufficient-condition overlay.")
    end
end
println("FIG3_CELLS_CONSUMED=",nrow(d),"; panel log10 colour limits markov=",(markov_lo,markov_hi)," ode=",(ode_lo,ode_hi))
open(joinpath(outdir,"render_verification.txt"),"w") do io
    template=joinpath(DIFFUSION_RESULTS,"grid_D0p1/fig3/plot/heatmap_D0p1_log_cmapB_ticks.jl")
    println(io,"csv_sha256=",bytes2hex(sha256(read(csvpath))))
    println(io,"renderer_sha256=",bytes2hex(sha256(read(@__FILE__))))
    println(io,"template_sha256=",bytes2hex(sha256(read(template))))
    println(io,"markov_log10_range=",markov_lo,",",markov_hi)
    println(io,"ode_log10_range=",ode_lo,",",ode_hi)
    for ext in ("pdf","svg","pgf")
        p=joinpath(outdir,"figs","wasserstein_distance_heatmap_log_cmapB_ticks."*ext)
        println(io,ext*"_sha256=",bytes2hex(sha256(read(p))))
    end
    println(io,"status=PASS")
    println(io,"pgf_markov_ticks=",join(parsed_color[1],','))
    println(io,"pgf_ode_ticks=",join(parsed_color[2],','))
    println(io,"axis_x_ticks=",join(axis_x,','))
    println(io,"axis_y_ticks=",join(axis_y,','))
    println(io,"axis_x_labels=",join(xlabels,','))
    println(io,"axis_y_labels=",join(ylabels,','))
end

end
if abspath(PROGRAM_FILE)==@__FILE__;render_grid(ARGS[1],ARGS[2]) end

"""Render matched Fig.3 comparison panels with optional criterion overlay.

The input table must contain k12,k21,W2_markov,W2_ode and may contain
speedup (full_wall/reduced_wall). Missing speedup values are shown as cells
with an x marker; they are never interpolated.
"""
function render_fig3_versions(csvfile, outdir; diffusion, L, horizon, paths,
                              ka=1e-4, kd=1e-3, a1=20, a2=30,
                              w2limits=(-3.0,-1.0), gainlimits=(-1.0,3.0),
                              speedlimits=(-2.0,2.0))
    csvpath=abspath(csvfile); outdir=abspath(outdir); mkpath(outdir)
    d=CSV.read(csvpath,DataFrame; comment="#")
    required=[:k12,:k21,:W2_markov,:W2_ode]
    all(x->x in propertynames(d), required) || error("Fig3 table missing required columns")
    @assert all(isfinite,d.W2_markov) && all(>(0),d.W2_markov)
    @assert all(isfinite,d.W2_ode) && all(>(0),d.W2_ode)
    x=log10.(Float64.(d.k21)); y=log10.(Float64.(d.k12))
    xs=sort(unique(x)); ys=sort(unique(y));
    @assert nrow(d)==length(xs)*length(ys)==length(unique(zip(x,y))) "incomplete or duplicate Fig3 grid"
    lx=xs; ly=ys
    xmin=minimum(lx); xmax=maximum(lx); ymin=minimum(ly); ymax=maximum(ly)
    dx=length(lx)>1 ? minimum(diff(lx)) : 1.0
    dy=length(ly)>1 ? minimum(diff(ly)) : 1.0
    xminset=xmin-dx/2; xmaxset=xmax+dx/2; yminset=ymin-dy/2; ymaxset=ymax+dy/2
    cmapmatch=match(r"colormap\s*=\s*\"([^\"]+)\"", read(joinpath(DIFFUSION_RESULTS,"grid_D0p1/fig3/plot/heatmap_D0p1_log_cmapB_ticks.jl"),String))
    cmapmatch===nothing && error("canonical cmapB definition not found")
    cmap=cmapmatch.captures[1]
    finite_or_zero(v)=ismissing(v) || !isfinite(Float64(v)) ? 0.0 : Float64(v)
    markov=log10.(max.([finite_or_zero(v) for v in d.W2_markov],1e-12))
    ode=log10.(max.([finite_or_zero(v) for v in d.W2_ode],1e-12))
    gain=log10.(max.(10.0 .^ ode ./ max.(10.0 .^ markov,1e-12),1e-12))
    speedcol=:speedup in propertynames(d) ? [finite_or_zero(v) for v in d.speedup] : fill(0.0,nrow(d))
    valid_speed=[isfinite(v) && v>0 for v in speedcol]
    speed=[valid_speed[i] ? log10(speedcol[i]) : NaN for i in eachindex(speedcol)]
    tickvals=filter(v->xminset<=v<=xmaxset && yminset<=v<=ymaxset, [-6.0,-4.0,-2.0,-1.0])
    tickstr=join(string.(tickvals),",")
    ticklabels=join(["\$10^{"*string(Int(round(v)))*"}\$" for v in tickvals],",")
    function table(z)
        order=sortperm([(y[i],x[i]) for i in eachindex(x)])
        cells=DataFrame(x=x[order],y=y[order],z=zeros(length(order)),value=z[order])
        @pgf Table({x="x",y="y",z="z",meta="value"},cells)
    end
    function criterion_data()
        astar=max(a1,a2-a1)
        base=ka*astar^3/pi^2
        xt=pi^2*diffusion*a2/astar^3
        yt=pi^2*diffusion*a1/astar^3-kd
        (base,xt,yt)
    end
    function add_boundary!(ax)
        base,xt,yt=criterion_data()
        if diffusion < base
            push!(ax,@pgf "\\node[anchor=south,fill=white,fill opacity=0.85,text opacity=1,font=\\scriptsize] at (rel axis cs:0.5,0.03) {c=1 criterion fails throughout grid};")
            return
        end
        feasible=[diffusion >= (astar=max(a1,a2-a1))^3/pi^2*max(ka,(kd+d.k12[i])/a1,d.k21[i]/a2) for i in eachindex(x)]
        if all(feasible)
            push!(ax,@pgf "\\node[anchor=south,fill=white,fill opacity=0.85,text opacity=1,font=\\scriptsize] at (rel axis cs:0.5,0.03) {c=1 criterion met throughout grid};")
            return
        elseif !any(feasible)
            push!(ax,@pgf "\\node[anchor=south,fill=white,fill opacity=0.85,text opacity=1,font=\\scriptsize] at (rel axis cs:0.5,0.03) {c=1 criterion fails throughout grid};")
            return
        end
        if xt>0 && log10(xt)>=xminset && log10(xt)<=xmaxset
            yend=yt>0 ? min(log10(yt),ymaxset) : yminset
            push!(ax,@pgf Plot({color="black",thick,dashed,no_marks},Coordinates([log10(xt),log10(xt)],[yminset,yend])))
        end
        if yt>0 && log10(yt)>=yminset && log10(yt)<=ymaxset
            xend=xt>0 ? min(log10(xt),xmaxset) : xminset
            push!(ax,@pgf Plot({color="black",thick,dashed,no_marks},Coordinates([xminset,xend],[log10(yt),log10(yt)])))
        end
        push!(ax,@pgf raw"\node[anchor=south west,fill=white,fill opacity=0.85,text opacity=1,font=\scriptsize] at (rel axis cs:0.03,0.03) {Dashed: $c=1$ crossover};")
    end
    function panel(z,title; colorbar=true, clim=(-3.0,-1.0), missingmask=nothing, boundary=false)
        cticks=collect(ceil(Int,clim[1]):floor(Int,clim[2]))
        clabels=join([raw"$10^{"*string(v)*raw"}$" for v in cticks],",")
        ax=@pgf Axis({width="3.0in",height="2.75in",xlabel="\$k_{21}\\ (\\mathrm{s}^{-1})\$",ylabel="\$k_{12}\\ (\\mathrm{s}^{-1})\$",title=title,
            title_style="{align=center,font=\\small}",
            colormap=cmap,xmin=xminset,xmax=xmaxset,ymin=yminset,ymax=ymaxset,view="{0}{90}",xtick=tickstr,xticklabels="{"*ticklabels*"}",ytick=tickstr,yticklabels="{"*ticklabels*"}",
            point_meta_min=clim[1],point_meta_max=clim[2],colorbar_style="{ytick={$(join(cticks,','))},yticklabels={$clabels},width=0.10in}"},
            Plot3({"matrix plot*",shader="flat",no_marks,"point meta"="explicit","mesh/cols"=length(xs),"mesh/rows"=length(ys)},table(clamp.(z,clim[1],clim[2]))))
        colorbar && (ax["colorbar"]=nothing)
        if missingmask!==nothing
            for i in eachindex(x)
                if missingmask[i]
                    push!(ax,@pgf ("\\fill[gray!20] (axis cs:$(x[i]-dx/2),$(y[i]-dy/2)) rectangle (axis cs:$(x[i]+dx/2),$(y[i]+dy/2));"))
                    push!(ax,@pgf Plot({color="gray",only_marks,mark="x",mark_size="1.5pt"},Coordinates([(x[i],y[i])])))
                end
            end
            all(missingmask) && push!(ax,@pgf raw"\node[fill=white,align=center,font=\small] at (rel axis cs:0.5,0.5) {Paired simulation timings\\not recorded};")
        end
        boundary && add_boundary!(ax)
        ax
    end
    function group(boundary)
        axes=Any[]
        push!(axes,panel(markov,"\$W_2^2\$: full vs reduced Markov\\\\{\\scriptsize D=$(diffusion), L=$(L), T=$(horizon) s, paths=$(paths)}";clim=w2limits,boundary=boundary))
        push!(axes,panel(ode,"\$W_2^2\$: full vs ODE";clim=w2limits,boundary=boundary))
        push!(axes,panel(gain,"Error ratio: ODE / reduced Markov";clim=gainlimits,boundary=false))
        push!(axes,panel(speed,"Wall-time ratio: full / reduced Markov";clim=speedlimits,missingmask=.!valid_speed,boundary=false))
        gp=@pgf GroupPlot({group_style="{group size=2 by 2, horizontal sep=1.30in, vertical sep=0.85in}",width="3.0in",height="2.75in"})
        for a in axes; push!(gp,a) end
        gp
    end
    function accuracy_group(boundary)
        gp=@pgf GroupPlot({group_style="{group size=2 by 1, horizontal sep=0.80in}",width="3.0in",height="2.75in"})
        push!(gp,panel(markov,"\$W_2^2\$: full vs reduced Markov\\\\{\\scriptsize D=$(diffusion), L=$(L), T=$(horizon) s, paths=$(paths)}";clim=w2limits,boundary=boundary,colorbar=false))
        push!(gp,panel(ode,"\$W_2^2\$: full vs ODE";clim=w2limits,boundary=boundary))
        gp
    end
    for (suffix,boundary) in (("clean",false),("boundary",true))
        gp=group(boundary); base=joinpath(outdir,"fig3_"*suffix)
        for ext in ("pdf","svg","pgf"); pgfsave(base*"."*ext,gp) end
        run(`pdftoppm -png -r 150 $(base*".pdf") $(base)`)
        ag=accuracy_group(boundary); abase=joinpath(outdir,"accuracy_"*(boundary ? "with_boundary" : "without_boundary"))
        for ext in ("pdf","svg","pgf"); pgfsave(abase*"."*ext,ag) end
        run(`pdftoppm -png -r 150 $(abase*".pdf") $(abase)`)
    end
    open(joinpath(outdir,"fig3_versions_metadata.txt"),"w") do io
        println(io,"csv=",csvpath); println(io,"D=",diffusion,",L=",L,",T=",horizon,",paths=",paths)
        base,xt,yt=criterion_data(); println(io,"criterion_base=",base,",k21_threshold=",xt,",k12_threshold=",yt)
        println(io,"valid_speed_cells=",count(valid_speed),"/",length(valid_speed)); println(io,"status=PASS")
    end
    println("FIG3_VERSIONS PASS output=",outdir)
end

# Re-aggregate existing Fig.3 metrics and matched timing records; no simulations or OT solves.
using JSON,Statistics
function prepare_fig3_comparison(output=joinpath(DIFFUSION_RESULTS,"fig3_criterion_comparison"))
    root=DIFFUSION_RESULTS
    out=abspath(output);mkpath(out)
    function ranks(v)
        p=sortperm(v); r=zeros(length(v)); i=1
        while i<=length(p)
            j=i; while j<length(p)&&v[p[j+1]]==v[p[i]]; j+=1 end
            r[p[i:j]].=(i+j)/2; i=j+1
        end;r
    end
    configs=[("L200_D0",200,0.0,10000.,1000,"experiments/L200_T10000_D0/out"),
    ("L200_D0p1",200,.1,10000.,1000,"experiments/L200_T10000_D0p1/out"),
    ("L200_D10",200,10.,10000.,1000,"experiments/L200_T10000_D10/out"),
    ("L5000_D0p1",5000,.1,1800.,4000,"grid_D0p1/fig3"),
    ("L5000_D100",5000,100.,1800.,4000,"grid_D100/fig3")]
    summary=DataFrame(); allcells=DataFrame(); manifest=Any[]
    for (name,L,D,T,P,rel) in configs
        src=joinpath(root,rel);dest=joinpath(out,name);mkpath(dest)
        d=DataFrame(k12=Float64[],k21=Float64[],W2_markov=Float64[],W2_ode=Float64[],full_wall=Float64[],reduced_wall=Float64[],speedup=Float64[],source=String[])
        files=String[]
        if L==5000
            auditfile=joinpath(src,"fig3_input_audit.csv");push!(files,auditfile)
            audit=CSV.read(auditfile,DataFrame)
            @assert nrow(audit)==121 && all(audit.D.==D)
            for r in eachrow(audit)
                cache=JSON.parsefile(r.cache); push!(files,r.cache)
                @assert cache["D"]==D && cache["paths"]==P && cache["L"]==L
                @assert length(cache["rows"])==360 && first(cache["rows"])["t"]==0 && last(cache["rows"])["t"]==1795
                @assert isapprox(mean(x["W2sq_Markov"] for x in cache["rows"]),r.mean_W2sq_Markov;rtol=1e-12)
                @assert isapprox(mean(x["W2sq_ODE"] for x in cache["rows"]),r.mean_W2sq_ODE;rtol=1e-12)
                metadata=r.fullstem*".cell_done.json";full=NaN;reduced=NaN
                if isfile(metadata)
                    m=JSON.parsefile(metadata);@assert m["D"]==D&&m["L"]==L&&m["paths"]==P
                    @assert isapprox(m["k12"],r.k12)&&isapprox(m["k21"],r.k21)
                    full=m["timing"]["full_wall"];reduced=m["timing"]["reduced_wall"];push!(files,metadata)
                end
                push!(d,(r.k12,r.k21,r.mean_W2sq_Markov,r.mean_W2sq_ODE,full,reduced,full/reduced,r.cache))
            end
        else
            configfile=joinpath(dirname(src),"config.json");push!(files,configfile)
            config=JSON.parsefile(configfile);@assert config["D"]==D&&config["L"]==L&&config["T"]==T&&config["paths"]==P
            for i in 0:120
                stem=joinpath(src,@sprintf("cell_%03d",i));meta=stem*".json";metric=stem*"_metric.csv"
                m=JSON.parsefile(meta);@assert m["D"]==D&&m["L"]==L&&m["paths"]==P&&m["T"]==T
                metricdata=CSV.read(metric,DataFrame);@assert nrow(metricdata)==2001&&first(metricdata.t)==0&&last(metricdata.t)==T
                redtime=CSV.read(stem*"_reduced_timing.csv",DataFrame).wall_seconds[1]
                push!(d,(m["k12"],m["k21"],mean(metricdata.W2_markov),mean(metricdata.W2_ode),NaN,redtime,NaN,metric))
                append!(files,[meta,metric,stem*"_reduced_timing.csv"])
            end
        end
        sort!(d,[:k12,:k21]);@assert nrow(d)==121&&length(unique(zip(d.k12,d.k21)))==121
        @assert all(isfinite,d.W2_markov)&&all(>(0),d.W2_markov)&&all(>(0),d.W2_ode)
        d.B=8000/pi^2 .* max.(1e-4,(1e-3 .+d.k12)./20,d.k21./30)
        d.margin=D ./d.B;d.meets_criterion=d.margin.>=1;d.gain=d.W2_ode ./d.W2_markov
        CSV.write(joinpath(dest,"cells.csv"),d)
        timed=d[isfinite.(d.speedup),:];inside=d.meets_criterion;outside=.!inside
        rho=D>0 ? cor(ranks(d.margin),ranks(d.W2_markov)) : NaN
        st=(dataset=name,L=L,D=D,T=T,metric_end=L==5000 ? 1795.0 : T,paths=P,cells=nrow(d),markov_better=sum(d.gain.>1),gain_median=median(d.gain),W2_markov_mean=mean(d.W2_markov),W2_ode_mean=mean(d.W2_ode),criterion_met=sum(inside),markov_median_inside=any(inside) ? median(d.W2_markov[inside]) : NaN,markov_median_outside=any(outside) ? median(d.W2_markov[outside]) : NaN,spearman_margin_error=rho,timing_cells=nrow(timed),speedup_median=isempty(timed) ? NaN : median(timed.speedup),speedup_min=isempty(timed) ? NaN : minimum(timed.speedup),speedup_max=isempty(timed) ? NaN : maximum(timed.speedup),speedup_ratio_totals=isempty(timed) ? NaN : sum(timed.full_wall)/sum(timed.reduced_wall),ka_floor=.8/pi^2,k12_boundary=pi^2*D*20/8000-.001,k21_boundary=pi^2*D*30/8000)
        push!(summary,st);annotated=copy(d);annotated.dataset=fill(name,nrow(d));append!(allcells,annotated)
        push!(manifest,Dict("dataset"=>name,"source_directory"=>src,"L"=>L,"D"=>D,"T"=>T,"paths"=>P,"inputs"=>[Dict("path"=>f,"sha256"=>bytes2hex(sha256(read(f)))) for f in files]));println(st)
    end
    CSV.write(joinpath(out,"summary.csv"),summary);CSV.write(joinpath(out,"all_cells.csv"),allcells)
    open(joinpath(out,"inputs.json"),"w") do io;JSON.print(io,manifest,2) end

    return summary
end

"""Render coverage-relaxation figures from the recorded clumped-model banks.

This is deliberately a renderer, not a simulation driver.  The binary banks use
the C++ layout `(channel, frame, path)` after reshaping: channel 1 is the number
of covered sites and channels 2--3 are the short/long rod counts.  Confidence
bands are pointwise 95% Monte-Carlo intervals across the recorded paths.  Only
existing frames are sampled (logarithmically in time, with no extrapolation).
"""
function render_relaxation_figures(output=joinpath(DIFFUSION_RESULTS,"figure_data","relaxation"))
    root=DIFFUSION_RESULTS; banks=joinpath(root,"clumped_Dscan"); out=abspath(output); mkpath(out)
    L=200; frames=20001; paths=1000; dt=50.0
    ka=1e-4; k12=1e-2; a1=20; a2=30
    function equilibrium_coverage(kd,k21)
        z1=ka/kd;z2=z1*k12/k21
        partition=0.0;covered=0.0
        for n1 in 0:div(L,a1),n2 in 0:div(L-a1*n1,a2)
            n=n1+n2;r=L-a1*n1-a2*n2
            weight=Float64(binomial(big(n),n1)*binomial(big(r+n),n))*z1^n1*z2^n2
            partition+=weight;covered+=(a1*n1+a2*n2)/L*weight
        end
        covered/partition
    end
    eqB=[equilibrium_coverage(1e-2,k21) for k21 in (1e-3,1e-4,1e-5)]
    function readbank(path)
        bytes=read(path)
        @assert rem(length(bytes),5*paths*sizeof(Int16)) == 0 "unexpected bank size: $path"
        nframes=div(length(bytes),5*paths*sizeof(Int16))
        a=reshape(reinterpret(Int16,bytes),5,nframes,paths)
        @assert all(0 .<= a[1,:,:] .<= L) "coverage outside [0,L] in $path"
        @assert all(a[2,1,:].==2) && all(a[3,1,:].==2) "unexpected initial counts in $path"
        @assert all(a[1,1,:].==a1*2+a2*2) "initial coverage does not match (2,2)"
        a
    end
    # Existing frame indices only: t=50,...,1e6, retaining enough resolution
    # near both the initial adsorption transient and the long tail.
    frameidx=unique(round.(Int,exp.(range(log(1),log(frames-1),length=180)))) .+ 1
    frameidx=sort(unique(vcat(2,frameidx,frames)))
    times=dt .* (frameidx .- 1)
    @assert first(times)==dt && last(times)==(frames-1)*dt
    function stats(path; indices=frameidx)
        a=readbank(path); means=Float64[]; ses=Float64[]
        for f in indices
            @assert all(a[1,f,:].==a1 .* a[2,f,:] .+ a2 .* a[3,f,:])
            x=Float64.(vec(@view a[1,f,:])) ./ L
            push!(means,mean(x)); push!(ses,std(x;corrected=true)/sqrt(paths))
        end
        (means,ses)
    end
    colors=Dict(0.0=>"black",1.0=>"blue!70!black",10.0=>"orange!85!black")
    function curve(t,y; color, style="solid", width="1.0pt", opacity=nothing)
        if style=="dashed"
            if opacity===nothing
                @pgf Plot({color=color,dashed,"line width"=width,no_marks},Coordinates(t,y))
            else
                @pgf Plot({color=color,dashed,"line width"=width,opacity=opacity,no_marks,forget_plot},Coordinates(t,y))
            end
        elseif style=="dotted"
            if opacity===nothing
                @pgf Plot({color=color,dotted,"line width"=width,no_marks},Coordinates(t,y))
            else
                @pgf Plot({color=color,dotted,"line width"=width,opacity=opacity,no_marks,forget_plot},Coordinates(t,y))
            end
        else
            if opacity===nothing
                @pgf Plot({color=color,"line width"=width,no_marks},Coordinates(t,y))
            else
                @pgf Plot({color=color,"line width"=width,opacity=opacity,no_marks,forget_plot},Coordinates(t,y))
            end
        end
    end
    function axis_single(series,eq; title,legend=true,t=times)
        early=min(t...) <= 1
        xticks=early ? "{1,10,50,1000,10000,100000,1000000}" : "{50,1000,10000,100000,1000000}"
        xticklabels=early ? "{1,10,50,\$10^3\$,\$10^4\$,\$10^5\$,\$10^6\$}" : "{50,\$10^3\$,\$10^4\$,\$10^5\$,\$10^6\$}"
        ax=@pgf Axis({width="5.4in",height="3.1in",xmode="log",xmin=min(t...),xmax=last(t),
            ymin=0.45,ymax=1.0,xlabel="time \$t\$ (s)",ylabel="coverage \$\\theta(t)\$",
            title=title,title_style="{font=\\small}",grid="major",legend_style="{at={(0.02,0.98)},anchor=north west,font=\\scriptsize,draw=none}",
            xtick=xticks,xticklabels=xticklabels})
        for D in sort(collect(keys(series)))
            m,se=series[D]
            c=colors[D]; lower=max.(m .- 1.96 .* se,0.0); upper=min.(m .+ 1.96 .* se,1.0)
            push!(ax,curve(t,lower;color=c,style="dashed",width="0.45pt",opacity="0.35"))
            push!(ax,curve(t,upper;color=c,style="dashed",width="0.45pt",opacity="0.35"))
            push!(ax,curve(t,m;color=c,width="1.2pt"))
            legend && push!(ax,@pgf LegendEntry(raw"$D="*string(D)*raw"$"))
        end
        push!(ax,curve([dt,last(t)],[eq,eq];color="gray!55",style="dotted",width="0.8pt"))
        legend && push!(ax,@pgf LegendEntry(raw"exact equilibrium"))
        ax
    end
    function merge_stats(longpath,earlypath; longindices=frameidx)
        lm,ls=stats(longpath;indices=longindices)
        em,es=stats(earlypath;indices=[2,11])
        (vcat(em,lm),vcat(es,ls))
    end
    # Family B: each panel has its own exact stationary reference because k21
    # changes across panels.  D=0 and D=10 share the same line colours in every
    # panel, making the relaxation comparison direct.
    bnames=[("k21_1e-3","L200k21_D0_ic1.bin","L200k21_D10_ic1.bin",1e-3,eqB[1]),
            ("k21_1e-4","L200k21b_D0_ic1.bin","L200k21b_D10_ic1.bin",1e-4,eqB[2]),
            ("k21_1e-5","L200k21c_D0_ic1.bin","L200k21c_D10_ic1.bin",1e-5,eqB[3])]
    gp=@pgf GroupPlot({group_style="{group size=3 by 1, horizontal sep=0.45in}",width="2.5in",height="2.7in"})
    for (j,(name,p0,p10,k21,eq)) in enumerate(bnames)
        e0=joinpath(banks,"early_k21_1em"*string(-round(Int,log10(k21)))*"_D0.bin")
        e10=joinpath(banks,"early_k21_1em"*string(-round(Int,log10(k21)))*"_D10.bin")
        series=Dict(0.0=>merge_stats(joinpath(banks,p0),e0),10.0=>merge_stats(joinpath(banks,p10),e10))
        panel_times=vcat([1.0,10.0],times)
        exponent=round(Int,log10(k21))
        ax=axis_single(series,eq;title=raw"$k_{21}=10^{"*string(exponent)*raw"}$",legend=(j==1),t=panel_times)
        ax["width"]="2.7in";ax["height"]="2.7in";ax["ymin"]=0.4
        push!(ax,@pgf ("\\node[anchor=north east,font=\\small] at (rel axis cs:0.98,0.98) {("*string(Char(Int('a')+j-1))*")};"))
        # GroupPlot owns the common horizontal footprint; keep labels only on
        # the first panel to avoid duplicated typography.
        j>1 && (ax["ylabel"]=""; ax["yticklabels"]="")
        push!(gp,ax)
    end
    Bbase=joinpath(FIG_DIR,"conversion_relaxation")
    for ext in ("pgf","pdf","svg"); pgfsave(Bbase*"."*ext,gp) end
    run(`pdftoppm -singlefile -png -r 150 $(Bbase*".pdf") $(Bbase)`)

    # Unbinding comparison: keep k12, k21 and ka fixed while changing kd.
    # Within each panel the exact equilibrium is therefore shared by D=0 and
    # the diffusive case; the equilibrium reference differs between panels
    # because kd is changed between the two experiments.
    # Controlled detachment sweep: same D pair, k21 and initial state in all panels.
    kdidx=sort(unique(vcat(frameidx[frameidx .<= 201],201))); kdt=vcat([1.0,10.0],dt .* (kdidx .- 1))
    kgp=@pgf GroupPlot({group_style="{group size=3 by 1, horizontal sep=0.45in}",width="2.7in",height="2.7in"})
    kev=DataFrame(t=Float64[],kd=Float64[],D=Float64[],mean=Float64[],se=Float64[],exact_equilibrium=Float64[])
    sources=String[]
    for (j,kd) in enumerate((1e-4,1e-3,1e-2))
        exponent=round(Int,log10(kd)); eq=equilibrium_coverage(kd,1e-3)
        ps=kd==1e-2 ? Dict(0.0=>joinpath(banks,"L200k21_D0_ic1.bin"),10.0=>joinpath(banks,"L200k21_D10_ic1.bin")) :
            Dict(D=>joinpath(banks,"kd_control_1em"*string(-exponent)*"_D"*string(Int(D))*".bin") for D in (0.0,10.0))
        eps=Dict(D=>joinpath(banks,"early_kd1em"*string(-exponent)*"_D"*string(Int(D))*".bin") for D in (0.0,10.0))
        series=Dict(D=>merge_stats(ps[D],eps[D];longindices=kdidx) for D in (0.0,10.0))
        ax=axis_single(series,eq;title=raw"$k_{\rm d}=10^{"*string(exponent)*raw"}$",legend=(j==1),t=kdt)
        ax["width"]="2.7in";ax["height"]="2.7in";ax["ymin"]=0.35;ax["ymax"]=0.9
        ax["xtick"]="{1,10,50,1000,10000}";ax["xticklabels"]=raw"{1,10,50,$10^3$,$10^4$}"
        push!(ax,@pgf ("\\node[anchor=north east,font=\\small] at (rel axis cs:0.98,0.98) {("*string(Char(Int('a')+j-1))*")};"))
        j>1 && (ax["ylabel"]="";ax["yticklabels"]="")
        push!(kgp,ax)
        for (D,(m,se)) in series
            append!(kev,DataFrame(t=kdt,kd=fill(kd,length(kdt)),D=fill(D,length(kdt)),mean=m,se=se,exact_equilibrium=fill(eq,length(kdt))))
        end
        append!(sources,values(ps))
    end
    kbase=joinpath(FIG_DIR,"detachment_relaxation")
    for ext in ("pgf","pdf","svg");pgfsave(kbase*"."*ext,kgp) end
    run(`pdftoppm -singlefile -png -r 150 $(kbase*".pdf") $(kbase)`)
    CSV.write(kbase*".csv",kev)
    open(kbase*"_metadata.txt","w") do io
        println(io,"L=200;ka=1e-4;k12=1e-2;k21=1e-3;kd={1e-4,1e-3,1e-2};D={0,10};paths=1000;initial=(2,2) clumped;long_dt=50;early_dt=1;plotted_times=1,10,50..10000 s")
        println(io,"new_source=wellmixed/sim_hazard_1s.cpp; early_flags=-O3 -fopenmp -std=c++17 -DLATTICE=200 -DNSNAP=11 -DSNAP_DT=1.0 -DINITIAL_N1=2 -DINITIAL_N2=2")
        println(io,"seeds=early_kd1e-4_D0:202610281001,early_kd1e-4_D10:202610281002,early_kd1e-3_D0:202610281003,early_kd1e-3_D10:202610281004,early_kd1e-2_D0:202610281009,early_kd1e-2_D10:202610281010,early_k21_1e-3_D0:202610281011,early_k21_1e-3_D10:202610281012,early_k21_1e-4_D0:202610281005,early_k21_1e-4_D10:202610281006,early_k21_1e-5_D0:202610281007,early_k21_1e-5_D10:202610281008;existing long banks reused")
        for p in sources;println(io,"sha256 ",basename(p),"=",bytes2hex(sha256(read(p)))) end
    end

    Bev=DataFrame(t=Float64[], k21=Float64[], D=Float64[], mean=Float64[], se=Float64[])
    for (_,p0,p10,k21,_) in bnames, (D,p) in ((0.0,p0),(10.0,p10))
        m,se=stats(joinpath(banks,p))
        append!(Bev,DataFrame(t=times,k21=fill(k21,length(times)),D=fill(D,length(times)),mean=m,se=se))
    end
    CSV.write(joinpath(out,"conversion_relaxation.csv"),Bev)
    println("RELAXATION_FIGURES PASS output=",out)
    out
end

# Render the response figures directly from the audited CSV tables.  Keeping
# the source values (rather than reusing an already-rendered PGF) makes the
# colour metadata and the plotted cells auditable.
function render_response_fig3(output=joinpath(DIFFUSION_RESULTS,"figure_data","fig3"))
    out=abspath(output); mkpath(out)
    source=joinpath(DIFFUSION_RESULTS,"fig3_criterion_comparison","L5000_D0p1","cells.csv")
    d=CSV.read(source,DataFrame); @assert nrow(d)==121
    @assert all(isfinite,d.W2_markov) && all(isfinite,d.W2_ode)
    # The table is small enough to pin: a silently edited CSV would otherwise
    # produce a plausible heatmap.  The digest ships beside the table.
    digest_file = joinpath(dirname(source), "cells.sha256")
    if isfile(digest_file)
        expected = strip(read(digest_file, String))
        actual = bytes2hex(sha256(read(source)))
        actual == expected || error("Fig.3 source digest mismatch: expected $expected, got $actual")
    end
    _response_heatmap(d,out; xcol=:k21,ycol=:k12,xlabel=raw"$k_{21}\ (\mathrm{s}^{-1})$",ylabel=raw"$k_{12}\ (\mathrm{s}^{-1})$",prefix="fig3",boundary=true,source=source,config="L=5000; D=0.1; T=1800; paths=4000; snapshots=0:5:1795 s; a1=20; a2=30")
    cp(joinpath(out,"fig3_caption.md"),joinpath(out,"caption.md");force=true)
    open(joinpath(out,"source_manifest.txt"),"w") do io
        println(io,"status=PASS"); println(io,"source=$(source)"); println(io,"sha256=$(bytes2hex(sha256(read(source))))")
        println(io,"rows=$(nrow(d)); columns=$(join(string.(propertynames(d)),','))"); println(io,"scale=[0,0.004]; clipped_markov=$(sum(d.W2_markov .> 0.004)); clipped_ode=$(sum(d.W2_ode .> 0.004))")
    end
    println("RESPONSE_FIG3 PASS: audited 121-cell L=5000,D=0.1 grid; hot linear W2 scale [0,0.004]")
    out
end

function _response_heatmap(d,out; xcol,ycol,xlabel,ylabel,prefix,boundary=false,source="",config="",clim=(0.0,0.004))
    panel_width, panel_height = prefix == "fig3" ? ("2.5in", "2.5in") : ("3.1in", "2.8in")
    x=log10.(Float64.(d[!,xcol])); y=log10.(Float64.(d[!,ycol])); xs=sort(unique(x)); ys=sort(unique(y))
    @assert nrow(d)==length(xs)*length(ys)==length(unique(zip(x,y)))
    dx=length(xs)>1 ? minimum(diff(xs)) : 1.0; dy=length(ys)>1 ? minimum(diff(ys)) : 1.0
    xmin=minimum(xs)-dx/2; xmax=maximum(xs)+dx/2; ymin=minimum(ys)-dy/2; ymax=maximum(ys)+dy/2
    order=sortperm([(y[i],x[i]) for i in eachindex(x)])
    table(z)=@pgf Table({x="x",y="y",z="z",meta="value"},DataFrame(x=x[order],y=y[order],z=zeros(length(order)),value=Float64.(z[order])))
    ticks(v)=join(string.(v),","); labels(v)=join([raw"$10^{"*@sprintf("%g",q)*raw"}$" for q in v],",")
    # Keep the half-decade cells in the mesh, but label only full decades so
    # the manuscript-style logarithmic axes remain legible.
    xt=filter(q->isapprox(q,round(q);atol=1e-8),xs); yt=filter(q->isapprox(q,round(q);atol=1e-8),ys)
    function axis(z,title; colorbar=false,letter='a',overlay=false)
        ax=@pgf Axis({width=panel_width,height=panel_height,xlabel=xlabel,ylabel=ylabel,title=title,title_style="{font=\\small}",
            colormap_name="hot",xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,view="{0}{90}",
            xtick="{"*ticks(xt)*"}",xticklabels="{"*labels(xt)*"}",ytick="{"*ticks(yt)*"}",yticklabels="{"*labels(yt)*"}",
            point_meta_min=clim[1],point_meta_max=clim[2],colorbar_style="{width=0.10in}"},
            Plot3({"matrix plot*",shader="flat",no_marks,"point meta"="explicit","mesh/cols"=length(xs),"mesh/rows"=length(ys)},table(z)))
        prefix == "fig3" && (ax["scale only axis"]=nothing)
        colorbar && (ax["colorbar"]=nothing)
        push!(ax,@pgf ("\\node[anchor=north west,font=\\small] at (rel axis cs:0.01,0.99) {("*string(letter)*")};"))
        if overlay
            astar=20.0; D=0.1; ka=1e-4; kd=1e-3; a1=20.0; a2=30.0
            xcrit=pi^2*D*a2/astar^3; ycrit=pi^2*D*a1/astar^3-kd
            if xcrit>0 && xmin<=log10(xcrit)<=xmax
                push!(ax,@pgf Plot({color="red",thick,dashed,no_marks},Coordinates([log10(xcrit),log10(xcrit)],[ymin,min(ymax,log10(ycrit))])))
            end
            if ycrit>0 && ymin<=log10(ycrit)<=ymax
                push!(ax,@pgf Plot({color="red",thick,dashed,no_marks},Coordinates([xmin,min(xmax,log10(xcrit))],[log10(ycrit),log10(ycrit)])))
            end
        end
        ax
    end
    for overlay in (boundary ? (false,true) : (false,))
        gp=@pgf GroupPlot({group_style="{group size=2 by 1,horizontal sep=0.75in}",width=panel_width,height=panel_height})
        push!(gp,axis(d.W2_markov,raw"$W_2^2$ (full, reduced Markov)";colorbar=false,letter='a',overlay=overlay))
        push!(gp,axis(d.W2_ode,raw"$W_2^2$ (full, ODE)";colorbar=true,letter='b',overlay=overlay))
        name = prefix == "fig3" && overlay ? "conversion_accuracy_heatmap" :
               prefix == "binding_W2" ? "binding_accuracy_heatmap" : nothing
        dest = name === nothing ? joinpath(out,prefix*"_"*(overlay ? "with_boundary" : "without_boundary")) :
               joinpath(FIG_DIR, name)
        for ext in ("pdf","svg","pgf","tex"); pgfsave(dest*"."*ext,gp) end
        run(`pdftoppm -singlefile -png -r 150 $(dest*".pdf") $dest`)
    end
    open(joinpath(out,prefix*"_caption.md"),"w") do io
        println(io,"Time-averaged squared Wasserstein distances from the audited grid ($(config)). The panels use the original hot colour map and a shared linear W₂² scale from $(clim[1]) to $(clim[2]); values above the upper limit are clipped only for display. Source: `$(source)`.")
        boundary && println(io,"The boundary version overlays the revised c=1 heuristic delimiter in red dashed lines.")
    end
end

function render_response_binding(output=joinpath(DIFFUSION_RESULTS,"figure_data","binding"))
    out=abspath(output); mkpath(out)
    source=joinpath(DIFFUSION_RESULTS,"experiments","L500_T10000_D0p1_kOnkOff","out","heatmap.csv")
    d=CSV.read(source,DataFrame;comment="#"); @assert nrow(d)==36 && all(d.D .== 0.1)
    _response_heatmap(d,out; xcol=:k_on,ycol=:k_off,xlabel=raw"$k_{\rm a}\ (\mathrm{s}^{-1})$",ylabel=raw"$k_{\rm d}\ (\mathrm{s}^{-1})$",prefix="binding_W2",boundary=false,source=source,config="L=500; D=0.1; T=10000; dt=5; paths=1000; initial=(2,2); k12=10^-3; k21=10^-4",clim=(0.0,0.025))
    open(joinpath(out,"source_manifest.txt"),"w") do io
        println(io,"status=PASS"); println(io,"source=$(source)"); println(io,"sha256=$(bytes2hex(sha256(read(source))))"); println(io,"rows=$(nrow(d)); columns=k_on,k_off,D,W2_markov,W2_ode,mean_coverage"); println(io,"config=L=500;D=0.1;T=10000;dt=5;paths=1000;initial=(2,2);k12=1e-3;k21=1e-4")
    end
    println("RESPONSE_BINDING PASS: audited 36-cell k_a-k_d W2 grid; hot linear W2 scale [0,0.025]")
    out
end

"""Render the verified L=5000, D=0.1 representative Fig. 2 comparison.

The figure is reconstructed from the completed 4000-path banks and the
existing W₂ cache; it does not run simulations or recompute transport costs.
"""
function render_response_fig2_verified(output=joinpath(DIFFUSION_RESULTS,"figure_data","fig2"))
    root=DIFFUSION_RESULTS; out=abspath(output); mkpath(out)
    L=5000; D=0.1; paths=4000; frames=1801; dt=1.0
    k12=1e-3; k21=1e-4; a1=20.0; a2=30.0
    fullstem=joinpath(root,"grid_D0p1","fig3","cell_i06_j04")
    fullpath=fullstem*".bin"; redpath=fullstem*"_reduced.bin"
    fullmeta=fullstem*".slim.json"; redmeta=fullstem*"_reduced_run.json"
    w2path=joinpath(root,"grid_D0p1","fig3","W2","k12_0.001_k21_0.0001.json")
    @assert isfile(fullpath) && isfile(redpath) && isfile(fullmeta) && isfile(redmeta) && isfile(w2path)
    fm=JSON.parsefile(fullmeta); rm=JSON.parsefile(redmeta); wm=JSON.parsefile(w2path)
    @assert fm["L"]==L && fm["parameters"]["D"]==D && fm["durable_count"]==paths && fm["time_grid"]=="0:1:1800"
    @assert rm["L"]==L && rm["paths"]==paths && rm["snapshot_count"]==frames && rm["times"]=="0:1:1800"
    @assert wm["L"]==L && wm["D"]==D && wm["paths"]==paths && wm["k12"]==k12 && wm["k21"]==k21
    @assert wm["time_grid"]=="0:5:1795"
    fsha=bytes2hex(sha256(read(fullpath))); rsha=bytes2hex(sha256(read(redpath)))
    @assert wm["source_files"]["full_bank"]["sha256"]==fsha
    @assert wm["source_files"]["reduced_bank"]["sha256"]==rsha
    # The full bank is C-order (path, frame, channel), whereas the reduced
    # bank is Julia-order (path, frame, channel); decode each declared layout.
    full=permutedims(reshape(reinterpret(Int16,read(fullpath)),3,frames,paths),(3,2,1))
    red=reshape(reinterpret(Int16,read(redpath)),paths,frames,3)
    inds=1:5:1796; times=collect(0.0:5.0:1795.0)
    @assert length(inds)==length(times)==360
    @assert all(full[:,1,2].==0) && all(full[:,1,3].==0)
    @assert all(red[:,1,2].==0) && all(red[:,1,3].==0)
    full_short=Float64.(full[:,inds,2]).*a1/L; full_long=Float64.(full[:,inds,3]).*a2/L
    red_short=Float64.(red[:,inds,2]).*a1/L; red_long=Float64.(red[:,inds,3]).*a2/L
    function moments(x)
        (vec(mean(x;dims=1)),vec(std(x;dims=1,corrected=true)))
    end
    fs,fl,rs,rl=moments(full_short)[1],moments(full_long)[1],moments(red_short)[1],moments(red_long)[1]
    fss,fls,rss,rls=moments(full_short)[2],moments(full_long)[2],moments(red_short)[2],moments(red_long)[2]
    odepath=joinpath(root,"..","..","data_simu","reduced_ode_plot_landscape_reduced_test.csv.gz")
    for (name,path) in (("full_manifest",fullmeta),("reduced_manifest",redmeta),("ode_reference",odepath))
        @assert wm["source_files"][name]["sha256"]==bytes2hex(sha256(read(path)))
    end
    ode=CSV.read(odepath,DataFrame)
    function ode_curve(id)
        row=only(filter(r->r.k_on==1e-4 && r.k_off==1e-3 && r.v_open==k21 && r.v_close==k12 && r.D1==10.0 && r.Id==id,eachrow(ode)))
        Float64[row[Symbol(string(Int(t)))] for t in times]
    end
    os=ode_curve(0.0); ol=ode_curve(1.0)
    @assert length(os)==360 && length(ol)==360
    # ODE rows are already coverage fractions for the selected Id convention.
    CSV.write(joinpath(out,"fig2_points.csv"),DataFrame(time_s=times,
        full_short=fs,full_short_sd=fss,reduced_short=rs,reduced_short_sd=rss,ode_short=os,
        full_long=fl,full_long_sd=fls,reduced_long=rl,reduced_long_sd=rls,ode_long=ol))
    function panel(yf,sf,yr,sr,yo,ylabel,letter)
        ax=@pgf Axis({width="3.05in",height="2.55in",xlabel=raw"time $t$ (s)",ylabel=ylabel,
            xmin=0,xmax=1795,ymin=0,ymax=0.65,legend_pos="north west",
            legend_style="{draw=none,fill=none,font=\\scriptsize}"})
        push!(ax,@pgf Plot({color="black",thick,no_marks},Coordinates(times,yf)))
        push!(ax,@pgf Plot({color="blue!70!black",thick,dashed,no_marks},Coordinates(times,yr)))
        push!(ax,@pgf Plot({color="red!75!black",thick,no_marks},Coordinates(times,yo)))
        ii=collect(1:24:length(times))
        for (y,s,c) in ((yf,sf,"black"),(yr,sr,"blue!70!black"))
            push!(ax,@pgf Plot({color=c,"forget plot",no_marks,"draw=none","error bars/.cd","y dir=both","y explicit","error bar style"="{line width=.5pt}"},
                Table({x="x",y="y","y error"="e"},[:x=>times[ii],:y=>y[ii],:e=>s[ii]])))
        end
        push!(ax,@pgf Legend(["full simulation mean ± SD","reduced Markov mean ± SD","ODE"]));
        push!(ax,"\\node[anchor=north east,font=\\small] at (rel axis cs:1,.98) {($(letter))};"); ax
    end
    gp=@pgf GroupPlot({group_style="{group size=2 by 1,horizontal sep=.65in}"},panel(fs,fss,rs,rss,os,raw"short coverage $20N_1/L$",'a'),panel(fl,fls,rl,rls,ol,raw"long coverage $30N_2/L$",'b'))
    base=joinpath(out,"fig2_verified")
    for ext in ("pdf","svg","pgf","tex")
        pgfsave(base*"."*ext,gp)
    end
    run(`pdftoppm -singlefile -png -r 150 $(base*".pdf") $base`)
    open(joinpath(out,"source_manifest.txt"),"w") do io
        println(io,"status=PASS"); println(io,"L=$L; D=$D; paths=$paths; k12=$k12; k21=$k21; initial=(Nshort=0,Nlong=0)")
        println(io,"time_grid=0:5:1795 s; frames=$frames; full_snapshot_dt=1 s; selected_stride=5")
        println(io,"full_bank=$(fullpath); sha256=$fsha"); println(io,"reduced_bank=$(redpath); sha256=$rsha")
        println(io,"full_manifest_sha256=",bytes2hex(sha256(read(fullmeta)))); println(io,"reduced_manifest_sha256=",bytes2hex(sha256(read(redmeta))))
        println(io,"ode_source=$(odepath); sha256=",bytes2hex(sha256(read(odepath))))
        println(io,"w2_cache=$(w2path); sha256=",bytes2hex(sha256(read(w2path))))
        println(io,"mean_W2sq_Markov=",wm["mean_W2sq_Markov"],"; mean_W2sq_ODE=",wm["mean_W2sq_ODE"])
        println(io,"objective=exact empirical W2^2 per snapshot in (20*Nshort/L,30*Nlong/L) coordinates; cache_version=",wm["cache_version"])
    end
    println("RESPONSE_FIG2 VERIFIED: L=5000 D=0.1 paths=4000 W2_Markov=$(wm["mean_W2sq_Markov"]) W2_ODE=$(wm["mean_W2sq_ODE"])")
    out
end

"""Compare means and variances using the verified Fig.2 moment table."""
function render_mean_variance_comparison(output=joinpath(DIFFUSION_RESULTS,"figure_data","fig2"))
    out=abspath(output)
    source=joinpath(out,"fig2_points.csv")
    d=CSV.read(source,DataFrame)
    t=d.time_s
    gp=@pgf GroupPlot({group_style="{group size=3 by 1,horizontal sep=.65in}"})
    colors=("black","blue!70!black","red!75!black")
    function line!(ax,y,color; dashed=false, label=nothing)
        p=dashed ? (@pgf Plot({color=color,thick,dashed,no_marks},Coordinates(t,y))) :
            (@pgf Plot({color=color,thick,no_marks},Coordinates(t,y)))
        push!(ax,p)
        label!==nothing && push!(ax,LegendEntry(label))
    end
    for (j,mode) in enumerate(("short","long","variance"))
        ylabel=j<3 ? (j==1 ? raw"mean short coverage $\langle a_1\rho_1\rangle$" : raw"mean long coverage $\langle a_2\rho_2\rangle$") : raw"coverage variance $\mathrm{Var}(a_i\rho_i)$"
        ax=@pgf Axis({width="2.9in",height="2.65in",xlabel=raw"time $t$ (s)",ylabel=ylabel,
            xmin=0,xmax=1795,ymin=0,scaled_y_ticks=false,
            legend_style="{draw=none,fill=white,font=\\scriptsize}",legend_pos="south east"})
        if j<3
            for (model,c) in zip(("full","reduced","ode"),colors)
                label=j==1 ? Dict("full"=>"full simulation","reduced"=>"reduced Markov","ode"=>"ODE")[model] : nothing
                line!(ax,d[!,Symbol(model*"_"*mode)],c;dashed=(model=="reduced"),label=label)
            end
        else
            ax["legend pos"]="south east"
            ax["yticklabel style"]="{/pgf/number format/fixed,/pgf/number format/precision=4}"
            for (model,c) in zip(("full","reduced"),colors[1:2]), mode in ("short","long")
                sd=d[!,Symbol(model*"_"*mode*"_sd")]
                @assert all(isfinite,sd) && all(sd .>= 0)
                label=(model=="full" ? "full" : "Markov")*", "*mode
                line!(ax,sd.^2,c;dashed=(mode=="long"),label=label)
            end
            line!(ax,zeros(length(t)),colors[3];label="ODE (both modes)")
        end
        push!(ax,"\\node[anchor=north west,font=\\small] at (rel axis cs:0.02,.98) {($(Char(Int('a')+j-1)))};")
        push!(gp,ax)
    end
    base=joinpath(FIG_DIR,"coverage_mean_variance")
    for ext in ("pdf","svg","pgf")
        pgfsave(base*"."*ext,gp)
    end
    run(`pdftoppm -singlefile -png -r 150 $(base*".pdf") $base`)
    ev=select(d,:time_s,:full_short,:reduced_short,:ode_short,:full_long,:reduced_long,:ode_long)
    for model in ("full","reduced"), mode in ("short","long")
        ev[!,Symbol(model*"_"*mode*"_variance")]=d[!,Symbol(model*"_"*mode*"_sd")].^2
    end
    CSV.write(base*".csv",ev)
    write(base*"_metadata.txt","Source: fig2_points.csv\nSHA256: "*bytes2hex(sha256(read(source)))*"\n"*read(joinpath(out,"source_manifest.txt"),String)*"\nVariances are squared sample standard deviations across trajectories. ODE variance is zero for the deterministic prediction.\n")
    println("MEAN_VARIANCE_COMPARISON PASS ",base)
end

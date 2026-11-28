# Multisegment Gillespie simulation
# CLI: case L D seed outfile. Writes one CSV of theta1/theta2 per seed.
#
# multisegment_gillespie.jl
# Full-scale 1D lattice Gillespie simulation of the multisegment binding model
# (Eq. (23) of the paper), adapted from the agent-based Simulate() in utils.jl.
#
# Model (paper, Fig. 7 + Eq. (23)):
#   * A protein has m segments, each occluding a consecutive sites.
#   * State (l,r): l peeled off left, r off right. Bound segments b = m-l-r,
#     occupying b*a consecutive sites.
#   * Events per particle:
#       - wrap left/right (l,r)->(l-1,r)/(l,r-1): rate k+ IF a consecutive
#         sites adjacent to the bound block are open (actual vacancy).
#       - peel left/right (l,r)->(l+1,r)/(l,r+1): rate k-, unconstrained.
#       - last segment (b==1): dissociation at rate k- (total).
#       - diffuse left/right: rate D if target site open (1-site hop).
#   * Binding from solution: at each run of >= a consecutive open sites,
#     rate m*ka per position (ka per entrance state); particle enters a uniform random edge state
#     (l+r = m-1), occupying a sites.
#   * Coverage theta = sum over particles of a*(m-l-r) / L.

using Random
using Printf

struct Spec
    m::Int
    a::Int
    kp::Float64
    km::Float64
    ka::Float64
end

mutable struct MPart
    id::Int32
    typ::Int
    m::Int
    a::Int
    l::Int
    r::Int
    pos::Int
end

bound_len(p::MPart) = p.a * (p.m - p.l - p.r)

mutable struct MGSystem
    L::Int
    spec::Vector{Spec}
    lattice::Vector{Int32}
    parts::Vector{MPart}
    D::Float64
    nbind::Vector{Int}
    bindpos::Vector{Vector{Bool}}
end

idx(i, L) = mod1(i, L)

function is_open_run(sys::MGSystem, s::Int, a::Int)
    lat = sys.lattice; L = sys.L
    for k in 0:a-1
        lat[idx(s + k, L)] == 0 || return false
    end
    return true
end

function refresh_bindpos!(sys::MGSystem, typ::Int, lo::Int, hi::Int)
    a = sys.spec[typ].a; bp = sys.bindpos[typ]
    lat = sys.lattice; L = sys.L
    steps = ((hi - lo) % L + L) % L + 1
    i = lo
    for _ in 1:steps
        ii = idx(i, L)
        ok = true
        for k in 0:a-1
            if lat[idx(ii + k, L)] != 0
                ok = false; break
            end
        end
        if ok && !bp[ii]
            bp[ii] = true; sys.nbind[typ] += 1
        elseif !ok && bp[ii]
            bp[ii] = false; sys.nbind[typ] -= 1
        end
        i += 1
    end
end

function set_block!(sys::MGSystem, s::Int, e::Int, val::Int32)
    lat = sys.lattice; L = sys.L
    for k in 0:((e - s) % L)
        lat[idx(s + k, L)] = val
    end
    for typ in 1:length(sys.spec)
        a = sys.spec[typ].a
        refresh_bindpos!(sys, typ, s - a + 1, e)
    end
end

# ---------------------------------------------------------------------------
# binding
# ---------------------------------------------------------------------------
function pick_bindpos(sys::MGSystem, typ::Int)
    n = sys.nbind[typ]; j = rand(1:n)
    bp = sys.bindpos[typ]; L = sys.L
    i = rand(1:L); cnt = 0
    while true
        if bp[i]
            cnt += 1; cnt == j && return i
        end
        i = idx(i + 1, L)
    end
end

function do_bind!(sys::MGSystem, typ::Int)
    sp = sys.spec[typ]; m = sp.m; a = sp.a
    l = rand(0:m-1); r = m - 1 - l
    pos = pick_bindpos(sys, typ)
    id = Int32(length(sys.parts) + 1)
    push!(sys.parts, MPart(id, typ, m, a, l, r, pos))
    set_block!(sys, pos, pos + a - 1, id)
end

function dissociate!(sys::MGSystem, i::Int)
    p = sys.parts[i]
    set_block!(sys, p.pos, p.pos + bound_len(p) - 1, Int32(0))
    sys.parts[i] = sys.parts[end]; pop!(sys.parts)
end

# ---------------------------------------------------------------------------
# Doob-Gillespie step
# ---------------------------------------------------------------------------
function total_rate(sys::MGSystem)
    total = 0.0
    for typ in 1:length(sys.spec)
        if sys.nbind[typ] > 0
            total += sys.nbind[typ] * sys.spec[typ].ka * sys.spec[typ].m
        end
    end
    for p in sys.parts
        blen = bound_len(p); a = p.a; pos = p.pos
        # wrap
        if p.l > 0 && is_open_run(sys, pos - a, a)
            total += sys.spec[p.typ].kp
        end
        if p.r > 0 && is_open_run(sys, pos + blen, a)
            total += sys.spec[p.typ].kp
        end
        # peel
        if p.l + p.r < p.m - 1
            total += 2 * sys.spec[p.typ].km
        else
            total += sys.spec[p.typ].km
        end
        # diffuse
        is_open_run(sys, pos - 1, 1) && (total += sys.D)
        is_open_run(sys, pos + blen, 1) && (total += sys.D)
    end
    return total
end

function execute_event!(sys::MGSystem, total::Float64)
    u = total * rand()
    # 1) binding
    for typ in 1:length(sys.spec)
        n = sys.nbind[typ]; ka = sys.spec[typ].ka
        if n > 0 && ka > 0
            r = n * ka * sys.spec[typ].m
            if u < r
                do_bind!(sys, typ); return
            end
            u -= r
        end
    end
    # 2) particles
    for (i, p) in enumerate(sys.parts)
        sp = sys.spec[p.typ]; blen = bound_len(p); a = p.a; pos = p.pos
        # wrap left
        if p.l > 0 && is_open_run(sys, pos - a, a)
            if u < sp.kp
                p.l -= 1; p.pos = idx(pos - a, sys.L)
                set_block!(sys, p.pos, p.pos + a - 1, p.id); return
            end
            u -= sp.kp
        end
        # wrap right
        if p.r > 0 && is_open_run(sys, pos + blen, a)
            if u < sp.kp
                p.r -= 1
                set_block!(sys, pos + blen, pos + blen + a - 1, p.id); return
            end
            u -= sp.kp
        end
        # peel
        if p.l + p.r < p.m - 1
            # left
            if u < sp.km
                set_block!(sys, pos, pos + a - 1, Int32(0))
                p.l += 1; p.pos = idx(pos + a, sys.L); return
            end
            u -= sp.km
            # right
            if u < sp.km
                set_block!(sys, pos + blen - a, pos + blen - 1, Int32(0))
                p.r += 1; return
            end
            u -= sp.km
        else
            # dissociation
            if u < sp.km
                dissociate!(sys, i); return
            end
            u -= sp.km
        end
        # diffuse left
        if is_open_run(sys, pos - 1, 1)
            if u < sys.D
                set_block!(sys, pos + blen - 1, pos + blen - 1, Int32(0))
                p.pos = idx(pos - 1, sys.L)
                set_block!(sys, p.pos, p.pos, p.id); return
            end
            u -= sys.D
        end
        # diffuse right
        if is_open_run(sys, pos + blen, 1)
            if u < sys.D
                set_block!(sys, pos, pos, Int32(0))
                p.pos = idx(pos + 1, sys.L)
                set_block!(sys, pos + blen, pos + blen, p.id); return
            end
            u -= sys.D
        end
    end
    @error "event selection failed (u=$u total=$total)"
end

function coverage(sys::MGSystem)
    th1 = 0.0; th2 = 0.0
    for p in sys.parts
        b = bound_len(p)
        if p.typ == 1
            th1 += b
        else
            th2 += b
        end
    end
    L = sys.L
    return th1 / L, th2 / L
end

function build_system(L::Int, species::Vector{Spec}, D::Float64)
    nspec = length(species)
    sys = MGSystem(L, species, zeros(Int32, L), MPart[], D,
                   zeros(Int, nspec), Vector{Bool}[])
    for typ in 1:nspec
        push!(sys.bindpos, trues(L))  # all-empty lattice initially
        sys.nbind[typ] = L
    end
    return sys
end

# ---------------------------------------------------------------------------
# main simulation loop
# ---------------------------------------------------------------------------
function simulate!(sys::MGSystem, t0::Float64, grid::Vector{Float64})
    n = length(grid)
    out1 = zeros(Float64, n); out2 = zeros(Float64, n)
    t = t0; gi = 1
    while gi <= n
        tgt = grid[gi]
        if t >= tgt
            th1, th2 = coverage(sys)
            out1[gi] = th1; out2[gi] = th2
            gi += 1; continue
        end
        total = total_rate(sys)
        if total == 0
            th1, th2 = coverage(sys)
            while gi <= n
                out1[gi] = th1; out2[gi] = th2; gi += 1
            end
            break
        end
        δt = -log(rand()) / total
        if t + δt > tgt
            # No event in [t, tgt]: the state at tgt is the current state.
            # Redraw from tgt; the waiting time is memoryless.
            t = tgt
            continue
        end
        execute_event!(sys, total)
        t += δt
    end
    return out1, out2
end

# ---------------------------------------------------------------------------
# CLI driver
# ---------------------------------------------------------------------------
# args: case L D seed outfile
# cases:
#   fig8a_trimer fig8a_monomeric fig8a_monomer
#   fig8b_trimer fig8b_monomeric fig8b_monomer
#   fig9a fig9a_ref fig9b fig9b_ref2
function main()
    case = ARGS[1]
    L = parse(Int, ARGS[2])
    D = parse(Float64, ARGS[3])
    seed = parse(Int, ARGS[4])
    outfile = ARGS[5]
    Random.seed!(seed)

    # build species
    species = Spec[]
    t_switch = 0.0
    turn_off = [(0, 0.0)]  # (typ, new_ka) at switch
    turn_on = [(0, 0.0)]

    if case == "fig8a_trimer"
        push!(species, Spec(3, 2, 1.0, 0.1, 0.5))
        t_switch = 0.0
    elseif case == "fig8a_monomeric"
        push!(species, Spec(1, 6, 1.0, 1.0 * 0.1^3 * 3, 0.5))
        t_switch = 0.0
    elseif case == "fig8a_monomer"
        push!(species, Spec(1, 2, 1.0, 0.1, 0.5))
        t_switch = 0.0
    elseif case == "fig8b_trimer"
        push!(species, Spec(3, 2, 1.0, 0.1, 0.5))
        t_switch = 100.0; turn_off = [(1, 0.0)]
    elseif case == "fig8b_monomeric"
        push!(species, Spec(1, 6, 1.0, 1.0 * 0.1^3 * 3, 0.5))
        t_switch = 100.0; turn_off = [(1, 0.0)]
    elseif case == "fig8b_monomer"
        push!(species, Spec(1, 2, 1.0, 0.1, 0.5))
        t_switch = 100.0; turn_off = [(1, 0.0)]
    elseif case == "fig9a"
        push!(species, Spec(3, 2, 1.0, 0.1, 0.5))  # type1
        push!(species, Spec(3, 2, 1.0, 0.1, 0.0))  # type2 (ka=0 in stage1)
        t_switch = 20.0
        turn_off = [(1, 0.0)]     # type1 ka=0
        turn_on = [(2, 0.5)]      # type2 ka=0.5
    elseif case == "fig9a_ref"
        km = 1.0 * 0.1^3 * 3
        push!(species, Spec(1, 6, 1.0, km, 0.5))
        push!(species, Spec(1, 6, 1.0, km, 0.0))
        t_switch = 20.0
        turn_off = [(1, 0.0)]
        turn_on = [(2, 0.5)]
    elseif case == "fig9b"
        push!(species, Spec(3, 2, 1.0, 0.1, 0.5))   # type1
        push!(species, Spec(1, 6, 1.0, 0.1 * 0.1^3 * 3, 0.0))  # type2 blank
        t_switch = 20.0
        turn_off = [(1, 0.0)]
    elseif case == "fig9b_ref2"
        push!(species, Spec(3, 2, 1.0, 0.1, 0.5))   # type1
        push!(species, Spec(1, 6, 1.0, 0.1 * 0.1^3 * 3, 0.0))  # type2 blank
        t_switch = 20.0
        turn_off = [(1, 0.0)]
    else
        error("unknown case $case")
    end

    sys = build_system(L, species, D)

    if t_switch == 0.0
        # single stage
        grid = collect(0.0:0.05:100.0)
        o1, o2 = simulate!(sys, 0.0, grid)
        t = grid; th1 = o1; th2 = o2
    else
        # stage 1
        grid1 = collect(0.0:0.1:t_switch)
        o1a, o2a = simulate!(sys, 0.0, grid1)
        # apply rate changes (typ==0 entries are placeholders, skip)
        for (typ, ka) in turn_off
            typ == 0 && continue
            sys.spec[typ] = Spec(sys.spec[typ].m, sys.spec[typ].a,
                                 sys.spec[typ].kp, sys.spec[typ].km, ka)
        end
        for (typ, ka) in turn_on
            typ == 0 && continue
            sys.spec[typ] = Spec(sys.spec[typ].m, sys.spec[typ].a,
                                 sys.spec[typ].kp, sys.spec[typ].km, ka)
        end
        # stage 2
        grid2 = collect(t_switch:0.2:t_switch + 200.0)
        length(grid2) > 0 && grid2[1] == t_switch && (grid2 = grid2[2:end])
        o1b, o2b = simulate!(sys, t_switch, grid2)
        t = vcat(grid1, grid2)
        th1 = vcat(o1a, o1b)
        th2 = vcat(o2a, o2b)
    end

    open(outfile, "w") do io
        write(io, "t,theta1,theta2\n")
        for i in eachindex(t)
            @printf(io, "%.6f,%.8f,%.8f\n", t[i], th1[i], th2[i])
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end

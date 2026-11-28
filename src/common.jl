# Shared paths for the whole repository.
#
# Every script includes this file first and resolves all paths from ROOT, so a
# script can live in any directory without hard-coding "../../".

const ROOT = normpath(joinpath(@__DIR__, ".."))

const DATA_DIR = joinpath(ROOT, "data")
const SIM_DIR  = joinpath(ROOT, "results")
const DIFFUSION_RESULTS = joinpath(SIM_DIR, "diffusion")
const FIG_DIR  = joinpath(ROOT, "figs")

mkpath(FIG_DIR)

"""Path to a shipped input bank or table."""
data(parts...) = joinpath(DATA_DIR, parts...)

"""Path to a generated result."""
sim(parts...) = joinpath(SIM_DIR, parts...)

"""Path to a figure output."""
fig(parts...) = joinpath(FIG_DIR, parts...)

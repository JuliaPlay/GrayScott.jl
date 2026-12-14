module GrayScott

using Makie
using OrdinaryDiffEqStabilizedRK: ODEProblem, ROCK2, init, reinit!, step!, u_modified!
using Random

export explore, demo, build_explorer, GrayScottSim, advance!, set_params!, drop!, reset!, PRESETS

include("theme.jl")
include("model.jl")
include("window.jl")

end

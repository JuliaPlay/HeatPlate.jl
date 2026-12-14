module HeatPlate

using LinearAlgebra, SparseArrays
import Ferrite as FE
using FFMPEG_jll: ffmpeg
using Makie

export explore, demo, build_explorer, Plate, step!, temperature, add_heater!, remove_heater!, clear!, total_heat

include("theme.jl")
include("plate.jl")
include("window.jl")

end

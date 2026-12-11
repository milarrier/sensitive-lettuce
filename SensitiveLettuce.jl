module SensitiveLettuce
using LinearAlgebra
using EllipticFunctions
using ControlSystems
using NumericalIntegration
using FFTW
using SparseArrays
using StochasticDiffEq
using Tullio

include("bctype.jl")
include("lettucef.jl")
include("lettucet.jl")

export Sinf, pctf, frSinf, norm2, modeSN, frSN, irSN, BC, Cyc, Acy, simlat, simstr, laplat, incstr
end

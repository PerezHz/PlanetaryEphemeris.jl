module PlanetaryEphemeris

# __precompile__(false)

export PlanetaryEphemerisProblem, TaylorSolution, DE430Params, DE430Constants,
       DE440Params, DE440Constants
export NBP_pN_A_J23E_J23M_J2S_threads!, DE430!
export semimajoraxis, eccentricity, inclination, longascnode, argperi, longperi, ecanomaly,
       trueanomaly,  meananomaly, timeperipass, lrlvec, eccentricanomaly, meanan2truean,
       meanmotion, time2truean, Rx, Ry, Rz, selecteph,
       numberofbodies,  kmsec2auday, auday2kmsec, ssb_posvel_pN, nbodyind, t2c_jpl_de430,
       propagate,  c2t_jpl_de430, pole_rotation, read_initial_conditions,
       c2t_jpl_de440, t2c_jpl_de440, read_parameters
export PE, au, yr, su, ea, mo, daysec, clightkms, c_au_per_day, c_au_per_sec,
       c_cm_per_sec, J2000, ITM1, ITM2, ω_E

using TaylorIntegration, LinearAlgebra, Printf, DelimitedFiles, Quadmath

using Dates: DateTime, datetime2julian, year
using Parameters: @unpack
using TaylorIntegration: RetAlloc, _determine_parsing!, init_expansions
using TaylorSeries: numtype, matmul!

import Base: show
import Dates: julian2datetime
import TaylorSeries

const TS = TaylorSeries

include("abstractproblem.jl")
include("constants.jl")
include("orientation.jl")
include("initcond.jl")
include("parameters.jl")
include("interpolation/TaylorSolution.jl")
include("propagation.jl")
include("osculating.jl")
include("barycenter.jl")
# include("precompile.jl")

include("trivial.jl")
include("DE430/params.jl")
include("DE430/earthorientation.jl")
include("DE430/moonorientation.jl")
include("DE440/earthorientation.jl")
include("DE430/dynamicalmodel.jl")
include("DE430/jetcoeffs.jl")
include("DE440/params.jl")

end # module

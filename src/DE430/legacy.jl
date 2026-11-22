# This file is part of the PlanetaryEphemeris.jl package; MIT licensed

# Global constants of the JPL DE430 model used by NEOs.jl. Deprecated: use DE430Constants
# instead. They are read from the DE430 parameters and initial conditions files, so they
# cannot drift from DE430Constants{Float64}(), e.g. μ == DE430Constants{Float64}(file).GM

const _DE430_PARAMS_FILE = joinpath(@__DIR__, "..", "..", "data", "de430params.txt")
const _DE430_IC_FILE = joinpath(@__DIR__, "..", "..", "data", "de430ic.txt")
include_dependency(_DE430_PARAMS_FILE)
include_dependency(_DE430_IC_FILE)

const _DE430_PARAMS = read_parameters(_DE430_PARAMS_FILE)

const μ = Vector{Float64}(_DE430_PARAMS["GM"])  # Mass parameters [au^3/day^2]
const RE = _DE430_PARAMS["RE"]                  # Earth's radius [km]
const J2E = _DE430_PARAMS["J2E"]                # Earth's second zonal harmonic
const J3E = _DE430_PARAMS["J3E"]                # Earth's third zonal harmonic
const R_sun = _DE430_PARAMS["ASUN"]/au          # Sun's radius [au]
const α_p_sun = _DE430_PARAMS["SUNPOLERA"]      # Sun's pole right ascension [deg]
const δ_p_sun = _DE430_PARAMS["SUNPOLEDEC"]     # Sun's pole declination [deg]

# Numbers of the 343 asteroids of DE430, in the order of the initial conditions
const de430_343ast_ids = let
    N = length(μ)
    ids = Vector{Int}(undef, N)
    for line in eachline(_DE430_IC_FILE)
        line = strip(line)
        (isempty(line) || startswith(line, '#')) && continue
        # The x coordinate of the j-th body has index 3j-2
        fields = split(line)
        i = parse(Int, fields[1])
        (i ≤ 3N && i % 3 == 1) && (ids[(i + 2) ÷ 3] = parse(Int, fields[2]))
    end
    ids[12:end] .- 2_000_000
end

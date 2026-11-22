using ArgParse, PlanetaryEphemeris, Dates, JLD2, Printf

# Parse a vector of body indices given as a comma-separated list of indices and
# ranges, e.g. "1:27", "1,2,3", "1:11,55,66" or "[1:2:11, 55]"
function ArgParse.parse_item(::Type{AbstractVector{Int}}, x::AbstractString)
    v = Int[]
    for item in split(strip(x, ['[', ']', ' ']), r"[,\s]+"; keepempty = false)
        r = parse.(Int, split(item, ':'))
        if length(r) == 1
            push!(v, r[1])
        elseif length(r) == 2
            append!(v, r[1]:r[2])
        elseif length(r) == 3
            append!(v, r[1]:r[2]:r[3])
        else
            throw(ArgumentError("Invalid body indices: $x"))
        end
    end
    return v
end

# Indices of the Sun, planets, Moon and Pluto, followed by the indices of the 16 most
# massive asteroids in data/de440ic.txt (bodies 12 to 420 are sorted by decreasing mass
# parameter, but include KBOs and the Kuiper belt masses):
# Ceres, Vesta, Pallas, Hygiea, Davida, Interamnia, Europa, Sylvia, Eunomia, Juno,
# Psyche, Camilla, Thisbe, Iris, Euphrosyne and Cybele
const DE440_BODYIND = vcat(1:11, [55, 66, 69, 80, 81, 82, 83, 84, 85, 86, 88, 89, 90, 91,
    92, 93])

# NAIF ids of the first `N` bodies in the initial conditions file `filename`; the Kuiper
# belt masses have no NAIF id and are returned as `nothing`
function read_spkids(filename::AbstractString, N::Int)
    spkids = Vector{Union{Nothing, Int}}(undef, N)
    for line in eachline(filename)
        line = strip(line)
        (isempty(line) || startswith(line, '#')) && continue
        # The x coordinate of the `j`-th body has index `3j-2`
        fields = split(line)
        i = parse(Int, fields[1])
        (i ≤ 3N && i % 3 == 1) && (spkids[(i + 2) ÷ 3] = tryparse(Int, fields[2]))
    end
    return spkids
end

function parse_commandline()

    s = ArgParseSettings()

    # Program name (for usage & help screen)
    s.prog = "de440.jl"
    # Desciption (for help screen)
    s.description = "Integrate JPL DE440 ephemeris"

    @add_arg_table! s begin
        "--params", "-p"
            help = "Parameters file"
            arg_type = String
            default = joinpath(pkgdir(PlanetaryEphemeris), "data", "de440params.txt")
        "--initcond", "-i"
            help = "Initial conditions file"
            arg_type = String
            default = joinpath(pkgdir(PlanetaryEphemeris), "data", "de440ic.txt")
        "--output", "-o"
            help = "Output (.jld2) ephemeris file"
            arg_type = String
            required = true
        "--nyears"
            help = "Number of years"
            arg_type = Float64
            default = 10.0
        "--maxsteps"
            help = "Maximum number of steps"
            arg_type = Int
            default = 1_000_000
        "--order"
            help = "Order of Taylor expansions with respect to time"
            arg_type = Int
            default = 25
        "--abstol"
            help = "Absolute tolerance"
            arg_type = Float64
            default = 1E-20
        "--parse_eqs"
            help = "Whether to use the specialized method of `jetcoeffs` or not"
            arg_type = Bool
            default = true
        "--bodyind"
            help = "Body indices in output, e.g. 1:27 or 1:11,55,66 (default: Sun, \
                planets, Moon, Pluto and the 16 most massive asteroids)"
            arg_type = AbstractVector{Int}
            default = DE440_BODYIND
        "--ttmtdb0"
            help = "TT-TDB at the initial epoch [s] (default: integrate TT-TDB from \
                its value at 1977 January 1, 0h TAI, which must be within the time span)"
            arg_type = Float64
    end

    s.epilog = """
        examples:\n
        \n
        # Multi-threaded\n
        julia -t 10 --project de440.jl -p ../data/de440params.txt -i ../data/de440ic.txt --nyears 100.0 -o de440.jld2\n
        \n
        # Single-threaded\n
        julia --project de440.jl -p ../data/de440params.txt -i ../data/de440ic.txt --nyears 100.0 -o de440.jld2\n
        \n
        # Save the Sun, planets, Moon, Pluto and Ceres only\n
        julia -t 10 --project de440.jl --nyears 100.0 -o de440.jld2 --bodyind 1:11,55\n
        \n
    """

    return parse_args(s)
end

computationtime(x::DateTime, y::DateTime) = @sprintf("%.2f", (y - x).value / 60_000)

printitle(s::AbstractString, d::AbstractString) = println(d ^ length(s),
    '\n', s, '\n', d ^ length(s))

function main()

    printitle("Integrate JPL DE440 ephemeris", "=")

    # Parse arguments from commandline
    parsed_args = parse_commandline()

    # Number of threads
    println("• Number of threads: ", Threads.nthreads())

    # Parameters file
    paramsfile::String = parsed_args["params"]
    println("• Parameters file: ", paramsfile)

    # Initial conditions file
    icfile::String = parsed_args["initcond"]
    println("• Initial conditions file: ", icfile)

    # Output ephemeris file
    output::String = parsed_args["output"]
    println("• Output ephemeris file: ", output)

    # Initial conditions and their epoch [JD TDB]
    jd0, q0 = read_initial_conditions(icfile)
    println("• Initial date: ", julian2datetime(jd0))

    # Number of years
    nyears::Float64 = parsed_args["nyears"]
    println("• Number of years: ", nyears)

    # Maximum number of steps
    maxsteps::Int = parsed_args["maxsteps"]
    println("• Maximum number of steps: ", maxsteps)

    # Order of Taylor polynomials
    order::Int = parsed_args["order"]
    println("• Order of Taylor polynomials: ", order)

    # Absolute tolerance
    abstol::Float64 = parsed_args["abstol"]
    println("• Absolute tolerance: ", abstol)

    # Wheter to use @taylorize or not
    parse_eqs::Bool = parsed_args["parse_eqs"]
    println("• Use @taylorize: ", parse_eqs)

    # Body indices in output
    bodyind::AbstractVector{Int} = parsed_args["bodyind"]
    println("• Body indices in output: ", bodyind)
    # NAIF ids of the bodies in output (checked before integrating, so a long run is not
    # lost)
    spkids = read_spkids(icfile, numberofbodies(q0))[bodyind]
    any(isnothing, spkids) && error("Kuiper belt masses have no NAIF id and cannot be \
        saved; remove them from --bodyind")
    spkids = Vector{Int}(spkids)

    # TT-TDB at the initial epoch [s]; if not given, TT-TDB is anchored at T_0 (1977
    # January 1, 0h TAI), which must be within the time span (checked before integrating)
    ttmtdb0::Union{Nothing, Float64} = parsed_args["ttmtdb0"]
    T_0 = PlanetaryEphemeris.T_0
    if isnothing(ttmtdb0)
        min(jd0, jd0 + nyears * yr) ≤ T_0 ≤ max(jd0, jd0 + nyears * yr) || error("The \
            time span does not contain 1977 January 1; give --ttmtdb0")
        println("• TT-TDB anchored at JD ", T_0)
    else
        println("• TT-TDB at the initial epoch: ", ttmtdb0, " s")
    end

    # Planetary ephemeris problem
    tspan = (jd0, jd0 + nyears * yr)
    consts = DE440Constants{Float64}(paramsfile)
    params = DE440Params(jd0, q0, order; parse_eqs, consts)
    PE = PlanetaryEphemerisProblem(DE440!, tspan, q0, params)

    printitle("Integrator warmup", "-")
    @time propagate(PE; maxsteps = 1, order, abstol, parse_eqs)

    printitle("Full integration", "-")
    println( "Initial time of integration: ", string(julian2datetime(PE.tspan[1])) )
    println( "Final time of integration: ", string(julian2datetime(PE.tspan[2])))
    @time sol = propagate(PE; maxsteps, order, abstol, parse_eqs)

    # TT-TDB [s], which DE440 does not integrate, from the ephemeris of all the bodies
    t0 = isnothing(ttmtdb0) ? T_0 - J2000 : jd0 - J2000
    if !(minimum(sol.t) ≤ t0 ≤ maximum(sol.t))
        jldsave(output; sol)
        error("The integration stopped before JD $(t0 + J2000) (maxsteps?), so TT-TDB \
            cannot be computed. The full solution was saved to $output as `sol`")
    end
    printitle("TT-TDB", "-")
    @time ttmtdb_sol = isnothing(ttmtdb0) ? PlanetaryEphemeris.ttmtdb(sol, consts) :
        PlanetaryEphemeris.ttmtdb(sol, consts; t0, ttmtdb0)

    # Bodies in output, lunar mantle and core Euler angles and TT-TDB (last column, as in
    # DE430)
    sseph = selecteph(sol, bodyind; euler = true, ttmtdb = false)
    sseph = TaylorSolution(sseph.t, hcat(sseph.p, ttmtdb_sol.p))
    # Gravitational parameters [au^3/day^2] of the bodies in output
    μ = consts.GM[bodyind]
    # Ephemeris model and model parameters used by NEOs.jl, with the names and units of
    # the JPL DE440 technical comments file (same as scripts/spice_to_pe.jl): Earth's
    # equatorial radius [km] and second and third zonal harmonics
    model = "DE440"
    allparams = read_parameters(paramsfile)
    params = Dict{String, Float64}(name => allparams[name] for name in ("RE", "J2E", "J3E"))

    # Save results
    jldsave(output; sseph, spkids, μ, model, params)
    println("• Saved output to: ", output)

    return nothing
end

main()

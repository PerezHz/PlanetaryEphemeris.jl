# This file is part of the PlanetaryEphemeris.jl package; MIT licensed

@doc raw"""
    ttmtdb(sseph::TaylorSolution, GM, J2SR2, RotM_su; t0 = T_0 - J2000, ttmtdb0 = -TDB_0 * daysec)
    ttmtdb(sseph::TaylorSolution, consts; kwargs...)

Return TT-TDB [s] at the geocenter as a dense `TaylorSolution` with the time steps of the
Solar System ephemeris `sseph`. TT-TDB is integrated along `sseph` (independent variable:
TDB) from
```math
\frac{d(TT - TDB)}{dTDB} = \left(L_B - \frac{\alpha}{c^2}\right)\left(1 + L_B - L_G\right)
    + \frac{\beta}{c^4} - L_G,
```
with
```math
\begin{align*}
    \alpha & = \frac{v_E^2}{2} + w_{0E} + w_{LE}, \\
    \beta & = -\frac{v_E^4}{8} + \frac{w_{0E}^2}{2} - \frac{3}{2}v_E^2 w_{0E}
        + 4\mathbf{v}_E\cdot\mathbf{w}_{AE} + \Delta_E,
\end{align*}
```
i.e. the derivative of equation (5) of Folkner et al. (2014) or (3) of Park et al. (2021)
at the geocenter, to first order in ``L_B`` and ``L_G`` in the products with ``\alpha``.
``w_{LE}`` only includes the Sun's ``J_2``, with the Earth's latitude measured from the
Sun's equator. The accelerations in ``\Delta_E`` are obtained by differentiating the
velocities in `sseph`. The same expression is integrated by [`DE430!`](@ref).

The integration constant is fixed by TT-TDB = `ttmtdb0` [s] at `t0` [days from J2000.0
TDB], which must lie within the time span of `sseph`. The default, `ttmtdb0 = 65.5 μs` at
``T_0`` (1977 January 1, 0h TAI), is the one of equation (5) of Folkner et al. (2014).

# Arguments

- `sseph::TaylorSolution`: dense Solar System ephemeris with the positions [au] and
    velocities [au/day] of all the bodies of the model, e.g. the output of
    [`propagate`](@ref).
- `GM::AbstractVector`: mass parameters of the bodies in `sseph` [au^3/day^2].
- `J2SR2::Real`: Sun's second zonal harmonic times the square of its radius [au^2].
- `RotM_su::AbstractMatrix`: space-fixed -> Sun-fixed rotation matrix.
- `consts`: a `DE430Constants` or `DE440Constants`, which provides `GM`,
    `J2SR2 = JSEM[su, 2]` and `RotM_su`.

!!! note
    The cost grows as ``N^2`` per time step (``N`` = number of bodies), as the Newtonian
    potential at every body enters ``\Delta_E``. The steps are processed in parallel
    using all available threads.

See equations (5)-(9) of https://ui.adsabs.harvard.edu/abs/2014IPNPR.196C...1F%2F/abstract,
equations (3)-(7) of https://doi.org/10.3847/1538-3881/abd414 and equations (2), (3) and (10)
of https://ui.adsabs.harvard.edu/abs/2009A%26A...507.1675F/abstract.
"""
function ttmtdb(sseph::TaylorSolution{T, U}, GM::AbstractVector, J2SR2::Real,
                RotM_su::AbstractMatrix; t0::Real = T_0 - J2000,
                ttmtdb0::Real = -TDB_0 * daysec) where {T <: Real, U <: Real}
    isnothing(sseph.p) && error("ttmtdb requires a dense TaylorSolution")
    N = numberofbodies(sseph)
    @assert length(GM) == N "sseph has $N bodies, but GM has $(length(GM)) elements"
    tmin, tmax = timespan(sseph)
    @assert tmin ≤ t0 ≤ tmax "t0 = $t0 is outside the time span [$tmin, $tmax] of sseph; \
        give TT-TDB (ttmtdb0) at an epoch (t0) within it"
    nsteps = size(sseph.p, 1)
    @assert nsteps > 0 "sseph has no time steps"
    order = TS.order(sseph.p[1])
    # d(TT-TDB)/dTDB [s/day] at each time step, computed in parallel (one task per chunk
    # of steps, each with its own auxiliaries)
    rates = Vector{Taylor1{U}}(undef, nsteps)
    chunks = Iterators.partition(1:nsteps, cld(nsteps, Threads.nthreads()))
    @sync for chunk in chunks
        Threads.@spawn begin
            ϕ = [Taylor1(zeros(U, order+1)) for _ in 1:N]
            auxs = [Taylor1(zeros(U, order+1)) for _ in 1:12]
            for k in chunk
                rates[k] = _ttmtdb_rate(view(sseph.p, k, :), GM, J2SR2, RotM_su, N, ϕ,
                    auxs)
            end
        end
    end
    # TT-TDB at each time step, with TT-TDB = 0 at sseph.t[1]
    p = Vector{Taylor1{U}}(undef, nsteps)
    c0 = zero(U)
    for k in 1:nsteps
        p[k] = _integrate_rate(rates[k], c0)
        c0 = p[k](sseph.t[k+1] - sseph.t[k])
    end
    # Integration constant: TT-TDB = ttmtdb0 at t0
    Δ = ttmtdb0 - TaylorSolution(sseph.t, p)(t0)
    for k in 1:nsteps
        p[k][0] += Δ
    end
    return TaylorSolution(sseph.t, p)
end

ttmtdb(sseph::TaylorSolution, consts; kwargs...) =
    ttmtdb(sseph, consts.GM, consts.JSEM[su, 2], consts.RotM_su; kwargs...)

# Taylor polynomial whose derivative is `rate`, with constant term `c0` (the last
# coefficient of `rate` is dropped to keep its order)
function _integrate_rate(rate::Taylor1{U}, c0) where {U}
    order = TS.order(rate)
    coeffs = Vector{U}(undef, order+1)
    coeffs[1] = c0
    for m in 1:order
        coeffs[m+1] = rate[m-1] / m
    end
    return Taylor1(coeffs, order)
end

# d(TT-TDB)/dTDB [s/day] at one time step; `p` holds the Taylor polynomials of the step,
# `ϕ` (N) and `auxs` (12) are auxiliary Taylor1s
function _ttmtdb_rate(p::AbstractVector{Taylor1{U}}, GM::AbstractVector, J2SR2::Real,
                      RotM_su::AbstractMatrix, N::Int, ϕ, auxs) where {U}
    order = TS.order(p[1])
    X, Y, Z, X2, Y2, Z2, X2pY2, r2, r, GMi_r, GMj_r, aux = auxs
    aux0 = zero(U)
    # Newtonian potential at each body, ϕ[j] = ∑_{i ≠ j} GM[i] / r_ij (same in-place
    # operations as accpoteph)
    for j in 1:N
        ϕ[j].coeffs .= zero(U)
    end
    for j in 1:N
        for i in j+1:N
            for ord in 0:order
                TS.subst!(X, p[3i-2], p[3j-2], ord)
                TS.subst!(Y, p[3i-1], p[3j-1], ord)
                TS.subst!(Z, p[3i  ], p[3j  ], ord)
                TS.sqr!(X2, X, aux0, ord)
                TS.sqr!(Y2, Y, aux0, ord)
                TS.sqr!(Z2, Z, aux0, ord)
                TS.add!(X2pY2, X2, Y2, ord)
                TS.add!(r2, X2pY2, Z2, ord)
                TS.sqrt!(r, r2, aux, ord)
                TS.div!(GMi_r, GM[i], r, ord)
                TS.add!(ϕ[j], ϕ[j], GMi_r, ord)
                TS.div!(GMj_r, GM[j], r, ord)
                TS.add!(ϕ[i], ϕ[i], GMj_r, ord)
            end
        end
    end
    # Barycentric position and velocity of the Earth
    xE = (p[3ea-2], p[3ea-1], p[3ea])
    vE = (p[3(N+ea)-2], p[3(N+ea)-1], p[3(N+ea)])
    vE2 = (vE[1]^2 + vE[2]^2) + vE[3]^2
    # w_0E: Newtonian potential at the Earth
    w0E = ϕ[ea]
    # w_LE: potential of the Sun's J_2 at the Earth (latitude from the Sun's equator)
    dS = (xE[1] - p[3su-2], xE[2] - p[3su-1], xE[3] - p[3su])
    rS2 = (dS[1]^2 + dS[2]^2) + dS[3]^2
    zS = (RotM_su[3, 1]*dS[1] + RotM_su[3, 2]*dS[2]) + RotM_su[3, 3]*dS[3]
    wLE = ((GM[su]*J2SR2)/(rS2*sqrt(rS2))) * ((1 - 3(zS^2/rS2))/2)
    # Terms of order 1/c^2
    α = (vE2/2 + w0E) + wLE
    # Terms of order 1/c^4: -v_E^4/8 + w_0E^2/2 + ∑_{i ≠ E} (GM[i]/r_iE) [4 v_i ⋅ v_E
    # - 3v_E^2/2 + (-2v_i^2 + ϕ[i] + (r_iE ⋅ v_i)^2/(2r_iE^2) + (r_iE ⋅ a_i)/2)], with
    # r_iE = r_i - r_E; the last four terms are Δ_E
    β = w0E^2/2 - vE2^2/8
    for i in 1:N
        i == ea && continue
        d = (p[3i-2] - xE[1], p[3i-1] - xE[2], p[3i] - xE[3])
        v = (p[3(N+i)-2], p[3(N+i)-1], p[3(N+i)])
        a = ordpres_differentiate.(v)
        d2 = (d[1]^2 + d[2]^2) + d[3]^2
        d_v = (d[1]*v[1] + d[2]*v[2]) + d[3]*v[3]
        d_a = (d[1]*a[1] + d[2]*a[2]) + d[3]*a[3]
        v_vE = (v[1]*vE[1] + v[2]*vE[2]) + v[3]*vE[3]
        v2 = (v[1]^2 + v[2]^2) + v[3]^2
        β_i = ((4v_vE + ϕ[i]) - (1.5vE2 + 2v2)) + ((d_a + d_v^2/d2)/2)
        β += (GM[i]/sqrt(d2)) * β_i
    end
    # d(TT-TDB)/dTDB; the factor daysec converts it to s/day
    return daysec*((L_B - c_m2*α)*one_plus_L_B_minus_L_G + (c_m4*β - L_G))
end

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# continuous and discrete symmetry group actions and
# infinitesimal generators for all five conformal Euler models, following
# Beyn et al. (2014) and Budanur et al. (2015).

function is_homogeneous_flat(p::ConformalEuler)
    isnothing(p.pressure) && all(iszero, p.noise)
end

function is_time_reversible_model(p::AbstractConformalProblem)
    if p isa ConformalEuler
        return isnothing(p.pressure) && all(iszero, p.noise) && all(iszero, p.damping) &&
               !p.has_filter && iszero(p.current) && iszero(p.vorticity)
    elseif p isa DyachenkoConformalEuler
        return !p.has_filter
    elseif p isa VariableBedConformalEuler
        return !p.moving && isnothing(p.pressure) && all(iszero, p.damping) &&
               !p.has_filter && iszero(p.current)
    elseif p isa FaradayConformalEuler
        # Reversible when gravity law is even in time (harmonic with phase 0 or π) and undamped.
        return all(iszero, p.damping) && !p.has_filter &&
               isnothing(p.gravity_law) && abs(sin(p.forcing_phase)) <= 16eps(eltype(p.k))
    elseif p isa ElectrohydrodynamicConformalEuler
        return all(iszero, p.damping) && !p.has_filter
    end
    return false
end

function is_reflection_invariant(p::AbstractConformalProblem)
    if p isa ConformalEuler
        return isnothing(p.pressure) && all(iszero, p.noise) && iszero(p.current) && iszero(p.vorticity)
    elseif p isa DyachenkoConformalEuler
        return true
    elseif p isa FaradayConformalEuler
        return true
    elseif p isa ElectrohydrodynamicConformalEuler
        return true
    elseif p isa VariableBedConformalEuler
        # Cannot infer exact symmetry of an arbitrary callable bed by sampling.
        return false
    end
    return false
end

function is_translation_invariant(p::AbstractConformalProblem)
    if p isa ConformalEuler
        return isnothing(p.pressure) && all(iszero, p.noise)
    elseif p isa DyachenkoConformalEuler
        return true
    elseif p isa FaradayConformalEuler
        return true
    elseif p isa ElectrohydrodynamicConformalEuler
        return true
    elseif p isa VariableBedConformalEuler
        return false
    end
    return false
end

"""
    symmetries(p)

Return the tuple of `WaterWaveBase` continuous and discrete symmetries
preserved by the conformal problem `p` ([Beyn et al. (2014)](@cite:Beyn2014a),
pp. 94 and 106–107).

A homogeneous, undamped, unforced flat-bed problem without current or vorticity
returns `(Translation1D(), SpatialReflection(), ShiftReflect(), TimeReversal())`.
External forcing, damping, background shear, currents, or variable topography
automatically restrict the tuple to the symmetries that remain exact.

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> Translation1D() in symmetries(p) && TimeReversal() in symmetries(p)
true
```
"""
function symmetries(p::AbstractConformalProblem)
    syms = WaterWaveBase.AbstractSymmetry[]
    is_translation_invariant(p) && push!(syms, Translation1D())
    if is_reflection_invariant(p)
        push!(syms, SpatialReflection())
        is_translation_invariant(p) && push!(syms, ShiftReflect())
    end
    is_time_reversible_model(p) && push!(syms, TimeReversal())
    return Tuple(syms)
end

"""
    apply_symmetry(p, sym, u)
    apply_symmetry(p, sym, u, s)

Return a new state obtained by applying symmetry `sym` to `u` without mutating
`u`. For `Translation1D()` with shift `s` in metres, `(g(s) u)(α) = u(α − s)`
multiplies mode `k` by `exp(−i k s)` ([Beyn et al. (2014)](@cite:Beyn2014a),
p. 94, Eq. (19)). For `SpatialReflection()`, `y(α) ↦ y(−α)` and `φ(α) ↦ φ(−α)`
conjugate both half-spectra; for `ShiftReflect()`, modes additionally flip sign
on odd harmonics; and for `TimeReversal()`, the potential (or complex velocity
`V`) reverses sign.

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.01);

julia> v = apply_symmetry(p, Translation1D(), u, π);

julia> v.y[2] ≈ -u.y[2]
true
```
"""
function apply_symmetry(p::AbstractConformalProblem{T}, sym::Translation1D, u, s::Real) where {T <: AbstractFloat}
    sym.axis == 1 || throw(ArgumentError("Got axis = $(sym.axis). Conformal problems have horizontal dimension 1."))
    is_translation_invariant(p) || throw(ArgumentError("Translation1D is not a symmetry of this problem."))
    p isa DyachenkoConformalEuler ? check_conformal_fields(p, u, iszero(u.R[1])) : check_state(p, u)
    shift = T(s)
    isfinite(shift) || throw(ArgumentError("Translation shift must be finite."))
    if p isa DyachenkoConformalEuler
        # AnalyticState stores nonpositive modes k_n = -p.k[j] (j = 1:m):
        # Shifting by s multiplies mode k_n by exp(-i k_n s) = exp(+i p.k[j] s).
        R_new = similar(u.R)
        V_new = similar(u.V)
        @inbounds for j in eachindex(p.k)
            fac = cis(p.k[j] * shift)
            R_new[j] = u.R[j] * fac
            V_new[j] = u.V[j] * fac
        end
        return (R = R_new, V = V_new)
    end
    y_new = similar(u.y)
    φ_new = similar(u.φ)
    @inbounds for j in eachindex(p.k)
        fac = cis(-p.k[j] * shift)
        y_new[j] = u.y[j] * fac
        φ_new[j] = u.φ[j] * fac
    end
    return (y = y_new, φ = φ_new)
end

function apply_symmetry(p::AbstractConformalProblem{T}, sym::SpatialReflection, u) where {T <: AbstractFloat}
    sym.axis == 1 || throw(ArgumentError("Got axis = $(sym.axis). Conformal problems have horizontal dimension 1."))
    is_reflection_invariant(p) || throw(ArgumentError("SpatialReflection is not a symmetry of this problem."))
    p isa DyachenkoConformalEuler ? check_conformal_fields(p, u, iszero(u.R[1])) : check_state(p, u)
    if p isa DyachenkoConformalEuler
        # Both analytic fields transform as conj(g(-α)). Reflection
        # and complex conjugation together preserve each mode index.
        return (R = conj.(u.R), V = conj.(u.V))
    end
    return (y = conj.(u.y), φ = conj.(u.φ))
end

function apply_symmetry(p::AbstractConformalProblem{T}, sym::ShiftReflect, u) where {T <: AbstractFloat}
    (sym.shift_axis == 1 && sym.reflect_axis == 1) || throw(ArgumentError(
        "Conformal problems have horizontal dimension 1."))
    (is_reflection_invariant(p) && is_translation_invariant(p)) || throw(ArgumentError(
        "ShiftReflect is not a symmetry of this problem."))
    p isa DyachenkoConformalEuler ? check_conformal_fields(p, u, iszero(u.R[1])) : check_state(p, u)
    if p isa DyachenkoConformalEuler
        R_new = similar(u.R)
        V_new = similar(u.V)
        @inbounds for j in eachindex(p.k)
            sgn = isodd(j - 1) ? -one(T) : one(T)
            R_new[j] = sgn * conj(u.R[j])
            V_new[j] = sgn * conj(u.V[j])
        end
        return (R = R_new, V = V_new)
    end
    y_new = similar(u.y)
    φ_new = similar(u.φ)
    @inbounds for j in eachindex(p.k)
        sgn = isodd(j - 1) ? -one(T) : one(T)
        y_new[j] = sgn * conj(u.y[j])
        φ_new[j] = sgn * conj(u.φ[j])
    end
    return (y = y_new, φ = φ_new)
end

function apply_symmetry(p::AbstractConformalProblem{T}, ::TimeReversal, u) where {T <: AbstractFloat}
    is_time_reversible_model(p) || throw(ArgumentError("TimeReversal is not a symmetry of this problem."))
    p isa DyachenkoConformalEuler ? check_conformal_fields(p, u, iszero(u.R[1])) : check_state(p, u)
    if p isa DyachenkoConformalEuler
        return (R = copy(u.R), V = -u.V)
    end
    return (y = copy(u.y), φ = -u.φ)
end

"""
    symmetry_generator(p, sym, u)

Return the infinitesimal generator `T(u)` of a continuous symmetry of `p`.
It is the derivative of `g(s) u` with respect to `s` at `s = 0`.
For `Translation1D()`, mode `k` is
multiplied by `−i k` ([Beyn et al. (2014)](@cite:Beyn2014a), pp. 106–107;
[Budanur et al. (2015)](@cite:Budanur2015)).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.01);

julia> g = symmetry_generator(p, Translation1D(), u);

julia> g.y[2] ≈ -im * u.y[2]
true
```
"""
function symmetry_generator(p::AbstractConformalProblem{T}, sym::Translation1D, u) where {T <: AbstractFloat}
    sym.axis == 1 || throw(ArgumentError("Got axis = $(sym.axis). Conformal problems have horizontal dimension 1."))
    is_translation_invariant(p) || throw(ArgumentError("Translation1D is not a symmetry of this problem."))
    p isa DyachenkoConformalEuler ? check_conformal_fields(p, u, iszero(u.R[1])) : check_state(p, u)
    if p isa DyachenkoConformalEuler
        return (R = (im .* p.k) .* u.R, V = (im .* p.k) .* u.V)
    end
    return (y = (-im .* p.k) .* u.y, φ = (-im .* p.k) .* u.φ)
end

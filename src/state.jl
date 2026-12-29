# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    SurfaceState

Use the named tuple `(y = ..., φ = ...)` for normalized Fourier coefficients
of elevation in m and potential in m²/s, following
[Li, Hyman and Choi (2004)](@cite:Li2004). The two disjoint vectors have
the same type. The mean `y[1]` is real and the potential gauge fixes `φ[1] = 0`.

```jldoctest
julia> using ConformalWaterWaves

julia> conformal_state(ConformalEuler(points=16),0) isa SurfaceState
true
```
"""
const SurfaceState{A<:AbstractVector} = NamedTuple{(:y,:φ),Tuple{A,A}}
"""
    AnalyticState

Use the named tuple `(R = ..., V = ...)` for the dimensionless reciprocal map
derivative and complex velocity in m/s on nonpositive Fourier modes, following
[Zakharov, Dyachenko and Vasilyev (2002)](@cite:Zakharov2002). The two disjoint
vectors have the same type, with `R[1] = 1` and `V[1] = 0` in a state.

```jldoctest
julia> using ConformalWaterWaves

julia> conformal_state(DyachenkoConformalEuler(points=16),0) isa AnalyticState
true
```
"""
const AnalyticState{A<:AbstractVector} = NamedTuple{(:R,:V),Tuple{A,A}}

function check_conformal_fields(p::AbstractConformalProblem{T},u,tangent) where {T}
    analytic = p isa DyachenkoConformalEuler
    u isa (analytic ? AnalyticState : SurfaceState) ||
        throw(ArgumentError(analytic ? "Use (R=..., V=...) in this order." : "Use (y=..., φ=...) in this order."))
    x,v = values(u)
    Base.require_one_based_indexing(x,v)
    length(x) == length(v) == length(p.k) || throw(DimensionMismatch("Each field needs $(length(p.k)) modes."))
    eltype(x) === Complex{T} || throw(ArgumentError("Use two Complex{$T} vectors."))
    !Base.mightalias(x,v) && x !== v || throw(ArgumentError("The state arrays must be disjoint."))
    a,b = host_array(x),host_array(v)
    all(isfinite,a) && all(isfinite,b) || throw(ArgumentError("The state contains a nonfinite mode."))
    if analytic
        expected = tangent ? zero(T) : one(T)
        a[1] == expected && iszero(b[1]) ||
            throw(ArgumentError("Require R₀=$expected and V₀=0."))
    else
        isreal(a[1]) && iszero(b[1]) || throw(ArgumentError("Require real y₀ and φ₀=0."))
    end
    return u
end

check_state(p::AbstractConformalProblem,u) = check_conformal_fields(p,u,false)
check_tangent_state(p::AbstractConformalProblem,u) = check_conformal_fields(p,u,true)

function sampled_trace(v,α,::Type{T}) where {T}
    if v isa AbstractVector
        length(v) == length(α) || throw(DimensionMismatch("Supply one sample per grid point."))
        return T.(Array(v))
    end
    return T[v isa Real ? v : v(x) for x in α]
end

function mean_defect(p::FlatProblem,u,target,t)
    T = eltype(p.k)
    δ,Δ = real(u.y[1])-target,one(T)
    !p.nonlinear && return δ,Δ
    D = strip_depth(p,u)
    for j in 2:length(u.y)
        a² = 2abs2(u.y[j])
        δ += strip_qcoth(p.k[j],D)*a²
        Δ -= strip_qcsch(p.k[j],D)^2*a²
    end
    return δ,Δ
end

function set_physical_mean!(p,u,level,t,tol)
    T = eltype(p.k)
    target = checked_real(T,level,"mean level")
    d = p.domain.depth
    isfinite(d) && target <= -d && throw(DomainError(target,"Insufficient mean depth."))
    u.y[1] = target
    δ,Δ = mean_defect(p,u,target,t)
    atol = tol*max(abs(target),inv(p.k[2]))
    abs(δ) <= atol && return u
    if !isfinite(d) || !nonlinear_model(p)
        u.y[1] -= δ
        return u
    end
    # The physical branch ends where the derivative of the area vanishes.
    # A Newton step from above is safe for the convex flat-bed residual.
    lo,hi = -d,target
    if δ < 0
        # Across a corrugated bed the cross term can place the solution
        # above the target. Bracket it before taking any Newton step.
        lo = target
        width = max(abs(δ),atol)
        for _ in 1:precision(T)
            hi = target+width
            u.y[1] = hi
            δ,Δ = mean_defect(p,u,target,t)
            abs(δ) <= atol && Δ > 0 && return u
            δ >= 0 && break
            lo = hi
            width *= 2
        end
        δ >= 0 || throw(DomainError(target,"Cannot bracket the physical mean."))
    end
    for _ in 1:2precision(T)
        y = real(u.y[1])
        if Δ <= 0
            lo = y
        elseif δ > 0
            hi = y
        else
            lo = y
        end
        trial = Δ > 0 ? y-δ/Δ : lo
        u.y[1] = lo < trial < hi ? trial : (lo+hi)/2
        δ,Δ = mean_defect(p,u,target,t)
        Δ > 0 && abs(δ) <= atol && return u
    end
    throw(DomainError(target,"No regular positive-depth branch matches this mean."))
end

function pullback_graph!(p,u,y,φ,α,t,tol,maxiter,shift)
    T = eltype(p.k)
    η = copy(u.y)
    ψ = copy(u.φ)
    u.y[1] += shift
    target = similar(α)
    w = workspace(p)
    X = similar(α)
    for _ in 1:maxiter
        geometry!(p,u,T(t),w)
        # The mapped bed may contain modes above the surface cutoff.
        if iszero(rem(p.M,p.N))
            copyto!(X,@view(w.x[1:div(p.M,p.N):end]))
        else
            for j in eachindex(α)
                X[j] = α[j]+eval_half_series(w.x_modes,w.fft.k,α[j])
            end
        end
        for i in eachindex(X)
            target[i] = y isa AbstractVector ? eval_half_series(η,p.k,X[i]) : y isa Real ? y : y(X[i])
        end
        a = analyse_real(target,length(η))
        a[1] += shift
        err = maximum(abs,a-u.y)
        if err <= tol*max(inv(p.k[2]),maximum(abs,a))
            copyto!(u.y,a)
            for i in eachindex(X)
                target[i] = φ isa AbstractVector ? eval_half_series(ψ,p.k,X[i]) : φ isa Real ? φ : φ(X[i])
            end
            copyto!(u.φ,analyse_real(target,length(ψ)))
            u.φ[1] = 0
            return u
        end
        @. u.y = (u.y + 3a)/4
    end
    throw(ErrorException("Physical graph pullback failed to converge. Check slope, bandwidth and depth."))
end

"""
    conformal_state(p, y, φ=0; space=:labels, mean_level=nothing, t=0, tol, maxiter=100)
    conformal_state(p, state)

Construct normalized spectra from elevations in m and periodic potentials
in m²/s. Use samples or functions of the label for `:labels`, physical
abscissas for `:graph`, or the retained half-spectra for `:coefficients`.
With `:graph`, the specified mean translates the input graph vertically
before its coordinates are pulled back to the strip. The physical mean in m is an area divided by the period, following the strip
map of [Li, Hyman and Choi (2004)](@cite:Li2004). Conversion of named states
uses the deep variables of [Zakharov, Dyachenko and Vasilyev (2002)](@cite:Zakharov2002).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(points=17);

julia> u = conformal_state(p,x -> cos(x)/100; mean_level=0);

julia> length(u.y) == 9 && iszero(u.φ[1])
true
```
"""
function conformal_state(p::SurfaceProblem,y,φ=0;space=:labels,mean_level=nothing,t=0,tol=nothing,maxiter=100)
    T = eltype(p.k)
    tol = isnothing(tol) ? 64eps(T) : T(tol)
    isfinite(tol) && tol > 0 && maxiter > 0 || throw(ArgumentError("Use positive tolerance and iteration limit."))
    m = length(p.k)
    if space === :coefficients
        a = Complex{T}.(Array(y))
        b = φ isa Number && iszero(φ) ? zeros(Complex{T},m) : Complex{T}.(Array(φ))
        u = (y=a,φ=b)
        check_state(p,u)
    elseif space in (:labels,:graph)
        α = T[only(p.domain.lengths)*j/p.N for j in 0:p.N-1]
        a = analyse_real(sampled_trace(y,α,T),m)
        b = analyse_real(sampled_trace(φ,α,T),m)
        b[1] = 0
        u = (y=a,φ=b)
        if space === :graph && nonlinear_model(p)
            shift = isnothing(mean_level) ? zero(T) : T(mean_level) - real(a[1])
            pullback_graph!(p,u,y,φ,α,t,tol,maxiter,shift)
        end
    else
        throw(ArgumentError("Use :labels, :graph or :coefficients."))
    end
    isnothing(mean_level) || set_physical_mean!(p,u,mean_level,t,tol)
    check_state(p,u)
    check_conformal_regime(p,u;t)
    return u
end

function conformal_state(p::SurfaceProblem,u::SurfaceState;kwargs...)
    return conformal_state(p,u.y,u.φ;space=:coefficients,kwargs...)
end

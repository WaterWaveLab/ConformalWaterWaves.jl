# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Stage evaluations have no clock of their own. A host bridge uses bulk
# transfers only, leaving storage and time integration on the chosen backend.
struct ConformalRate{P,W,H}
    model::P
    workspace::W
    host::H
end

@inline function cpu_rate!(du,p::SurfaceProblem,u,t,w)
    surface_rate!(du,p,u,t,w,true)
    return nothing
end
@inline cpu_rate!(du,p::DyachenkoConformalEuler,u,t,w) = polynomial_rate!(du,p,u,w,true)

function (rate::ConformalRate)(du,u,t)
    if isnothing(rate.host)
        cpu_rate!(du,rate.model,u,t,rate.workspace)
    else
        x,f = rate.host
        map(copyto!,x,u)
        cpu_rate!(f,rate.model,x,t,rate.workspace)
        map(copyto!,du,f)
    end
    return nothing
end

function linear_part(p)
    rows = [linear_block(p,j) for j in eachindex(p.k)]
    return PairLinear(ntuple(i -> getindex.(rows,i),4)...)
end

# Preserve callback parameters and numerical choices independently of plans.
frozen_value(x) = x
frozen_value(x::AbstractArray) = deepcopy(x)
frozen_value(x::Ref) = (typeof(x),frozen_value(x[]))
frozen_value(x::Union{Tuple,NamedTuple}) = map(frozen_value,x)
frozen_value(x::Function) = (typeof(x),ntuple(i -> frozen_value(getfield(x,i)),fieldcount(typeof(x))))
function conformal_signature(p)
    vals = ntuple(i -> frozen_value(getfield(p,i)),fieldcount(typeof(p)))
    return (typeof(p),precision(eltype(p.k)),vals)
end

function energy_callback(p,w,host)
    closed_model(p) || return nothing
    if p isa DyachenkoConformalEuler
        flat = ConformalEuler(p.domain;padding=p.padding,regime_check=:off)
        scratch = workspace(flat)
        return u -> begin
            s = surface_modes_from_rv(p,u)
            a = physical_integrals(flat,s,zero(eltype(p.k));ws=scratch)
            a.kinetic_energy+a.potential_energy
        end
    end
    return u -> begin
        v = isnothing(host) ? u : map(copyto!,host[1],u)
        a = physical_integrals(p,v,zero(eltype(p.k));ws=w)
        a.kinetic_energy+a.potential_energy
    end
end

"""
    time_problem(p, [u]; t=0, regime_check=p.regime_check)

Build the coupled Fourier evolution for a state at time `t` in s.
Omit the state to prepare a CPU problem at rest. Each call owns its
transforms and stage storage. The linear rotation
uses the finite-depth operator of [Li, Hyman and Choi (2004)](@cite:Li2004).
A pressure noise amplitude is divided by density before integration.

```jldoctest
julia> using ConformalWaterWaves, WaveTimeSteppers

julia> p = ConformalEuler(points=16);

julia> time_problem(p,conformal_state(p,0)).linear isa PairLinear
true
```
"""
function time_problem(p::AbstractConformalProblem{T},u;t=0,regime_check=p.regime_check) where {T}
    check_conformal_regime(p,u;t,regime_check)
    w = workspace(p)
    host = if first(values(u)) isa Vector
        nothing
    else
        x = map(a -> Vector{Complex{T}}(undef,length(a)),u)
        (x,map(similar,x))
    end
    N! = ConformalRate(p,w,host)
    noise = has_noise(p) ? WhiteNoise(zero(T),-p.noise ./ p.domain.density) : nothing
    return SemilinearProblem(N!,linear_part(p);
        energy=energy_callback(p,w,host),noise,model=conformal_signature(p))
end

function time_problem(p::AbstractConformalProblem{T};t=0,regime_check=p.regime_check) where {T}
    x = zeros(Complex{T},length(p.k))
    state = if p isa DyachenkoConformalEuler
        x[1] = 1
        (R=x,V=zero(x))
    else
        (y=x,φ=zero(x))
    end
    return time_problem(p,state;t,regime_check)
end

function conformal_method(p)
    if !(p isa VariableBedConformalEuler) && closed_model(p)
        return LawsonVerner(8)
    end
    return ETDRK43()
end

function check_stepper(p,method)
    if method isa Relaxation && !closed_model(p)
        throw(ArgumentError("Energy relaxation requires a closed, autonomous, lossless system."))
    end
    if has_noise(p) && method isa GeneralizedLawson
        throw(ArgumentError("Use a one-step method for white pressure noise."))
    end
end

"""
    TimeStepper(p::AbstractConformalProblem, u; method=nothing, start_time=0, kwargs...)

Prepare a reusable time stepper. Times are in s. Conservative flat beds
use the integrating factor of [Lawson (1967)](@cite:Lawson1967) and the
eighth-order pair of [Verner (1978)](@cite:Verner1978). Other models use
the exponential formula of [Cox and Matthews (2002)](@cite:Cox2002).

```jldoctest
julia> using ConformalWaterWaves, WaveTimeSteppers

julia> p = ConformalEuler(points=16); u = conformal_state(p,0);

julia> s = TimeStepper(p,u); step!(u,s,0.125);

julia> current_time(s)
0.125
```
"""
function TimeStepper(p::AbstractConformalProblem,u;method=nothing,start_time=0,
                     regime_check=p.regime_check,kwargs...)
    method = something(method,conformal_method(p))
    check_stepper(p,method)
    tp = time_problem(p,u;t=start_time,regime_check)
    return WaveTimeSteppers.TimeStepper(tp,u;method,start_time,kwargs...)
end

@inline function default_conformal_rtol(::Type{T}) where {T <: AbstractFloat}
    if eps(T) < eps(Float64)
        return cbrt(eps(T))
    elseif eps(T) > eps(Float64)
        return max(T(1) / 10^5, 64 * eps(T))
    else
        return T(1) / 10^6
    end
end

"""
    evolve!(u, p, span; method=nothing, regime_check=p.regime_check, kwargs...)

Advance the two arrays in place and return the evolution record. Give a
duration or pair of times in s, or a saved restart. White pressure noise
requires a positive fixed step. Conservative flat beds use the pair of
[Verner (1978)](@cite:Verner1978) with the transformation of
[Lawson (1967)](@cite:Lawson1967). The other models use the exponential
stages of [Cox and Matthews (2002)](@cite:Cox2002). For a spatially uniform
initial state, the default absolute tolerances use the fundamental length
and gravity-wave potential scales in place of zero modal amplitudes.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(points=16); u = conformal_state(p,0);

julia> evolve!(u,p,0.25; step=0.125).time
0.25
```
"""
function evolve!(u,p::AbstractConformalProblem{T},span;regime_check=p.regime_check,method=nothing,kwargs...) where {T}
    restart = span isa EvolutionRestart
    t = restart ? span.time.t : span isa Tuple ? first(span) : get(kwargs,:start_time,0)
    restart || (method = something(method,conformal_method(p)))
    check_stepper(p,isnothing(method) && restart ? span.method : method)
    # Resume the accepted evolution without treating its final spectrum as new initial data.
    tp = time_problem(p,u;t,regime_check=restart ? :off : regime_check)
    use_default_rtol = !restart && isnothing(get(kwargs,:step,nothing)) && isnothing(get(kwargs,:rtol,nothing))
    rtol_default = default_conformal_rtol(T)
    if !restart && isnothing(get(kwargs,:step,nothing)) && isnothing(get(kwargs,:atol,nothing)) &&
            all(a -> all(iszero,@view(host_array(a)[2:end])),values(u))
        ℓ = inv(p.k[2])
        c = sqrt(p.domain.gravity*ℓ)
        r = T(something(get(kwargs,:rtol,nothing),rtol_default))/100
        floors = p isa DyachenkoConformalEuler ? (r,r*c) : (r*ℓ,r*ℓ*c)
        if use_default_rtol
            result = WaveTimeSteppers.evolve!(u,tp,span;method,rtol=rtol_default,kwargs...,atol=floors)
        else
            result = WaveTimeSteppers.evolve!(u,tp,span;method,kwargs...,atol=floors)
        end
    elseif isnothing(method)
        result = WaveTimeSteppers.evolve!(u,tp,span;kwargs...)
    elseif use_default_rtol
        result = WaveTimeSteppers.evolve!(u,tp,span;method,rtol=rtol_default,kwargs...)
    else
        result = WaveTimeSteppers.evolve!(u,tp,span;method,kwargs...)
    end
    # White pressure can deliberately populate the highest modes. Always
    # check geometry, including at an interrupted endpoint.
    check_conformal_regime(p,u;t=result.time,regime_check=has_noise(p) ? :off : regime_check)
    return result
end

"""
    reverse_flow!(u, p)

Reverse the potential in m²/s or analytic velocity in m/s in place,
leaving the geometry fixed. The analytic velocity convention follows
[Zakharov, Dyachenko and Vasilyev (2002)](@cite:Zakharov2002).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(points=16); u = conformal_state(p,0,x -> sin(x));

julia> reverse_flow!(u,p).φ[2] ≈ 0.5im
true
```
"""
function reverse_flow!(u,p::AbstractConformalProblem)
    capabilities(p).time_reversible || throw(ArgumentError("Time reversal requires a reversible model."))
    check_state(p,u)
    v = last(values(u))
    v .*= -1
    return u
end

"""
    time_reversal_check(u, p, duration; kwargs...)

Run forward twice for the same positive duration in s, reversing the
flow between runs and once more at the end. Return the largest coefficient
error divided by the larger of the initial field magnitude and one in
its physical units. The initial state is unchanged. The reversal follows
the potential equations of [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(points=16); u = conformal_state(p,0);

julia> time_reversal_check(u,p,0.1; step=0.05)
0.0
```
"""
function time_reversal_check(u,p::AbstractConformalProblem{T},duration;kwargs...) where {T}
    duration > 0 || throw(ArgumentError("Give a positive duration."))
    capabilities(p).time_reversible || throw(ArgumentError("Time reversal requires a reversible model."))
    v = map(copy,u)
    for _ in 1:2
        evolve!(v,p,duration;kwargs...)
        reverse_flow!(v,p)
    end
    return maximum(maximum(abs,y-x)/max(one(T),maximum(abs,x)) for (x,y) in zip(values(u),values(v)))
end

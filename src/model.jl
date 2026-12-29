# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

import WaterWaveBase: domain, bathymetry, surface_representation, capabilities,
    volume, excess_volume, kinetic_energy, potential_energy, energy, momentum,
    conserved_quantities, diagnostics, evolve!, reverse_flow!, time_reversal_check
using WaterWaveBase: AbstractWaveProblem, PeriodicBoxDomain, ParametricSurface,
    SolverCapabilities, RegimeValidityError, spectral_tail_ratio, wave_regime
import WaveTimeSteppers
using WaveTimeSteppers: ETDRK43, LawsonVerner, GeneralizedLawson, Relaxation,
    PairLinear, SemilinearProblem, WhiteNoise, EvolutionRestart
import WaveTimeSteppers: TimeStepper

"""
    AbstractConformalProblem

Describe one periodic water surface in a vertical section, with lengths in m
and time in s. The strip coordinates follow [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves

julia> ConformalEuler() isa AbstractConformalProblem
true
```
"""
abstract type AbstractConformalProblem{T<:AbstractFloat} <: AbstractWaveProblem{1,T} end

"""
    ConformalEuler(dom; tension=0, current=0, vorticity=0, nonlinear=true, padding=2,
                   pressure=nothing, pressure_space=:modes, project_invariants=false,
                   regime_check=:strict, kwargs...)
    ConformalEuler(; length=2π, points=128, depth=Inf, gravity=1, density=1, kwargs...)

Evolve gravity and capillary waves over a flat bed by the strip equations of
[Li, Hyman and Choi (2004)](@cite:Li2004). Supply depth in m, tension in N/m,
current in m/s and gravity in m/s². The periodic potential excludes the uniform
current. The keyword `vorticity` is the shear Ω in s⁻¹
of `U(z) = current + Ωz`, so the scalar curl is −Ω, following
[Choi (2009)](@cite:Choi2009a), equations (2.1) and (2.17) to (2.23).

The default `nonlinear = true` evolves the full strip equations. Set
`nonlinear = false` to linearize about the flat surface. Supply pressure
in Pa. The default `pressure_space = :modes` reads normalized Fourier
coefficients `pressure(k, t)` at positive wavenumbers. Choose
`pressure_space = :physical` to evaluate `pressure(x, t)` at physical
surface abscissae on the padded grid, or `:labels` to sample at fixed
conformal labels instead.

Supply damping rates in s⁻¹ and white pressure amplitudes in Pa √s.
A positive `filter_strength` sets
the attenuation exponent per second. Above `k_hi` the additional damping
is `nu_hi ((k − k_hi)/(k_max − k_hi))^p_hi`. With `project_invariants=true` the
solver truncates Cartesian velocity before forming products and projects
the unforced rate onto the common tangent space of area, momentum and
energy. Use this option for long runs with steep, irrotational waves.

```jldoctest
julia> using ConformalWaterWaves

julia> length(ConformalEuler(points=32, depth=2).k)
16
```
"""
struct ConformalEuler{T,FP} <: AbstractConformalProblem{T}
    domain::PeriodicBoxDomain{1,T}
    k::Vector{T}
    N::Int
    M::Int
    padding::Int
    tension::T
    current::T
    vorticity::T
    nonlinear::Bool
    damping::Vector{T}
    filter_rate::Vector{T}
    has_filter::Bool
    pressure::FP
    pressure_space::Symbol
    noise::Vector{T}
    project_invariants::Bool
    regime_check::Symbol
end

"""
    VariableBedConformalEuler(dom, bed; bed_x=nothing, moving=false,
        bed_t=nothing, bed_xt=nothing, bed_tt=nothing, gauge=:mean, kwargs...)

Specify positive periodic bed depth in m by `bed(x)` or `bed(x,t)`.
A moving bottom requires its partial time derivative in m/s at fixed x.
Supply spatial derivatives for best accuracy. The mean gauge fixes the mean
displacement. The anchor gauge fixes the seam between the last and first
labels. The geometric construction follows [Viotti, Dutykh and Dias (2014)](@cite:Viotti2014)
and the moving boundary condition follows [Ruban (2005)](@cite:Ruban2005).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = VariableBedConformalEuler(PeriodicBoxDomain(2π,32; depth=1), x -> 1 + cos(x)/8);

julia> bathymetry(p,0)
1.125
```
"""
struct VariableBedConformalEuler{T,FB,FBX,FBT,FBXT,FBTT,FP} <: AbstractConformalProblem{T}
    domain::PeriodicBoxDomain{1,T}
    k::Vector{T}
    N::Int
    M::Int
    padding::Int
    K_bed::Int
    k_bed::Vector{T}
    bed::FB
    bed_x::FBX
    bed_t::FBT
    bed_xt::FBXT
    bed_tt::FBTT
    moving::Bool
    tension::T
    current::T
    gauge::Symbol
    damping::Vector{T}
    filter_rate::Vector{T}
    has_filter::Bool
    pressure::FP
    pressure_space::Symbol
    bed_rtol::T
    bed_atol::T
    bed_maxiter::Int
    regime_check::Symbol
end

"""
    DyachenkoConformalEuler(dom; excess_volume_target=0, padding=2, kwargs...)

Use the deep gravity equations of [Zakharov, Dyachenko and Vasilyev (2002)](@cite:Zakharov2002).
The reciprocal derivative is dimensionless and the complex velocity has units
m/s. The signed excess area in m² fixes the missing vertical translation.
Set `excess_volume_target = L * mean_level` on this model to retain a given
mean. Neither the analytic modes nor the mean of the input overrides it.

```jldoctest
julia> using ConformalWaterWaves

julia> DyachenkoConformalEuler(points=33).N
33
```
"""
struct DyachenkoConformalEuler{T} <: AbstractConformalProblem{T}
    domain::PeriodicBoxDomain{1,T}
    k::Vector{T}
    N::Int
    M::Int
    padding::Int
    excess_volume_target::T
    filter_rate::Vector{T}
    has_filter::Bool
    regime_check::Symbol
end

"""
    FaradayConformalEuler(dom; amplitude=0, frequency=1, phase=0, gravity_law=nothing, kwargs...)

Use effective gravity `g₀ + amplitude*cos(frequency*t + phase)` in m/s²
or supply the full law `gravity_law(t)`. Time is in s and angular frequency
in rad/s. The accelerating frame follows [Benjamin and Ursell (1954)](@cite:Benjamin1954a).

```jldoctest
julia> using ConformalWaterWaves

julia> FaradayConformalEuler(amplitude=0.1, frequency=2).forcing_frequency
2.0
```
"""
struct FaradayConformalEuler{T,FG,FL} <: AbstractConformalProblem{T}
    domain::PeriodicBoxDomain{1,T}
    k::Vector{T}
    N::Int
    M::Int
    padding::Int
    gravity_law::FG
    loss_law::FL
    forcing_amplitude::T
    forcing_frequency::T
    forcing_phase::T
    tension::T
    nonlinear::Bool
    damping::Vector{T}
    filter_rate::Vector{T}
    has_filter::Bool
    regime_check::Symbol
end

"""
    ElectrohydrodynamicConformalEuler(dom; electric_field=nothing, permittivity=1,
        chi=nothing, electric_bond=nothing, tension=0, kwargs...)

Model a perfect conductor below an unbounded dielectric as in
[Yang (2020)](@cite:Yang2020) and [Hunt and Dutykh (2021)](@cite:Hunt2020).
Give `electric_field` in V/m and `permittivity` in F/m or supply
`chi = ε_d E²/ρ` in m²/s². In gravitational units based on length ℓ,
the dimensionless electric Bond number is `Bₑ = χ/(gℓ)`. Use
`electric_bond = Bₑ` in those nondimensional equations. This keyword
defaults to `nothing` and aliases `chi` without rescaling. Give at most
one of the three inputs. The field vanishes when all three are omitted.

For positive surface tension σ the continuous threshold is
`E_c = (4 ρ g σ / ε_d²)^(1/4)`. Calling [`critical_electric_field`](@ref)
with just `p` minimizes over the retained nonzero wavenumbers, so its
result can be higher.

```jldoctest
julia> using ConformalWaterWaves

julia> ElectrohydrodynamicConformalEuler(electric_field=2, permittivity=0.5).chi
2.0
```
"""
struct ElectrohydrodynamicConformalEuler{T} <: AbstractConformalProblem{T}
    domain::PeriodicBoxDomain{1,T}
    k::Vector{T}
    N::Int
    M::Int
    padding::Int
    tension::T
    electric_field::T
    permittivity::T
    chi::T
    nonlinear::Bool
    damping::Vector{T}
    filter_rate::Vector{T}
    has_filter::Bool
    weld_rtol::T
    weld_atol::T
    weld_maxiter::Int
    regime_check::Symbol
end

const SurfaceProblem = Union{ConformalEuler,VariableBedConformalEuler,FaradayConformalEuler,
                             ElectrohydrodynamicConformalEuler}
const LoadedProblem = Union{ConformalEuler,VariableBedConformalEuler}
const FlatProblem = Union{ConformalEuler,FaradayConformalEuler,ElectrohydrodynamicConformalEuler}

function checked_real(::Type{T},x,name,lower=-Inf) where {T}
    v = T(x)
    isfinite(v) && v >= lower || throw(ArgumentError("Invalid $name = $x."))
    return v
end

function grid_parameters(dom::PeriodicBoxDomain{1,T},padding,mode,K_bed=0) where {T}
    N = only(dom.sizes)
    N >= 3 || throw(ArgumentError("Use at least three points."))
    padding isa Integer && padding >= 2 || throw(ArgumentError("Use integer padding of at least two."))
    mode in (:strict,:warn,:off) || throw(ArgumentError("Use :strict, :warn or :off for regime_check."))
    k = T[(2T(π)/only(dom.lengths))*n for n in 0:fld(N-1,2)]
    all(isfinite,k) && k[2] > 0 || throw(ArgumentError("The Fourier grid exceeds the working range."))
    M = enough_points(T, max(Base.checked_mul(Int(padding),N),4K_bed+1))
    return dom,k,N,M,Int(padding)
end

function boundary_controls(T,rtol,atol,n)
    r,a = checked_real(T,rtol,"relative tolerance",0),checked_real(T,atol,"absolute tolerance",0)
    (r > 0 || a > 0) && n isa Integer && n > 0 || throw(ArgumentError("Use positive accuracy and iteration limits."))
    return r,a,Int(n)
end

function ConformalEuler(dom::PeriodicBoxDomain{1,T}; tension=0,current=0,vorticity=0,
        nonlinear::Bool=true,padding=2,pressure=nothing,pressure_space=:modes,
        noise=nothing,sigma=0,k_force=(1,1),project_invariants::Bool=false,
        regime_check=:strict,kwargs...) where {T}
    grid = grid_parameters(dom,padding,regime_check)
    k = grid[2]
    γ,filter,on = forcing_parameters(k;kwargs...)
    amplitudes = noise_amplitudes(k,noise,sigma,k_force)
    check_pressure_space(pressure_space)
    vort = checked_real(T,vorticity,"vorticity")
    project_invariants && !iszero(vort) && throw(ArgumentError("The invariant projection requires zero shear."))
    return ConformalEuler(grid...,checked_real(T,tension,"tension",0),checked_real(T,current,"current"),
        vort,nonlinear,γ,filter,on,pressure,pressure_space,amplitudes,project_invariants,regime_check)
end

@inline shear_rate(p::ConformalEuler) = p.vorticity
@inline shear_rate(p::AbstractConformalProblem{T}) where {T} = zero(T)

function VariableBedConformalEuler(dom::PeriodicBoxDomain{1,T},bed; bed_x=nothing,bed_t=nothing,
        bed_xt=nothing,bed_tt=nothing,moving::Bool=false,gauge=:mean,K_bed=fld(only(dom.sizes)-1,2),
        padding=2,tension=0,current=0,pressure=nothing,pressure_space=:modes,bed_rtol=8eps(T),
        bed_atol=zero(T),bed_maxiter=50,regime_check=:strict,kwargs...) where {T}
    isfinite(dom.depth) || throw(ArgumentError("A bed needs a finite reference depth."))
    gauge in (:mean,:anchor) || throw(ArgumentError("The bed gauge must be :mean or :anchor."))
    moving && isnothing(bed_t) && throw(ArgumentError("Supply bed_t(x,t) at fixed horizontal position."))
    K_bed isa Integer && K_bed >= 1 || throw(ArgumentError("Use a positive bed bandwidth."))
    grid = grid_parameters(dom,padding,regime_check,Int(K_bed))
    check_pressure_space(pressure_space)
    controls = boundary_controls(T,bed_rtol,bed_atol,bed_maxiter)
    return VariableBedConformalEuler(grid...,Int(K_bed),T[grid[2][2]*j for j in 0:K_bed],bed,bed_x,bed_t,bed_xt,bed_tt,moving,
        checked_real(T,tension,"tension",0),checked_real(T,current,"current"),gauge,
        forcing_parameters(grid[2];kwargs...)...,pressure,pressure_space,controls...,regime_check)
end

function DyachenkoConformalEuler(dom::PeriodicBoxDomain{1,T}; excess_volume_target=0,padding=2,
        filter_strength=0,filter_cutoff=3//5,filter_order=15,regime_check=:strict) where {T}
    isinf(dom.depth) || throw(ArgumentError("Use ConformalEuler for finite water depth."))
    grid = grid_parameters(dom,padding,regime_check)
    filter,on = spectral_filter(grid[2],filter_strength,filter_cutoff,filter_order)
    return DyachenkoConformalEuler(grid...,checked_real(T,excess_volume_target,"excess area"),filter,on,regime_check)
end

function FaradayConformalEuler(dom::PeriodicBoxDomain{1,T}; amplitude=0,frequency=1,phase=0,
        gravity_law=nothing,tension=0,nonlinear::Bool=true,padding=2,regime_check=:strict,kwargs...) where {T}
    grid = grid_parameters(dom,padding,regime_check)
    return FaradayConformalEuler(grid...,gravity_law,loss_parameters(grid[2];kwargs...),checked_real(T,amplitude,"amplitude"),
        checked_real(T,frequency,"frequency",0),checked_real(T,phase,"phase"),
        checked_real(T,tension,"tension",0),nonlinear,forcing_parameters(grid[2];kwargs...)...,regime_check)
end

function ElectrohydrodynamicConformalEuler(dom::PeriodicBoxDomain{1,T}; electric_field=nothing,
        permittivity=1,chi=nothing,electric_bond=nothing,tension=0,nonlinear::Bool=true,padding=2,
        weld_rtol=64eps(T),weld_atol=zero(T),weld_maxiter=40,regime_check=:strict,kwargs...) where {T}
    grid = grid_parameters(dom,padding,regime_check)
    count(!isnothing,(chi,electric_bond,electric_field)) <= 1 ||
        throw(ArgumentError("Give one of electric_field, chi or electric_bond."))
    ε = checked_real(T,permittivity,"permittivity",0)
    ε > 0 || throw(ArgumentError("Permittivity must be positive."))
    ratio = checked_real(T,something(chi,electric_bond,zero(T)),"chi",0)
    E = isnothing(electric_field) ? sqrt(ratio*dom.density/ε) : checked_real(T,electric_field,"electric field")
    isfinite(E) || throw(ArgumentError("The electric field exceeds the working range."))
    isnothing(electric_field) || (ratio = checked_real(T,ε*E^2/dom.density,"chi",0))
    controls = boundary_controls(T,weld_rtol,weld_atol,weld_maxiter)
    return ElectrohydrodynamicConformalEuler(grid...,checked_real(T,tension,"tension",0),E,ε,ratio,
        nonlinear,forcing_parameters(grid[2];kwargs...)...,controls...,regime_check)
end

for P in (:ConformalEuler,:DyachenkoConformalEuler,:FaradayConformalEuler,:ElectrohydrodynamicConformalEuler)
    @eval function $P(;length=2π,points=128,depth=Inf,gravity=1,density=1,kwargs...)
        dom = PeriodicBoxDomain(length,points;depth,gravity,density)
        return $P(dom;kwargs...)
    end
end
VariableBedConformalEuler(bed;length=2π,points=128,depth=1,gravity=1,density=1,kwargs...) =
    VariableBedConformalEuler(PeriodicBoxDomain(length,points;depth,gravity,density),bed;kwargs...)
VariableBedConformalEuler(dom::PeriodicBoxDomain;bed,kwargs...) = VariableBedConformalEuler(dom,bed;kwargs...)
VariableBedConformalEuler(;bed,kwargs...) = VariableBedConformalEuler(bed;kwargs...)

@inline model_current(p::AbstractConformalProblem{T}) where {T} = zero(T)
@inline model_current(p::LoadedProblem) = p.current
@inline model_tension(p::SurfaceProblem) = p.tension
@inline model_tension(p::DyachenkoConformalEuler{T}) where {T} = zero(T)
@inline nonlinear_model(p) = true
@inline nonlinear_model(p::FlatProblem) = p.nonlinear
@inline electric_ratio(p::AbstractConformalProblem{T}) where {T} = zero(T)
@inline electric_ratio(p::ElectrohydrodynamicConformalEuler) = p.chi
@inline has_noise(p) = false
@inline has_noise(p::ConformalEuler) = any(!iszero,p.noise)
@inline has_pressure(p) = p isa LoadedProblem && !isnothing(p.pressure)
@inline moving_bed(p) = p isa VariableBedConformalEuler && p.moving
@inline has_losses(p) = p.has_filter || (!(p isa DyachenkoConformalEuler) && any(!iszero,p.damping))
@inline driven_gravity(p) = p isa FaradayConformalEuler && (!isnothing(p.gravity_law) || !iszero(p.forcing_amplitude))
@inline closed_model(p) = !(moving_bed(p) || has_pressure(p) || driven_gravity(p) || has_noise(p) || has_losses(p))

function Base.show(io::IO,p::AbstractConformalProblem)
    print(io,nameof(typeof(p)),"(",p.N," points, L = ",only(p.domain.lengths),
        " m, depth = ",p.domain.depth," m, ",nonlinear_model(p) ? "nonlinear" : "linear",")")
end

"""
    domain(p::AbstractConformalProblem)

Return the periodic box, including its length and reference depth in m.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> domain(ConformalEuler()).sizes
(128,)
```
"""
domain(p::AbstractConformalProblem) = p.domain

"""
    surface_representation(p::AbstractConformalProblem)

Follow the surface in label order, retaining both coordinates in m through an overhang.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> surface_representation(ConformalEuler()) isa ParametricSurface
true
```
"""
surface_representation(::AbstractConformalProblem) = ParametricSurface()

"""
    bathymetry(p::AbstractConformalProblem, [x, [t]])

Return positive still-water depth in m. A moving bed uses time in s.
Omit the position to sample a variable bed on the physical grid.
The variable map uses [Wilkening and Zhao (2023)](@cite:Wilkening2023).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> bathymetry(ConformalEuler(depth=2),0)
2.0
```
"""
bathymetry(p::AbstractConformalProblem; t=0) = p.domain.depth
bathymetry(p::AbstractConformalProblem,x::Real; t=0) = p.domain.depth
bathymetry(p::AbstractConformalProblem,x::Real,t::Real) = bathymetry(p,x;t)
function bathymetry(p::VariableBedConformalEuler{T},x::Real;t=0) where {T}
    d = T(p.moving ? p.bed(T(x),T(t)) : p.bed(T(x)))
    isfinite(d) && d > 0 || throw(DomainError(d,"Bed depth must be positive and finite."))
    return d
end
bathymetry(p::VariableBedConformalEuler;t=0) =
    [bathymetry(p,j*only(p.domain.lengths)/p.N;t) for j in 0:p.N-1]

"""
    capabilities(p::AbstractConformalProblem)

Report the geometry, arithmetic and conservative symmetries of this configuration.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> capabilities(ConformalEuler()).overturning
true
```
"""
function capabilities(p::AbstractConformalProblem)
    variable = p isa VariableBedConformalEuler
    closed = closed_model(p)
    return SolverCapabilities(horizontal_dimension=1,domain_type=PeriodicBoxDomain,
        surface=ParametricSurface(),variable_bed=variable,moving_bed=moving_bed(p),
        overturning=nonlinear_model(p),surface_tension=!iszero(model_tension(p)),
        arbitrary_precision=true,gpu_capable=false,time_reversible=closed && iszero(model_current(p)) && iszero(shear_rate(p)),
        conserves_energy=closed,conserves_momentum=!variable && !has_pressure(p) && !has_noise(p) && !has_losses(p),
        well_balanced=!moving_bed(p) && !has_pressure(p) && !has_noise(p) && iszero(model_current(p)),
        discrete_reciprocity=false,differentiable=false)
end

"""
    dispersion_frequency(p, k; direction = 1)
    dispersion_frequency(p)

Return the angular frequency ω in rad/s at signed wavenumber `k` in rad/m.
For positive `k`, the default `direction = 1` selects the rightward branch
and `direction = -1` the leftward branch relative to the surface current.
The signed wavenumber enters the current shift `U k`. Omit `k` to evaluate
the default branch at every retained mode. The Faraday reference uses
the unmodulated gravity.

The electric stress follows [Yang (2020)](@cite:Yang2020). At a nonzero
wavenumber with `q = abs(k)`, the threshold is `χ_c = g/q + σ q/ρ`.
For `χ > χ_c` the default branch is complex and unstable with `imag(ω) > 0`.
The opposite branch decays.

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> dispersion_frequency(ConformalEuler(),1)
1.0
```
"""
function dispersion_frequency(p::AbstractConformalProblem{T},k::Real; direction=1) where {T}
    direction in (-1,1) || throw(ArgumentError("Use direction +1 or −1."))
    p isa VariableBedConformalEuler && throw(ArgumentError("Variable depth couples Fourier modes."))
    q = abs(T(k))
    d = p.domain
    a = d.gravity + model_tension(p)*q^2/d.density - electric_ratio(p)*q
    shift = shear_rate(p)*sign(T(k))*strip_tanh(q,d.depth)/2
    restoring = q*strip_tanh(q,d.depth)*a
    doppler = model_current(p)*T(k)
    if restoring < 0
        return doppler + direction*sqrt(complex(restoring))
    end
    # The high-shear roots can differ by many orders of magnitude.
    # Compute the larger magnitude first and use the product for its partner.
    large = -shift - copysign(hypot(shift,sqrt(restoring)),shift)
    iszero(large) && return doppler
    return doppler + (signbit(large) == (direction < 0) ? large : -restoring/large)
end
dispersion_frequency(p::AbstractConformalProblem) = dispersion_frequency.(Ref(p),p.k)

"""
    critical_electric_field(p::ElectrohydrodynamicConformalEuler, [k])

Return the field in V/m for neutral stability at a nonzero mode in rad/m.
Omit the mode to minimize over the retained nonzero frequencies.
The threshold follows from the stress in [Yang (2020)](@cite:Yang2020).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> critical_electric_field(ElectrohydrodynamicConformalEuler(),1)
1.0
```
"""
function critical_electric_field(p::ElectrohydrodynamicConformalEuler{T},k::Real) where {T}
    q = abs(T(k))
    isfinite(q) && q > 0 || throw(DomainError(k,"Use a finite nonzero wavenumber."))
    return sqrt((p.domain.density*p.domain.gravity/q+p.tension*q)/p.permittivity)
end
critical_electric_field(p::ElectrohydrodynamicConformalEuler) =
    minimum(k -> critical_electric_field(p,k),@view p.k[2:end])

"""
    faraday_floquet(p::FaradayConformalEuler, k; period, steps=512)

Integrate both fundamental solutions for a linear mode over one forcing
period in s. Return the monodromy matrix, multipliers and largest growth
rate in s⁻¹. Give the period explicitly for a custom law. Off-grid modes
use the continuous loss law. A nonuniform table of rates requires a grid mode.
The modal equation follows [Benjamin and Ursell (1954)](@cite:Benjamin1954a)
and uses the time formula of [Cox and Matthews (2002)](@cite:Cox2002).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> r = faraday_floquet(FaradayConformalEuler(),1; steps=32);

julia> abs(r.growth_rate) < 1e-10
true
```
"""
function faraday_floquet(p::FaradayConformalEuler{T},k::Real;period=nothing,steps=512) where {T}
    if isnothing(period)
        isnothing(p.gravity_law) && p.forcing_frequency > 0 ||
            throw(ArgumentError("Supply the period of the gravity law."))
        period = 2T(π)/p.forcing_frequency
    end
    τ = T(period)
    steps isa Integer && steps > 0 && isfinite(τ) && τ > 0 || throw(ArgumentError("Use positive steps and period."))
    q = abs(T(k))
    q > 0 && isfinite(q) || throw(DomainError(k,"Use a finite nonzero wavenumber."))
    γ = modal_loss_at(p,q)
    G = q*strip_tanh(q,p.domain.depth)
    A = p.domain.gravity + p.tension*q^2/p.domain.density
    L = PairLinear(-γ,G,-A,-γ)
    function modulation!(du,u,t)
        fill!(du.y,zero(T))
        δg = gravity_at(p,t)-p.domain.gravity
        @. du.φ = -δg*u.y
        return nothing
    end
    u = (y=T[1,0],φ=T[0,1])
    prob = SemilinearProblem(modulation!,L)
    WaveTimeSteppers.evolve!(u,prob,τ;step=τ/steps,method=ETDRK43())
    M = [u.y[1] u.y[2]; u.φ[1] u.φ[2]]
    h = (M[1,1]+M[2,2])/2
    Δ = sqrt(complex(((M[1,1]-M[2,2])/2)^2 + M[1,2]*M[2,1]))
    μ = (h+Δ,h-Δ)
    return (period=τ,monodromy=M,multipliers=μ,growth_rate=log(maximum(abs,μ))/τ)
end

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Flux is positive out of the upper boundary. At the bed the exterior
# normal is reversed. The potential excludes the uniform current.
@inline arc_excess(a,b) = a >= 0 ? b*b/(hypot(a,b)+a) : hypot(a,b)-a

function physical_integrals(p::SurfaceProblem,u,t;ws=nothing)
    T = eltype(p.k)
    ρ,g,L = p.domain.density,gravity_at(p,t),only(p.domain.lengths)
    τ,χ,U,Ω = p.tension,electric_ratio(p),model_current(p),shear_rate(p)
    v = host_state(u)
    if !nonlinear_model(p)
        y₀ = real(v.y[1])
        ke,pe,imp = zero(T),ρ*g*y₀^2/2,ρ*Ω*y₀^2/2
        for j in 2:length(p.k)
            y,φ,k = v.y[j],v.φ[j],p.k[j]
            ke += ρ*k*strip_tanh(k,p.domain.depth)*abs2(φ)
            pe += (ρ*(g-χ*k)+τ*k^2)*abs2(y)
            imp += ρ*(2real(conj(y)*im*k*φ)+Ω*abs2(y))
        end
        return (volume=L*(p.domain.depth+y₀),excess_volume=L*y₀,
                kinetic_energy=L*(ke+U*imp+ρ*U^2*y₀/2),potential_energy=L*pe,
                momentum=L*(imp+ρ*U*y₀))
    end
    w = isnothing(ws) ? workspace(p) : ws
    D,_ = geometry!(p,v,t,w)
    variable = p isa VariableBedConformalEuler
    if variable
        for j in eachindex(w.modes)
            k = w.fft.k[j]
            φ = j <= length(p.k) ? v.φ[j] : zero(Complex{T})
            f = j <= length(w.bed.f) ? w.bed.f[j]-U*im*k*w.h_modes[j] : zero(φ)
            w.modes[j] = strip_sech(k,D)*φ-(j == 1 ? D : strip_tanh(k,D)/k)*f
        end
        synth_real!(w.tmp,w.fft,w.modes)
    end
    excess = bed = ke = pe = imp = zero(T)
    @inbounds for i in eachindex(w.y)
        y,A,B = w.y[i],w.A[i],w.B[i]
        excess += y*A
        imp += y*w.P[i]+Ω*y*y*A/2
        ke += w.φ[i]*w.G[i]/2 + Ω*y^2*w.P[i]/2 + Ω^2*y^3*A/6
        pe += ρ*g*y*y*A/2+τ*arc_excess(A,B)
        if variable
            bed += w.h[i]*w.A_b[i]
            ke -= w.tmp[i]*(w.f[i]+U*w.B_b[i])/2
            imp += w.tmp[i]*w.B_b[i]
        end
    end
    if p isa ElectrohydrodynamicConformalEuler && !iszero(χ)
        weld = solve_weld!(p,v,w)
        pe -= ρ*χ*(p.M*weld.y_upper_mean-excess)/2
    end
    scale = L/p.M
    area = variable ? scale*(bed+excess) : L*p.domain.depth+scale*excess
    return (volume=area,excess_volume=scale*excess,
            kinetic_energy=ρ*scale*(ke+U*imp+U^2*excess/2),potential_energy=scale*pe,
            momentum=ρ*scale*(imp+U*excess))
end

function physical_integrals(p::DyachenkoConformalEuler,u,t;ws=nothing)
    model = ConformalEuler(p.domain;padding=p.padding,regime_check=:off)
    return physical_integrals(model,surface_modes_from_rv(p,u),t;ws)
end

function measured_integrals(p,u,t)
    check_state(p,u)
    return physical_integrals(p,u,eltype(p.k)(t))
end

"""
    volume(p, u; t=0)

Return area in m² per transverse metre, infinite for a deep half-plane.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> isinf(volume(p,u))
true
```
"""
volume(p::AbstractConformalProblem,u;t=0) = measured_integrals(p,u,t).volume

"""
    excess_volume(p, u; t=0)

Return signed displaced area in m² using the oriented horizontal differential.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> iszero(excess_volume(p,u))
true
```
"""
excess_volume(p::AbstractConformalProblem,u;t=0) = measured_integrals(p,u,t).excess_volume

"""
    kinetic_energy(p, u; t=0)

Return kinetic energy in J/m relative to the undisturbed current or shear.
A moving bed contributes its lower-boundary flux.
The shear terms use [Choi (2009)](@cite:Choi2009a), equation (2.21).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> iszero(kinetic_energy(p,u))
true
```
"""
kinetic_energy(p::AbstractConformalProblem,u;t=0) = measured_integrals(p,u,t).kinetic_energy

"""
    potential_energy(p, u; t=0)

Return gravity, excess arclength and electric energy in J/m relative to
still water over the instantaneous bed. For a moving bottom, the rate
of this energy uses pressure in excess of hydrostatic pressure. The
electric contribution is for a fixed far field.
The electric pressure follows [Yang (2020)](@cite:Yang2020).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> iszero(potential_energy(p,u))
true
```
"""
potential_energy(p::AbstractConformalProblem,u;t=0) = measured_integrals(p,u,t).potential_energy

"""
    momentum(p, u; t=0)

Return the lab-frame horizontal momentum in kg/s relative to the still
background flow. Topography can exchange impulse with the fluid.
The shear term follows [Choi (2009)](@cite:Choi2009a), equation (2.20).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> iszero(momentum(p,u))
true
```
"""
momentum(p::AbstractConformalProblem,u;t=0) = measured_integrals(p,u,t).momentum

"""
    energy(p, u; t=0)

Return the total mechanical energy per transverse width in J/m at time `t` in s.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> iszero(energy(p,u))
true
```
"""
function energy(p::AbstractConformalProblem,u;t=0)
    a = measured_integrals(p,u,t)
    return a.kinetic_energy+a.potential_energy
end

"""
    conserved_quantities(p, u; t=0)

Return finite invariants only, with area in m², energy in J/m and impulse
in kg/s. A moving bed conserves total area rather than displaced area.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> iszero(conserved_quantities(p,u).energy)
true
```
"""
function conserved_quantities(p::AbstractConformalProblem,u;t=0)
    a = measured_integrals(p,u,t)
    flags = capabilities(p)
    area = moving_bed(p) ? (volume=a.volume,) : isfinite(a.volume) ?
        (volume=a.volume,excess_volume=a.excess_volume) : (excess_volume=a.excess_volume,)
    e = flags.conserves_energy ? (energy=a.kinetic_energy+a.potential_energy,) : (;)
    m = flags.conserves_momentum ? (momentum=a.momentum,) : (;)
    return merge(area,e,m)
end

"""
    diagnostics(p, u; t=0)

Return strip depth and clearance in m, dimensionless resolution and stretch
indicators, integrated quantities and nonlinear boundary residuals.
A variable bed also supplies `domain_energy` in J/m with gravitational
datum at zero elevation. Its rate for zero current includes work by the
total bottom pressure. The `energy` field uses the instantaneous bed
as reference and pairs with pressure in excess of hydrostatic pressure.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> u = conformal_state(p,0);

julia> diagnostics(p,u).single_valued
true
```
"""
function diagnostics(p::AbstractConformalProblem,u;t=0)
    g = evaluate_geometry(p,u;t)
    a = measured_integrals(p,u,t)
    r = regime_indicators(p,u,g,t)
    ok,amin,margin = certify_positive(g.A,only(p.domain.lengths))
    total = a.kinetic_energy+a.potential_energy
    physical = if p isa VariableBedConformalEuler
        scale = p.domain.density*only(p.domain.lengths)/(2p.M)
        correction = sum(i -> g.A_b[i]*g.h[i]*(p.current^2-p.domain.gravity*g.h[i]),eachindex(g.h))
        (domain_energy=total+scale*correction,)
    else
        (;)
    end
    return (;a...,energy=total,physical...,time=eltype(p.k)(t),
        strip_depth=g.D,D=g.D,min_A=amin,min_J=minimum(g.J),min_y=minimum(g.y),max_y=maximum(g.y),
        single_valued=ok,overturning=amin <= 0,certificate_margin=margin,
        bed_stats=g.bed_stats,weld_stats=isnothing(g.weld) ? nothing : g.weld.stats,
        regime_check=p.regime_check,r...,damping_power=damping_power(p,u;t),
        pressure_power=pressure_power(p,u;t))
end

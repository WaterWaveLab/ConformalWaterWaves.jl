# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The filter of Hou and Li (2007), equation (5), is applied as an
# exponential loss over physical time. Its strength has units s⁻¹.
function spectral_filter(k::Vector{T},strength,cutoff,order) where {T}
    s = checked_real(T,strength,"filter strength",0)
    c = checked_real(T,cutoff,"filter cutoff",0)
    0 < c <= 1 && order isa Integer && order > 0 || throw(ArgumentError("Use a cutoff in (0,1] and a positive integer order."))
    f = zeros(T,length(k))
    if !iszero(s)
        for j in 2:length(k)
            f[j] = s*(k[j]/(c*k[end]))^order
            isfinite(f[j]) || throw(ArgumentError("Invalid filter exponent."))
        end
    end
    return f,!iszero(s)
end

check_pressure_space(space) = space in (:modes,:physical,:labels,:grid) ||
    throw(ArgumentError("Use :modes, :physical or :labels for pressure_space."))

function modal_values(k::Vector{T},v,name) where {T}
    a = if v isa AbstractVector
        length(v) == length(k) || throw(DimensionMismatch("Give one $name per retained mode."))
        T.(collect(v))
    else
        T[j == 1 ? zero(T) : v isa Number ? v : v(k[j]) for j in eachindex(k)]
    end
    iszero(a[1]) && all(x -> isfinite(x) && x >= 0,a) ||
        throw(ArgumentError("Use finite nonnegative $name values with zero mean slot."))
    return a
end

# Use the same continuous law for evolution on the grid and for an
# off-grid Floquet mode. A vector of unrelated rates has no such extension.
function loss_parameters(k::Vector{T}; nu_hi=0,k_hi=1,p_hi=8,nu_lo=0,k_lo=1,p_lo=2,
                         damping=nothing,filter_strength=0,filter_cutoff=3//5,filter_order=15) where {T}
    hi = checked_real(T,nu_hi,"high-frequency loss",0)
    lo = checked_real(T,nu_lo,"low-frequency loss",0)
    kh = checked_real(T,k_hi,"high-frequency cutoff",0)
    kl = checked_real(T,k_lo,"low-frequency cutoff",0)
    ph = checked_real(T,p_hi,"high-frequency power",0)
    pl = checked_real(T,p_lo,"low-frequency power",0)
    hi > 0 && kh >= last(k) && throw(ArgumentError("Use k_hi below the last retained wavenumber."))
    lo > 0 && kl == 0 && throw(ArgumentError("Use a positive k_lo."))
    return (; hi, lo, kh, kl, ph, pl, damping, strength=T(filter_strength),
              cutoff=T(filter_cutoff), order=filter_order, kmax=last(k))
end

function band_loss(law,k)
    rate = zero(k)
    if law.hi > 0 && k > law.kh
        rate += law.hi*((k-law.kh)/(law.kmax-law.kh))^law.ph
    end
    if law.lo > 0 && 0 < k <= law.kl
        rate += law.lo*(law.kl/k)^law.pl
    end
    return rate
end

function forcing_parameters(k::Vector{T}; kwargs...) where {T}
    law = loss_parameters(k; kwargs...)
    γ = isnothing(law.damping) ? zeros(T,length(k)) : modal_values(k,law.damping,"damping")
    for j in 2:length(k)
        γ[j] += band_loss(law,k[j])
    end
    all(isfinite,γ) || throw(ArgumentError("Nonfinite modal loss."))
    return γ,spectral_filter(k,law.strength,law.cutoff,law.order)...
end

function modal_loss_at(p::FaradayConformalEuler{T}, q::T) where {T}
    i = findfirst(k -> abs(q-k) <= 64eps(T)*max(one(T),q), @view p.k[2:end])
    isnothing(i) || return modal_loss(p,i+1)
    law = p.loss_law
    d = law.damping
    if d isa AbstractVector
        all(==(d[2]), @view d[2:end]) ||
            throw(ArgumentError("Off-grid Floquet analysis needs uniform damping or a rate function."))
        d = d[2]
    end
    rate = isnothing(d) ? zero(T) : d isa Number ? T(d) : T(d(q))
    isfinite(rate) && rate >= 0 || throw(DomainError(rate,"Invalid off-grid damping rate."))
    rate += band_loss(law,q)
    p.has_filter && (rate += law.strength*(q/(law.cutoff*law.kmax))^law.order)
    isfinite(rate) || throw(DomainError(rate,"Nonfinite off-grid loss."))
    return rate
end

function noise_amplitudes(k::Vector{T},noise,sigma,k_force) where {T}
    if !isnothing(noise)
        iszero(sigma) || throw(ArgumentError("Give noise or sigma, not both."))
        return modal_values(k,noise,"pressure noise")
    end
    a = checked_real(T,sigma,"pressure noise",0)
    iszero(a) && return zeros(T,length(k))
    lo,hi = k_force
    amps = modal_values(k,q -> lo <= q <= hi ? a : zero(T),"pressure noise")
    any(!iszero,amps) || throw(ArgumentError("The pressure band contains no retained nonzero mode."))
    return amps
end

@inline function modal_loss(p,j)
    T = eltype(p.k)
    γ = p isa DyachenkoConformalEuler ? zero(T) : p.damping[j]
    return p.has_filter ? γ+p.filter_rate[j] : γ
end

@inline gravity_at(p,t) = p.domain.gravity
@inline function gravity_at(p::FaradayConformalEuler{T},t) where {T}
    g = isnothing(p.gravity_law) ?
        T(p.domain.gravity+p.forcing_amplitude*cos(p.forcing_frequency*t+p.forcing_phase)) :
        T(p.gravity_law(t))
    isfinite(g) || throw(DomainError(g,"Effective gravity must be finite."))
    return g
end

function pressure_modes!(out,p,t,w)
    T = eltype(p.k)
    if !has_pressure(p)
        fill!(out,zero(eltype(out)))
    elseif p.pressure_space === :modes
        out[1] = 0
        for j in 2:length(out)
            out[j] = p.pressure(p.k[j],t)
        end
    else
        nodes = p.pressure_space === :labels ? w.α : w.x
        for j in eachindex(nodes)
            w.load[j] = T(p.pressure(nodes[j],t))
        end
        analyse_real!(out,w.fft,w.load)
    end
    all(isfinite,out) || throw(DomainError(t,"Pressure returned a nonfinite value."))
    return out
end

# The derivative of the physical area with respect to the mean can be
# small even when neither of the two boundary tangents vanishes.
function damping_mean(p,u,D)
    T = eltype(p.k)
    (!nonlinear_model(p) || !has_losses(p)) && return zero(T)
    rate,Δ = zero(T),one(T)
    @inbounds for j in 2:length(p.k)
        k = p.k[j]
        a² = abs2(u.y[j])
        rate += 4modal_loss(p,j)*strip_qcoth(k,D)*a²
        Δ -= 2strip_qcsch(k,D)^2*a²
    end
    Δ > 32eps(T) || throw(DomainError(Δ,"Singular mean-depth correction."))
    return rate/Δ
end
function damping_variation(p,y,D)
    T = eltype(p.k)
    n,b,dn,db = zero(T),one(T),zero(T),zero(T)
    for j in 2:length(y)
        q = p.k[j]
        c = strip_qcoth(q,D)
        dc = -strip_qcsch(q,D)^2
        a = abs2(y[j])
        n += 4modal_loss(p,j)*c*a
        b += 2dc*a
        dn += 4modal_loss(p,j)*dc*a
        db -= 4c*dc*a
    end
    b > 32eps(T) || throw(DomainError(b,"Singular mean-depth correction."))
    return n/b,b,(dn-db*n/b)/b
end

@inline function damping_gradient(p,j,D,mean,Δ)
    k = p.k[j]
    return (4modal_loss(p,j)*strip_qcoth(k,D)+2mean*strip_qcsch(k,D)^2)/Δ
end

function damping_mean_tangent(p,y,dy,D,dD)
    mean,Δ,d = damping_variation(p,y,D)
    v = d*dD
    for j in 2:length(y)
        v += 2real(conj(dy[j])*y[j])*damping_gradient(p,j,D,mean,Δ)
    end
    return v
end

function damping_mean_adjoint!(bar_y,p,y,D,bar_mean)
    mean,Δ,d = damping_variation(p,y,D)
    for j in 2:length(y)
        bar_y[j] += bar_mean*y[j]*damping_gradient(p,j,D,mean,Δ)
    end
    return d*bar_mean
end

function bed_area_variation(p,u,w,v)
    bed_direction!(p,u,w,v)
    analyse_real!(w.pressure_modes,w.fft,v)
    D = strip_depth(p,u,w.h_modes)
    dD = real(w.bed.v[1]+w.pressure_modes[1])
    variation = dot(w.A,v)/p.M
    for j in 2:length(p.k)
        q,y = p.k[j],u.y[j]
        dh = j <= length(w.bed.v) ? w.bed.v[j] : zero(y)
        h = j <= length(w.h_modes) ? w.h_modes[j] : zero(y)
        da = strip_qcoth(q,D)*w.pressure_modes[j] + strip_qcsch(q,D)*dh +
             q*dD*(strip_coth_d(q,D)*y+strip_csch_d(q,D)*h)
        variation += 2real(conj(y)*da)
    end
    return variation
end

function bed_damping_mean(p,u,w)
    T = eltype(p.k)
    for j in eachindex(p.k)
        w.pressure_modes[j] = -modal_loss(p,j)*u.y[j]
    end
    synth_real!(w.tmp,w.fft,w.pressure_modes)
    v = bed_area_variation(p,u,w,w.tmp)
    fill!(w.tmp,one(T))
    Δ = bed_area_variation(p,u,w,w.tmp)
    Δ > 32eps(T) || throw(DomainError(Δ,"Singular bed area correction."))
    return -v/Δ
end
# The linear loss changes the vertical mean through the area constraint.
# Differentiate the two triangular reciprocal series for the analytic branch.
function loss_direction(p::DyachenkoConformalEuler{T},u) where {T}
    s = surface_modes_from_rv(p,u)
    R,V = values(host_state(u))
    z = zero(R)
    z[1] = 1
    dz,dy,dφ = zero(R),zero(R),zero(R)
    for j in 2:length(R)
        f = zero(Complex{T})
        for l in 2:j
            i = j+1-l
            γ = modal_loss(p,l)
            z[j] -= R[l]*z[i]
            dz[j] -= R[l]*(dz[i]-γ*z[i])
            f += V[l]*(dz[i]-γ*z[i])
        end
        q = p.k[j]
        dy[j],dφ[j] = conj(dz[j]/(2q)),conj(f/(2q))
        dy[1] -= 4q*real(conj(s.y[j])*dy[j])
    end
    return s,(y=dy,φ=dφ)
end

function loss_direction(p::SurfaceProblem,u,w,D)
    γ = [modal_loss(p,j) for j in eachindex(p.k)]
    dy,dφ = -γ.*u.y,-γ.*u.φ
    dy[1] = p isa VariableBedConformalEuler ? bed_damping_mean(p,u,w) : damping_mean(p,u,D)
    return (y=dy,φ=dφ)
end

function bed_loss_terms!(da,p,u,du,w,D,t)
    T = eltype(p.k)
    h = w.h_modes
    dh = solve_bed_tangent(p,u,(h_modes=h,),du.y,t)
    dD = real(du.y[1]+dh[1])
    dx = zero(w.x_modes)
    for j in 2:length(dx)
        q = w.fft.k[j]
        y = j <= length(u.y) ? u.y[j] : zero(Complex{T})
        dy = j <= length(u.y) ? du.y[j] : zero(Complex{T})
        hj = j <= length(h) ? h[j] : zero(Complex{T})
        v = j <= length(h) ? dh[j] : zero(Complex{T})
        dx[j] = -im*(strip_csch(q,D)*dy+strip_coth(q,D)*v+
            dD*(strip_csch_d(q,D)*y+strip_coth_d(q,D)*hj))
        da[j] = q*(strip_coth(q,D)*dy+strip_csch(q,D)*v+
            dD*(strip_coth_d(q,D)*y+strip_csch_d(q,D)*hj))
    end
    p.gauge === :anchor && (dx[1] = -eval_half_series(dx,w.fft.k,bed_anchor(p)))
    synth_real!(w.tmp,w.fft,dx)
    synth_real!(w.aux,w.fft,dx,first_derivative)
    for i in eachindex(w.tmp)
        w.tmp[i] = -eval_bed_xt(p,w.x_b[i],t)*w.tmp[i]*w.A_b[i]-bed_time(p,w.x_b[i],t)*w.aux[i]
    end
    df = analyse_real(w.tmp,length(h))
    # The two surface/bed cross terms cancel in Green's identity.
    work = real(conj(w.bed.f[1])*df[1])*D + abs2(w.bed.f[1])*dD/2
    for j in 2:length(h)
        q = w.fft.k[j]
        f = w.bed.f[j]-im*q*p.current*h[j]
        v = df[j]-im*q*p.current*dh[j]
        work += 2real(conj(f)*v)*strip_tanh(q,D)/q+strip_sech2(q,D)*abs2(f)*dD
        φ = j <= length(u.φ) ? u.φ[j] : zero(f)
        dφ = j <= length(u.φ) ? du.φ[j] : zero(f)
        φb = strip_sech(q,D)*φ-strip_tanh(q,D)*f/q
        dφb = strip_sech(q,D)*dφ+strip_sech_d(q,D)*dD*φ-
            strip_tanh(q,D)*v/q-strip_sech2(q,D)*f*dD
        work += 2p.current*real(conj(φb)*(-im*q*dh[j])+conj(dφb)*(-im*q*h[j]))
    end
    return dD,work
end

function loss_work(p,u,du,D,t,w)
    T = eltype(p.k)
    ρ,g,L = p.domain.density,gravity_at(p,t),only(p.domain.lengths)
    Ω,U,τ = shear_rate(p),model_current(p),p.tension/ρ
    da = zero(w.x_modes)
    dD,rate = zero(T),zero(T)
    if p isa VariableBedConformalEuler
        dD,rate = bed_loss_terms!(da,p,u,du,w,D,t)
    elseif nonlinear_model(p)
        dD = real(du.y[1])
        for j in 2:length(da)
            q = p.k[j]
            da[j] = strip_qcoth(q,D)*du.y[j]-strip_qcsch(q,D)^2*dD*u.y[j]
        end
    end
    for j in 2:length(p.k)
        q = p.k[j]
        rate += 2q*strip_tanh(q,D)*real(conj(u.φ[j])*du.φ[j])+
                (q*strip_sech(q,D))^2*dD*abs2(u.φ[j])
        if !nonlinear_model(p)
            rate += 2(g+τ*q^2-electric_ratio(p)*q+U*Ω)*real(conj(u.y[j])*du.y[j])
            rate += 2U*real(im*q*(conj(du.y[j])*u.φ[j]+conj(u.y[j])*du.φ[j]))
        end
    end
    nonlinear_model(p) || return ρ*L*rate
    dy = synth_real(du.y,p.M)
    dB = synth_real(im.*p.k.*du.y,p.M)
    dP = synth_real(im.*p.k.*du.φ,p.M)
    dA = synth_real(da,p.M)
    for i in eachindex(dy)
        y,A,B,P = w.y[i],w.A[i],w.B[i],w.P[i]
        dM = dy[i]*P+y*dP[i]+Ω*(y*dy[i]*A+y^2*dA[i]/2)
        rate += (g*(y*dy[i]*A+y^2*dA[i]/2)+τ*((A*dA[i]+B*dB[i])/sqrt(w.J[i])-dA[i])+
            Ω*(y*dy[i]*P+y^2*dP[i]/2)+Ω^2*(y^2*dy[i]*A/2+y^3*dA[i]/6)+U*dM)/p.M
    end
    if p isa ElectrohydrodynamicConformalEuler && !iszero(p.chi)
        weld = solve_weld!(p,u,w)
        dx = zero(da)
        for j in 2:length(dx)
            dx[j] = da[j]/(im*p.k[j])
        end
        δx = synth_real(dx,p.M)
        for i in eachindex(dy)
            rate -= p.chi*(weld.Q_grid[i]^2/w.J[i]-1)*(w.A[i]*dy[i]-w.B[i]*δx[i])/(2p.M)
        end
    end
    return ρ*L*rate
end

"""
    damping_power(p, u; t=0)

Return the signed change of mechanical energy due to modal loss in W/m.
The mean correction preserves physical area. In the electric branch the
stress work is evaluated by quadrature at the resolved correspondence.
The spectral dissipation follows [Chalikov and Sheinin (2005)](@cite:Chalikov2005).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> damping_power(p,conformal_state(p,0))
0.0
```
"""
function damping_power(p::AbstractConformalProblem{T},u;t=0) where {T}
    check_state(p,u)
    has_losses(p) || return zero(T)
    if p isa DyachenkoConformalEuler
        s,v = loss_direction(p,u)
        flat = ConformalEuler(p.domain;padding=p.padding,regime_check=:off)
        w = workspace(flat)
        D,_ = geometry!(flat,s,T(t),w)
        return loss_work(flat,s,v,D,T(t),w)
    end
    w = workspace(p)
    s = host_state(u)
    D,_ = geometry!(p,s,T(t),w)
    v = loss_direction(p,s,w,D)
    return loss_work(p,s,v,D,T(t),w)
end

"""
    pressure_power(p, u; t=0)

Return the work of the imposed surface pressure per unit time and transverse
width in W/m. Positive pressure acts downwards.
The strip convention follows [Li, Hyman and Choi (2004)](@cite:Li2004).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(points=16);

julia> ConformalWaterWaves.pressure_power(p,conformal_state(p,0))
0.0
```
"""
function pressure_power(p::AbstractConformalProblem{T},u;t=0) where {T}
    check_state(p,u)
    has_pressure(p) || return zero(T)
    w = workspace(p)
    geometry!(p,host_state(u),T(t),w)
    pressure_modes!(w.pressure_modes,p,T(t),w)
    synth_real!(w.load,w.fft,w.pressure_modes)
    Ω,U = shear_rate(p),model_current(p)
    power = zero(T)
    for i in eachindex(w.y)
        power -= w.load[i]*(w.G[i]-(U+Ω*w.y[i])*w.B[i])
    end
    return only(p.domain.lengths)*power/p.M
end

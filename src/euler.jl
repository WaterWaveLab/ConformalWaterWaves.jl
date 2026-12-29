# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Choi (2009), (2.17) and (2.18), with the opposite transform sign.
# For a uniform current on a flat bed its exact action is translation.
# A corrugated bed requires the total normal flux in the map velocity.
function map_velocity!(p,D,w)
    T = eltype(p.k)
    m = length(p.k)
    variable = p isa VariableBedConformalEuler
    Ω = shear_rate(p)
    current = variable ? model_current(p) : zero(T)
    @inbounds for i in eachindex(w.ν)
        w.ν[i] = (w.G[i]-(current+Ω*w.y[i])*w.B[i])/w.J[i]
        w.m_b[i] = w.f[i]/w.J_b[i]
    end
    analyse_real!(w.pressure_modes,w.fft,w.ν)
    synth_real!(w.ν,w.fft,w.pressure_modes)
    grid_operator!(w.m_b,w.fft,w.m_b,unchanged,m)
    mul!(w.fft.spec,w.fft.forward,w.m_b)
    Ddot = isinf(D) ? zero(T) : real(w.pressure_modes[1])-real(w.fft.spec[1])/p.M
    w.modes[1] = 0
    @inbounds for j in 2:m
        q = p.k[j]
        v,b = w.pressure_modes[j],w.fft.spec[j]/p.M
        C,S = -im*strip_coth(q,D),-im*strip_csch(q,D)
        w.pressure_modes[j] = C*v-S*b
        w.modes[j] = S*v-C*b
    end
    @inbounds for j in m+1:length(w.modes)
        w.modes[j] = 0
    end
    w.pressure_modes[1] = 0
    synth_real!(w.U,w.fft,w.pressure_modes)
    synth_real!(w.U_b,w.fft,w.modes)
    mean_shift = isinf(D) ? zero(T) : (dot(w.B,w.ν)-dot(w.A,w.U))/p.M
    c = mean_shift
    if variable && p.gauge === :anchor
        a = bed_anchor(p)
        c = -eval_half_series(w.modes,w.fft.k,a)
        if p.moving
            Ab = one(T)+eval_half_series_deriv(w.xb_modes,w.fft.k,a,1)
            Bb = -eval_half_series_deriv(w.h_modes,w.fft.k,a,1)
            analyse_real!(w.pressure_modes,w.fft,w.m_b)
            c += Bb*eval_half_series(w.pressure_modes,p.k,a)/Ab
        end
    end
    @inbounds for i in eachindex(w.U)
        w.U[i] += c
        w.U_b[i] += c
        w.xdot_b[i] = w.A_b[i]*w.U_b[i]-w.B_b[i]*w.m_b[i]
        w.hdot[i] = variable ? -w.f[i]/w.A_b[i]+w.bed.bx[i]*w.xdot_b[i] : zero(T)
    end
    return Ddot,c-mean_shift
end

# In the conservative projection use the analytic Cartesian velocity on
# the same band as the transport. This prevents unresolved harmonics of
# the reciprocal derivative from driving the last few Bernoulli modes.
function project_cartesian_velocity!(w,D)
    @inbounds for i in eachindex(w.φ)
        w.φ[i] = (w.A[i]*w.P[i]-w.B[i]*w.G[i])/w.J[i]
    end
    analyse_real!(w.pressure_modes,w.fft,w.φ)
    synth_real!(w.φ,w.fft,w.pressure_modes)
    synth_real!(w.load,w.fft,w.pressure_modes,(v,q) -> -im*strip_tanh(q,D)*v)
    @inbounds for i in eachindex(w.G)
        w.G[i] = w.A[i]*w.load[i]-w.B[i]*w.φ[i]
    end
end

# Differentiate area, impulse and the full gravity-capillary energy in the
# real Fourier metric. Curvature multiplies the normal variation of the map.
function invariant_normals!(p,u,D,w)
    T = eltype(p.k)
    g,τ = p.domain.gravity,p.tension/p.domain.density
    mass,imp,E = w.normals
    @inbounds for i in eachindex(w.aux)
        κ = iszero(τ) ? zero(T) : (w.A[i]*w.aux[i]-w.B[i]*w.tmp[i])/(w.J[i]*sqrt(w.J[i]))
        f = g*w.y[i]-τ*κ
        w.load[i] = f*w.A[i]
        w.φ[i] = -f*w.B[i]
    end
    analyse_real!(E.y,w.fft,w.load)
    analyse_real!(E.φ,w.fft,w.φ)
    mass.y[1],mass.φ[1] = one(T),zero(T)
    imp.y[1] = imp.φ[1] = E.φ[1] = 0
    @inbounds for j in 2:length(p.k)
        q = p.k[j]
        y,φ = u.y[j],u.φ[j]
        dA = -strip_qcsch(q,D)^2
        mass.y[1] += 2dA*abs2(y)
        mass.y[j],mass.φ[j] = 2strip_qcoth(q,D)*y,zero(φ)
        imp.y[j],imp.φ[j] = im*q*φ,-im*q*y
        E.y[1] += 2real(conj(E.φ[j])*(-im*strip_coth_d(q,D))*y) + (q*strip_sech(q,D))^2*abs2(φ)
        E.y[j] += im*strip_coth(q,D)*E.φ[j]
        E.φ[j] = q*strip_tanh(q,D)*φ
    end
end

function surface_inner(a,b)
    v = real(a.y[1])*real(b.y[1])
    @inbounds for j in 2:length(a.y)
        v += 2real(conj(a.y[j])*b.y[j]+conj(a.φ[j])*b.φ[j])
    end
    return v
end

function surface_subtract!(u,c,v)
    subtract_multiple!(u.y,c,v.y)
    subtract_multiple!(u.φ,c,v.φ)
end

function project_invariants!(du,p,u,D,w)
    invariant_normals!(p,u,D,w)
    T = eltype(p.k)
    scale = sqrt(p.domain.gravity/(p.k[2]*strip_tanh(p.k[2],p.domain.depth)))
    du.φ ./= scale
    # At a travelling wave energy and impulse normals can be dependent.
    # Avoid magnifying roundoff by normalizing their tiny difference.
    tol = 32eps(T)*sqrt(surface_inner(du,du))
    resolved = true
    for a in w.normals
        a.φ .*= scale
        resolved &= abs(surface_inner(du,a)) <= tol*sqrt(surface_inner(a,a))
    end
    if resolved
        du.φ .*= scale
        return nothing
    end
    for i in 1:3
        a = w.normals[i]
        initial = sqrt(surface_inner(a,a))
        for _ in 1:2, j in 1:i-1
            b = w.normals[j]
            surface_subtract!(a,surface_inner(a,b),b)
        end
        n = sqrt(surface_inner(a,a))
        if n > 64eps(T)*initial
            a.y ./= n
            a.φ ./= n
            surface_subtract!(du,surface_inner(du,a),a)
        else
            fill!(a.y,0)
            fill!(a.φ,0)
        end
    end
    du.φ .*= scale
    return nothing
end

@inline function linear_block(p,j)
    T = eltype(p.k)
    q = p.k[j]
    th = strip_tanh(q,p.domain.depth)
    diag = complex(-modal_loss(p,j),-q*model_current(p))
    stiffness = j == 1 ? zero(T) : p.domain.gravity+p.tension*q*q/p.domain.density
    return diag,q*th,-stiffness,diag+im*shear_rate(p)*th
end

function linear_surface_rate!(du,p,u,t,w,split)
    T = eltype(p.k)
    g = gravity_at(p,t)
    χ = electric_ratio(p)
    if has_pressure(p) && p.pressure_space !== :modes
        copyto!(w.x,w.α)
    end
    pressure_modes!(w.pressure_modes,p,t,w)
    du.y[1] = du.φ[1] = 0
    @inbounds for j in 2:length(p.k)
        y,φ = u.y[j],u.φ[j]
        dy = zero(Complex{T})
        dφ = (p.domain.gravity-g+χ*p.k[j])*y-w.pressure_modes[j]/p.domain.density
        if !split
            a,b,c,d = linear_block(p,j)
            dy = a*y+b*φ
            dφ += c*y+d*φ
        end
        du.y[j],du.φ[j] = dy,dφ
    end
    fill!(w.xdot_b,zero(T))
    fill!(w.hdot,zero(T))
    return (mean_rphi=-g*real(u.y[1])-real(w.pressure_modes[1])/p.domain.density,
            Ddot=zero(T),mean_xdot=zero(T),xdot_b=w.xdot_b,hdot=w.hdot)
end

function surface_rate!(du,p,u,t,w,split)
    nonlinear_model(p) || return linear_surface_rate!(du,p,u,t,w,split)
    T = eltype(p.k)
    D,_ = geometry!(p,u,t,w)
    project = p isa ConformalEuler && p.project_invariants
    project && project_cartesian_velocity!(w,D)
    Ddot,mean_xdot = map_velocity!(p,D,w)
    g = gravity_at(p,t)
    τ = p.tension/p.domain.density
    Ω,current = shear_rate(p),model_current(p)
    variable = p isa VariableBedConformalEuler
    if !iszero(τ)
        synth_real!(w.tmp,w.fft,w.x_modes,second_derivative)
        synth_real!(w.aux,w.fft,u.y,second_derivative)
    end
    if !iszero(Ω)
        synth_real!(w.load,w.fft,u.φ,(z,q) -> im*strip_tanh(q,D)*z)
    end
    χ = electric_ratio(p)
    if p isa ElectrohydrodynamicConformalEuler && !iszero(χ)
        solve_weld!(p,u,w)
    end
    @inbounds for i in eachindex(w.y)
        A,B,J,P,G = w.A[i],w.B[i],w.J[i],w.P[i],w.G[i]
        y = w.y[i]
        adv = variable ? w.U[i] : w.U[i]-current
        w.ydot[i] = B*adv+A*w.ν[i]
        if project
            vx,vy = w.φ[i],w.load[i]
            xt = A*w.U[i]-B*w.ν[i]
            yt = B*w.U[i]+A*w.ν[i]
            rate = vx*xt+vy*yt-(vx^2+vy^2)/2-g*y-current*P
        else
            rate = P*adv+(G^2-P^2)/(2J)-g*y
        end
        variable && (rate -= current*A*P/J)
        iszero(Ω) || (rate += Ω*(w.load[i]-y*A*P/J))
        iszero(τ) || (rate += τ*(A*w.aux[i]-B*w.tmp[i])/(J*sqrt(J)))
        if p isa ElectrohydrodynamicConformalEuler && !iszero(χ)
            rate += χ*(w.weld.Q[i]^2/J-one(T))/2
        end
        w.rφ[i] = rate
    end
    analyse_real!(du.y,w.fft,w.ydot)
    analyse_real!(du.φ,w.fft,w.rφ)
    mean_rphi = real(du.φ[1])
    du.φ[1] = 0
    project && project_invariants!(du,p,u,D,w)
    if has_losses(p)
        du.y[1] += variable ? bed_damping_mean(p,u,w) : damping_mean(p,u,D)
    end
    pressure_modes!(w.pressure_modes,p,t,w)
    mean_rphi -= real(w.pressure_modes[1])/p.domain.density
    @inbounds for j in 2:length(p.k)
        y,φ = u.y[j],u.φ[j]
        γ = modal_loss(p,j)
        du.y[j] -= γ*y
        du.φ[j] -= γ*φ+w.pressure_modes[j]/p.domain.density
        if split
            a,b,c,d = linear_block(p,j)
            du.y[j] -= a*y+b*φ
            du.φ[j] -= c*y+d*φ
        end
    end
    if !split && isfinite(D)
        Ddot,mean_xdot = bed_coordinate_rates!(p,u,du.y,w,D)
    end
    return (;mean_rphi,Ddot,mean_xdot,xdot_b=w.xdot_b,hdot=w.hdot)
end

function compute_full_rhs!(du,p::SurfaceProblem,u,t;ws=nothing)
    w = isnothing(ws) ? workspace(p) : ws
    return surface_rate!(du,p,u,t,w,false)
end

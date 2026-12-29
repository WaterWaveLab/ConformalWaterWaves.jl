# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Positive depth means that the mapped bed elevation is -h. Both traces
# use the same horizontal origin (Viotti, Dutykh and Dias 2014).
@inline bed_wave_numbers(p) = length(p.k) >= length(p.k_bed) ? p.k : p.k_bed
@inline mode_or_zero(v,j) = j <= length(v) ? v[j] : zero(eltype(v))
@inline bed_anchor(p) = -only(p.domain.lengths)/(2p.N)
@inline function bed_slope(p::VariableBedConformalEuler{T},x,t) where {T}
    if isnothing(p.bed_x)
        δ = cbrt(eps(T))*only(p.domain.lengths)/(2T(π))
        return (bathymetry(p,x+δ;t)-bathymetry(p,x-δ;t))/(2δ)
    end
    return T(p.moving ? p.bed_x(x,t) : p.bed_x(x))
end

@inline bed_time(p::VariableBedConformalEuler{T},x,t) where {T} =
    p.moving ? T(p.bed_t(x,t)) : zero(T)

function boundary_modes!(dest,y,h,k,D,top::Bool)
    dest[1] = 0
    @inbounds for j in 2:length(dest)
        q = k[j]
        c,s = strip_coth(q,D),strip_csch(q,D)
        a = j <= length(y) ? y[j] : zero(eltype(y))
        b = j <= length(h) ? h[j] : zero(eltype(h))
        dest[j] = -im*(top ? c*a+s*b : s*a+c*b)
    end
    return dest
end

function bed_residual!(out,h,p,u,t,w)
    T = eltype(p.k)
    b = w.bed
    analyse_real!(w.h_modes,w.fft,h)
    D = real(u.y[1]+w.h_modes[1])
    isfinite(D) && D > 0 || return false
    boundary_modes!(w.xb_modes,u.y,w.h_modes,w.fft.k,D,false)
    if p.gauge === :anchor
        a = bed_anchor(p)
        w.xb_modes[1] = -a-eval_half_series(w.xb_modes,w.fft.k,a)
    end
    synth_real!(w.x_b,w.fft,w.xb_modes)
    synth_real!(w.A_b,w.fft,w.xb_modes,first_derivative)
    @inbounds for i in eachindex(h)
        w.x_b[i] += w.α[i]
        w.A_b[i] += one(T)
        w.A_b[i] > 0 && h[i] > 0 || return false
        out[i] = bathymetry(p,w.x_b[i];t)
        b.bx[i] = bed_slope(p,w.x_b[i],t)
    end
    grid_operator!(out,w.fft,out,unchanged,length(w.h_modes))
    @. out = h-out
    b.mode[1] = 0
    @inbounds for j in 2:length(b.mode)
        q = w.fft.k[j]
        yj = j <= length(u.y) ? u.y[j] : zero(Complex{T})
        hj = j <= length(w.h_modes) ? w.h_modes[j] : zero(Complex{T})
        b.mode[j] = -im*(strip_csch_d(q,D)*yj+strip_coth_d(q,D)*hj)
    end
    if p.gauge === :anchor
        b.mode[1] = -eval_half_series(b.mode,w.fft.k,bed_anchor(p))
    end
    synth_real!(b.dD,w.fft,b.mode)
    return all(isfinite,out)
end

# Differentiate the projected residual, including the rank-one depth
# change and the change in the common anchor displacement.
function bed_action!(out,v,p,u,w,from_surface::Bool)
    modes = from_surface ? w.pressure_modes : w.bed.v
    analyse_real!(modes,w.fft,v)
    dD = real(modes[1])
    D = real(u.y[1]+w.h_modes[1])
    modes[1] = 0
    @inbounds for j in 2:length(modes)
        q = w.fft.k[j]
        modes[j] *= -im*(from_surface ? strip_csch(q,D) : strip_coth(q,D))
    end
    if p.gauge === :anchor
        modes[1] = -eval_half_series(modes,w.fft.k,bed_anchor(p))
    end
    synth_real!(out,w.fft,modes)
    @. out = -w.bed.bx*(out + dD*w.bed.dD)
    grid_operator!(out,w.fft,out,unchanged,length(w.h_modes))
    from_surface || (out .+= v)
    return out
end

bed_jacobian_h!(out,v,p,u,w) = bed_action!(out,v,p,u,w,false)
bed_jacobian_y!(out,v,p,u,w) = bed_action!(out,v,p,u,w,true)

function solve_bed!(p::VariableBedConformalEuler{T},u,t,w;warm_start=false) where {T}
    b = w.bed
    R! = (out,h) -> bed_residual!(out,h,p,u,t,w)
    J! = (out,v) -> bed_jacobian_h!(out,v,p,u,w)
    if warm_start && minimum(b.guess) > 0 && R!(b.solver.residual,b.guess)
        copyto!(b.h,b.guess)
    else
        for i in eachindex(w.α)
            b.h[i] = bathymetry(p,w.α[i];t)
        end
        grid_operator!(b.h,w.fft,b.h,unchanged,length(w.h_modes))
        if !R!(b.solver.residual,b.h)
            fill!(b.h,sum(b.h)/p.M)
        end
    end
    tol = p.bed_atol+p.bed_rtol*max(p.domain.depth,boundary_norm(b.h))
    stats = solve_boundary!(b.h,R!,J!,b.solver,tol,p.bed_maxiter)
    copyto!(b.guess,b.h)
    D = strip_depth(p,u,w.h_modes)
    synth_real!(w.h,w.fft,w.h_modes)
    synth_real!(w.B_b,w.fft,w.h_modes,first_derivative)
    defect = zero(T)
    @inbounds for i in eachindex(w.α)
        w.B_b[i] = -w.B_b[i]
        w.J_b[i] = w.A_b[i]^2+w.B_b[i]^2
        w.f[i] = -bed_time(p,w.x_b[i],t)*w.A_b[i]
        defect = max(defect,abs(w.h[i]-bathymetry(p,w.x_b[i];t)))
    end
    analyse_real!(b.f,w.fft,w.f)
    return D,(;stats...,unprojected_residual=defect,min_A_b=minimum(w.A_b))
end

function solve_bed(p::VariableBedConformalEuler{T},u,t=zero(T);ws=nothing,warm_start=true) where {T}
    check_state(p,u)
    w = isnothing(ws) ? workspace(p) : ws
    D,stats = solve_bed!(p,host_state(u),T(t),w;warm_start)
    return (h_modes=w.h_modes,xb=w.x_b,h_grid=w.h,D=D,stats=stats)
end

function mean_defect(p::VariableBedConformalEuler{T},u,target,t) where {T}
    w = workspace(p)
    D,_ = geometry!(p,u,T(t),w)
    fill!(w.tmp,one(T))
    bed_direction!(p,u,w,w.tmp)
    dD = one(T)+real(w.bed.v[1])
    Δ = one(T)
    for j in 2:length(u.y)
        q,y = p.k[j],u.y[j]
        h = j <= length(w.h_modes) ? w.h_modes[j] : zero(y)
        dh = j <= length(w.h_modes) ? w.bed.v[j] : zero(y)
        Δ += 2q*real(conj(y)*(strip_csch(q,D)*dh +
            dD*(strip_coth_d(q,D)*y+strip_csch_d(q,D)*h)))
    end
    return dot(w.y,w.A)/p.M-target,Δ
end
@inline eval_bed_t(p,x,t) = bed_time(p,x,t)
@inline eval_bed_x(p,x,t) = bed_slope(p,x,t)
function eval_bed_xt(p::VariableBedConformalEuler{T},x,t) where {T}
    !p.moving && return zero(T)
    !isnothing(p.bed_xt) && return T(p.bed_xt(x,t))
    δ = cbrt(eps(T))/p.k[2]
    return (bed_time(p,x+δ,t)-bed_time(p,x-δ,t))/(2δ)
end
function eval_bed_tt(p::VariableBedConformalEuler{T},x,t) where {T}
    !p.moving && return zero(T)
    !isnothing(p.bed_tt) && return T(p.bed_tt(x,t))
    δ = cbrt(eps(T))*max(abs(t),sqrt(p.domain.depth/p.domain.gravity))
    return (bed_time(p,x,t+δ)-bed_time(p,x,t-δ))/(2δ)
end

function bed_linearization(p,u,geom,t)
    w = workspace(p)
    synth_real!(w.h,w.fft,geom.h_modes)
    bed_residual!(w.tmp,w.h,p,u,t,w) || throw(DomainError(t,"Invalid bed linearization."))
    return w
end

function bed_direction!(p::VariableBedConformalEuler{T},u,w,v,include_time=false) where {T}
    b = w.bed.solver
    bed_jacobian_y!(b.rhs,v,p,u,w)
    b.rhs .*= -one(T)
    if include_time && p.moving
        @. w.load = -w.f/w.A_b
        grid_operator!(w.load,w.fft,w.load,unchanged,length(w.h_modes))
        b.rhs .+= w.load
    end
    J! = (out,x) -> bed_jacobian_h!(out,x,p,u,w)
    boundary_gmres!(w.aux,J!,b.rhs,b,64eps(T)*boundary_length(b.rhs)) ||
        throw(ErrorException("The linearized bed solve failed."))
    return analyse_real!(w.bed.v,w.fft,w.aux)
end

function solve_bed_tangent(p::VariableBedConformalEuler,u,geom,δy,t)
    w = bed_linearization(p,u,geom,t)
    synth_real!(w.tmp,w.fft,δy)
    return bed_direction!(p,u,w,w.tmp)
end

# Differentiate the same finite Fourier bed equation as in the geometry
# solve. This keeps the interior reconstruction consistent with the actual
# returned surface rates, even after modal losses or invariant projection.
function bed_coordinate_rates!(p,u,dy,w,D)
    variable = p isa VariableBedConformalEuler
    if variable
        synth_real!(w.tmp,w.fft,dy)
        dh = bed_direction!(p,u,w,w.tmp,true)
        synth_real!(w.hdot,w.fft,dh)
    else
        dh = w.h_modes
        fill!(w.hdot,zero(eltype(p.k)))
    end
    dD = real(dy[1]+dh[1])
    boundary_modes!(w.modes,dy,dh,w.fft.k,D,false)
    for j in 2:length(w.modes)
        q = w.fft.k[j]
        y = j <= length(u.y) ? u.y[j] : zero(eltype(dy))
        h = j <= length(dh) ? w.h_modes[j] : zero(eltype(dy))
        w.modes[j] -= im*dD*(strip_csch_d(q,D)*y+strip_coth_d(q,D)*h)
    end
    if variable && p.gauge === :anchor
        w.modes[1] = -eval_half_series(w.modes,w.fft.k,bed_anchor(p))
    end
    synth_real!(w.xdot_b,w.fft,w.modes)
    return dD,real(w.modes[1])
end

# The transpose of the anchor evaluation scatters the mean cotangent
# against the conjugate phase. The depth derivative already includes it.
function bed_pullback!(out,v,p,geom,w,surface)
    T = eltype(p.k)
    grid_operator!(w.tmp,w.fft,v,unchanged,length(p.k_bed))
    @. w.tmp *= w.bed.bx
    dD = dot(w.tmp,w.bed.dD)/p.M
    a = surface ? w.pressure_modes : w.bed.v
    analyse_real!(a,w.fft,w.tmp)
    avg = real(a[1])
    a[1] = dD
    for j in 2:length(a)
        q = w.fft.k[j]
        if p.gauge === :anchor
            a[j] -= avg*cis(-q*bed_anchor(p))
        end
        a[j] *= im*(surface ? strip_csch(q,geom.D) : strip_coth(q,geom.D))
    end
    synth_real!(out,w.fft,a)
    surface || (@. out = v-out)
    return out
end

function solve_bed_adjoint!(bar_y,p::VariableBedConformalEuler{T},u,geom,bar_h,t; multiplier=nothing) where {T}
    w = bed_linearization(p,u,geom,t)
    b = w.bed.solver
    synth_real!(b.rhs,w.fft,bar_h)
    J! = (out,v) -> bed_pullback!(out,v,p,geom,w,false)
    boundary_gmres!(w.aux,J!,b.rhs,b,64eps(T)*boundary_length(b.rhs)) ||
        throw(ErrorException("The transposed bed solve failed."))
    if !isnothing(multiplier)
        grid_operator!(multiplier,w.fft,w.aux,unchanged,length(p.k_bed))
    end
    bed_pullback!(w.load,w.aux,p,geom,w,true)
    bar_y .+= w.pressure_modes
    return bar_y
end

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function checked_depth(D)
    D > 0 || throw(DomainError(D,"Conformal strip closure requires positive depth."))
    return D
end
strip_depth(p::FlatProblem,u) = checked_depth(p.domain.depth+(p.nonlinear ? real(u.y[1]) : zero(eltype(p.k))))
strip_depth(p::DyachenkoConformalEuler,u) = p.domain.depth
strip_depth(p::VariableBedConformalEuler,u) = solve_bed(p,u).D
strip_depth(p::VariableBedConformalEuler,u,h) = checked_depth(real(u.y[1]+h[1]))
strip_depth(p::FlatProblem,u,h) = strip_depth(p,u)

function geometry!(p::SurfaceProblem,u,t,w)
    T = eltype(p.k)
    variable = p isa VariableBedConformalEuler
    if variable
        D,stats = solve_bed!(p,u,t,w)
    else
        D,stats = strip_depth(p,u),nothing
        w.h_modes[1] = 0
        fill!(w.f,zero(T))
    end
    if nonlinear_model(p)
        boundary_modes!(w.x_modes,u.y,w.h_modes,w.fft.k,D,true)
    else
        fill!(w.x_modes, zero(T))
    end
    variable && (w.x_modes[1] = w.xb_modes[1])
    synth_real!(w.x,w.fft,w.x_modes)
    synth_real!(w.A,w.fft,w.x_modes,first_derivative)
    synth_real!(w.y,w.fft,u.y)
    synth_real!(w.B,w.fft,u.y,first_derivative)
    synth_real!(w.P,w.fft,u.φ,first_derivative)
    synth_real!(w.φ,w.fft,u.φ)
    @inbounds for j in eachindex(w.modes)
        k = w.fft.k[j]
        v = j <= length(u.φ) ? k*strip_tanh(k,D)*u.φ[j] : zero(Complex{T})
        if variable && j <= length(w.bed.f)
            # Subtract the normal component of the uniform current at the bed.
            f = w.bed.f[j]-p.current*im*k*w.h_modes[j]
            v += strip_sech(k,D)*f
        end
        w.modes[j] = v
    end
    synth_real!(w.G,w.fft,w.modes)
    @inbounds for i in eachindex(w.x)
        w.x[i] += w.α[i]
        w.A[i] += one(T)
        J = w.A[i]^2+w.B[i]^2
        isfinite(J) && J > 0 || throw(DomainError(J,"Vanishing or nonfinite surface Jacobian."))
        w.J[i] = J
        if !variable
            w.x_b[i] = w.α[i]
            w.h[i] = p.domain.depth
            w.A_b[i] = w.J_b[i] = one(T)
            w.B_b[i] = zero(T)
        end
        if isfinite(D) && nonlinear_model(p)
            h = variable ? bathymetry(p,w.x[i];t) : p.domain.depth
            w.y[i]+h > 0 || throw(DomainError(w.y[i]+h,"The free surface touches the bed."))
        end
    end
    return D,stats
end

function evaluate_geometry(p::SurfaceProblem,u;t=0,ws=nothing)
    check_state(p,u)
    uh = host_state(u)
    w = isnothing(ws) ? workspace(p) : ws
    D,stats = geometry!(p,uh,eltype(p.k)(t),w)
    variable = p isa VariableBedConformalEuler
    if !variable && isfinite(D) && nonlinear_model(p)
        # A horizontal bed has nonuniform conformal labels in a wave.
        boundary_modes!(w.xb_modes,uh.y,w.h_modes,w.fft.k,D,false)
        synth_real!(w.x_b,w.fft,w.xb_modes)
        synth_real!(w.A_b,w.fft,w.xb_modes,first_derivative)
        w.x_b .+= w.α
        w.A_b .+= one(eltype(p.k))
        @. w.J_b = w.A_b^2
    end
    weld = p isa ElectrohydrodynamicConformalEuler && !iszero(p.chi) && p.nonlinear ?
        solve_weld!(p,uh,w) : nothing
    return (D=D,x=w.x,y=w.y,A=w.A,B=w.B,J=w.J,P=w.P,G=w.G,
        x_b=isfinite(D) ? w.x_b : nothing,h=isfinite(D) ? w.h : nothing,
        A_b=isfinite(D) ? w.A_b : nothing,B_b=isfinite(D) ? w.B_b : nothing,
        J_b=isfinite(D) ? w.J_b : nothing,f=w.f,h_modes=variable ? w.h_modes : nothing,
        bed_stats=stats,weld=weld,x_shift=real(w.x_modes[1]))
end

# Bound each arc by its linear interpolant. For an arc of width Δ the
# interpolation remainder is at most Δ² sup|A″|/8. Refinement uses the
# original trigonometric polynomial, including a possible bed contribution.
function certify_positive(A,L)
    T = eltype(A)
    minimum(A) > 0 || return false,minimum(A),zero(T)
    n = length(A)
    a = analyse_real(A,cld(n,2))
    bound = zero(T)
    scale = abs(real(a[1]))
    for j in 2:length(a)
        q = 2T(π)*(j-1)/L
        bound += 2q^2*abs(a[j])
        scale += 2abs(a[j])
    end
    rounding = 32eps(T)*scale
    sampled = minimum(A)
    margin = rounding+bound*(L/n)^2/8
    for _ in 1:8
        sampled > margin && return true,sampled,margin
        sampled <= rounding && break
        n *= 2
        sampled = minimum(synth_real(a,n))
        margin = rounding+bound*(L/n)^2/8
    end
    return sampled > margin,sampled,margin
end

function is_single_valued_certified(p::AbstractConformalProblem,u;t=0)
    geom = evaluate_geometry(p,u;t)
    ok,a,margin = certify_positive(geom.A,only(p.domain.lengths))
    return (ok=ok,min_A=a,margin=margin)
end

# The change of argument of Z′ must vanish around a period of the strip.
# Count signed crossings of the negative real ray after excluding zero.
function check_stretch(A,B,L)
    T = eltype(A)
    n = length(A)
    lo,hi = minimum(hypot.(A,B)),maximum(hypot.(A,B))
    lo > 0 && isfinite(hi) || throw(DomainError(lo,"Singular conformal derivative."))
    a,b = analyse_real(A,cld(n,2)),analyse_real(B,cld(n,2))
    bound = zero(T)
    for j in 2:length(a)
        q = (j-1)*2T(π)/L
        bound += 2q*hypot(abs(a[j]),abs(b[j]))
    end
    for _ in 1:8
        lo > bound*L/n + 32eps(T)*hi && break
        n *= 2
        A,B = synth_real(a,n),synth_real(b,n)
        lo = minimum(hypot.(A,B))
    end
    lo > bound*L/n + 32eps(T)*hi ||
        throw(DomainError(lo,"Unable to separate the conformal derivative from zero."))
    winding = 0
    for j in 1:n
        i = j == 1 ? n : j-1
        det = A[i]*B[j]-A[j]*B[i]
        if B[i] <= 0 < B[j] && det > 0
            winding += 1
        elseif B[j] <= 0 < B[i] && det < 0
            winding -= 1
        end
    end
    winding == 0 || throw(DomainError(winding,"Nonzero winding of the conformal derivative."))
    return lo
end

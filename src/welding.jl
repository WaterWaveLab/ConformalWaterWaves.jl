# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The dielectric is the upper half-plane. The unknown r is the lower
# label minus the upper label at the same material point. The Hilbert
# transform in this equation acts on the upper grid.
function weld_residual!(out,r,p,u,w)
    z = w.weld
    grid_operator!(z.w,w.fft,r,first_derivative)
    @inbounds for i in eachindex(r)
        z.w[i] += one(eltype(r))
        z.w[i] > 0 || return false
        α = w.α[i]+r[i]
        a = one(eltype(r))+eval_half_series_deriv(w.x_modes,p.k,α,1)
        b = eval_half_series_deriv(u.y,p.k,α,1)
        z.a[i],z.b[i],z.j[i] = a,b,a*a+b*b
        z.j[i] > 0 || return false
        z.upper[i] = eval_half_series(u.y,p.k,α)
        out[i] = r[i]+eval_half_series(w.x_modes,p.k,α)
    end
    grid_operator!(z.work,w.fft,z.upper,hilbert_mode)
    out .+= z.work
    return all(isfinite,out)
end

function weld_jacobian!(out,v,w)
    z = w.weld
    @. z.work = z.b*v
    grid_operator!(out,w.fft,z.work,hilbert_mode)
    @. out += z.a*v
    return out
end

function weld_transpose!(out,v,w)
    z = w.weld
    grid_operator!(z.work,w.fft,v,hilbert_mode)
    @. out = z.a*v-z.b*z.work
    return out
end

# Dividing the upper analytic variation by Z⁺′ gives the imaginary part
# b f/(w j). Its zero-mean real part is the negative Hilbert transform.
function weld_inverse!(out,f,w)
    z = w.weld
    @. z.work = z.b*f/(z.w*z.j)
    grid_operator!(out,w.fft,z.work,hilbert_mode)
    @. out = z.a*f/z.j-z.w*out
    return out
end

# Certify positive label derivative on each arc using the second
# derivative bound for 1+r′. Refine only when the coarse bound is inconclusive.
function check_weld_orientation(z,k,L)
    T = eltype(k)
    bound = zero(T)
    for j in 2:length(z.rhat)
        bound += 2k[j]^3*abs(z.rhat[j])
    end
    n = length(z.r)
    smallest = minimum(z.w)
    for _ in 1:8
        smallest > bound*(L/n)^2/8+32eps(T) && return
        smallest > 0 || break
        for j in 1:n
            α = L*(2j-1)/(2n)
            smallest = min(smallest,one(T)+eval_half_series_deriv(z.rhat,k,α,1))
        end
        n *= 2
    end
    throw(DomainError(smallest,"Unable to certify a monotone upper correspondence."))
end

function inverse_weld!(p,w,tol)
    z = w.weld
    T = eltype(p.k)
    analyse_real!(z.rhat,w.fft,z.r)
    L = only(p.domain.lengths)
    check_weld_orientation(z,w.fft.k,L)
    @inbounds for i in eachindex(w.α)
        α = w.α[i]
        lo,hi = α-L,α+L
        s = α-z.r[i]
        for iter in 1:precision(T)+8
            err = s-α+eval_half_series(z.rhat,w.fft.k,s)
            d = one(T)+eval_half_series_deriv(z.rhat,w.fft.k,s,1)
            d > 0 || throw(DomainError(d,"The upper correspondence lost monotonicity."))
            if abs(err) <= tol
                z.S[i],z.Q[i] = s,inv(d)
                break
            end
            iter == precision(T)+8 && throw(ErrorException("Upper label inversion did not converge."))
            if err > 0
                hi = s
            else
                lo = s
            end
            step = s-err/d
            s = lo < step < hi ? step : (lo+hi)/2
        end
    end
end

function solve_weld!(p::ElectrohydrodynamicConformalEuler{T},u,w;warm_start=false) where {T}
    z = w.weld
    warm_start || fill!(z.r,zero(T))
    R! = (out,r) -> weld_residual!(out,r,p,u,w)
    J! = (out,v) -> weld_jacobian!(out,v,w)
    inv! = (out,v) -> weld_inverse!(out,v,w)
    tol = p.weld_atol+p.weld_rtol*max(inv(p.k[2]),boundary_norm(w.y))
    stats = solve_boundary!(z.r,R!,J!,z.solver,tol,p.weld_maxiter;inverse! = inv!)
    inverse_weld!(p,w,tol)
    return (r_grid=z.r,Q_grid=z.Q,y_upper_mean=sum(z.upper)/p.M,
            stats=(;stats...,min_derivative=minimum(z.w)))
end

function solve_weld(p::ElectrohydrodynamicConformalEuler,u;ws=nothing,warm_start=true)
    check_state(p,u)
    uh = host_state(u)
    w = isnothing(ws) ? workspace(p) : ws
    geometry!(p,uh,zero(eltype(p.k)),w)
    return solve_weld!(p,uh,w;warm_start)
end

function weld_linearization(p,u,geom)
    w = workspace(p)
    geometry!(p,u,zero(eltype(p.k)),w)
    copyto!(w.weld.r,geom.weld.r_grid)
    weld_residual!(w.tmp,w.weld.r,p,u,w) || throw(DomainError(geom.D,"Invalid upper trace."))
    inverse_weld!(p,w,p.weld_atol+p.weld_rtol*max(inv(p.k[2]),boundary_norm(w.y)))
    return w
end

function solve_weld_tangent(p::ElectrohydrodynamicConformalEuler{T},u,geom,δy,δD,δJ) where {T}
    w = weld_linearization(p,u,geom)
    z = w.weld
    b = z.solver
    dx = zero(δy)
    for j in 2:length(p.k)
        q = p.k[j]
        dx[j] = -im*(strip_coth(q,geom.D)*δy[j]+strip_coth_d(q,geom.D)*δD*u.y[j])
    end
    for i in eachindex(w.α)
        α = w.α[i]+z.r[i]
        w.tmp[i] = eval_half_series(δy,p.k,α)
        b.rhs[i] = -eval_half_series(dx,p.k,α)
    end
    grid_operator!(w.aux,w.fft,w.tmp,hilbert_mode)
    b.rhs .-= w.aux
    J! = (out,v) -> weld_jacobian!(out,v,w)
    boundary_gmres!(w.tmp,J!,b.rhs,b,64eps(T)*boundary_length(b.rhs)) ||
        throw(ErrorException("The electric tangent solve failed."))
    dr = analyse_real(w.tmp,length(z.rhat))
    for i in eachindex(w.α)
        Q,s,J = z.Q[i],z.S[i],geom.J[i]
        dS = -Q*eval_half_series(dr,w.fft.k,s)
        dQ = -Q^2*(eval_half_series_deriv(dr,w.fft.k,s,1)+
                    eval_half_series_deriv(z.rhat,w.fft.k,s,2)*dS)
        w.aux[i] = p.chi*(Q*dQ/J-Q^2*δJ[i]/(2J^2))
    end
    return w.aux
end

function solve_weld_adjoint!(bar_y,bar_J,p::ElectrohydrodynamicConformalEuler{T},u,geom,bar_e) where {T}
    w = weld_linearization(p,u,geom)
    z = w.weld
    b = z.solver
    bar_r = zero(z.rhat)
    for i in eachindex(w.α)
        Q,s,J = z.Q[i],z.S[i],geom.J[i]
        bar_J[i] -= bar_e[i]*p.chi*Q^2/(2J^2)
        v = -bar_e[i]*p.chi*Q^3/(J*p.M)
        h = -v*Q*eval_half_series_deriv(z.rhat,w.fft.k,s,2)
        for j in eachindex(bar_r)
            q = w.fft.k[j]
            bar_r[j] += (h-im*q*v)*cis(-q*s)
        end
    end
    synth_real!(b.rhs,w.fft,bar_r)
    JT! = (out,v) -> weld_transpose!(out,v,w)
    boundary_gmres!(w.tmp,JT!,b.rhs,b,64eps(T)*boundary_length(b.rhs)) ||
        throw(ErrorException("The transposed electric solve failed."))
    grid_operator!(w.aux,w.fft,w.tmp,hilbert_mode)
    barD = zero(T)
    for j in eachindex(p.k)
        q = p.k[j]
        bx = by = zero(Complex{T})
        for i in eachindex(w.α)
            phase = cis(-q*(w.α[i]+z.r[i]))/p.M
            bx -= w.tmp[i]*phase
            by += w.aux[i]*phase
        end
        bar_y[j] += by+im*strip_coth(q,geom.D)*bx
        barD += 2real(conj(-im*strip_coth_d(q,geom.D)*u.y[j])*bx)
    end
    return barD
end

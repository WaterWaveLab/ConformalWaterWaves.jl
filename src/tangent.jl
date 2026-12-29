# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Residual and matrix-free Fréchet derivative
# jacobian_action(p, u, v; t = 0) across all five conformal Euler models.

"""
    residual(p, u; t = 0)

Return the complete deterministic time derivative `F(u, t) = L u + N(u, t)` of
the conformal problem `p` at state `u` and time `t`, without mutating `u`.

For stochastic problems, the random-forcing term is excluded so that `residual`
gives the deterministic drift alone.

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, ω = airy_wave(p; amplitude = 1e-6);

julia> r = residual(p, u);

julia> isapprox(r.y[2], -im * ω * u.y[2]; rtol = 1e-5)
true
```
"""
function residual(p::AbstractConformalProblem{T}, u; t::Real = zero(T)) where {T <: AbstractFloat}
    check_state(p, u)
    if p isa DyachenkoConformalEuler
        du = (R = similar(host_array(u.R)), V = similar(host_array(u.V)))
        compute_dyachenko_full_rhs!(du, p, (R = host_array(u.R), V = host_array(u.V)), T(t))
        return du
    end
    uh = (y = host_array(u.y), φ = host_array(u.φ))
    du = (y = similar(uh.y), φ = similar(uh.φ))
    compute_full_rhs!(du, p, uh, T(t))
    return du
end

# Apply a real-valued zero-mean multiplier sym on half-spectrum a to padded M-grid out.
function _synth_mul!(out::Vector{T}, spec::Vector{Complex{T}}, bwd, a::AbstractVector{Complex{T}}, sym) where {T}
    fill!(spec, zero(Complex{T}))
    @inbounds for j in 2:length(a)
        spec[j] = sym(j) * a[j]
    end
    mul!(out, bwd, spec)
    return out
end

function _synth_all!(out::Vector{T}, spec::Vector{Complex{T}}, bwd, a::AbstractVector{Complex{T}}) where {T}
    fill!(spec, zero(Complex{T}))
    @inbounds for j in 1:length(a)
        spec[j] = a[j]
    end
    mul!(out, bwd, spec)
    return out
end

function _analyse_trunc!(out::Vector{Complex{T}}, spec::Vector{Complex{T}}, fwd, grid::Vector{T}) where {T}
    mul!(spec, fwd, grid)
    invM = inv(T(length(grid)))
    @inbounds for j in eachindex(out)
        out[j] = spec[j] * invM
    end
    out[1] = Complex{T}(real(out[1]))
    return out
end

function _project_and_conj!(
    proj_grid::Vector{T},
    conj_grid::Vector{T},
    spec::Vector{Complex{T}},
    spec2::Vector{Complex{T}},
    fwd,
    bwd,
    grid::Vector{T},
    m::Int,
    sym_conj,
) where {T}
    mul!(spec, fwd, grid)
    invM = inv(T(length(grid)))
    spec[1] = Complex{T}(real(spec[1]) * invM)
    spec2[1] = zero(Complex{T})
    @inbounds for j in 2:m
        c = spec[j] * invM
        spec[j] = c
        spec2[j] = sym_conj(j) * c
    end
    @inbounds for j in (m + 1):length(spec)
        spec[j] = zero(Complex{T})
        spec2[j] = zero(Complex{T})
    end
    mul!(proj_grid, bwd, spec)
    mul!(conj_grid, bwd, spec2)
    return proj_grid, conj_grid
end


# The common horizontal shift enforces X_b(a) = 0 at the anchor.
function bed_displacement(p,u,g,dy,dh,dD)
    k = bed_wave_numbers(p)
    dx = zeros(eltype(dy),length(k))
    D = g.D
    for j in 2:length(k)
        q = k[j]
        dx[j] = -im*(strip_csch(q,D)*mode_or_zero(dy,j) + strip_coth(q,D)*mode_or_zero(dh,j) +
            dD*(strip_csch_d(q,D)*mode_or_zero(u.y,j) + strip_coth_d(q,D)*mode_or_zero(g.h_modes,j)))
    end
    p.gauge === :anchor && (dx[1] = -eval_half_series(dx,k,bed_anchor(p)))
    return dx
end

function anchor_traces(p,u,g,mb)
    k = bed_wave_numbers(p)
    a = bed_anchor(p)
    xb = zeros(eltype(u.y),length(k))
    boundary_modes!(xb,u.y,g.h_modes,k,g.D,false)
    A = one(g.D) + eval_half_series_deriv(xb,k,a,1)
    B = -eval_half_series_deriv(g.h_modes,p.k_bed,a,1)
    return A,B,eval_half_series(mb,p.k,a)
end

# The bed damping correction samples the derivative of the bed slope.
@inline function spatial_slope(f,x::T,t,h) where {T}
    near = T(f(x+h,t)) - T(f(x-h,t))
    far = T(f(x+2h,t)) - T(f(x-2h,t))
    return (8near-far)/(12h)
end
@inline physical_load(p) = has_pressure(p) && p.pressure_space in (:physical,:grid)

# Compute the gradient of the scalar mean correction without a dense state
# Jacobian. If V is the area per period and r = -γ y + c e₀, then V'[r] = 0,
# hence ∇c = (γ ∇V − V'' r) / V'[e₀]. The second variation below uses the
# multiplier of h = P b(X_b) to eliminate the second bed solve for each mode.
function bed_damping_gradient(p::VariableBedConformalEuler{T},u,g,t) where {T}
    y,h,D = u.y,g.h_modes,g.D
    gy,gh = zero(y),zero(h)
    depth = zero(T)
    for j in 2:length(y)
        q = p.k[j]
        C,S = strip_qcoth(q,D),strip_qcsch(q,D)
        z = mode_or_zero(h,j)
        gy[j] = 2C*y[j]+S*z
        j <= length(h) && (gh[j] = S*y[j])
        depth -= 2S*real(conj(y[j])*(S*y[j]+C*z))
    end
    gy[1],gh[1] = one(T)+depth,depth
    λ = zeros(T,p.M)
    solve_bed_adjoint!(gy,p,u,g,gh,t;multiplier=λ)
    Δ = real(gy[1])
    Δ > 32eps(T) || throw(DomainError(Δ,"Singular bed area correction."))
    r = zero(y)
    for j in 2:length(y)
        r[j] = -modal_loss(p,j)*y[j]
        r[1] -= 2real(conj(gy[j])*r[j])/Δ
    end
    dh = solve_bed_tangent(p,u,g,r,t)
    dD = real(r[1]+dh[1])
    dx = synth_real(bed_displacement(p,u,g,r,dh,dD),p.M)
    k = bed_wave_numbers(p)
    slope(x,t) = bed_slope(p,x,t)
    step = eps(T)^(one(T)/5)/p.k[2]
    bx = [slope(x,t) for x in g.x_b]
    bxx = [spatial_slope(slope,x,t,step) for x in g.x_b]
    Xbar = analyse_real(λ .* bx,length(k))
    dXbar = analyse_real(λ .* bxx .* dx,length(k))

    # Differentiate the partial gradients of V + ⟨λ, b(X_b) − h⟩ at fixed λ.
    hy,hh = zero(y),zero(h)
    ddepth = zero(T)
    for j in 2:length(k)
        q = k[j]
        if p.gauge === :anchor
            phase = cis(-q*bed_anchor(p))
            Xbar[j] -= real(Xbar[1])*phase
            dXbar[j] -= real(dXbar[1])*phase
        end
        Y,H = mode_or_zero(y,j),mode_or_zero(h,j)
        dY,dH = mode_or_zero(r,j),mode_or_zero(dh,j)
        C,S = strip_qcoth(q,D),strip_qcsch(q,D)
        Cd,Sd = -S^2,-C*S
        Cdd,Sdd = 2C*S^2,S*(C^2+S^2)
        if j <= length(y)
            hy[j] = 2C*dY + S*dH + dD*(2Cd*Y+Sd*H) +
                im*(S*dXbar[j]+Sd*dD*Xbar[j])/q
        end
        if j <= length(h)
            hh[j] = S*dY + Sd*dD*Y + im*(C*dXbar[j]+Cd*dD*Xbar[j])/q
        end
        ddepth += 2real(conj(dY)*(Cd*Y+Sd*H) +
            conj(Y)*(Cd*dY+Sd*dH+dD*(Cdd*Y+Sdd*H)))
        ddepth += 2real((-im/q)*(conj(dXbar[j])*(Sd*Y+Cd*H) +
            conj(Xbar[j])*(Sd*dY+Cd*dH+dD*(Sdd*Y+Cdd*H))))
    end
    hy[1] = hh[1] = ddepth
    solve_bed_adjoint!(hy,p,u,g,hh,t)
    for j in eachindex(y)
        hy[j] = (modal_loss(p,j)*gy[j]-hy[j])/Δ
    end
    return hy
end

"""
    jacobian_action(p, u, v; t = 0)

Return the action `J(u) v` of the Fréchet derivative of [`residual`](@ref).
Differentiate `F(u + ε v)` at `ε = 0` without forming a matrix or mutating
`u` or `v` ([Beyn et al. (2014)](@cite:Beyn2014a), pp. 114–115).

Includes exact strip-depth variation terms (`δD = ⟨δy + δh⟩`), surface-tension
curvature linearization, volume-preserving spectral damping linearization,
variable- and moving-bed implicit differentiation (`R_h δh = −R_y δy`), and
electrohydrodynamic conformal-welding linearization (`W_r δr = −δx ∘ α − H(δy ∘ α)`).
A smooth physical pressure is differentiated at each unperturbed abscissa
by propagating a Taylor coefficient through the callback. If the callback
requires a concrete float, a fourth-order centred difference uses a step
scaled by the largest retained wavenumber. Severe disagreement on step
halving raises an `ArgumentError`. The bed damping correction uses a
centred difference for the derivative of the bed slope. The nonlinear
vorticity and invariant-projection cases do not support this operation.

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.02);

julia> v = (y = copy(u.y), φ = copy(u.φ));

julia> jv = jacobian_action(p, u, v);

julia> length(jv.y) == length(u.y) && isfinite(real(jv.y[1]))
true
```
"""
function jacobian_action(p::DyachenkoConformalEuler{T}, u, v; t::Real = zero(T)) where {T <: AbstractFloat}
    check_state(p, u)
    check_tangent_state(p, v)
    M = p.M
    m = length(p.k)
    fwd, bwd = make_complex_plans(T, M)
    invM = inv(T(M))

    R_hat = host_array(u.R)
    V_hat = host_array(u.V)
    dR_hat = host_array(v.R)
    dV_hat = host_array(v.V)

    # Synthesize nonpositive-mode analytic functions and α-derivatives on M-grid:
    # Slot j (1..m) holds mode -(j-1) => FFT slot is j == 1 ? 1 : M + 2 - j,
    # derivative multiplier is i * (-p.k[j]) = -im * p.k[j].
    function synth_neg(a; deriv::Bool = false)
        buf = zeros(Complex{T}, M)
        buf[1] = deriv ? zero(Complex{T}) : a[1]
        @inbounds for j in 2:m
            buf[M + 2 - j] = deriv ? (-im * p.k[j]) * a[j] : a[j]
        end
        bwd * buf
        return buf
    end

    function proj_minus!(buf::Vector{Complex{T}})
        fwd * buf
        buf[1] = (buf[1] * invM) / 2
        @inbounds for j in 2:m
            buf[M + 2 - j] *= invM
        end
        @inbounds for j in 2:(M - m + 1)
            buf[j] = zero(Complex{T})
        end
        # Also extract nonpositive derivative before bwd:
        dbuf = zeros(Complex{T}, M)
        @inbounds for j in 2:m
            dbuf[M + 2 - j] = (-im * p.k[j]) * buf[M + 2 - j]
        end
        bwd * buf
        bwd * dbuf
        return buf, dbuf
    end

    R = synth_neg(R_hat)
    Rp = synth_neg(R_hat; deriv = true)
    V = synth_neg(V_hat)
    Vp = synth_neg(V_hat; deriv = true)
    dR = synth_neg(dR_hat)
    dRp = synth_neg(dR_hat; deriv = true)
    dV = synth_neg(dV_hat)
    dVp = synth_neg(dV_hat; deriv = true)

    Ua_buf = @. R * conj(V) + conj(R) * V
    dUa_buf = @. dR * conj(V) + R * conj(dV) + conj(dR) * V + conj(R) * dV
    Ba_buf = @. V * conj(V)
    dBa_buf = @. dV * conj(V) + V * conj(dV)

    Ua, Uap = proj_minus!(Ua_buf)
    dUa, dUap = proj_minus!(dUa_buf)
    _, Bap = proj_minus!(Ba_buf)
    _, dBap = proj_minus!(dBa_buf)

    dRdot_grid = @. im * (dUa * Rp + Ua * dRp - dUap * R - Uap * dR)
    dVdot_grid = @. im * (dUa * Vp + Ua * dVp - dR * Bap - R * dBap) + p.domain.gravity * dR

    fwd * dRdot_grid
    fwd * dVdot_grid
    out_R = zeros(Complex{T}, m)
    out_V = zeros(Complex{T}, m)
    @inbounds for j in 2:m
        out_R[j] = dRdot_grid[M + 2 - j] * invM - modal_loss(p,j)*dR_hat[j]
        out_V[j] = dVdot_grid[M + 2 - j] * invM - modal_loss(p,j)*dV_hat[j]
    end
    return (R = out_R, V = out_V)
end

function jacobian_action(p::AbstractConformalProblem{T}, u, v; t::Real = zero(T)) where {T <: AbstractFloat}
    check_state(p, u)
    check_tangent_state(p, v)
    t_T = T(t)
    uh = (y = host_array(u.y), φ = host_array(u.φ))
    vh = (y = host_array(v.y), φ = host_array(v.φ))

    if p isa ConformalEuler && p.project_invariants
        throw(ArgumentError(
            "jacobian_action requires project_invariants = false (tangent-space rank transitions are nonsmooth)."))
    end
    if p isa ConformalEuler && p.nonlinear && !iszero(p.vorticity)
        throw(ArgumentError("Analytical jacobian_action is implemented for irrotational flows (vorticity = 0)."))
    end

    # Linear flat-bed fast path:
    if !nonlinear_model(p)
        du = (y = similar(vh.y), φ = similar(vh.φ))
        g_t = gravity_at(p,t_T)
        d = p.domain.depth
        τ = p.tension / p.domain.density
        U_cur = model_current(p)
        χ = p isa ElectrohydrodynamicConformalEuler ? p.chi : zero(T)
        du.y[1] = zero(Complex{T})
        du.φ[1] = zero(Complex{T})
        @inbounds for j in 2:length(p.k)
            kj = p.k[j]
            γj = modal_loss(p,j)
            Gj = kj * strip_tanh(kj, d)
            Aj = g_t + τ * kj * kj - χ * kj
            du.y[j] = (-γj - im * kj * U_cur) * vh.y[j] + Gj * vh.φ[j]
            du.φ[j] = -Aj * vh.y[j] + (-γj - im * kj * U_cur + im * shear_rate(p)*strip_tanh(kj,d)) * vh.φ[j]
        end
        return du
    end

    M = p.M
    m = length(p.k)
    nh = M ÷ 2 + 1
    fwd, bwd = make_real_plans(T, M)
    spec = Vector{Complex{T}}(undef, nh)
    spec2 = Vector{Complex{T}}(undef, nh)
    L = only(p.domain.lengths)
    invM = inv(T(M))
    g_t = gravity_at(p,t_T)
    τ = p.tension / p.domain.density
    U_cur = model_current(p)

    # Evaluate base geometry (and bed / weld solves when applicable):
    geom = evaluate_geometry(p, uh; t = t_T)
    D = geom.D
    is_varbed = p isa VariableBedConformalEuler
    is_moving = is_varbed && p.moving
    is_ehd = p isa ElectrohydrodynamicConformalEuler
    h_modes = geom.h_modes
    k_bed = is_varbed ? p.k_bed : p.k

    # Implicit bed variation: R_h δh = -R_y δy
    δh_modes = nothing
    δD = real(vh.y[1])
    if is_varbed
        δh_modes = solve_bed_tangent(p, uh, geom, vh.y, t_T)
        δD += real(δh_modes[1])
    end

    # Base fields on padded M-grid:
    A = geom.A
    B = geom.B
    J = geom.J
    P = geom.P
    G = geom.G

    # Perturbed geometry on padded M-grid:
    # δA = ∂_α(C δy + S δh + (C_D y + S_D h) δD)
    fill!(spec, zero(Complex{T}))
    @inbounds for j in 2:m
        kj = p.k[j]
        c_sym = kj * strip_coth(kj, D)
        cd_sym = -kj * kj * strip_csch2(kj, D)
        spec[j] = c_sym * vh.y[j] + (cd_sym * δD) * uh.y[j]
    end
    if is_varbed && isfinite(D)
        @inbounds for j in 2:length(k_bed)
            kj = k_bed[j]
            s_sym = kj * strip_csch(kj, D)
            sd_sym = -kj * kj * strip_csch(kj, D) * strip_coth(kj, D)
            spec[j] += s_sym * δh_modes[j] + (sd_sym * δD) * h_modes[j]
        end
    end
    δxb_hat = is_varbed ? bed_displacement(p,uh,geom,vh.y,δh_modes,δD) : nothing
    if physical_load(p)
        k = is_varbed ? bed_wave_numbers(p) : p.k
        δx_hat = zeros(Complex{T},length(k))
        is_varbed && (δx_hat[1] = δxb_hat[1])
        for j in 2:length(k)
            δx_hat[j] = spec[j] / (im*k[j])
        end
        δx = synth_real(δx_hat,M)
    end
    δA = Vector{T}(undef, M)
    mul!(δA, bwd, spec)

    δB = Vector{T}(undef, M)
    _synth_mul!(δB, spec, bwd, vh.y, j -> im * p.k[j])

    δJ = @. 2 * (A * δA + B * δB)

    δP = Vector{T}(undef, M)
    _synth_mul!(δP, spec, bwd, vh.φ, j -> im * p.k[j])

    # Moving-bed bottom flux f and its variation δf:
    δG = Vector{T}(undef, M)
    fill!(spec, zero(Complex{T}))
    @inbounds for j in 2:m
        kj = p.k[j]
        g_sym = kj * strip_tanh(kj, D)
        gd_sym = kj * kj * strip_sech2(kj, D)
        spec[j] = g_sym * vh.φ[j] + (gd_sym * δD) * uh.φ[j]
    end
    δm_b_grid = nothing
    if is_varbed
        # The map uses the geometric flux. The potential uses f − U h_α.
        f_hat = analyse_real(geom.f,length(k_bed))
        δf_hat = zero(f_hat)
        if is_moving
            k = bed_wave_numbers(p)
            δx_b = synth_real(δxb_hat,M)
            δA_b = synth_real(im .* k .* δxb_hat,M)
            δB_b = synth_real(-im .* k_bed .* δh_modes,M)
            δJ_b = @. 2 * (geom.A_b * δA_b + geom.B_b * δB_b)
            δf_grid = similar(δx_b)
            @inbounds for i in eachindex(δx_b)
                x = geom.x_b[i]
                δf_grid[i] = -eval_bed_xt(p,x,t_T)*geom.A_b[i]*δx_b[i] - bed_time(p,x,t_T)*δA_b[i]
            end
            δf_hat = analyse_real(δf_grid,length(k_bed))
            δm_b_grid = @. (δf_grid - geom.f / geom.J_b * δJ_b) / geom.J_b
        end
        for j in eachindex(k_bed)
            q = k_bed[j]
            f = f_hat[j] - im*q*U_cur*h_modes[j]
            δf = δf_hat[j] - im*q*U_cur*δh_modes[j]
            spec[j] += strip_sech(q,D)*(δf - q*strip_tanh(q,D)*δD*f)
        end
    end
    mul!(δG, bwd, spec)

    # Normal velocity ν = G / J and its variation δν = (δG − ν δJ) / J:
    # Match euler.jl projection: project ν and δν onto retained m modes before conjugations.
    map_current = is_varbed ? U_cur : zero(T)
    advection = is_varbed ? zero(T) : U_cur
    ν_raw = @. (G - map_current * B) / J
    δν_raw = @. (δG - map_current * δB - ν_raw * δJ) / J
    ν_hat = Vector{Complex{T}}(undef, m)
    δν_hat = Vector{Complex{T}}(undef, m)
    _analyse_trunc!(ν_hat, spec, fwd, ν_raw)
    _analyse_trunc!(δν_hat, spec, fwd, δν_raw)

    ν_proj = Vector{T}(undef, M)
    δν_proj = Vector{T}(undef, M)
    _synth_all!(ν_proj, spec, bwd, ν_hat)
    _synth_all!(δν_proj, spec, bwd, δν_hat)

    # Tangential velocity U* = C ν − S m_b and its variation:
    Ustar = Vector{T}(undef, M)
    δUstar = Vector{T}(undef, M)
    fill!(spec, zero(Complex{T}))
    fill!(spec2, zero(Complex{T}))
    @inbounds for j in 2:m
        kj = p.k[j]
        c_i = -im * strip_coth(kj, D)
        cd_i = im * kj * strip_csch2(kj, D)
        spec[j] = c_i * ν_hat[j]
        spec2[j] = c_i * δν_hat[j] + (cd_i * δD) * ν_hat[j]
    end
    if is_moving
        mb_hat = analyse_real(geom.f ./ geom.J_b, m)
        δmb_hat = analyse_real(δm_b_grid, m)
        @inbounds for j in 2:m
            kj = p.k[j]
            s_i = -im * strip_csch(kj, D)
            sd_i = im * kj * strip_csch(kj, D) * strip_coth(kj, D)
            spec[j] -= s_i * mb_hat[j]
            spec2[j] -= s_i * δmb_hat[j] + (sd_i * δD) * mb_hat[j]
        end
    end
    mul!(Ustar, bwd, spec)
    mul!(δUstar, bwd, spec2)

    # Gauge constant c₀ and δc₀:
    if is_varbed && p.gauge === :anchor
        # Anchor gauge: c₀ = −(S ν − C m_b)(α_anchor)
        α_anc = bed_anchor(p)
        c0 = zero(T)
        δc0 = zero(T)
        @inbounds for j in 2:m
            kj = p.k[j]
            e = cis(kj * α_anc)
            s_i = -im * strip_csch(kj, D)
            sd_i = im * kj * strip_csch(kj, D) * strip_coth(kj, D)
            c0 -= 2 * real(s_i * ν_hat[j] * e)
            δc0 -= 2 * real((s_i * δν_hat[j] + sd_i * δD * ν_hat[j]) * e)
            if is_moving
                c_i = -im * strip_coth(kj, D)
                cd_i = im * kj * strip_csch2(kj, D)
                c0 += 2 * real(c_i * mb_hat[j] * e)
                δc0 += 2 * real((c_i * δmb_hat[j] + cd_i * δD * mb_hat[j]) * e)
            end
        end
        if is_moving
            Ab,Bb,mb = anchor_traces(p,uh,geom,mb_hat)
            δAb = eval_half_series_deriv(δxb_hat,bed_wave_numbers(p),α_anc,1)
            δBb = -eval_half_series_deriv(δh_modes,k_bed,α_anc,1)
            δmb = eval_half_series(δmb_hat,p.k,α_anc)
            c0 += Bb*mb/Ab
            δc0 += (δBb*mb + Bb*δmb - Bb*mb*δAb/Ab)/Ab
        end
    else
        # Mean gauge ⟨ẋ⟩ = 0 => c₀ = ⟨B ν − A U*⟩ (identically zero in deep water):
        if isinf(D)
            c0 = zero(T)
            δc0 = zero(T)
        else
            c0 = sum(i -> B[i] * ν_proj[i] - A[i] * Ustar[i], 1:M) * invM
            δc0 = sum(i -> δB[i] * ν_proj[i] + B[i] * δν_proj[i] -
                           δA[i] * Ustar[i] - A[i] * δUstar[i], 1:M) * invM
        end
    end

    U_tan = @. Ustar + c0
    δU_tan = @. δUstar + δc0

    # Elevation rate variation: δẏ = δB U + B δU + δA ν + A δν − U_cur δB
    δydot_grid = @. δB * U_tan + B * δU_tan + δA * ν_proj + A * δν_proj - advection * δB

    # Bernoulli rate variation:
    δy_grid = Vector{T}(undef, M)
    _synth_all!(δy_grid, spec, bwd, vh.y)
    δrφ_grid = @. P * δU_tan + U_tan * δP + (G * δG - P * δP) / J -
                  (G * G - P * P) * δJ / (2 * J * J) - g_t * δy_grid - advection * δP
    if is_varbed
        @. δrφ_grid -= U_cur*((δA*P+A*δP)/J - A*P*δJ/J^2)
    end
    if physical_load(p)
        dp = pressure_coefficients(p,geom.x,t_T,1)
        for i in eachindex(δrφ_grid)
            δrφ_grid[i] -= dp[1,i]*δx[i]/p.domain.density
        end
    end

    # Surface tension curvature variation:
    if !iszero(τ)
        A_α = Vector{T}(undef, M)
        B_α = Vector{T}(undef, M)
        δA_α = Vector{T}(undef, M)
        δB_α = Vector{T}(undef, M)
        # Base A_α, B_α from geom or spectral diff:
        A_hat = analyse_real(A, nh)
        B_hat = analyse_real(B, nh)
        δA_hat = analyse_real(δA, nh)
        δB_hat = analyse_real(δB, nh)
        kM = T[(j - 1) * (2 * T(π) / L) for j in 1:nh]
        for (dst, src) in ((A_α, A_hat), (B_α, B_hat), (δA_α, δA_hat), (δB_α, δB_hat))
            spec[1] = zero(Complex{T})
            @inbounds for j in 2:(nh - 1)
                spec[j] = im * kM[j] * src[j]
            end
            spec[nh] = zero(Complex{T})
            mul!(dst, bwd, spec)
        end
        @inbounds for i in 1:M
            J32 = J[i] * sqrt(J[i])
            κ_i = (A[i] * B_α[i] - B[i] * A_α[i]) / J32
            δκ_i = (δA[i] * B_α[i] + A[i] * δB_α[i] - δB[i] * A_α[i] - B[i] * δA_α[i]) / J32 -
                   (T(3) / 2) * κ_i * δJ[i] / J[i]
            δrφ_grid[i] += τ * δκ_i
        end
    end

    # Electric Maxwell stress variation for EHD:
    if is_ehd && !iszero(p.chi)
        δe_grid = solve_weld_tangent(p, uh, geom, vh.y, δD, δJ)
        @. δrφ_grid += δe_grid
    end

    # Project onto retained m modes:
    du_y = Vector{Complex{T}}(undef, m)
    du_φ = Vector{Complex{T}}(undef, m)
    _analyse_trunc!(du_y, spec, fwd, δydot_grid)
    _analyse_trunc!(du_φ, spec, fwd, δrφ_grid)
    du_φ[1] = zero(Complex{T})

    if has_losses(p)
        for j in 2:m
            γ = modal_loss(p,j)
            du_y[j] -= γ*vh.y[j]
            du_φ[j] -= γ*vh.φ[j]
        end
        if is_varbed
            grad = bed_damping_gradient(p,uh,geom,t_T)
            du_y[1] += 2real(dot(grad,vh.y)) - real(grad[1])*real(vh.y[1])
        else
            du_y[1] += damping_mean_tangent(p,uh.y,vh.y,D,δD)
        end
    end

    return (y = du_y, φ = du_φ)
end

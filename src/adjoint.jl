# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Discrete reverse-mode adjoint action adjoint_action(p, u, w; t = 0)
# with respect to the exact Parseval real inner product on the retained half-spectrum:
#   halfinner(a, b) = real(a[1] b[1]) + 2 ∑_{j ⩾ 2} Re(conj(a[j]) b[j]),
# and the unit-weight real inner product on nonpositive analytic modes for
# DyachenkoConformalEuler.

"""
    adjoint_action(p, u, w; t = 0)

Return the discrete adjoint Jacobian action `J(u)* w` at state `u`
applied to cotangent state `w`, without forming a matrix or mutating `u` or `w`
([Griewank (2003)](@cite:Griewank2003), pp. 350–359). Physical pressure uses
the same spatial derivative as [`jacobian_action`](@ref), including its
centred approximation for callbacks that require a concrete float.

For `SurfaceState` models (`ConformalEuler`, `VariableBedConformalEuler`,
`FaradayConformalEuler`, `ElectrohydrodynamicConformalEuler`), the adjoint is
defined with respect to the real physical-mean inner product on the retained
half-spectrum. Both sums below run over positive modes (`j ⩾ 2`).

```text
⟨a, b⟩ = Re(a_y[1] b_y[1]) + 2 ∑ Re(conj(a_y[j]) b_y[j])
       + Re(a_φ[1] b_φ[1]) + 2 ∑ Re(conj(a_φ[j]) b_φ[j])
```

The tangent space obeys the gauge conditions `Im(y[1]) = 0` and `φ[1] = 0`.
For `DyachenkoConformalEuler`, the adjoint uses the unit-weight real inner
product over the unconstrained negative Fourier modes (`j ⩾ 2`).

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.02);

julia> v = (y = copy(u.y), φ = copy(u.φ));

julia> w = (y = copy(u.y), φ = -copy(u.φ));

julia> jv = jacobian_action(p, u, v); aw = adjoint_action(p, u, w);

julia> halfinner(a, b) = sum(sum((j == 1 ? 1 : 2) * real(conj(x[j]) * z[j]) for j in eachindex(x)) for (x, z) in zip(values(a), values(b)));

julia> isapprox(halfinner(jv, w), halfinner(v, aw); atol = 1e-13)
true
```
"""
function adjoint_action(p::DyachenkoConformalEuler{T}, u, w; t::Real = zero(T)) where {T <: AbstractFloat}
    check_state(p, u)
    check_tangent_state(p, w)
    M = p.M
    m = length(p.k)
    fwd, bwd = make_complex_plans(T, M)
    invM = inv(T(M))

    R_hat = host_array(u.R)
    V_hat = host_array(u.V)
    wR_hat = host_array(w.R)
    wV_hat = host_array(w.V)

    function synth_neg(a; deriv::Bool = false)
        buf = zeros(Complex{T}, M)
        buf[1] = deriv ? zero(Complex{T}) : a[1]
        @inbounds for j in 2:m
            buf[M + 2 - j] = deriv ? (-im * p.k[j]) * a[j] : a[j]
        end
        bwd * buf
        return buf
    end

    function proj_minus_with_deriv(grid::Vector{Complex{T}})
        buf = copy(grid)
        fwd * buf
        buf[1] = (buf[1] * invM) / 2
        @inbounds for j in 2:m
            buf[M + 2 - j] *= invM
        end
        @inbounds for j in 2:(M - m + 1)
            buf[j] = zero(Complex{T})
        end
        dbuf = zeros(Complex{T}, M)
        @inbounds for j in 2:m
            dbuf[M + 2 - j] = (-im * p.k[j]) * buf[M + 2 - j]
        end
        bwd * buf
        bwd * dbuf
        return buf, dbuf
    end

    # Adjoint of proj_minus (self-adjoint on mean grid inner product: 1/2 on mode 0, 1 on modes -1..-K)
    # plus adjoint of ∂_α ∘ proj_minus (skew-adjoint ∂_α: +im * p.k[j] on mode -(j-1)).
    function adj_proj_minus(bar_f::Vector{Complex{T}}, bar_fp::Vector{Complex{T}})
        bf = copy(bar_f)
        bfp = copy(bar_fp)
        fwd * bf
        fwd * bfp
        out = zeros(Complex{T}, M)
        out[1] = (bf[1] * invM) / 2
        @inbounds for j in 2:m
            idx = M + 2 - j
            out[idx] = bf[idx] * invM + (im * p.k[j]) * (bfp[idx] * invM)
        end
        bwd * out
        return out
    end

    R = synth_neg(R_hat)
    Rp = synth_neg(R_hat; deriv = true)
    V = synth_neg(V_hat)
    Vp = synth_neg(V_hat; deriv = true)
    Ua, Uap = proj_minus_with_deriv(@. R * conj(V) + conj(R) * V)
    _, Bap = proj_minus_with_deriv(@. V * conj(V))

    # Reverse pass from output cotangents (zero mean constrained):
    # wR_hat[1] = 0, wV_hat[1] = 0 on the tangent space.
    bar_dRdot = zeros(Complex{T}, M)
    bar_dVdot = zeros(Complex{T}, M)
    @inbounds for j in 2:m
        bar_dRdot[M + 2 - j] = wR_hat[j]
        bar_dVdot[M + 2 - j] = wV_hat[j]
    end
    bwd * bar_dRdot
    bwd * bar_dVdot

    # From dRdot = i (dUa * Rp + Ua * dRp - dUap * R - Uap * dR)
    # and dVdot  = i (dUa * Vp + Ua * dVp - dR * Bap - R * dBap) + g dR:
    # For real inner product Re(conj(a * x) * y) = Re(conj(x) * (conj(a) * y)):
    # Multiplication by i has adjoint -i.
    qR = @. -im * bar_dRdot
    qV = @. -im * bar_dVdot

    bar_Ua = @. qR * conj(Rp) + qV * conj(Vp)
    bar_Uap = @. -qR * conj(R)
    bar_Bap = @. -qV * conj(R)
    bar_Rp = @. qR * conj(Ua)
    bar_Vp = @. qV * conj(Ua)
    bar_R = @. -qR * conj(Uap) - qV * conj(Bap) + p.domain.gravity * bar_dVdot
    bar_V = zeros(Complex{T}, M)

    bar_Ua_in = adj_proj_minus(bar_Ua, bar_Uap)
    bar_Ba_in = adj_proj_minus(zeros(Complex{T}, M), bar_Bap)

    # From dUa_in = dR * conj(V) + R * conj(dV) + conj(dR) * V + conj(R) * dV:
    # Note Re(conj(conj(dR) * V) * y) = Re(dR * conj(V) * y) = Re(conj(dR) * (V * conj(y))).
    @. bar_R += bar_Ua_in * V + conj(bar_Ua_in) * V
    @. bar_V += bar_Ua_in * R + conj(bar_Ua_in) * R
    # From dBa_in = dV * conj(V) + V * conj(dV):
    @. bar_V += bar_Ba_in * V + conj(bar_Ba_in) * V

    # Pull back bar_R, bar_Rp and bar_V, bar_Vp to nonpositive modes (j = 2:m; mode 1 constrained 0):
    fwd * bar_R
    fwd * bar_Rp
    fwd * bar_V
    fwd * bar_Vp
    out_R = zeros(Complex{T}, m)
    out_V = zeros(Complex{T}, m)
    @inbounds for j in 2:m
        idx = M + 2 - j
        # ∂_α on mode -(j-1) is -im * p.k[j], whose adjoint is +im * p.k[j].
        out_R[j] = (bar_R[idx]+im*p.k[j]*bar_Rp[idx])*invM - modal_loss(p,j)*wR_hat[j]
        out_V[j] = (bar_V[idx]+im*p.k[j]*bar_Vp[idx])*invM - modal_loss(p,j)*wV_hat[j]
    end
    return (R = out_R, V = out_V)
end

function adjoint_action(p::AbstractConformalProblem{T}, u, w; t::Real = zero(T)) where {T <: AbstractFloat}
    check_state(p, u)
    check_tangent_state(p, w)
    t_T = T(t)
    uh = (y = host_array(u.y), φ = host_array(u.φ))
    wh = (y = host_array(w.y), φ = host_array(w.φ))

    if p isa ConformalEuler && p.project_invariants
        throw(ArgumentError(
            "adjoint_action requires project_invariants = false (tangent-space rank transitions are nonsmooth)."))
    end
    if p isa ConformalEuler && p.nonlinear && !iszero(p.vorticity)
        throw(ArgumentError("Analytical adjoint_action is implemented for irrotational flows (vorticity = 0)."))
    end

    # Linear flat-bed fast path:
    if !nonlinear_model(p)
        aw = (y = similar(wh.y), φ = similar(wh.φ))
        g_t = gravity_at(p,t_T)
        d = p.domain.depth
        τ = p.tension / p.domain.density
        U_cur = model_current(p)
        χ = p isa ElectrohydrodynamicConformalEuler ? p.chi : zero(T)
        aw.y[1] = zero(Complex{T})
        aw.φ[1] = zero(Complex{T})
        @inbounds for j in 2:length(p.k)
            kj = p.k[j]
            γj = modal_loss(p,j)
            Gj = kj * strip_tanh(kj, d)
            Aj = g_t + τ * kj * kj - χ * kj
            # Transpose conjugate of 2x2 block [(-γ - i k U)  G ; -A  (-γ - i k U)]:
            aw.y[j] = (-γj + im * kj * U_cur) * wh.y[j] - Aj * wh.φ[j]
            aw.φ[j] = Gj * wh.y[j] + (-γj + im * kj * U_cur - im * shear_rate(p)*strip_tanh(kj,d)) * wh.φ[j]
        end
        return aw
    end

    M = p.M
    m = length(p.k)
    nh = M ÷ 2 + 1
    fwd, bwd = make_real_plans(T, M)
    spec = Vector{Complex{T}}(undef, nh)
    L = only(p.domain.lengths)
    invM = inv(T(M))
    g_t = gravity_at(p,t_T)
    τ = p.tension / p.domain.density
    U_cur = model_current(p)

    # --- Forward tape ---
    geom = evaluate_geometry(p, uh; t = t_T)
    D = geom.D
    is_varbed = p isa VariableBedConformalEuler
    is_moving = is_varbed && p.moving
    is_ehd = p isa ElectrohydrodynamicConformalEuler
    h_modes = geom.h_modes
    k_bed = is_varbed ? p.k_bed : p.k
    A, B, J, P, G = geom.A, geom.B, geom.J, geom.P, geom.G

    map_current = is_varbed ? U_cur : zero(T)
    advection = is_varbed ? zero(T) : U_cur
    ν_raw = @. (G - map_current * B) / J
    ν_hat = Vector{Complex{T}}(undef, m)
    _analyse_trunc!(ν_hat, spec, fwd, ν_raw)
    ν_proj = Vector{T}(undef, M)
    _synth_all!(ν_proj, spec, bwd, ν_hat)

    Ustar = Vector{T}(undef, M)
    fill!(spec, zero(Complex{T}))
    @inbounds for j in 2:m
        spec[j] = (-im * strip_coth(p.k[j], D)) * ν_hat[j]
    end
    mb_hat = nothing
    m_b_grid = nothing
    if is_moving
        m_b_grid = @. geom.f / geom.J_b
        mb_hat = analyse_real(m_b_grid, m)
        @inbounds for j in 2:m
            spec[j] -= (-im * strip_csch(p.k[j], D)) * mb_hat[j]
        end
    end
    mul!(Ustar, bwd, spec)

    if is_varbed && p.gauge === :anchor
        α_anc = bed_anchor(p)
        c0 = zero(T)
        @inbounds for j in 2:m
            kj = p.k[j]
            e = cis(kj * α_anc)
            c0 -= 2 * real((-im * strip_csch(kj, D)) * ν_hat[j] * e)
            if is_moving
                c0 += 2 * real((-im * strip_coth(kj, D)) * mb_hat[j] * e)
            end
        end
        if is_moving
            Ab,Bb,mb = anchor_traces(p,uh,geom,mb_hat)
            c0 += Bb*mb/Ab
        end
    else
        c0 = isinf(D) ? zero(T) : sum(i -> B[i] * ν_proj[i] - A[i] * Ustar[i], 1:M) * invM
    end
    U_tan = @. Ustar + c0

    # --- Reverse pass (exact adjoint in Parseval mean inner product) ---
    bar_y_hat = zeros(Complex{T}, m)
    bar_φ_hat = zeros(Complex{T}, m)
    bar_D = zero(T)

    # Pull back damping & volume-preserving damping mean:
    if has_losses(p)
        for j in 2:m
            γ = modal_loss(p,j)
            bar_y_hat[j] -= γ*wh.y[j]
            bar_φ_hat[j] -= γ*wh.φ[j]
        end
        if is_varbed
            bar_y_hat .+= real(wh.y[1]) .* bed_damping_gradient(p,uh,geom,t_T)
        else
            bar_D += damping_mean_adjoint!(bar_y_hat,p,uh.y,D,real(wh.y[1]))
        end
    end

    bar_ydot = Vector{T}(undef, M)
    bar_rφ = Vector{T}(undef, M)
    _synth_all!(bar_ydot, spec, bwd, wh.y)
    wφ_zero = copy(wh.φ)
    wφ_zero[1] = zero(Complex{T})
    _synth_all!(bar_rφ, spec, bwd, wφ_zero)

    bar_A = zeros(T, M)
    bar_B = zeros(T, M)
    bar_J = zeros(T, M)
    bar_P = zeros(T, M)
    bar_G = zeros(T, M)
    bar_U = zeros(T, M)
    bar_ν_proj = zeros(T, M)
    bar_y_grid = zeros(T, M)

    # From δẏ = δB U + B δU + δA ν + A δν − U_cur δB:
    @. bar_B += bar_ydot * (U_tan - advection)
    @. bar_U += bar_ydot * B
    @. bar_A += bar_ydot * ν_proj
    @. bar_ν_proj += bar_ydot * A

    # From δrφ = P δU + (U - U_cur) δP + (G δG − P δP)/J − (G² − P²) δJ/(2 J²) − g_t δy + τ δκ + δe:
    @. bar_U += bar_rφ * P
    @. bar_P += bar_rφ * (U_tan - advection - P / J)
    @. bar_G += bar_rφ * (G / J)
    @. bar_J += bar_rφ * (-(G * G - P * P) / (2 * J * J))
    @. bar_y_grid += bar_rφ * (-g_t)
    if is_varbed
        @. bar_A -= bar_rφ*U_cur*P/J
        @. bar_P -= bar_rφ*U_cur*A/J
        @. bar_J += bar_rφ*U_cur*A*P/J^2
    end

    # Pull back surface tension curvature τ δκ:
    if !iszero(τ)
        A_hat = analyse_real(A, nh)
        B_hat = analyse_real(B, nh)
        kM = T[(j - 1) * (2 * T(π) / L) for j in 1:nh]
        A_α = Vector{T}(undef, M)
        B_α = Vector{T}(undef, M)
        for (dst, src) in ((A_α, A_hat), (B_α, B_hat))
            spec[1] = zero(Complex{T})
            @inbounds for j in 2:(nh - 1)
                spec[j] = im * kM[j] * src[j]
            end
            spec[nh] = zero(Complex{T})
            mul!(dst, bwd, spec)
        end
        bar_Aα = zeros(T, M)
        bar_Bα = zeros(T, M)
        @inbounds for i in 1:M
            J32 = J[i] * sqrt(J[i])
            κ_i = (A[i] * B_α[i] - B[i] * A_α[i]) / J32
            wκ = τ * bar_rφ[i]
            bar_J[i] += wκ * (-(T(3) / 2) * κ_i / J[i])
            c32 = wκ / J32
            bar_A[i] += c32 * B_α[i]
            bar_Bα[i] += c32 * A[i]
            bar_B[i] -= c32 * A_α[i]
            bar_Aα[i] -= c32 * B[i]
        end
        # Adjoint of ∂_α is −∂_α on the M-grid.
        for (bar_src, bar_dst) in ((bar_Aα, bar_A), (bar_Bα, bar_B))
            s_hat = analyse_real(bar_src, nh)
            spec[1] = zero(Complex{T})
            @inbounds for j in 2:(nh - 1)
                spec[j] = (-im * kM[j]) * s_hat[j]
            end
            spec[nh] = zero(Complex{T})
            tmp = Vector{T}(undef, M)
            mul!(tmp, bwd, spec)
            @. bar_dst += tmp
        end
    end

    # Pull back electric Maxwell stress δe:
    if is_ehd && !iszero(p.chi)
        bar_D += solve_weld_adjoint!(bar_y_hat, bar_J, p, uh, geom, bar_rφ)
    end

    # Pull back U_tan = Ustar + c0:
    bar_Ustar = copy(bar_U)
    bar_c0 = sum(bar_U) * invM
    bar_ν_hat = Vector{Complex{T}}(undef, m)
    bar_mb_hat = is_moving ? zeros(Complex{T}, m) : nothing
    bar_Ab = zero(T)
    bar_Bb = zero(T)

    if is_varbed && p.gauge === :anchor
        α_anc = bed_anchor(p)
        if is_moving
            bar_Ab = -bar_c0*Bb*mb/Ab^2
            bar_Bb = bar_c0*mb/Ab
            for j in 1:m
                bar_mb_hat[j] += bar_c0*Bb/Ab*cis(-p.k[j]*α_anc)
            end
        end
        _analyse_trunc!(bar_ν_hat, spec, fwd, bar_ν_proj)
        # Ustar = C ν - S m_b => bar_ν_hat += C* bar_Ustar = -C bar_Ustar
        bar_Ustar_hat = Vector{Complex{T}}(undef, m)
        _analyse_trunc!(bar_Ustar_hat, spec, fwd, bar_Ustar)
        @inbounds for j in 2:m
            kj = p.k[j]
            c_i = -im * strip_coth(kj, D)
            cd_i = im * kj * strip_csch2(kj, D)
            bar_ν_hat[j] += conj(c_i) * bar_Ustar_hat[j]
            bar_D += 2 * real(conj(cd_i * ν_hat[j]) * bar_Ustar_hat[j])
            # Anchor c0 contribution: δc0 = -2 Re(s_i δν_j e + sd_i δD ν_j e)
            e = cis(kj * α_anc)
            s_i = -im * strip_csch(kj, D)
            sd_i = im * kj * strip_csch(kj, D) * strip_coth(kj, D)
            # In halfinner, 2 Re(conj(δν_j) * bar) = -2 Re(δν_j * s_i * e * bar_c0)
            # => bar = -conj(s_i * e) * bar_c0.
            bar_ν_hat[j] -= conj(s_i * e) * bar_c0
            bar_D -= 2 * real(sd_i * ν_hat[j] * e) * bar_c0
            if is_moving
                bar_mb_hat[j] -= conj(s_i) * bar_Ustar_hat[j]
                bar_D -= 2 * real(conj(sd_i * mb_hat[j]) * bar_Ustar_hat[j])
                bar_mb_hat[j] += conj(c_i * e) * bar_c0
                bar_D += 2 * real(cd_i * mb_hat[j] * e) * bar_c0
            end
        end
    else
        if !isinf(D)
            @. bar_B += bar_c0 * ν_proj
            @. bar_ν_proj += bar_c0 * B
            @. bar_A -= bar_c0 * Ustar
            @. bar_Ustar -= bar_c0 * A
        end
        _analyse_trunc!(bar_ν_hat, spec, fwd, bar_ν_proj)
        bar_Ustar_hat = Vector{Complex{T}}(undef, m)
        _analyse_trunc!(bar_Ustar_hat, spec, fwd, bar_Ustar)
        @inbounds for j in 2:m
            kj = p.k[j]
            c_i = -im * strip_coth(kj, D)
            cd_i = im * kj * strip_csch2(kj, D)
            bar_ν_hat[j] += conj(c_i) * bar_Ustar_hat[j]
            bar_D += 2 * real(conj(cd_i * ν_hat[j]) * bar_Ustar_hat[j])
            if is_moving
                s_i = -im * strip_csch(kj, D)
                sd_i = im * kj * strip_csch(kj, D) * strip_coth(kj, D)
                bar_mb_hat[j] -= conj(s_i) * bar_Ustar_hat[j]
                bar_D -= 2 * real(conj(sd_i * mb_hat[j]) * bar_Ustar_hat[j])
            end
        end
    end

    # Pull back ν_hat = Π(ν_raw), ν_raw = G / J:
    bar_ν_raw = Vector{T}(undef, M)
    _synth_all!(bar_ν_raw, spec, bwd, bar_ν_hat)
    @. bar_G += bar_ν_raw / J
    @. bar_B -= map_current * bar_ν_raw / J
    @. bar_J += bar_ν_raw * (-ν_raw / J)

    # Pull back δJ = 2 (A δA + B δB):
    @. bar_A += 2 * A * bar_J
    @. bar_B += 2 * B * bar_J

    # Pull back δP = ∂_α δφ, δG = (k tanh) δφ + (k² sech²) φ δD (+ moving bed terms):
    bar_P_hat = Vector{Complex{T}}(undef, m)
    bar_G_hat_full = analyse_real(bar_G, nh)
    _analyse_trunc!(bar_P_hat, spec, fwd, bar_P)
    @inbounds for j in 2:m
        kj = p.k[j]
        g_sym = kj * strip_tanh(kj, D)
        gd_sym = kj * kj * strip_sech2(kj, D)
        bar_φ_hat[j] += (-im * kj) * bar_P_hat[j] + g_sym * bar_G_hat_full[j]
        bar_D += 2 * real(conj(gd_sym * uh.φ[j]) * bar_G_hat_full[j])
    end

    # Pull back moving-bed flux f and m_b = f / J_b:
    bar_A_hat = analyse_real(bar_A, nh)
    shift_bar = zero(T)
    if physical_load(p)
        k = is_varbed ? bed_wave_numbers(p) : p.k
        dp = pressure_coefficients(p,geom.x,t_T,1)
        bar_x = [-dp[1,i]*bar_rφ[i]/p.domain.density for i in eachindex(bar_rφ)]
        bar_x_hat = analyse_real(bar_x,length(k))
        shift_bar = real(bar_x_hat[1])
        for j in 2:length(k)
            bar_A_hat[j] += im*bar_x_hat[j]/k[j]
        end
    end
    bar_h_modes = is_varbed ? zeros(Complex{T}, length(k_bed)) : nothing
    if is_varbed
        k = bed_wave_numbers(p)
        f_hat = analyse_real(geom.f,length(k_bed))
        bar_f_hat = zero(f_hat)
        for j in eachindex(k_bed)
            q = k_bed[j]
            f = f_hat[j] - im*q*U_cur*h_modes[j]
            bar_f_hat[j] = strip_sech(q,D)*bar_G_hat_full[j]
            bar_h_modes[j] += im*q*U_cur*bar_f_hat[j]
            bar_D -= 2q*strip_tanh(q,D)*real(conj(f)*bar_f_hat[j])
        end
        bar_xb_hat = zeros(Complex{T},length(k))
        if is_moving
            bar_mb_grid = synth_real(bar_mb_hat,M)
            bar_f_grid = synth_real(bar_f_hat,M)
            @. bar_f_grid += bar_mb_grid / geom.J_b
            bar_Jb = @. -bar_mb_grid * m_b_grid / geom.J_b
            bar_xb = similar(bar_Jb)
            bar_Ab_grid = similar(bar_Jb)
            bar_Bb_grid = @. 2 * geom.B_b * bar_Jb
            for i in eachindex(bar_xb)
                x = geom.x_b[i]
                bar_xb[i] = -eval_bed_xt(p,x,t_T)*geom.A_b[i]*bar_f_grid[i]
                bar_Ab_grid[i] = 2*geom.A_b[i]*bar_Jb[i] - bed_time(p,x,t_T)*bar_f_grid[i]
            end
            bar_xb_hat = analyse_real(bar_xb,length(k))
            bar_Ab_hat = analyse_real(bar_Ab_grid,length(k))
            bar_Bb_hat = analyse_real(bar_Bb_grid,length(k_bed))
            # Scatter both point evaluations at the anchor to retained modes.
            for j in 2:length(k)
                phase = cis(-k[j]*bed_anchor(p))
                bar_xb_hat[j] -= im*k[j]*(bar_Ab_hat[j]+bar_Ab*phase)
                if j <= length(k_bed)
                    bar_h_modes[j] += im*k[j]*(bar_Bb_hat[j]+bar_Bb*phase)
                end
            end
        end
        # Both boundaries carry the same constant of horizontal integration.
        for j in 2:length(k)
            q = k[j]
            v = bar_xb_hat[j]
            if p.gauge === :anchor
                v -= (real(bar_xb_hat[1])+shift_bar)*cis(-q*bed_anchor(p))
            end
            j <= m && (bar_y_hat[j] += im*strip_csch(q,D)*v)
            j <= length(k_bed) && (bar_h_modes[j] += im*strip_coth(q,D)*v)
            dx = -im*(strip_csch_d(q,D)*mode_or_zero(uh.y,j) +
                      strip_coth_d(q,D)*mode_or_zero(h_modes,j))
            bar_D += 2real(conj(dx)*v)
        end
    end

    bar_B_hat = Vector{Complex{T}}(undef, m)
    bar_yg_hat = Vector{Complex{T}}(undef, m)
    _analyse_trunc!(bar_B_hat, spec, fwd, bar_B)
    _analyse_trunc!(bar_yg_hat, spec, fwd, bar_y_grid)

    bar_y_hat[1] += bar_yg_hat[1]
    @inbounds for j in 2:m
        kj = p.k[j]
        c_sym = kj * strip_coth(kj, D)
        cd_sym = -kj * kj * strip_csch2(kj, D)
        bar_y_hat[j] += c_sym * bar_A_hat[j] + (-im * kj) * bar_B_hat[j] + bar_yg_hat[j]
        bar_D += 2 * real(conj(cd_sym * uh.y[j]) * bar_A_hat[j])
    end
    if is_varbed && isfinite(D)
        @inbounds for j in 2:length(k_bed)
            kj = k_bed[j]
            s_sym = kj * strip_csch(kj, D)
            sd_sym = -kj * kj * strip_csch(kj, D) * strip_coth(kj, D)
            bar_h_modes[j] += s_sym * bar_A_hat[j]
            bar_D += 2 * real(conj(sd_sym * h_modes[j]) * bar_A_hat[j])
        end
    end

    # Pull back δD = real(δy[1]) + (is_varbed ? real(δh[1]) : 0) and implicit bed equation R_h δh = -R_y δy:
    bar_y_hat[1] += Complex{T}(bar_D)
    if is_varbed
        bar_h_modes[1] += Complex{T}(bar_D)
        solve_bed_adjoint!(bar_y_hat, p, uh, geom, bar_h_modes, t_T)
    end

    # Project onto gauge tangent space (Im(y[1]) = 0, φ[1] = 0):
    bar_y_hat[1] = Complex{T}(real(bar_y_hat[1]))
    bar_φ_hat[1] = zero(Complex{T})
    return (y = bar_y_hat, φ = bar_φ_hat)
end

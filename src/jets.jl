# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Truncated Taylor series with inverse-factorial coefficients. Strip
# multipliers, reciprocal Jacobians and curvature use Cauchy products.

function _jet_mul(a::Vector{Vector{T}}, b::Vector{Vector{T}}) where {T}
    P = length(a) - 1
    M = length(a[1])
    out = [zeros(T, M) for _ in 0:P]
    @inbounds for k in 0:P
        ck = out[k + 1]
        for j in 0:k
            aj = a[j + 1]
            bkj = b[k - j + 1]
            for i in 1:M
                ck[i] += aj[i] * bkj[i]
            end
        end
    end
    return out
end

function _jet_div(a::Vector{Vector{T}}, b::Vector{Vector{T}}) where {T}
    P = length(a) - 1
    M = length(a[1])
    out = [zeros(T, M) for _ in 0:P]
    b0 = b[1]
    @inbounds for i in 1:M
        out[1][i] = a[1][i] / b0[i]
    end
    @inbounds for k in 1:P
        ck = out[k + 1]
        ak = a[k + 1]
        for i in 1:M
            s = ak[i]
            for j in 1:k
                s -= b[j + 1][i] * out[k - j + 1][i]
            end
            ck[i] = s / b0[i]
        end
    end
    return out
end

function _jet_sqrt(a::Vector{Vector{T}}) where {T}
    P = length(a) - 1
    M = length(a[1])
    out = [zeros(T, M) for _ in 0:P]
    @inbounds for i in 1:M
        out[1][i] = sqrt(a[1][i])
    end
    s0 = out[1]
    @inbounds for k in 1:P
        sk = out[k + 1]
        ak = a[k + 1]
        for i in 1:M
            s = ak[i]
            for j in 1:(k - 1)
                s -= out[j + 1][i] * out[k - j + 1][i]
            end
            sk[i] = s / (2 * s0[i])
        end
    end
    return out
end

# Scalar power-series exponential exp(c * x(ε)) with x(0) > 0, c < 0 (overflow-free).
function _scalar_jet_exp(x::Vector{T}, c::T) where {T <: AbstractFloat}
    P = length(x) - 1
    e = zeros(T, P + 1)
    e[1] = exp(c * x[1])
    @inbounds for k in 1:P
        s = zero(T)
        for j in 1:k
            s += j * x[j + 1] * e[k - j + 1]
        end
        e[k + 1] = (c / k) * s
    end
    return e
end

function _scalar_jet_div(a::Vector{T}, b::Vector{T}) where {T <: AbstractFloat}
    P = length(a) - 1
    out = zeros(T, P + 1)
    out[1] = a[1] / b[1]
    @inbounds for k in 1:P
        s = a[k + 1]
        for j in 1:k
            s -= b[j + 1] * out[k - j + 1]
        end
        out[k + 1] = s / b[1]
    end
    return out
end

# Exact Taylor jets of tanh(k D(ε)), coth(k D(ε)), and csch²(k D(ε)) for a scalar series D(ε).
function _strip_tanh_coth_csch2_jets(k::T, D_jet::Vector{T}) where {T <: AbstractFloat}
    P = length(D_jet) - 1
    if isinf(D_jet[1])
        o = zeros(T, P + 1)
        o[1] = one(T)
        z = zeros(T, P + 1)
        return o, copy(o), z
    end
    x = k .* D_jet
    E2 = _scalar_jet_exp(x, -T(2))
    num = -E2
    num[1] = -expm1(-2 * x[1])
    den = copy(E2)
    den[1] = one(T) + E2[1]
    num2 = zeros(T, P + 1)
    @inbounds for r in 0:P
        s = zero(T)
        for j in 0:r
            s += num[j + 1] * num[r - j + 1]
        end
        num2[r + 1] = s
    end
    csch2_j = _scalar_jet_div(4 .* E2, num2)
    return _scalar_jet_div(num, den), _scalar_jet_div(den, num), csch2_j
end

# Apply a depth-dependent multiplier series M_jet[j][order+1] to a mode series a_jet[order+1][j]
# (mode j ⩾ 2 only, zero mean) via Cauchy convolution in order.
function _convolve_mode_jet(
    a_jet::Vector{Vector{Complex{T}}},
    M_jets::Vector{Vector{T}},
    factor::Complex{T},
) where {T <: AbstractFloat}
    P = length(a_jet) - 1
    m = length(a_jet[1])
    out = [zeros(Complex{T}, m) for _ in 0:P]
    @inbounds for k in 0:P
        ok = out[k + 1]
        for j in 2:m
            Mj = M_jets[j]
            s = zero(Complex{T})
            for r in 0:k
                s += Mj[r + 1] * a_jet[k - r + 1][j]
            end
            ok[j] = factor * s
        end
    end
    return out
end

function apply_pressure_jet!(rates,p,t,Ahat,y0,D0,spec,bwd)
    T = eltype(p.k)
    order = length(Ahat)-1
    dx = [zeros(T,p.M) for _ in 0:order]
    for n in 2:length(Ahat)
        _synth_mul!(dx[n],spec,bwd,Ahat[n],j -> -im/p.k[j])
    end
    # Match the residual's surface nodes, including the order of the
    # floating-point operations in the ramp and strip multiplier.
    L = only(p.domain.lengths)
    x = similar(dx[1])
    _synth_mul!(x,spec,bwd,y0,j -> -im*strip_coth(p.k[j],D0))
    for i in eachindex(x)
        x[i] += L*(i-1)/p.M
    end
    deriv = pressure_coefficients(p,x,t,order)
    # Compose the spatial Taylor series with X(ε) − X(0).
    power = dx
    for n in 1:order
        for r in n:order, i in eachindex(x)
            rates[r+1][i] -= deriv[n,i]*power[r+1][i]/p.domain.density
        end
        n < order && (power = _jet_mul(power,dx))
    end
end

"""
    taylor_jet(p, u, v, order; t = 0)
    taylor_jet(p, series; t = 0)

Return the tuple `(F₀, F₁, …, F_p)` of Taylor coefficients of
[`residual`](@ref) along the ray `U(ε) = u + ε v` up to `order = p ⩾ 0`, or
along an arbitrary truncated state series `series = (U₀, …, U_p)`
([Najah et al. (1998)](@cite:Najah1998), pp. 31–33).

With inverse-factorial normalization `F_k = (1/k!) D^k F(u)[v, …, v]`, the
zeroth coefficient matches `residual(p, u; t)` and the first matches
`jacobian_action(p, u, v; t)`. A smooth physical pressure is evaluated on
a truncated Taylor series in the physical abscissa. Callbacks that require
a concrete float use centred differences instead. The first derivative
uses the same step-halving check as [`jacobian_action`](@ref). Higher
derivatives use polynomial interpolation with a grid-scaled initial step
and can lose accuracy through cancellation. Modal and label loads affect
only the zeroth coefficient.
Variable beds and nonlinear electric welding support orders zero and one.

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.02);

julia> v = (y = copy(u.y), φ = copy(u.φ));

julia> jet = taylor_jet(p, u, v, 2);

julia> jet[1].y ≈ residual(p, u).y && jet[2].y ≈ jacobian_action(p, u, v).y
true
```
"""
function taylor_jet(p::AbstractConformalProblem{T}, u, v, order::Integer; t::Real = zero(T)) where {T <: AbstractFloat}
    order isa Bool && throw(ArgumentError("Got order = $order (Bool). Give a whole number ⩾ 0."))
    order >= 0 || throw(ArgumentError("Got order = $order. Give a whole number ⩾ 0."))
    check_state(p, u)
    check_tangent_state(p, v)
    P = Int(order)
    if P == 0
        return (residual(p, u; t = t),)
    elseif P == 1
        return (residual(p, u; t = t), jacobian_action(p, u, v; t = t))
    end
    zero_state = map(x -> zeros(eltype(x), size(x)), u)
    series = ntuple(k -> k == 1 ? u : (k == 2 ? v : zero_state), P + 1)
    return taylor_jet(p, series; t = t)
end

function taylor_jet(p::DyachenkoConformalEuler{T}, series; t::Real = zero(T)) where {T <: AbstractFloat}
    seq = collect(series)
    isempty(seq) && throw(ArgumentError("Give a nonempty series of states."))
    P = length(seq) - 1
    check_state(p, seq[1])
    for k in 2:(P + 1)
        check_tangent_state(p, seq[k])
    end
    M = p.M
    m = length(p.k)
    fwd, bwd = make_complex_plans(T, M)
    invM = inv(T(M))

    function synth_neg(a; deriv::Bool = false)
        buf = zeros(Complex{T}, M)
        buf[1] = deriv ? zero(Complex{T}) : a[1]
        @inbounds for j in 2:m
            buf[M + 2 - j] = deriv ? (-im * p.k[j]) * a[j] : a[j]
        end
        bwd * buf
        return buf
    end

    function proj_minus_pair(grid::Vector{Complex{T}})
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

    states = host_state.(seq)
    Rs = [synth_neg(s.R) for s in states]
    Rps = [synth_neg(host_array(s.R); deriv = true) for s in seq]
    Vs = [synth_neg(host_array(s.V)) for s in seq]
    Vps = [synth_neg(host_array(s.V); deriv = true) for s in seq]

    Uas = Vector{Vector{Complex{T}}}(undef, P + 1)
    Uaps = Vector{Vector{Complex{T}}}(undef, P + 1)
    Baps = Vector{Vector{Complex{T}}}(undef, P + 1)
    for k in 0:P
        ua = zeros(Complex{T}, M)
        ba = zeros(Complex{T}, M)
        for j in 0:k
            @. ua += Rs[j + 1] * conj(Vs[k - j + 1]) + conj(Rs[j + 1]) * Vs[k - j + 1]
            @. ba += Vs[j + 1] * conj(Vs[k - j + 1])
        end
        Uas[k + 1], Uaps[k + 1] = proj_minus_pair(ua)
        _, Baps[k + 1] = proj_minus_pair(ba)
    end

    out = Vector{NamedTuple{(:R, :V), Tuple{Vector{Complex{T}}, Vector{Complex{T}}}}}(undef, P + 1)
    g = p.domain.gravity
    out[1] = residual(p,seq[1];t)
    for k in 1:P
        rd = zeros(Complex{T}, M)
        vd = zeros(Complex{T}, M)
        for j in 0:k
            @. rd += im * (Uas[j + 1] * Rps[k - j + 1] - Uaps[j + 1] * Rs[k - j + 1])
            @. vd += im * (Uas[j + 1] * Vps[k - j + 1] - Rs[j + 1] * Baps[k - j + 1])
        end
        @. vd += g * Rs[k + 1]
        fwd * rd
        fwd * vd
        oR = zeros(Complex{T}, m)
        oV = zeros(Complex{T}, m)
        @inbounds for j in 2:m
            oR[j] = rd[M + 2 - j] * invM - modal_loss(p,j)*states[k+1].R[j]
            oV[j] = vd[M + 2 - j] * invM - modal_loss(p,j)*states[k+1].V[j]
        end
        out[k + 1] = (R = oR, V = oV)
    end
    return Tuple(out)
end

function taylor_jet(p::AbstractConformalProblem{T}, series; t::Real = zero(T)) where {T <: AbstractFloat}
    seq = collect(series)
    isempty(seq) && throw(ArgumentError("Give a nonempty series of states."))
    P = length(seq) - 1
    check_state(p, seq[1])
    for k in 2:(P + 1)
        check_tangent_state(p, seq[k])
    end
    t_T = T(t)
    if P == 0
        return (residual(p, seq[1]; t = t_T),)
    elseif P == 1
        return (residual(p, seq[1]; t = t_T), jacobian_action(p, seq[1], seq[2]; t = t_T))
    end
    if !nonlinear_model(p)
        return ntuple(k -> k == 1 ? residual(p, seq[1]; t = t_T) :
                           jacobian_action(p, seq[1], seq[k]; t = t_T), P + 1)
    end
    p isa ConformalEuler || p isa FaradayConformalEuler || throw(ArgumentError(
        "Higher orders require a flat bed without nonlinear electric welding."))
    if p isa ConformalEuler && (p.project_invariants || !iszero(p.vorticity))
        throw(ArgumentError(
            "Higher orders require project_invariants = false and vorticity = 0."))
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

    y_seq = [host_array(s.y) for s in seq]
    φ_seq = [host_array(s.φ) for s in seq]

    # Strip depth series D(ε) = d + y_0(ε):
    D_jet = T[k == 1 ? (p.domain.depth + real(y_seq[1][1])) : real(y_seq[k][1]) for k in 1:(P + 1)]
    D_jet[1] > zero(T) || throw(DomainError(D_jet[1], "Conformal strip has closed."))

    # Exact multiplier series tanh(k D(ε)), coth(k D(ε)), and csch²(k D(ε)) for every retained mode j = 1:m:
    tanh_jets = Vector{Vector{T}}(undef, m)
    coth_jets = Vector{Vector{T}}(undef, m)
    csch2_jets = Vector{Vector{T}}(undef, m)
    tanh_jets[1] = zeros(T, P + 1)
    coth_jets[1] = zeros(T, P + 1)
    csch2_jets[1] = zeros(T, P + 1)
    for j in 2:m
        tanh_jets[j], coth_jets[j], csch2_jets[j] = _strip_tanh_coth_csch2_jets(p.k[j], D_jet)
    end
    kcoth_jets = [j == 1 ? zeros(T, P + 1) : (p.k[j] .* coth_jets[j]) for j in 1:m]
    ktanh_jets = [j == 1 ? zeros(T, P + 1) : (p.k[j] .* tanh_jets[j]) for j in 1:m]

    # Synthesize A(ε), B(ε), P(ε), G(ε), y(ε) on padded M-grid:
    A_hat_jet = _convolve_mode_jet(y_seq, kcoth_jets, one(Complex{T}))
    A_hat_jet[1][1] = one(Complex{T})  # +1 ramp at order 0.
    G_hat_jet = _convolve_mode_jet(φ_seq, ktanh_jets, one(Complex{T}))

    A_jet = [Vector{T}(undef, M) for _ in 0:P]
    B_jet = [Vector{T}(undef, M) for _ in 0:P]
    P_jet = [Vector{T}(undef, M) for _ in 0:P]
    G_jet = [Vector{T}(undef, M) for _ in 0:P]
    y_jet = [Vector{T}(undef, M) for _ in 0:P]
    for k in 0:P
        _synth_all!(A_jet[k + 1], spec, bwd, A_hat_jet[k + 1])
        _synth_mul!(B_jet[k + 1], spec, bwd, y_seq[k + 1], j -> im * p.k[j])
        _synth_mul!(P_jet[k + 1], spec, bwd, φ_seq[k + 1], j -> im * p.k[j])
        _synth_all!(G_jet[k + 1], spec, bwd, G_hat_jet[k + 1])
        _synth_all!(y_jet[k + 1], spec, bwd, y_seq[k + 1])
    end

    # J(ε) = A² + B², ν_raw(ε) = G / J:
    AA = _jet_mul(A_jet, A_jet)
    BB = _jet_mul(B_jet, B_jet)
    J_jet = [AA[k] .+ BB[k] for k in 1:(P + 1)]
    ν_raw_jet = _jet_div(G_jet, J_jet)

    # Project ν onto retained m modes, then conjugate U*(ε) = C(D(ε)) ν(ε):
    ν_hat_jet = [Vector{Complex{T}}(undef, m) for _ in 0:P]
    ν_proj_jet = [Vector{T}(undef, M) for _ in 0:P]
    for k in 0:P
        _analyse_trunc!(ν_hat_jet[k + 1], spec, fwd, ν_raw_jet[k + 1])
        _synth_all!(ν_proj_jet[k + 1], spec, bwd, ν_hat_jet[k + 1])
    end
    Ustar_hat_jet = _convolve_mode_jet(ν_hat_jet, coth_jets, -im * one(Complex{T}))
    Ustar_jet = [Vector{T}(undef, M) for _ in 0:P]
    for k in 0:P
        _synth_all!(Ustar_jet[k + 1], spec, bwd, Ustar_hat_jet[k + 1])
    end

    # Gauge constant c0(ε) = ⟨B ν − A U*⟩ (0 in deep water):
    Bν = _jet_mul(B_jet, ν_proj_jet)
    AU = _jet_mul(A_jet, Ustar_jet)
    U_jet = [copy(Ustar_jet[k]) for k in 1:(P + 1)]
    if isfinite(D_jet[1])
        for k in 1:(P + 1)
            ck = (sum(Bν[k]) - sum(AU[k])) * invM
            @. U_jet[k] += ck
        end
    end

    # ẏ(ε) = B U + A ν − U_cur B:
    BU = _jet_mul(B_jet, U_jet)
    Aν = _jet_mul(A_jet, ν_proj_jet)
    ydot_jet = [@. BU[k] + Aν[k] - U_cur * B_jet[k] for k in 1:(P + 1)]

    # rφ(ε) = U P + (G² − P²) / (2 J) − g y − U_cur P (+ τ κ):
    UP = _jet_mul(U_jet, P_jet)
    GG = _jet_mul(G_jet, G_jet)
    PP = _jet_mul(P_jet, P_jet)
    kin_num = [@. (GG[k] - PP[k]) / 2 for k in 1:(P + 1)]
    kin_jet = _jet_div(kin_num, J_jet)
    rφ_jet = [@. UP[k] + kin_jet[k] - g_t * y_jet[k] - U_cur * P_jet[k] for k in 1:(P + 1)]

    if !iszero(τ)
        # Curvature κ(ε) = (A B' − B A') / (J √J):
        sqrtJ = _jet_sqrt(J_jet)
        J32 = _jet_mul(J_jet, sqrtJ)
        kM = T[(j - 1) * (2 * T(π) / L) for j in 1:nh]
        Aα_jet = [Vector{T}(undef, M) for _ in 0:P]
        Bα_jet = [Vector{T}(undef, M) for _ in 0:P]
        for k in 1:(P + 1)
            for (dst, src) in ((Aα_jet[k], A_jet[k]), (Bα_jet[k], B_jet[k]))
                sh = analyse_real(src, nh)
                spec[1] = zero(Complex{T})
                @inbounds for j in 2:(nh - 1)
                    spec[j] = im * kM[j] * sh[j]
                end
                spec[nh] = zero(Complex{T})
                mul!(dst, bwd, spec)
            end
        end
        ABp = _jet_mul(A_jet, Bα_jet)
        BAp = _jet_mul(B_jet, Aα_jet)
        κ_num = [@. ABp[k] - BAp[k] for k in 1:(P + 1)]
        κ_jet = _jet_div(κ_num, J32)
        for k in 1:(P + 1)
            @. rφ_jet[k] += τ * κ_jet[k]
        end
    end

    physical_load(p) && apply_pressure_jet!(rφ_jet,p,t_T,A_hat_jet,y_seq[1],D_jet[1],spec,bwd)

    # The constant coefficient includes all loads in their original coordinates.
    out = Vector{NamedTuple{(:y, :φ), Tuple{Vector{Complex{T}}, Vector{Complex{T}}}}}(undef, P + 1)
    has_damp = has_losses(p)
    # Volume-preserving damping mean series on a flat bed.
    # dm(ε) = num_dm(ε) / den_dm(ε) where:
    #   num_dm = 4 ∑ γ_j k_j coth(k_j D) |y_j|²
    #   den_dm = 1 − 2 ∑ k_j² csch²(k_j D) |y_j|²
    dm_jet = zeros(T, P + 1)
    if has_damp
        num_dm = zeros(T, P + 1)
        den_dm = zeros(T, P + 1)
        den_dm[1] = one(T)
        for j in 2:m
            kj = p.k[j]
            # |y_j(ε)|² series:
            a2_jet = zeros(T, P + 1)
            for k in 0:P
                s = zero(T)
                for r in 0:k
                    s += real(conj(y_seq[r + 1][j]) * y_seq[k - r + 1][j])
                end
                a2_jet[k + 1] = s
            end
            csch2_j = csch2_jets[j]
            for k in 0:P
                sn = zero(T)
                sd = zero(T)
                for r in 0:k
                    sn += kcoth_jets[j][r + 1] * a2_jet[k - r + 1]
                    sd += csch2_j[r + 1] * a2_jet[k - r + 1]
                end
                num_dm[k + 1] += 4 * modal_loss(p,j) * sn
                den_dm[k + 1] -= 2 * kj * kj * sd
            end
        end
        dm_jet = _scalar_jet_div(num_dm, den_dm)
    end

    out[1] = residual(p,seq[1];t=t_T)
    for k in 2:(P + 1)
        oy = Vector{Complex{T}}(undef, m)
        oφ = Vector{Complex{T}}(undef, m)
        _analyse_trunc!(oy, spec, fwd, ydot_jet[k])
        _analyse_trunc!(oφ, spec, fwd, rφ_jet[k])
        oφ[1] = zero(Complex{T})
        if has_damp
            @inbounds for j in 2:m
                oy[j] -= modal_loss(p,j) * y_seq[k][j]
                oφ[j] -= modal_loss(p,j) * φ_seq[k][j]
            end
            oy[1] += Complex{T}(dm_jet[k])
        end
        out[k] = (y = oy, φ = oφ)
    end
    return Tuple(out)
end

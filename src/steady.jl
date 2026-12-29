# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Exact and high-precision initial wave builders in generic floating-point
# precision T (Float32, Float64, Double64, BigFloat):
#   - airy_wave: exact linear gravity, capillary-gravity, current, vorticity, and EHD waves
#   - crapper_wave: exact analytical deep-water capillary wave of Crapper (1957),
#     including overhanging multi-valued profiles above H_w / λ = 2 / π
#   - stokes_wave: generic-precision Petviashvili conformal solver
#     following Clamond and Dutykh (2018) (with corrected trough argument π / k)
#   - solitary_wave: generic-precision Babenko solitary-wave solver
#     following Clamond and Dutykh (2013), mapped consistently to the periodic box
#   - peregrine_breather: Shemer and Alperovich (2013) / Peregrine (1983) breather
#     transferred to conformal labels via fixed-point inversion
#   - random_sea: physical directional-1D random sea spectrum mapped to conformal labels

"""
    airy_wave(p; amplitude, mode = 1, phase = 0, direction = 1, mean_level = 0)

Return `(state, frequency)` for a small-amplitude periodic linear wave of
integer harmonic `mode ⩾ 1` on `p`, propagating in the direction of `direction`
(`+1` rightward, `−1` leftward), following the linear water-wave theory of
[Airy (1845)](@cite:Airy1845) and [Whitham (1974)](@cite:Whitham1974), pp. 436–439.

For a `ConformalEuler`, `FaradayConformalEuler`, or
`ElectrohydrodynamicConformalEuler` problem with gravity `g`, depth `d`,
surface tension `σ`, mean current `U`, vorticity `Ω`, and electric parameter `χ`,
the wave has elevation `y(ξ) = y₀ + a cos(k ξ + θ)` and surface potential
`φ(ξ) = (a ω_intr / (k tanh(k d))) sin(k ξ + θ)` where
`ω_intr = ω − kU` is the signed intrinsic frequency on the selected branch
of [`dispersion_frequency`](@ref).
For `DyachenkoConformalEuler`, the corresponding analytic state `(R, V)` is
returned.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 64, depth = 1.0, gravity = 9.81);

julia> u, ω = airy_wave(p; amplitude = 1e-4, mode = 2);

julia> isapprox(ω, sqrt(9.81 * 2 * tanh(2)); rtol = 1e-13)
true
```
"""
function airy_wave(
    p::AbstractConformalProblem{T};
    amplitude::Real,
    mode::Integer = 1,
    phase::Real = zero(T),
    direction::Integer = 1,
    mean_level::Real = zero(T),
) where {T <: AbstractFloat}
    K = length(p.k) - 1
    1 <= mode <= K || throw(ArgumentError(
        "Got mode = $mode. Give an integer mode between 1 and $K for this grid."))
    direction in (-1, 1) || throw(ArgumentError(
        "Got direction = $direction. Give +1 for a rightward wave or −1 for a leftward wave."))
    a = T(amplitude)
    θ = T(phase)
    isfinite(a) && isfinite(θ) || throw(ArgumentError("Give finite amplitude and phase."))
    k_val = p.k[mode + 1]
    d = p.domain.depth
    ω = dispersion_frequency(p, k_val; direction = direction)
    # Intrinsic frequency (excluding mean current Doppler shift k U) sets the
    # potential-to-elevation impedance in the fluid frame.
    U = hasproperty(p, :current) ? getproperty(p, :current) : zero(T)
    ω_rel = ω - k_val * U
    G_k = k_val * strip_tanh(k_val, d)
    iszero(G_k) && throw(ArgumentError("Linear dispersion degenerates at zero wavenumber."))
    # For y = a cos(k ξ + θ) = Re(a cis(θ) e^{i k ξ}), mode coefficient is (a/2) cis(θ).
    # For right/left wave y_t = -i ω_rel y_k = G_k φ_k => φ_k = (-i ω_rel / G_k) y_k.
    y_hat = zeros(Complex{T}, length(p.k))
    φ_hat = zeros(Complex{T}, length(p.k))
    y_hat[1] = Complex{T}(T(mean_level))
    yk = (a / 2) * cis(θ)
    y_hat[mode + 1] = yk
    φ_hat[mode + 1] = (-im * ω_rel / G_k) * yk
    if p isa DyachenkoConformalEuler
        u = surface_to_rv(p, y_hat, φ_hat)
        return u, ω
    end
    u = (y = y_hat, φ = φ_hat)
    if p isa ConformalEuler && !iszero(mean_level)
        # Adjust conformal zero mode when nonlinear so physical excess volume matches mean_level * L.
        u = conformal_state(p, synth_real(y_hat, p.N), synth_real(φ_hat, p.N);
                            space = :labels, mean_level = T(mean_level))
    end
    return u, ω
end

# Crapper (1957), pp. 537–538. At self-contact the local minimum of
# x(θ) = θ − 4A sin θ / (1 + 2A cos θ + A²) reaches the symmetry axis.
# The larger turning angle has cos θ = −√(2 − ((1+A²)/(2A))²).
function crapper_contact_parameter(::Type{T}) where {T <: AbstractFloat}
    function f_contact(A::T)
        r = (one(T) + A * A) / (2 * A)
        c2 = 2 - r * r
        c2 <= zero(T) && return one(T)
        ct = -sqrt(c2)
        st = sqrt(one(T) - c2)
        θ = acos(ct)
        return θ - (4 * A * st) / (one(T) + 2 * A * ct + A * A)
    end
    lo = sqrt(T(2)) - one(T)
    hi = T(46) / 100
    for _ in 1:(precision(T) + 16)
        mid = (lo + hi) / 2
        if f_contact(mid) > zero(T)
            lo = mid
        else
            hi = mid
        end
        abs(hi - lo) <= 4 * eps(T) && break
    end
    return (lo + hi) / 2
end

"""
    crapper_wave(p; steepness = nothing, height = nothing, parameter = nothing,
                 mode = 1, phase = 0, direction = 1)

Return `(state, speed, info)` for the exact finite-amplitude deep-water
progressive capillary wave of [Crapper (1957)](@cite:Crapper1957), pp. 534–539,
Eqs. (24)–(35), in conformal coordinates on a deep-water `ConformalEuler`
problem. The formula assumes zero gravity. The domain requires positive
gravity, so use `gravity = 1e-30` with unit density, tension and wavenumber
to approximate this limit. For appreciable `gravity_ratio = g/(τ k²)`,
the returned profile is an initial condition for gravity-capillary flow.

Specify exactly one of `parameter = A` (with `0 < A < A_max ≈ 0.4546700`),
`steepness = H_w / λ` (the ratio of trough-to-crest height to wavelength,
`0 < H_w / λ < 0.72976...`), or `height = H_w` in metres. Above the vertical
tangency threshold `A = √2 − 1 ≈ 0.41421` (`H_w / λ = 2 / π ≈ 0.63662`), the
exact wave overhangs (`min(x_ξ) < 0`) and remains smooth up to the trapped-bubble
self-contact limit `A_max ≈ 0.4546700` (`H_w / λ ≈ 0.72976`).

In the conformal lower half-plane `w = ξ + i β` (`β ⩽ 0`) with wavenumber
`k = 2π mode / L` and `τ = σ / ρ`, the exact surface and zero-circulation
laboratory-frame potential satisfy

```text
z(ξ) = ξ + i y₀ + (4i / k) ((1 + A exp(−i k ξ))⁻¹ − 1),
y₀ = −(8 / k) A² / (1 − A²)²,
c = √(τ k (1 − A²) / (1 + A²)),    φ(ξ) = direction · c · (x(ξ) − ξ).
```

The fields `parameter`, `steepness`, `analytic_height`, `wavelength`,
`overturning`, `min_x_alpha`, `contact_parameter` and `mean_elevation`
describe the infinite series. The field `height` gives the crest-to-trough
span of the retained harmonics. The field `truncation_error` gives the
omitted height. The laboratory speed is `U + direction * speed`.

```jldoctest
julia> using ConformalWaterWaves, WaterWaveBase

julia> dom = PeriodicBoxDomain(2π, 128; depth = Inf, gravity = 1e-30, density = 1.0);

julia> p = ConformalEuler(dom; tension = 1.0);

julia> u, c, info = crapper_wave(p; parameter = 0.43);

julia> info.overturning && info.min_x_alpha < 0 && c > 0
true
```
"""
function crapper_wave(
    p::ConformalEuler{T};
    steepness::Union{Nothing, Real} = nothing,
    height::Union{Nothing, Real} = nothing,
    parameter::Union{Nothing, Real} = nothing,
    mode::Integer = 1,
    phase::Real = zero(T),
    direction::Integer = 1,
) where {T <: AbstractFloat}
    isinf(p.domain.depth) || throw(ArgumentError(
        "The exact Crapper capillary wave requires infinite depth (depth = Inf)."))
    p.tension > zero(T) || throw(ArgumentError(
        "The exact Crapper capillary wave requires positive surface tension (tension > 0)."))
    K = length(p.k) - 1
    1 <= mode <= K || throw(ArgumentError(
        "Got mode = $mode. Give an integer mode between 1 and $K."))
    direction in (-1, 1) || throw(ArgumentError(
        "Got direction = $direction. Give +1 or −1."))
    supplied = count(!isnothing, (steepness, height, parameter))
    supplied == 1 || throw(ArgumentError(
        "Specify exactly one of steepness (H_w / λ), height (H_w), or parameter (A)."))

    L = only(p.domain.lengths)
    λ = L / mode
    k0 = p.k[mode + 1]
    A_max = crapper_contact_parameter(T)
    A = if !isnothing(parameter)
        T(parameter)
    else
        s = !isnothing(steepness) ? T(steepness) : T(height) / λ
        s > zero(T) || throw(ArgumentError("Wave steepness and height must be positive."))
        # s = 4 A / (π (1 - A^2))  =>  π s A^2 + 4 A - π s = 0
        ps = T(π) * s
        ps / (2 + hypot(T(2), ps))
    end
    zero(T) < A < A_max || throw(ArgumentError(
        "Crapper parameter A = $A must satisfy 0 < A < $A_max (self-contact limit H_w/λ ≈ 0.72976)."))

    τ = p.tension / p.domain.density
    c = sqrt(τ * k0 * (one(T) - A * A) / (one(T) + A * A))
    y0 = -(8 / k0) * (A * A) / (one(T) - A * A)^2
    θ = T(phase)

    # Exact Fourier expansion on the retained half-spectrum:
    # Conjugating each elevation harmonic gives the horizontal
    # displacement. The potential is the signed speed times that displacement.
    y_hat = zeros(Complex{T}, length(p.k))
    φ_hat = zeros(Complex{T}, length(p.k))
    y_hat[1] = Complex{T}(y0)
    An = -A
    n = 1
    while n * mode <= K
        j = n * mode + 1
        coeff = (T(2) / k0) * An * cis(n * θ)
        y_hat[j] = coeff
        φ_hat[j] = Complex{T}(direction) * c * (-im * coeff)
        An *= -A
        n += 1
    end

    # Minimize the analytic horizontal derivative over u = cos(θ) in [−1,1].
    u_star = clamp(((one(T) + A * A)^2 - 8 * A * A) / (2 * A * (one(T) + A * A)), -one(T), one(T))
    denom_star = one(T) + 2 * A * u_star + A * A
    min_x_alpha = one(T) - 4 * A * ((one(T) + A * A) * u_star + 2 * A) / (denom_star * denom_star)
    Hw = 8 * A / (k0 * (one(T) - A * A))
    omitted = Hw * A^(2 * cld(n - 1, 2))
    gravity_ratio = p.domain.gravity / (τ * k0^2)
    if gravity_ratio > sqrt(eps(T)) || !iszero(p.vorticity)
        @warn "Crapper's speed applies to pure capillarity without shear. Use the profile as initial data only." gravity_ratio
    end
    info = (
        gravity_ratio = gravity_ratio,
        lab_speed = p.current + direction * c,
        parameter = A,
        steepness = Hw / λ,
        height = Hw - omitted,
        analytic_height = Hw,
        truncation_error = omitted,
        wavelength = λ,
        overturning = min_x_alpha <= zero(T),
        min_x_alpha = min_x_alpha,
        contact_parameter = A_max,
        mean_elevation = y0,
    )
    return (y = y_hat, φ = φ_hat), c, info
end

function iteration_tolerance(::Type{T}, tol, maxiter, factor) where {T}
    maxiter >= 1 || throw(ArgumentError("Give maxiter ⩾ 1."))
    value = isnothing(tol) ? factor * eps(T) : T(tol)
    isfinite(value) && value > zero(T) || throw(ArgumentError("Give a positive finite tolerance."))
    return value
end

"""
    stokes_wave(p; steepness = nothing, height = nothing, mode = 1,
                phase = 0, direction = 1, tol = nothing, maxiter = 250)

Return `(state, speed, info)` for an exact steady periodic gravity wave on
arbitrary flat depth (`d = Inf` or finite `d > 0`), computed in
generic precision `T` by the conformal Babenko–Petviashvili method of
[Clamond and Dutykh (2018)](@cite:Clamond2018b), pp. 500–504, Eqs. (4.11) and
(5.2)–(5.13), with the corrected trough argument `π / k` in Eq. (5.5).

Specify either `steepness = k H_w / 2` (the half-height-times-wavenumber
steepness convention of Clamond and Dutykh) or `height = H_w` (trough-to-crest
wave height in metres). The returned `speed` is Stokes's first phase speed `c_E`
in the zero-circulation laboratory frame (`⟨φ_ξ⟩ = 0`), while `info` reports
`c_E`, `c_S`, `bernoulli`, `strip_depth`, `steepness`, `height`, `iterations`,
and `residual`. The residual measures the internal iteration. The height
and steepness refer to the retained harmonics, with `requested_height`
and `truncation_error` reporting the target and absolute height loss.
The laboratory speed is `info.lab_speed = U + direction * c_E`.
The solver throws if it exhausts `maxiter` before reaching `tol`.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0);

julia> u, c, info = stokes_wave(p; steepness = 0.2);

julia> isapprox(c, 1.02020299589288; rtol = 1e-12) && info.residual < 1e-13
true
```
"""
function stokes_wave(
    p::AbstractConformalProblem{T};
    steepness::Union{Nothing, Real} = nothing,
    height::Union{Nothing, Real} = nothing,
    mode::Integer = 1,
    phase::Real = zero(T),
    direction::Integer = 1,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 250,
) where {T <: AbstractFloat}
    p isa ConformalEuler || p isa DyachenkoConformalEuler || p isa VariableBedConformalEuler ||
        throw(ArgumentError("stokes_wave requires a flat-bed or compatible conformal problem."))
    iszero(model_tension(p)) && iszero(shear_rate(p)) || throw(ArgumentError(
        "Stokes waves require pure gravity with zero tension and zero vorticity."))
    if p isa VariableBedConformalEuler
        d = p.domain.depth
        L = only(p.domain.lengths)
        !p.moving && all(i -> abs(bathymetry(p, L*i/p.M) - d) <= 16eps(T)*d, 0:p.M-1) ||
            throw(ArgumentError("Stokes waves require a stationary flat bed at the domain depth."))
    end
    K = length(p.k) - 1
    1 <= mode <= K || throw(ArgumentError(
        "Got mode = $mode. Give an integer mode between 1 and $K."))
    direction in (-1, 1) || throw(ArgumentError("Got direction = $direction. Give +1 or −1."))
    supplied = count(!isnothing, (steepness, height))
    supplied == 1 || throw(ArgumentError(
        "Specify exactly one of steepness (k H_w / 2) or height (H_w)."))

    L = only(p.domain.lengths)
    g = p.domain.gravity
    d = p.domain.depth
    k0 = p.k[mode + 1]
    H = !isnothing(height) ? T(height) : (2 * T(steepness)) / k0
    isfinite(H) && H > zero(T) || throw(ArgumentError("Wave height and steepness must be positive."))
    ε = k0 * H / 2

    # Solve on a single-wavelength even grid N_w = 2 * M_w (so crest is index 1,
    # trough is index M_w + 1 at α = π / k0, matching Clamond & Dutykh 2018 Eq. 5.5).
    M_w = max(cld(K, mode) + 1, 32)
    N_w = enough_points(T, 2 * M_w)
    if isodd(N_w)
        N_w += 1
    end
    nh = N_w ÷ 2 + 1
    half_idx = N_w ÷ 2 + 1  # α = π / k0 (trough)
    kw = T[j * k0 for j in 0:(nh - 1)]
    fwd, bwd = make_real_plans(T, N_w)
    invN = inv(T(N_w))
    spec = Vector{Complex{T}}(undef, nh)
    work = Vector{T}(undef, N_w)

    # Check effective infinite depth by Eq. (5.1) of Clamond & Dutykh (2018).
    tol_T = iteration_tolerance(T, tol, maxiter, 64)
    deep = isinf(d) || (one(T) - strip_tanh(k0, d) <= tol_T / 4)

    # Initial guess: Eq. (5.6a,b), Υ^(0)(α) = (H/2)(1 + cos(k0 α)), σ^(0) = 1.
    Υ = T[(H / 2) * (one(T) + cos(2 * T(π) * (j - 1) / N_w)) for j in 1:N_w]
    σ = one(T)
    B_over_g = zero(T)
    δ = zero(T)
    y_mean = zero(T)
    C_Υ = Vector{T}(undef, N_w)
    C_Υ2 = Vector{T}(undef, N_w)
    N_val = Vector{T}(undef, N_w)
    L_val = Vector{T}(undef, N_w)
    Υ_hat = Vector{Complex{T}}(undef, nh)
    Υ2_hat = Vector{Complex{T}}(undef, nh)
    N_hat = Vector{Complex{T}}(undef, nh)
    C_sym = Vector{T}(undef, nh)
    Th_sym = Vector{T}(undef, nh)

    # Helper: apply multiplier sym to real-FFT spectrum in-place into out_grid
    function apply_sym!(out_grid, coeff, sym)
        spec[1] = sym[1] * coeff[1]
        @inbounds for j in 2:nh
            spec[j] = sym[j] * coeff[j]
        end
        mul!(out_grid, bwd, spec)
        return out_grid
    end

    res = T(Inf)
    iters = 0
    for it in 1:maxiter
        iters = it
        mul!(Υ_hat, fwd, Υ)
        @inbounds for j in 1:nh
            Υ_hat[j] *= invN
        end
        Υ_hat[1] = Complex{T}(real(Υ_hat[1]))
        mean_Υ = real(Υ_hat[1])

        # Step 1: update σ = D / d and conformal mean y_mean = (σ - 1) d (Eqs. 5.7-5.9).
        if deep
            σ = one(T)
            # y_mean = -⟨Ỹ C_∞{Ỹ}⟩ = -2 ∑_{j⩾2} k_j |Υ_hat[j]|² (for j < nh) - k_nh |Υ_hat[nh]|²
            s_vol = zero(T)
            @inbounds for j in 2:(nh - 1)
                s_vol += 2 * kw[j] * abs2(Υ_hat[j])
            end
            s_vol += kw[nh] * abs2(Υ_hat[nh])
            y_mean = -s_vol
            D_strip = T(Inf)
        else
            # Newton iteration on E(σ) = ⟨Ỹ C{Ỹ}⟩ + (σ - 1) d = 0 (Eqs. 5.8-5.9)
            for _ in 1:25
                D_try = σ * d
                E_val = (σ - one(T)) * d
                Ep_val = d
                @inbounds for j in 2:nh
                    wgt = (j == nh) ? one(T) : T(2)
                    a2 = abs2(Υ_hat[j])
                    E_val += wgt * (kw[j] * strip_coth(kw[j], D_try)) * a2
                    Ep_val -= wgt * d * (kw[j] * kw[j] * strip_csch2(kw[j], D_try)) * a2
                end
                Ep_val > zero(T) || throw(DomainError(σ, "Singular conformal depth branch in Stokes solver."))
                step_σ = E_val / Ep_val
                σ -= step_σ
                σ > zero(T) || throw(DomainError(σ, "Conformal strip depth became nonpositive in Stokes solver."))
                abs(step_σ) <= 8 * eps(T) * max(one(T), abs(σ)) && break
            end
            y_mean = (σ - one(T)) * d
            D_strip = σ * d
        end
        δ = y_mean - mean_Υ

        # Build strip multipliers C(k) = k coth(k D) with C(0) = 1/D (Clamond & Dutykh 2018, Eq. 3.24)
        # and C_∞ ∘ C⁻¹(k) = tanh(k D) (Eq. 4.12).
        C_sym[1] = deep ? zero(T) : inv(D_strip)
        Th_sym[1] = zero(T)
        @inbounds for j in 2:nh
            C_sym[j] = kw[j] * strip_coth(kw[j], D_strip)
            Th_sym[j] = strip_tanh(kw[j], D_strip)
        end

        # Compute C{Υ} and C{Υ²}; because C(0) = 1/D is nonzero on finite depth,
        # both C{Υ} and C{Υ²} carry nonzero constant shifts ⟨Υ⟩/D and ⟨Υ²⟩/D.
        apply_sym!(C_Υ, Υ_hat, C_sym)
        @inbounds for i in 1:N_w
            work[i] = Υ[i] * Υ[i]
        end
        mul!(Υ2_hat, fwd, work)
        @inbounds for j in 1:nh
            Υ2_hat[j] *= invN
        end
        apply_sym!(C_Υ2, Υ2_hat, C_sym)

        # Step 2: compute Bernoulli constant B/g from Eq. (5.12) (crest = 1, trough = half_idx).
        # Note [f]_0^{π/k} = f(π/k) - f(0) and [C{Υ}]_0 includes the finite-depth mean ⟨Υ⟩/D.
        diff_C = C_Υ[half_idx] - C_Υ[1]
        diff_C2 = C_Υ2[half_idx] - C_Υ2[1]
        one_plus_δd = deep ? one(T) : (one(T) + δ / d)
        B_over_g = 2 * δ - ((one_plus_δd + σ * C_Υ[1]) / (σ * diff_C)) * H + diff_C2 / (2 * diff_C)

        # Step 3: assemble L{Υ} and N{Υ} in Fourier space (Eqs. 5.2-5.3):
        #   L_sym[j] = (B/g - 2δ) k_j - (1 + δ/d) σ⁻¹ tanh(k_j D)
        #   N{Υ}_hat[j] = ½ k_j (Υ²)_hat[j] + tanh(k_j D) (Υ C{Υ})_hat[j]
        @inbounds for i in 1:N_w
            work[i] = Υ[i] * C_Υ[i]
        end
        mul!(N_hat, fwd, work)
        @inbounds for j in 1:nh
            N_hat[j] *= invN
        end

        num_S = zero(T)
        den_S = zero(T)
        L_coeff_1 = B_over_g - 2 * δ
        L_coeff_2 = one_plus_δd / σ
        spec[1] = zero(Complex{T})
        max_res_L = zero(T)
        @inbounds for j in 2:nh
            L_j = L_coeff_1 * kw[j] - L_coeff_2 * Th_sym[j]
            N_j = (kw[j] / 2) * Υ2_hat[j] + Th_sym[j] * N_hat[j]
            wgt = (j == nh) ? one(T) : T(2)
            num_S += wgt * real(conj(Υ_hat[j]) * (L_j * Υ_hat[j]))
            den_S += wgt * real(conj(Υ_hat[j]) * N_j)
            N_hat[j] = N_j
            spec[j] = iszero(L_j) ? zero(Complex{T}) : N_j / L_j
            r_j = abs(L_j * Υ_hat[j] - N_j)
            isfinite(r_j) || error("Nonfinite Stokes residual at iteration $it.")
            if r_j > max_res_L
                max_res_L = r_j
            end
        end

        # Check residual in physical space on L{Υ} - N{Υ} (Eq. 4.11)
        res = max_res_L / max(one(T), H)
        if res <= tol_T && it > 1
            break
        end

        it == maxiter && error("Stokes solver did not converge in $it iterations (residual $res, tolerance $tol_T).")
        S_factor = num_S / den_S
        S2 = S_factor * S_factor
        @inbounds for j in 2:nh
            spec[j] *= S2
        end
        mul!(work, bwd, spec)

        # Renormalisation Eq. (5.5) with corrected trough argument α = π / k0 (index half_idx).
        crest_new = work[1]
        trough_new = work[half_idx]
        span = crest_new - trough_new
        span > zero(T) || throw(DomainError(span, "Stokes Petviashvili iteration collapsed."))
        scale_H = H / span
        @inbounds for i in 1:N_w
            Υ[i] = (work[i] - trough_new) * scale_H
        end
    end

    # Postprocessing (Eq. 5.13): c_E = √(g B_over_g) * ⟨ (1 + C{Ỹ}) / ((1 + C{Ỹ})² + Ỹ_α²) ⟩^{-1/2}
    # Recompute exact final Υ_hat, C_Υ, Ỹ_α on the converged profile:
    mul!(Υ_hat, fwd, Υ)
    @inbounds for j in 1:nh
        Υ_hat[j] *= invN
    end
    Υ_hat[1] = Complex{T}(real(Υ_hat[1]))
    D_strip = deep ? T(Inf) : σ * d
    C_sym[1] = zero(T)
    @inbounds for j in 2:nh
        C_sym[j] = kw[j] * strip_coth(kw[j], D_strip)
    end
    apply_sym!(C_Υ, Υ_hat, C_sym)
    # Ỹ_α:
    spec[1] = zero(Complex{T})
    @inbounds for j in 2:(nh - 1)
        spec[j] = im * kw[j] * Υ_hat[j]
    end
    spec[nh] = zero(Complex{T})
    mul!(work, bwd, spec)

    mean_ratio = zero(T)
    @inbounds for i in 1:N_w
        a_i = one(T) + C_Υ[i]
        b_i = work[i]
        mean_ratio += a_i / (a_i * a_i + b_i * b_i)
    end
    mean_ratio *= invN
    B_phys = g * B_over_g
    c_E = sqrt(B_phys / mean_ratio)
    c_S = σ * c_E

    # Assemble state on p's half-spectrum (harmonic stride `mode`, shifted by `phase`).
    # In zero-circulation laboratory frame: φ(ξ) = direction * c_E * (x(ξ) - ξ),
    # where x_hat[j] = H coth(k D) y_hat[j] = (-i coth(k D)) y_hat[j].
    θ = T(phase)
    y_out = zeros(Complex{T}, length(p.k))
    φ_out = zeros(Complex{T}, length(p.k))
    y_out[1] = Complex{T}(y_mean)
    n = 1
    while n * mode <= K && n + 1 < nh
        j = n * mode + 1
        yk = Complex{T}(real(Υ_hat[n + 1])) * cis(n * θ)
        y_out[j] = yk
        coth_val = strip_coth(p.k[j], D_strip)
        φ_out[j] = Complex{T}(direction) * c_E * (-im * coth_val * yk)
        n += 1
    end

    retained_height = 4 * sum(real(Υ_hat[j + 1]) for j in 1:2:(n - 1))
    info = (
        c_E = c_E,
        lab_speed = model_current(p) + direction * c_E,
        c_S = c_S,
        bernoulli = B_phys,
        strip_depth = D_strip,
        steepness = k0 * retained_height / 2,
        height = retained_height,
        requested_height = H,
        truncation_error = abs(H - retained_height),
        iterations = iters,
        residual = res,
    )
    if p isa DyachenkoConformalEuler
        return surface_to_rv(p, y_out, φ_out), c_E, info
    end
    return (y = y_out, φ = φ_out), c_E, info
end

"""
    solitary_wave(p; speed = nothing, froude = nothing, amplitude = nothing,
                  center = only(domain(p).lengths) / 2, direction = 1,
                  tol = nothing, maxiter = 800)

Return `(state, speed, info)` for an exact steady solitary gravity wave over a
flat finite depth `d`, computed in generic precision `T` by the
conformal Babenko–Petviashvili method of [Clamond and Dutykh (2013)](@cite:Clamond2013),
pp. 36–38, Eqs. (2.4)–(3.2), and rescaled exactly to the periodic box of
length `L` so that the conformal strip width obeys `D = d + ⟨y⟩` with unit mean
horizontal stretch.

Specify one of `froude = c / √(g d)` (with `1 < F ≲ 1.294`), `speed = c` in
m/s, or `amplitude = a` in metres (crest height above the undisturbed tail
level, solved by safeguarded secant search over `F` for `0 < a / d < 0.79`).
The periodic domain length `L` should be long enough for the exponential tails
to decay to rounding level (typically `L ⩾ 30 d` for moderate amplitudes).
In the zero-circulation periodic frame (`⟨φ_ξ⟩ = 0`), the exact periodic
travelling speed is `c_E = c_S · d / D`, where `c_S = F √(g d)` is the
infinite-line solitary speed relative to the undisturbed tails. The
laboratory speed is `info.lab_speed = U + direction * c_E`. The amplitude
is measured on the retained grid centred on the crest. The solver throws
if the iteration fails to converge or the target cannot be bracketed.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 60.0, points = 256, depth = 1.0, gravity = 9.81);

julia> u, c, info = solitary_wave(p; froude = 1.1);

julia> info.amplitude > 0.20 && info.residual < 1e-12
true
```
"""
function solitary_wave(
    p::ConformalEuler{T};
    speed::Union{Nothing, Real} = nothing,
    froude::Union{Nothing, Real} = nothing,
    amplitude::Union{Nothing, Real} = nothing,
    center::Real = only(p.domain.lengths) / 2,
    direction::Integer = 1,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 800,
) where {T <: AbstractFloat}
    d = p.domain.depth
    isfinite(d) || throw(ArgumentError(
        "Solitary gravity waves require finite water depth (depth < Inf)."))
    iszero(p.tension) && iszero(p.vorticity) || throw(ArgumentError(
        "solitary_wave computes pure gravity solitary waves; set tension = 0 and vorticity = 0."))
    direction in (-1, 1) || throw(ArgumentError("Got direction = $direction. Give +1 or −1."))
    supplied = count(!isnothing, (speed, froude, amplitude))
    supplied == 1 || throw(ArgumentError(
        "Specify exactly one of froude, speed, or amplitude."))

    g = p.domain.gravity
    L = only(p.domain.lengths)
    c0 = sqrt(g * d)
    tol_T = iteration_tolerance(T, tol, maxiter, 128)

    # Inner Babenko-Petviashvili solver at given Froude number F > 1 on strip depth d
    # and conformal period L_c chosen so physical period L_c * (1 + ⟨η⟩/d) = L.
    function solve_for_froude(F::T)
        isfinite(F) && F > one(T) || throw(ArgumentError("Froude number must exceed one (got $F)."))
        c_S = F * c0
        # Asymptotic decay rate κ solving tan(κ d) / (κ d) = F^2 (Eq. 3.1b):
        # Solve tan(u) = F^2 u on u ∈ (0, π/2) by bisection.
        u_lo = zero(T)
        u_hi = T(π) / 2 - sqrt(eps(T))
        for _ in 1:(precision(T) + 16)
            u_mid = (u_lo + u_hi) / 2
            if tan(u_mid) - F * F * u_mid < zero(T)
                u_lo = u_mid
            else
                u_hi = u_mid
            end
            abs(u_hi - u_lo) <= 8 * eps(T) && break
        end
        κ = (u_lo + u_hi) / (2 * d)

        N_s = p.N
        nh = N_s ÷ 2 + 1
        fwd, bwd = make_real_plans(T, N_s)
        invN = inv(T(N_s))
        η_hat = Vector{Complex{T}}(undef, nh)
        η2_hat = Vector{Complex{T}}(undef, nh)
        N_hat = Vector{Complex{T}}(undef, nh)
        spec = Vector{Complex{T}}(undef, nh)
        Cη = Vector{T}(undef, N_s)
        work = Vector{T}(undef, N_s)

        # Solve L_c iteratively alongside Petviashvili so L_phys = L_c * (1 + ⟨η⟩/d) = L.
        L_c = L
        η = Vector{T}(undef, N_s)
        for i in 1:N_s
            ξ = (i - 1) * L_c / N_s
            s = ξ > L_c / 2 ? ξ - L_c : ξ
            η[i] = d * (F * F - one(T)) * sech(κ * s / 2)^2
        end

        # Exclude the even-grid Nyquist coefficient throughout the iteration.
        kept = length(p.k)
        res = T(Inf)
        iters = 0
        for it in 1:maxiter
            iters = it
            mul!(η_hat, fwd, η)
            @inbounds for j in 1:nh
                η_hat[j] *= invN
            end
            if nh > kept
                η_hat[nh] = zero(Complex{T})
                spec[nh] = zero(Complex{T})
                if it == 1
                    copyto!(spec, η_hat)
                    mul!(η, bwd, spec)
                end
            end
            η_hat[1] = Complex{T}(real(η_hat[1]))
            mean_η = real(η_hat[1])
            L_c = L / (one(T) + mean_η / d)
            dk = 2 * T(π) / L_c

            # C{η} with C{1} = 1/d, C{e^{ikα}} = k coth(k d) e^{ikα} (Eq. 2.4).
            spec[1] = η_hat[1] / d
            @inbounds for j in 2:nh
                kj = (j - 1) * dk
                spec[j] = (kj * strip_coth(kj, d)) * η_hat[j]
            end
            mul!(Cη, bwd, spec)

            @inbounds for i in 1:N_s
                work[i] = η[i] * Cη[i]
            end
            mul!(N_hat, fwd, work)
            @inbounds for i in 1:N_s
                work[i] = η[i] * η[i]
            end
            mul!(η2_hat, fwd, work)
            @inbounds for j in 1:nh
                N_hat[j] *= invN
                η2_hat[j] *= invN
            end

            # Eq. (2.6): L{η} = c² η - g C⁻¹{η},  N{η} = g C⁻¹{η C{η}} + ½ g η².
            # Note C⁻¹(0) = d, C⁻¹(k) = tanh(k d) / k.
            num_S = zero(T)
            den_S = zero(T)
            max_r = zero(T)
            @inbounds for j in 1:kept
                Cinv_j = (j == 1) ? d : strip_tanh((j - 1) * dk, d) / ((j - 1) * dk)
                L_j = c_S * c_S - g * Cinv_j
                N_j = g * Cinv_j * N_hat[j] + (g / 2) * η2_hat[j]
                wgt = (j == 1 || (iseven(N_s) && j == nh)) ? one(T) : T(2)
                num_S += wgt * real(conj(η_hat[j]) * (L_j * η_hat[j]))
                den_S += wgt * real(conj(η_hat[j]) * N_j)
                spec[j] = N_j / L_j
                rj = abs(L_j * η_hat[j] - N_j)
                isfinite(rj) || error("Nonfinite solitary residual at iteration $it.")
                if rj > max_r
                    max_r = rj
                end
            end
            res = max_r / (c_S * c_S * max(one(T), maximum(abs, η)))
            if res <= tol_T && it > 2
                break
            end
            it == maxiter && error("Solitary solver did not converge in $it iterations (residual $res, tolerance $tol_T).")
            S_fac = num_S / den_S
            S2 = S_fac * S_fac
            nh > kept && (spec[nh] = zero(Complex{T}))
            @inbounds for j in 1:kept
                spec[j] *= S2
            end
            mul!(η, bwd, spec)
        end
        # Return exactly the even, band-limited profile used to measure the span.
        @inbounds for j in eachindex(η_hat)
            η_hat[j] = real(η_hat[j])
        end
        copyto!(spec, η_hat)
        mul!(η, bwd, spec)
        amp = η[1] - minimum(η)
        return η, η_hat, c_S, L_c, amp, res, iters
    end

    if isnothing(amplitude)
        F_val = isnothing(froude) ? T(speed) / c0 : T(froude)
        solution = solve_for_froude(F_val)
    else
        a_target = T(amplitude)
        zero(T) < a_target < T(79) * d / 100 || throw(ArgumentError(
            "Solitary amplitude must satisfy 0 < a < 0.79 d."))
        threshold = max(16 * tol_T, 64 * eps(T)) * d
        lo = one(T) + min(one(T) / 20, a_target / (4 * d))
        limit = T(1294) / 1000
        hi = min(limit, sqrt(one(T) + a_target / d) + one(T) / 20)
        a_lo = solve_for_froude(lo)[5]
        a_hi = solve_for_froude(hi)[5]
        while a_hi < a_target && hi < limit
            hi = min(limit, hi + one(T) / 25)
            a_hi = solve_for_froude(hi)[5]
        end
        a_lo <= a_target <= a_hi || throw(DomainError(a_target,
            "Could not bracket the requested solitary amplitude in [$a_lo, $a_hi]."))
        # Fall back to bisection if the interpolant stalls at an endpoint.
        for it in 1:(precision(T) + 16)
            fraction = (a_target - a_lo) / (a_hi - a_lo)
            if !isfinite(fraction) || iszero(it % 5)
                fraction = one(T) / 2
            end
            F_val = lo + fraction * (hi - lo)
            solution = solve_for_froude(F_val)
            a = solution[5]
            abs(a - a_target) <= threshold && break
            if a < a_target
                lo, a_lo = F_val, a
            else
                hi, a_hi = F_val, a
            end
        end
        abs(solution[5] - a_target) <= threshold || error(
            "Solitary amplitude $(solution[5]) missed target $a_target by more than $threshold.")
    end
    η, η_hat, c_S, L_c, amp, res, iters = solution
    mean_y = real(η_hat[1])
    D_strip = d + mean_y
    c_E = c_S * (d / D_strip)

    # Transfer modes onto p's retained half-spectrum shifted to `center` (crest at α = center):
    K = length(p.k) - 1
    y_out = zeros(Complex{T}, K + 1)
    φ_out = zeros(Complex{T}, K + 1)
    y_out[1] = Complex{T}(mean_y)
    xc = T(center)
    @inbounds for j in 2:(K + 1)
        yk = Complex{T}(real(η_hat[j])) * cis(-p.k[j] * xc)
        y_out[j] = yk
        coth_val = strip_coth(p.k[j], D_strip)
        φ_out[j] = Complex{T}(direction) * c_E * (-im * coth_val * yk)
    end

    info = (
        froude = F_val,
        lab_speed = p.current + direction * c_E,
        c_S = c_S,
        c_E = c_E,
        amplitude = amp,
        strip_depth = D_strip,
        conformal_period = L_c,
        tail_elevation = minimum(η),
        iterations = iters,
        residual = res,
    )
    return (y = y_out, φ = φ_out), c_E, info
end

"""
    peregrine_breather(p; amplitude, carrier_mode, focus_distance,
                       focus_time = nothing, taper_periods = 2,
                       group_periods = nothing, direction = 1, tol = nothing)

Return `(state, info)` for the deep-water Peregrine breather initial condition
of [Peregrine (1983)](@cite:Peregrine1983), p. 27, Eq. (6.7), in the spatial
wave-flume parametrization of [Shemer and Alperovich (2013)](@cite:Shemer2013b),
pp. 2–3, Eqs. (1)–(4), mapped accurately onto conformal labels via fixed-point
inversion of `y(α) = η(x(α))`.

The carrier has wavenumber `k₀ = 2π carrier_mode / L`, linear frequency
`ω₀ = √(g k₀ tanh(k₀d))`, group speed `c_g = dω₀/dk₀`, background surface amplitude
`ζ₀ = amplitude` (`a₀ = ζ₀ / √2`), and steepness `ε = a₀ k₀`. Optional
`group_periods` tapers the train symmetrically around the centre of the domain
over a finite packet width with `taper_periods` linear ramp wavelengths on each
side. When `focus_time` is omitted, `X₀ = focus_distance` sets the spatial
focus offset from the group centre. The field `focus_time` reports the
time shift used (zero by default), while `group_travel_time = X₀ / c_g`.
At finite depth the carrier and group speeds use the finite-depth dispersion
relation. The envelope remains a deep-water approximation.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 20.0, points = 256, depth = Inf, gravity = 9.81);

julia> u, info = peregrine_breather(p; amplitude = 0.01, carrier_mode = 20, focus_distance = 5.0);

julia> info.steepness > 0 && maximum(surface_elevation(p, u)) > 0.01
true
```
"""
function peregrine_breather(
    p::AbstractConformalProblem{T};
    amplitude::Real,
    carrier_mode::Integer,
    focus_distance::Real,
    focus_time::Union{Nothing, Real} = nothing,
    taper_periods::Real = 2,
    group_periods::Union{Nothing, Real} = nothing,
    direction::Integer = 1,
    tol::Union{Nothing, Real} = nothing,
) where {T <: AbstractFloat}
    L = only(p.domain.lengths)
    g = p.domain.gravity
    K = length(p.k) - 1
    1 <= carrier_mode < K || throw(ArgumentError(
        "Got carrier_mode = $carrier_mode. Give an integer between 1 and $(K - 1)."))
    direction in (-1, 1) || throw(ArgumentError("Got direction = $direction. Give +1 or −1."))
    ζ0 = T(amplitude)
    ζ0 > zero(T) || throw(ArgumentError("Amplitude must be positive."))
    k0 = p.k[carrier_mode + 1]
    λ0 = L / carrier_mode
    ω0 = sqrt(g * k0 * strip_tanh(k0, p.domain.depth))
    q = 2 * k0 * p.domain.depth
    cg = (ω0 / (2 * k0)) * (isfinite(q) ? one(T) + q / sinh(q) : one(T))
    a0 = ζ0 / sqrt(T(2))
    ε = a0 * k0
    X0 = T(focus_distance)
    t_shift = isnothing(focus_time) ? zero(T) : T(focus_time)
    x_center = L / 2
    half_width = isnothing(group_periods) ? L / 4 : (T(group_periods) * λ0) / 2
    taper_w = T(taper_periods) * λ0
    all(isfinite, (ζ0, X0, t_shift, half_width, taper_w)) &&
        half_width > zero(T) && taper_w >= zero(T) || throw(ArgumentError(
            "Give finite packet parameters, positive width and nonnegative taper."))
    taper_w = min(taper_w, half_width)

    function taper(dx::T)
        adx = abs(dx)
        adx >= half_width && return zero(T)
        if taper_w > zero(T) && adx > half_width - taper_w
            return (half_width - adx) / taper_w
        end
        return one(T)
    end

    function η_phys(x::T)
        dx = mod(x - x_center + L / 2, L) - L / 2
        w = taper(dx)
        iszero(w) && return zero(T)
        # Spatial Peregrine breather (Shemer & Alperovich 2013, Eq. 4) at t = 0:
        ξ_p = ε * ω0 * (dx / cg - t_shift)
        η_p = ε * ε * k0 * (dx - X0)
        A_p = -sqrt(T(2)) * (one(T) - 4 * (one(T) - 4im * η_p) / (one(T) + 4 * ξ_p * ξ_p + 16 * η_p * η_p)) * cis(-2 * η_p)
        return w * real(a0 * A_p * cis(direction * k0 * dx))
    end

    # Evaluate physical elevation on uniform grid to obtain exact Airy surface potential
    # φ̂(k) = -i direction * (g / ω_k) η̂(k), then transfer (η(x), φ(x)) to conformal labels.
    N_p = p.N
    x_grid = T[(j - 1) * L / N_p for j in 1:N_p]
    η_grid = T[η_phys(xv) for xv in x_grid]
    η_hat = analyse_real(η_grid, K + 1)
    φ_hat_phys = zeros(Complex{T}, K + 1)
    d = p.domain.depth
    @inbounds for j in 2:(K + 1)
        kj = p.k[j]
        ωj = sqrt(g * kj * strip_tanh(kj, d))
        φ_hat_phys[j] = -im * T(direction) * (g / ωj) * η_hat[j]
    end
    η_eval(xv) = eval_half_series(η_hat, p.k, T(xv))
    φ_eval(xv) = eval_half_series(φ_hat_phys, p.k, T(xv))
    u = conformal_state(p, η_eval, φ_eval; space = :graph, tol = tol)
    info = (
        carrier_wavenumber = k0,
        carrier_wavelength = λ0,
        carrier_frequency = ω0,
        group_speed = cg,
        steepness = ε,
        focus_time = t_shift,
        group_travel_time = X0 / cg,
    )
    return u, info
end

"""
    random_sea(p, spectrum; rng = Random.default_rng(), direction = 1,
               mean_level = 0, tol = nothing)

Return `(state, info)` for a random unidirectional sea state with prescribed
one-sided elevation variance spectrum `spectrum(k)` (`m³` per rad/m, so that
`⟨η²⟩ = ∑ S(k) Δk` over positive wavenumbers) mapped onto conformal coordinates on `p`.

Each resolved mode `k_j = 2π j / L` draws an independent uniform phase in
`[0, 2π)` with amplitude `√(2 S(k_j) Δk)` and linear Airy velocity potential
in direction `direction` (`+1` rightward, `−1` leftward), then solves the
exact conformal pullback `y(α) = η(x(α))` so the physical surface matches the
prescribed spectrum to rounding accuracy.

```jldoctest
julia> using ConformalWaterWaves, Random

julia> p = ConformalEuler(length = 2π, points = 64, depth = Inf, gravity = 1.0);

julia> S(k) = (2 <= k <= 6) ? 1e-4 / k^3 : 0.0;

julia> u, info = random_sea(p, S; rng = Xoshiro(7));

julia> info.significant_height > 0 && isfinite(energy(p, u))
true
```
"""
function random_sea(
    p::AbstractConformalProblem{T},
    spectrum;
    rng::AbstractRNG = Random.default_rng(),
    direction::Integer = 1,
    mean_level::Real = zero(T),
    tol::Union{Nothing, Real} = nothing,
) where {T <: AbstractFloat}
    direction in (-1, 1) || throw(ArgumentError("Got direction = $direction. Give +1 or −1."))
    L = only(p.domain.lengths)
    g = p.domain.gravity
    d = p.domain.depth
    K = length(p.k) - 1
    Δk = 2 * T(π) / L
    η_hat = zeros(Complex{T}, K + 1)
    φ_hat = zeros(Complex{T}, K + 1)
    η_hat[1] = Complex{T}(T(mean_level))
    var_sum = zero(T)
    for j in 2:(K + 1)
        kj = p.k[j]
        Sk = T(spectrum(kj))
        Sk >= zero(T) && isfinite(Sk) || throw(ArgumentError(
            "Spectrum value at k = $kj must be finite and nonnegative (got $Sk)."))
        iszero(Sk) && continue
        amp = sqrt(2 * Sk * Δk)
        ph = 2 * T(π) * rand(rng, T)
        c_j = (amp / 2) * cis(ph)
        η_hat[j] = c_j
        ωj = dispersion_frequency(p, kj; direction = direction)
        U = hasproperty(p, :current) ? getproperty(p, :current) : zero(T)
        Gj = kj * strip_tanh(kj, d)
        φ_hat[j] = (-im * (ωj - kj * U) / Gj) * c_j
        var_sum += Sk * Δk
    end
    η_eval(xv) = eval_half_series(η_hat, p.k, T(xv))
    φ_eval(xv) = eval_half_series(φ_hat, p.k, T(xv))
    u = conformal_state(p, η_eval, φ_eval; space = :graph, mean_level = T(mean_level), tol = tol)
    info = (
        variance = var_sum,
        significant_height = 4 * sqrt(var_sum),
    )
    return u, info
end

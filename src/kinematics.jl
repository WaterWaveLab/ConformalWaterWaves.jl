# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Free-surface and interior fluid kinematics, curvature, velocity gradients,
# fixed-abscissa Eulerian wave probes, exact bed pressure, and full interior
# velocity, material acceleration, and dynamic/total pressure reconstruction
# via conformal strip inversion.

# Evaluate Z_t|ζ (without ramp α + i β) and its α-derivative Z_t'|ζ inside the strip.
function eval_map_time_deriv(
    ydot_modes::AbstractVector{Complex{T}},
    heff_modes::Union{Nothing, AbstractVector{Complex{T}}},
    mean_xdot::T,
    k::AbstractVector{T},
    k_bed::AbstractVector{T},
    D::T,
    α::T,
    β::T,
) where {T <: AbstractFloat}
    Xt = mean_xdot
    Yt = real(ydot_modes[1])
    Xt_α = zero(T)
    Yt_α = zero(T)
    @inbounds for j in 2:length(ydot_modes)
        kj = k[j]
        yj = ydot_modes[j]
        iszero(yj) && continue
        z = yj * cis(kj * α)
        zr, zi = real(z), imag(z)
        cs = strip_cosh_over_sinh(kj, D, β)
        ss = strip_sinh_ratio(kj, D, β)
        Xt += 2 * cs * zi
        Yt += 2 * ss * zr
        Xt_α += 2 * kj * cs * zr
        Yt_α -= 2 * kj * ss * zi
    end
    if !isnothing(heff_modes) && isfinite(D)
        @inbounds for j in 2:length(heff_modes)
            kj = k_bed[j]
            hj = heff_modes[j]
            iszero(hj) && continue
            z = hj * cis(kj * α)
            zr, zi = real(z), imag(z)
            bc = strip_bed_cosh_over_sinh(kj, D, β)
            bs = strip_bed_sinh_ratio(kj, D, β)
            Xt += 2 * bc * zi
            Yt -= 2 * bs * zr
            Xt_α += 2 * kj * bc * zr
            Yt_α += 2 * kj * bs * zi
        end
    end
    return Complex{T}(Xt, Yt), Complex{T}(Xt_α, Yt_α)
end

# Extract (y_modes, φ_modes, h_modes, f_modes, D, x_surf_grid, x_bed_grid, single_valued)
# uniformly across all five conformal problem types.
function surface_representation_data(p::AbstractConformalProblem{T}, u; t::Real = zero(T)) where {T <: AbstractFloat}
    check_state(p, u)
    if p isa DyachenkoConformalEuler
        rec = reconstruct_surface_from_rv(p, u; n = p.M)
        sv, _, _ = is_single_valued_certified(p, u; t = t)
        return (
            y_modes = rec.y_modes,
            φ_modes = rec.φ_modes,
            h_modes = nothing,
            f_modes = nothing,
            k_bed = p.k,
            D = T(Inf),
            x_surf = rec.x,
            x_bed = nothing,
            single_valued = sv,
            geom = rec,
        )
    end
    geom = evaluate_geometry(p, u; t = T(t))
    sv, _, _ = is_single_valued_certified(p, u; t = t)
    k_bed = p isa VariableBedConformalEuler ? p.k_bed : p.k
    # The periodic part of the potential carries the part of the bed
    # flux left over after removing the uniform current.
    f_modes = nothing
    if p isa VariableBedConformalEuler && (p.moving || !iszero(p.current))
        f_modes = analyse_real(geom.f, length(k_bed))
        @. f_modes -= p.current * im * k_bed * geom.h_modes
    end
    return (
        y_modes = host_array(u.y),
        φ_modes = host_array(u.φ),
        h_modes = geom.h_modes,
        f_modes = f_modes,
        k_bed = k_bed,
        D = geom.D,
        x_surf = geom.x,
        x_bed = geom.x_b,
        single_valued = sv,
        geom = geom,
    )
end

"""
    surface_nodes(p, u; t = 0, n = p.N)

Return the physical free-surface coordinates `(x, z)` in metres along the
uniform conformal label grid `α_j = j L / n` (`0 ⩽ j < n`).

Because every conformal solver uses the `ParametricSurface` representation of
`WaterWaveBase`, `surface_nodes` remains well-defined and exact even when the
free surface becomes vertical or overturns (`x_α ⩽ 0`), as in steep Crapper
capillary waves ([Crapper (1957)](@cite:Crapper1957), pp. 537–539) or plunging
gravity breakers ([Dyachenko et al. (1996)](@cite:Dyachenko1996a), pp. 76–77).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.01);

julia> x, z = surface_nodes(p, u);

julia> length(x) == 32 && maximum(abs, z) ≈ 0.01
true
```
"""
function surface_nodes(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    n >= p.N || throw(ArgumentError("Surface sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    if !nonlinear_model(p)
        x = T[(j - 1) * L / n for j in 1:n]
        z = synth_real(data.y_modes, Int(n))
        return x, z
    end
    nh = Int(n) ÷ 2 + 1
    x_hat = zeros(Complex{T}, nh)
    y_hat = zeros(Complex{T}, nh)
    y_hat[1] = data.y_modes[1]
    D = data.D
    @inbounds for j in 2:length(data.y_modes)
        yj = data.y_modes[j]
        y_hat[j] = yj
        x_hat[j] = (-im * strip_coth(p.k[j], D)) * yj
    end
    if !isnothing(data.h_modes) && isfinite(D)
        @inbounds for j in 2:min(length(data.h_modes), nh)
            x_hat[j] += (-im * strip_csch(data.k_bed[j], D)) * data.h_modes[j]
        end
    end
    _, bwd = make_real_plans(T, Int(n))
    dx = Vector{T}(undef, Int(n))
    z = Vector{T}(undef, Int(n))
    mul!(dx, bwd, x_hat)
    mul!(z, bwd, y_hat)
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    x = Vector{T}(undef, Int(n))
    @inbounds for j in 1:Int(n)
        x[j] = (j - 1) * L / n + dx[j] + x_shift
    end
    return x, z
end

"""
    surface_elevation(p, u; t = 0)

Return the free-surface elevation `η(x_j)` in metres sampled on the uniform
physical grid `x_j = j L / N` (`0 ⩽ j < N`) by inverting the conformal surface
map `x(α) = x_j`.

Throws `OverturningSurfaceError` whenever the free surface reaches a
vertical tangent or overhangs (`min(x_α) ⩽ 0`), directing callers to
[`surface_nodes`](@ref) instead.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.01);

julia> length(surface_elevation(p, u)) == 32
true
```
"""
function surface_elevation(p::AbstractConformalProblem{T}, u; t::Real = zero(T)) where {T <: AbstractFloat}
    data = surface_representation_data(p, u; t = t)
    if !nonlinear_model(p)
        return synth_real(data.y_modes, p.N)
    end
    data.single_valued || throw(OverturningSurfaceError())
    L = only(p.domain.lengths)
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    η = Vector{T}(undef, p.N)
    for j in 1:p.N
        xj = (j - 1) * L / p.N - x_shift
        α, _, _ = invert_surface_abscissa(
            data.x_surf .- x_shift, L, data.y_modes, data.h_modes, p.k, data.k_bed, data.D, xj)
        _, yj, _, _ = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
        η[j] = yj
    end
    return η
end

"""
    surface_potential(p, u; t = 0, n = p.N)

Return the surface velocity potential `φ(α_j)` in m²/s at the uniform conformal
label grid `α_j = j L / n` (`0 ⩽ j < n`), matching the node ordering of
[`surface_nodes`](@ref) ([Zakharov (1968)](@cite:Zakharov1968), p. 190).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.01);

julia> length(surface_potential(p, u)) == 32
true
```
"""
function surface_potential(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    n >= p.N || throw(ArgumentError("Surface sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    data = surface_representation_data(p, u; t = t)
    return synth_real(data.φ_modes, Int(n))
end

"""
    surface_velocity(p, u; t = 0, n = p.N)

Return the Cartesian surface fluid velocity components `(u_s, w_s)` in m/s at
the `n` conformal surface nodes of [`surface_nodes`](@ref), where `u_s` is
horizontal and `w_s` is positive upward.

On a nonlinear free surface with `Z_α = A + i B`, `J = A² + B²`, `P = φ_α`,
and `G = Φ_β|top`, the complex velocity `W = F_α / Z_α = (P − i G) / (A + i B) = u − i w`
gives `u = (P A − G B) / J + U` and `w = (P B + G A) / J`
([Dyachenko et al. (1996)](@cite:Dyachenko1996a), p. 76;
[Li, Hyman, and Choi (2004)](@cite:Li2004), p. 308), remaining smooth across
vertical tangents and overturning crests.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> us, ws = surface_velocity(p, u);

julia> isapprox(maximum(abs, us), 1e-4; rtol = 1e-3) && isapprox(maximum(abs, ws), 1e-4; rtol = 1e-3)
true
```
"""
function surface_velocity(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    n >= p.N || throw(ArgumentError("Surface sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    U = model_current(p)
    Ω = shear_rate(p)
    us = Vector{T}(undef, Int(n))
    ws = Vector{T}(undef, Int(n))
    if !nonlinear_model(p)
        for j in 1:Int(n)
            α = (j - 1) * L / n
            _, y_val, _, _ = eval_conformal_map(data.y_modes, nothing, p.k, p.k, data.D, α, zero(T))
            _, P, G, _, _ = eval_potential_derivatives(data.φ_modes, nothing, p.k, p.k, data.D, α, zero(T))
            us[j] = P + U + Ω * y_val
            ws[j] = G
        end
        return us, ws
    end
    for j in 1:Int(n)
        α = (j - 1) * L / n
        _, y_val, A, B = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
        _, P, G, _, _ = eval_potential_derivatives(data.φ_modes, data.f_modes, p.k, data.k_bed, data.D, α, zero(T))
        J = A * A + B * B
        us[j] = (P * A - G * B) / J + U + Ω * y_val
        ws[j] = (P * B + G * A) / J
    end
    return us, ws
end

"""
    surface_velocity_gradients(p, u; t = 0, n = p.N)

Return the physical spatial velocity gradients `(u_x, w_x, u_z, w_z)` in s⁻¹ at
the `n` conformal surface nodes of [`surface_nodes`](@ref).

From the analyticity of `W(z) = u − i w` in irrotational flow
(`u_x + w_z = 0`, `w_x − u_z = 0`), differentiating `W = F_α / Z_α` along the
conformal parameter gives `W_z = (F_αα − W Z_αα) / Z_α² = u_x − i w_x`, so
`u_x = Re(W_z)`, `w_x = −Im(W_z)`, `u_z = w_x`, and `w_z = −u_x` (adding the
uniform vertical shear `Ω` to `u_z` when constant vorticity is present).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> ux, wx, uz, wz = surface_velocity_gradients(p, u);

julia> maximum(abs, ux .+ wz) < 1e-16 && maximum(abs, wx .- uz) < 1e-16
true
```
"""
function surface_velocity_gradients(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    n >= p.N || throw(ArgumentError("Surface sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    Ω = shear_rate(p)
    ux = Vector{T}(undef, Int(n))
    wx = Vector{T}(undef, Int(n))
    uz = Vector{T}(undef, Int(n))
    wz = Vector{T}(undef, Int(n))
    for j in 1:Int(n)
        α = (j - 1) * L / n
        if !nonlinear_model(p)
            _, _, _, P_α, G_α = eval_potential_derivatives(data.φ_modes, nothing, p.k, p.k, data.D, α, zero(T))
            ux[j] = P_α
            wx[j] = G_α
            uz[j] = G_α + Ω
            wz[j] = -P_α
        else
            _, _, A, B = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
            A_α, B_α = eval_conformal_map_d2(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
            _, P, G, P_α, G_α = eval_potential_derivatives(data.φ_modes, data.f_modes, p.k, data.k_bed, data.D, α, zero(T))
            Zp = Complex{T}(A, B)
            Zpp = Complex{T}(A_α, B_α)
            Fp = Complex{T}(P, -G)
            Fpp = Complex{T}(P_α, -G_α)
            W = Fp / Zp
            Wz = (Fpp - W * Zpp) / (Zp * Zp)
            ux[j] = real(Wz)
            wx[j] = -imag(Wz)
            uz[j] = wx[j] + Ω
            wz[j] = -ux[j]
        end
    end
    return ux, wx, uz, wz
end

"""
    surface_curvature(p, u; t = 0, n = p.N)

Return the signed curvature `κ = (x_α y_αα − y_α x_αα) / (x_α² + y_α²)^(3/2)`
in m⁻¹ at the `n` conformal surface nodes of [`surface_nodes`](@ref).

The sign is negative at a concave-downward crest and positive in a trough, so
that capillary pressure enters the dynamic Bernoulli equation as `+(σ / ρ) κ`
([Crapper (1957)](@cite:Crapper1957), p. 533;
[Milewski, Vanden-Broeck, and Wang (2010)](@cite:Milewski2010), p. 429).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> isapprox(surface_curvature(p, u)[1], -1e-4; rtol = 1e-3)
true
```
"""
function surface_curvature(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    n >= p.N || throw(ArgumentError("Surface sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    κ = Vector{T}(undef, Int(n))
    for j in 1:Int(n)
        α = (j - 1) * L / n
        if !nonlinear_model(p)
            _, B_α = eval_conformal_map_d2(data.y_modes, nothing, p.k, p.k, data.D, α, zero(T))
            κ[j] = B_α
        else
            _, _, A, B = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
            A_α, B_α = eval_conformal_map_d2(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
            J = A * A + B * B
            κ[j] = (A * B_α - B * A_α) / (J * sqrt(J))
        end
    end
    return κ
end

"""
    normal_velocity(p, u; t = 0, n = p.N)

Return the outward unit-normal fluid velocity `u_n = (Φ_β − (U + Ωy)y_α) / √J` in m/s at the
`n` conformal surface nodes of [`surface_nodes`](@ref), positive out of the
water.

This definition remains exact across vertical tangents and overturning crests
where a graph-based Dirichlet–Neumann flux diverges.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> isapprox(maximum(abs, normal_velocity(p, u)), 1e-4; rtol = 1e-3)
true
```
"""
function normal_velocity(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    n >= p.N || throw(ArgumentError("Surface sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    un = Vector{T}(undef, Int(n))
    for j in 1:Int(n)
        α = (j - 1) * L / n
        _, P, G, _, _ = eval_potential_derivatives(data.φ_modes, data.f_modes, p.k, data.k_bed, data.D, α, zero(T))
        if !nonlinear_model(p)
            un[j] = G - model_current(p)*eval_half_series_deriv(data.y_modes, p.k, α, 1)
        else
            _, y, A, B = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
            un[j] = (G - (model_current(p) + shear_rate(p)*y)*B) / hypot(A, B)
        end
    end
    return un
end

"""
    dirichlet_neumann(p, u; t = 0)

Return the vertical surface flux `∂η/∂t = w − u η_x = (Φ_β − (U + Ωy)y_α) / x_α` in m/s
resampled at the uniform physical abscissae `x_j = j L / N`
([Craig and Sulem (1993)](@cite:Craig1993), pp. 74–75, Eqs. (2.4)–(2.5)).

Throws `OverturningSurfaceError` when the free surface reaches a
vertical tangent or folds over (`min(x_α) ⩽ 0`).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> isapprox(maximum(abs, dirichlet_neumann(p, u)), 1e-4; rtol = 1e-3)
true
```
"""
function dirichlet_neumann(p::AbstractConformalProblem{T}, u; t::Real = zero(T)) where {T <: AbstractFloat}
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    nonlinear_model(p) || return normal_velocity(p, u; t)
    data.single_valued || throw(OverturningSurfaceError())
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    out = Vector{T}(undef, p.N)
    for j in 1:p.N
        xj = (j - 1) * L / p.N - x_shift
        α, _, A = invert_surface_abscissa(
            data.x_surf .- x_shift, L, data.y_modes, data.h_modes, p.k, data.k_bed, data.D, xj)
        _, _, G, _, _ = eval_potential_derivatives(data.φ_modes, data.f_modes, p.k, data.k_bed, data.D, α, zero(T))
        y = eval_half_series(data.y_modes, p.k, α)
        B = eval_half_series_deriv(data.y_modes, p.k, α, 1)
        out[j] = (G - (model_current(p) + shear_rate(p)*y)*B) / A
    end
    return out
end

"""
    bed_nodes(p, u; t = 0, n = p.N)

Return the physical seabed coordinates `(x_b, z_b)` in metres along the lower
boundary `β = −D` of the conformal strip at `n` uniform labels. Throws an
`ArgumentError` on infinite-depth problems.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.5, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 0.01);

julia> xb, zb = bed_nodes(p, u);

julia> all(z -> z ≈ -1.5, zb)
true
```
"""
function bed_nodes(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    isfinite(p.domain.depth) || throw(ArgumentError("Infinite-depth problems have no seabed."))
    n >= p.N || throw(ArgumentError("Bed sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    xb = Vector{T}(undef, Int(n))
    zb = Vector{T}(undef, Int(n))
    if !nonlinear_model(p)
        return T[(j - 1)*L/n for j in 1:n], fill(-data.D, n)
    end
    for j in 1:Int(n)
        α = (j - 1) * L / n
        X, Y, _, _ = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, -data.D)
        xb[j] = X + x_shift
        zb[j] = Y
    end
    return xb, zb
end

"""
    probe_values(p, u, positions; t = 0)

Evaluate the Eulerian free-surface elevation `y` (m), conformal label `α` (m),
and horizontal and vertical surface fluid velocities `(u, w)` (m/s) at fixed
physical horizontal abscissae `positions` (modulo `L`) by safeguarded
Newton–bisection inversion of the conformal surface map.

Throws `OverturningSurfaceError` whenever the free surface is folded
or vertically tangent (`min(x_α) ⩽ 0`).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> rec = only(probe_values(p, u, [0.0]));

julia> isapprox(rec.y, 1e-4; rtol = 1e-3)
true
```
"""
function probe_values(p::AbstractConformalProblem{T}, u, positions; t::Real = zero(T)) where {T <: AbstractFloat}
    data = surface_representation_data(p, u; t = t)
    data.single_valued || throw(OverturningSurfaceError())
    L = only(p.domain.lengths)
    U = model_current(p)
    Ω = shear_rate(p)
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    x_base = data.x_surf .- x_shift
    return map(positions) do xp_raw
        xp = T(xp_raw)
        isfinite(xp) || throw(ArgumentError("Nonfinite probe position $xp_raw."))
        if !nonlinear_model(p)
            α = mod(xp, L)
            _, yv, _, _ = eval_conformal_map(data.y_modes, nothing, p.k, p.k, data.D, α, zero(T))
            _, P, G, _, _ = eval_potential_derivatives(data.φ_modes, nothing, p.k, p.k, data.D, α, zero(T))
            return (x = xp, α = α, y = yv, u = P + U + Ω * yv, w = G)
        end
        α, _, _ = invert_surface_abscissa(x_base, L, data.y_modes, data.h_modes, p.k, data.k_bed, data.D, xp - x_shift)
        _, yv, A, B = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, zero(T))
        _, P, G, _, _ = eval_potential_derivatives(data.φ_modes, data.f_modes, p.k, data.k_bed, data.D, α, zero(T))
        J = A * A + B * B
        return (x = xp, α = α, y = yv, u = (P * A - G * B) / J + U + Ω * yv, w = (P * B + G * A) / J)
    end
end

function interior_label(p, data, x, z, L, shift, xs, xb, idx)
    if nonlinear_model(p)
        return invert_conformal_point(data.y_modes, data.h_modes, p.k, data.k_bed,
            L, data.D, x - shift, z, data.single_valued, xs, xb, idx, p.N)
    end
    isfinite(x) && isfinite(z) || throw(DomainError((x,z), "Use finite coordinates."))
    α = mod(x, L)
    tol = 32eps(eltype(p.k))*max(one(L), L, abs(z))
    abs(z - eval_half_series(data.y_modes, p.k, α)) <= tol && return α, zero(z), :surface
    -data.D - tol <= z <= tol || throw(DomainError((x,z), "Point lies outside the linear strip."))
    return α, clamp(z, -data.D, zero(z)), :interior
end

"""
    subsurface_velocity(p, u, points; t = 0)

Return a vector of fluid velocity pairs `(u, w)` in m/s at each interior or
boundary point `(x, z)` in `points`, computed by inverting the holomorphic
conformal map `Z(α + i β) = x + i z` and evaluating `W = F'(ζ) / Z'(ζ) = u − i w`
in generic precision `T` ([Clamond and Constantin (2013)](@cite:Clamond2013a);
[Dutykh and Clamond (2014)](@cite:Dutykh2013b)).

Throws a `DomainError` if any requested point lies outside the fluid domain
(above the free surface or below the seabed). Works on both single-valued and
overhanging fluid domains. Linear models use the unperturbed strip from
the bed to zero. A point supplied exactly on the plotted linear elevation
is interpreted as a request for its surface trace at zero.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> vel = only(subsurface_velocity(p, u, [(0.0, -0.5)]));

julia> vel[1] > 0 && abs(vel[2]) < 1e-12
true
```
"""
function subsurface_velocity(p::AbstractConformalProblem{T}, u, points; t::Real = zero(T)) where {T <: AbstractFloat}
    data = surface_representation_data(p, u; t = t)
    L = only(p.domain.lengths)
    U = model_current(p)
    Ω = shear_rate(p)
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    x_base = data.x_surf .- x_shift
    xb_base = isnothing(data.x_bed) ? nothing : (data.x_bed .- x_shift)
    out = Vector{Tuple{T, T}}(undef, length(points))
    for (idx, pt) in enumerate(points)
        xp, zp = T(pt[1]), T(pt[2])
        α, β, _ = interior_label(p, data, xp, zp, L, x_shift, x_base, xb_base, idx)
        _, P, G, _, _ = eval_potential_derivatives(data.φ_modes, data.f_modes, p.k, data.k_bed, data.D, α, β)
        if !nonlinear_model(p)
            out[idx] = (P + U + Ω*zp, G)
            continue
        end
        _, _, A, B = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, β)
        J = A * A + B * B
        u_val = (P * A - G * B) / J + U + Ω * zp
        w_val = (P * B + G * A) / J
        out[idx] = (u_val, w_val)
    end
    return out
end

# Helper to compute deterministic time-derivative modes (ẏ_modes, φ̇_full_modes,
# heff_modes, f_eff_modes, mean_xdot) needed for fixed-point material acceleration
# and dynamic Bernoulli pressure without finite-differencing in time.
function kinematics_time_modes(p::AbstractConformalProblem{T}, u, data, t::T) where {T <: AbstractFloat}
    has_noise(p) && throw(ArgumentError(
        "Instantaneous material acceleration and dynamic pressure are undefined under white-noise forcing."))
    has_losses(p) && throw(ArgumentError(
        "Inviscid Bernoulli pressure and material acceleration require zero artificial damping and filter loss."))
    !iszero(shear_rate(p)) && throw(ArgumentError(
        "Bernoulli interior pressure recovery assumes irrotational flow (vorticity = 0)."))

    if p isa DyachenkoConformalEuler
        # Reconstruct flat deep-water ConformalEuler temporarily to obtain exact (ẏ, φ̇_full).
        p_flat = ConformalEuler(p.domain; padding = p.padding, regime_check = :off)
        u_surf = (y = data.y_modes, φ = data.φ_modes)
        du_surf = (y = similar(u_surf.y), φ = similar(u_surf.φ))
        info = compute_full_rhs!(du_surf, p_flat, u_surf, t)
        φdot_full = copy(du_surf.φ)
        φdot_full[1] = Complex{T}(info.mean_rphi)
        return (
            ydot_modes = du_surf.y,
            φdot_full_modes = φdot_full,
            heff_modes = nothing,
            f_eff_modes = nothing,
            mean_xdot = info.mean_xdot,
            g_t = p.domain.gravity,
            K_e = zero(T),
        )
    end

    u_host = (y = data.y_modes, φ = data.φ_modes)
    du = (y = similar(u_host.y), φ = similar(u_host.φ))
    info = compute_full_rhs!(du, p, u_host, t)
    φdot_full = copy(du.φ)
    φdot_full[1] = Complex{T}(info.mean_rphi)

    heff_modes = nothing
    f_eff_modes = nothing
    if p isa VariableBedConformalEuler
        # Only the imposed geometric flux is projected to the bed band.
        # A_b and Φ_αα can also contain higher surface harmonics.
        k = bed_wave_numbers(p)
        mb = length(p.k_bed)
        dh = analyse_real(info.hdot,mb)
        heff_modes = analyse_real(info.hdot .- info.Ddot .* data.geom.A_b,length(k))
        f_eff_modes = zeros(Complex{T},length(k))
        if p.moving
            # Differentiate −b_t(X_b,t) A_b at fixed label.
            dx = analyse_real(info.xdot_b,length(k))
            dA = synth_real(im .* k .* dx,p.M)
            df = similar(info.xdot_b)
            for i in eachindex(df)
                x = data.geom.x_b[i]
                dbt = eval_bed_tt(p,x,t) + eval_bed_xt(p,x,t)*info.xdot_b[i]
                df[i] = -dbt*data.geom.A_b[i] - bed_time(p,x,t)*dA[i]
            end
            f_eff_modes[1:mb] .= analyse_real(df,mb)
        end
        # The periodic potential has flux f − U h_α. Its fixed-strip
        # derivative is ḟ − U ḣ_α − Ḋ Φ_αα at β = −D.
        for j in 2:length(k)
            q = k[j]
            j <= mb && (f_eff_modes[j] -= im*q*p.current*dh[j])
            f = isnothing(data.f_modes) ? zero(Complex{T}) : mode_or_zero(data.f_modes,j)
            Φaa = q*strip_tanh(q,data.D)*f - q^2*strip_sech(q,data.D)*mode_or_zero(data.φ_modes,j)
            f_eff_modes[j] -= info.Ddot*Φaa
        end
    elseif isfinite(data.D) && !iszero(info.Ddot)
        # Even on a flat finite-depth bed, the moving strip depth D(t) = d + y₀(t)
        # contributes exact boundary rates at β = −D(t):
        #   h_eff = −Ḋ A_b  =>  (h_eff)_j = −Ḋ k_j csch(k_j D) y_j  (j ⩾ 2),
        #   f_eff = −Ḋ Φ_{αα}|bed  =>  (f_eff)_j = +Ḋ k_j² sech(k_j D) φ_j  (j ⩾ 2).
        m = length(p.k)
        heff_modes = zeros(Complex{T}, m)
        f_eff_modes = zeros(Complex{T}, m)
        Ddot = info.Ddot
        D = data.D
        @inbounds for j in 2:m
            kj = p.k[j]
            heff_modes[j] = (-Ddot * kj * strip_csch(kj, D)) * data.y_modes[j]
            f_eff_modes[j] = (Ddot * kj * kj * strip_sech(kj, D)) * data.φ_modes[j]
        end
    end

    g_t = p isa FaradayConformalEuler ? gravity_at(p, t) : p.domain.gravity
    K_e = p isa ElectrohydrodynamicConformalEuler ? (p.domain.density * p.chi / 2) : zero(T)
    return (
        ydot_modes = du.y,
        φdot_full_modes = φdot_full,
        heff_modes = heff_modes,
        f_eff_modes = f_eff_modes,
        mean_xdot = info.mean_xdot,
        g_t = g_t,
        K_e = K_e,
    )
end

# Recover velocity, material acceleration and pressure from a common
# trace. At first order only advection by the background current survives.
function point_kinematics(p, data, tm, α, β, z, patm)
    U, ρ = model_current(p), p.domain.density
    _, P, G, Pα, Gα = eval_potential_derivatives(data.φ_modes, data.f_modes,
                                                 p.k, data.k_bed, data.D, α, β)
    k_time = p isa VariableBedConformalEuler ? bed_wave_numbers(p) : p.k
    Φt, Pt, Gt, _, _ = eval_potential_derivatives(tm.φdot_full_modes, tm.f_eff_modes,
                                                  p.k, k_time, data.D, α, β)
    Fp, Fpp, Ftp = complex(P, -G), complex(Pα, -Gα), complex(Pt, -Gt)
    if nonlinear_model(p)
        _, _, A, B = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, β)
        Zp = complex(A, B)
        Zpp = complex(eval_conformal_map_d2(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, β)...)
        Zt, Ztp = eval_map_time_deriv(tm.ydot_modes, tm.heff_modes, tm.mean_xdot,
                                      p.k, k_time, data.D, α, β)
        V = Fp / Zp
        W = V + U
        Wp = (Fpp - V*Zpp) / Zp
        acc = (Ftp + (conj(W) - Zt)*Wp - V*Ztp) / Zp
        pd = -ρ*(Φt - real(V*Zt) + U*real(V) + abs2(V)/2)
    else
        W = Fp + U
        acc = Ftp + U*Fpp
        pd = -ρ*(Φt + U*P)
    end
    return (velocity = (real(W), -imag(W)), acceleration = (real(acc), -imag(acc)),
            pressure = pd, total_pressure = patm - tm.K_e - ρ*tm.g_t*z + pd)
end

"""
    subsurface_kinematics(p, u, points; t = 0, p_atm = 0)

Return a vector of named tuples `(velocity = (u, w), acceleration = (a_x, a_z),
pressure = p_dyn, total_pressure = p_total)` in SI units (m/s, m/s², Pa, Pa) at
each interior or boundary point `(x, z)` in `points`.

Write W for the total complex velocity and F for the periodic potential.
The Eulerian derivative is `H_phys = F_t|ζ − (W − U) Z_t|ζ`. The dynamic
pressure is `p_dyn = −ρ (Re H_phys + (|W|² − U²)/2)` and the total is
`p_total = p_atm − ρ χ / 2 − ρ g_eff(t) z + p_dyn`. Linear models keep
first-order terms only. Noise, artificial losses and nonzero shear are
excluded from this inviscid, irrotational reconstruction
([Clamond (2013)](@cite:Clamond2013b); [Dutykh and Clamond (2014)](@cite:Dutykh2013b)).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 9.81, density = 1000.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> rec = only(subsurface_kinematics(p, u, [(0.0, -0.5)]));

julia> isfinite(rec.pressure) && rec.total_pressure > 4000.0
true
```
"""
function subsurface_kinematics(
    p::AbstractConformalProblem{T},
    u,
    points;
    t::Real = zero(T),
    p_atm::Real = zero(T),
) where {T <: AbstractFloat}
    t_T = T(t)
    patm_T = T(p_atm)
    data = surface_representation_data(p, u; t = t_T)
    tm = kinematics_time_modes(p, u, data, t_T)
    L = only(p.domain.lengths)
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    x_base = data.x_surf .- x_shift
    xb_base = isnothing(data.x_bed) ? nothing : (data.x_bed .- x_shift)

    out = Vector{NamedTuple{(:velocity, :acceleration, :pressure, :total_pressure),
                            Tuple{Tuple{T, T}, Tuple{T, T}, T, T}}}(undef, length(points))
    for (idx, pt) in enumerate(points)
        xp, zp = T(pt[1]), T(pt[2])
        α, β, _ = interior_label(p, data, xp, zp, L, x_shift, x_base, xb_base, idx)
        q = point_kinematics(p, data, tm, α, β, zp, patm_T)
        δ = zp + p.domain.depth
        if !(p isa VariableBedConformalEuler) && isfinite(δ) &&
            zero(T) < δ < sqrt(sqrt(eps(T)))*min(p.domain.depth,inv(p.k[end]))
            # Dynamic pressure is even about a horizontal bed. Integrate
            # ∂z p_dyn = −ρ a_z with the odd acceleration, retaining the
            # quadratic change without cancellation in Bernoulli's formula.
            ab = nonlinear_model(p) ? first(invert_surface_abscissa(
                xb_base,L,data.y_modes,nothing,p.k,p.k,data.D,xp,-data.D,p.N)) : α
            trace = point_kinematics(p,data,tm,ab,-data.D,-p.domain.depth,patm_T)
            pd = trace.pressure - p.domain.density*δ*q.acceleration[2]/2
            pt = patm_T - tm.K_e - p.domain.density*tm.g_t*zp + pd
            q = (;q.velocity,q.acceleration,pressure=pd,total_pressure=pt)
        end
        out[idx] = q
    end
    return out
end

"""
    surface_acceleration(p, u; t = 0, n = p.N)

Return the Lagrangian fluid acceleration components `(a_x, a_z)` in m/s² at the
`n` conformal surface nodes of [`surface_nodes`](@ref).

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 9.81);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> ax, az = surface_acceleration(p, u);

julia> isapprox(az[1], -9.81 * 1e-4; rtol = 1e-2)
true
```
"""
function surface_acceleration(p::AbstractConformalProblem{T}, u; t::Real = zero(T), n::Integer = p.N) where {T <: AbstractFloat}
    n >= p.N || throw(ArgumentError("Surface sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    t_T = T(t)
    data = surface_representation_data(p, u; t = t_T)
    tm = kinematics_time_modes(p, u, data, t_T)
    L = only(p.domain.lengths)
    ax = Vector{T}(undef, Int(n))
    az = Vector{T}(undef, Int(n))
    for j in 1:Int(n)
        α = (j - 1) * L / n
        ax[j], az[j] = point_kinematics(p, data, tm, α, zero(T), zero(T), zero(T)).acceleration
    end
    return ax, az
end

"""
    bed_pressure(p, u; t = 0, n = p.N, p_atm = 0)

Return `(x_b, p_dyn, p_total)` along the seabed `β = −D` at `n` uniform
conformal labels, giving physical abscissae `x_b` (m), dynamic excess pressure
`p_dyn` (Pa), and total pressure `p_total` (Pa). The total is gauge pressure
when `p_atm = 0` and absolute pressure when atmospheric pressure `p_atm`
is supplied. For bottom-pressure sensing, see
[Clamond and Constantin (2013)](@cite:Clamond2013a) and
[Clamond (2013)](@cite:Clamond2013b).

Throws an `ArgumentError` on infinite-depth problems.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 9.81, density = 1000.0);

julia> u, _ = airy_wave(p; amplitude = 1e-4);

julia> xb, pdyn, ptot = bed_pressure(p, u);

julia> isapprox(pdyn[1], 1000.0 * 9.81 * 1e-4 / cosh(1.0); rtol = 1e-2)
true
```
"""
function bed_pressure(
    p::AbstractConformalProblem{T},
    u;
    t::Real = zero(T),
    n::Integer = p.N,
    p_atm::Real = zero(T),
) where {T <: AbstractFloat}
    isfinite(p.domain.depth) || throw(ArgumentError("Infinite-depth problems have no seabed."))
    n >= p.N || throw(ArgumentError("Bed sampling grid n = $n must satisfy n ⩾ N = $(p.N)."))
    t_T = T(t)
    patm_T = T(p_atm)
    data = surface_representation_data(p, u; t = t_T)
    tm = kinematics_time_modes(p, u, data, t_T)
    L = only(p.domain.lengths)
    x_shift = hasproperty(data.geom, :x_shift) ? data.geom.x_shift : zero(T)
    xb = Vector{T}(undef, Int(n))
    p_dyn = Vector{T}(undef, Int(n))
    p_tot = Vector{T}(undef, Int(n))
    for j in 1:Int(n)
        α = (j - 1) * L / n
        if nonlinear_model(p)
            X, Y, _, _ = eval_conformal_map(data.y_modes, data.h_modes, p.k, data.k_bed, data.D, α, -data.D)
        else
            X, Y = α, -data.D
        end
        q = point_kinematics(p, data, tm, α, -data.D, Y, patm_T)
        xb[j], p_dyn[j], p_tot[j] = X + x_shift, q.pressure, q.total_pressure
    end
    return xb, p_dyn, p_tot
end

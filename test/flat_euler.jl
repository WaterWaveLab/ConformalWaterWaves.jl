# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Airy linear waves: gravity, capillarity, current, vorticity, and damping" begin
    # Deep and finite depth gravity-capillary waves with current and vorticity
    for (d, σ, U, Ω) in ((Inf, 0.0, 0.0, 0.0),
                         (1.2, 0.0, 0.0, 0.0),
                         (Inf, 0.072, 0.0, 0.0),
                         (0.8, 0.15, 0.3, 0.0),
                         (Inf, 0.0, 0.0, 0.6),
                         (1.1, 0.1, -0.25, -0.4))
        p = ConformalEuler(length = 2π, points = 64, depth = d, gravity = 9.81,
                           density = 1000.0, tension = σ, current = U, vorticity = Ω,
                           nonlinear = false, regime_check = :off)
        for dir in (1, -1), mode in (1, 3)
            k = p.k[mode + 1]
            ω = dispersion_frequency(p, k; direction = dir)
            # Check exact quadratic dispersion relation:
            # (ω - U k)^2 + Ω tanh(k d) (ω - U k) - (g k + (σ/ρ) k^3) tanh(k d) = 0
            λ = ω - U * k
            th = isinf(d) ? 1.0 : tanh(k * d)
            res = λ^2 + Ω * th * λ - (9.81 * k + (σ / 1000.0) * k^3) * th
            @test abs(res) < 1e-12

            u, ω_w = airy_wave(p; amplitude = 1e-3, mode = mode, phase = 0.35, direction = dir)
            @test isapprox(ω_w, ω; rtol = 1e-14)
            u0 = (y = copy(u.y), φ = copy(u.φ))
            T_run = 2π / abs(ω)
            evolve!(u, p, T_run; rtol = 1e-11)
            @test norm(u.y - u0.y) < 1e-10
            @test norm(u.φ - u0.φ) < 1e-10
        end
    end

    # Linear damped wave decay rate check
    γ0 = 0.15
    p_damp = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0,
                            damping = γ0, nonlinear = false, regime_check = :off)
    u, ω = airy_wave(p_damp; amplitude = 1e-3, mode = 2)
    a0 = abs(u.y[3])
    t_end = 1.7
    evolve!(u, p_damp, t_end; rtol = 1e-11)
    @test isapprox(abs(u.y[3]), a0 * exp(-γ0 * t_end); rtol = 1e-9)
end

@testset "Exact nonlinear constant-vorticity conservation" begin
    for (d, Ω) in ((Inf, 0.5), (1.2, -0.6), (0.8, 0.4))
        p = ConformalEuler(length = 2π, points = 64, depth = d, gravity = 1.0,
                           density = 1.0, tension = 0.05, vorticity = Ω, regime_check = :warn)
        u = conformal_state(p, x -> 0.06 * cos(x) + 0.015 * sin(2x),
                            x -> 0.05 * sin(x) - 0.01 * cos(2x); mean_level = 0.0)
        q0 = conserved_quantities(p, u)
        evolve!(u, p, 3.0; rtol = 1e-11)
        q1 = conserved_quantities(p, u)
        @test abs(q1.excess_volume - q0.excess_volume) < 1e-12
        @test abs(q1.momentum - q0.momentum) < 1e-11
        @test abs(q1.energy - q0.energy) / max(abs(q0.energy), 1e-12) < 1e-11
    if isfinite(d)
        @test abs(volume(p, u) - (2π * d + q0.excess_volume)) < 1e-12
    end
    end
end

@testset "Exact periodic Stokes waves (deep, intermediate, shallow)" begin
    # Deep water steep Stokes wave propagated 20 full periods
    p_deep = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0, project_invariants = true)
    u, c, info = stokes_wave(p_deep; steepness = 0.25)
    @test info.residual < 1e-13
    @test isapprox(info.steepness, 0.25; rtol = 1e-12)
    u0 = (y = copy(u.y), φ = copy(u.φ))
    q0 = conserved_quantities(p_deep, u)
    @test !haskey(q0, :volume)
    @test abs(q0.excess_volume) < 1e-13
    T_per = 2π / c
    evolve!(u, p_deep, 20 * T_per; rtol = 1e-11)
    q1 = conserved_quantities(p_deep, u)
    @test norm(u.y - u0.y) / norm(u0.y) < 1e-9
    @test norm(u.φ - u0.φ) / norm(u0.φ) < 1e-9
    @test abs(q1.energy - q0.energy) / abs(q0.energy) < 1e-10
    @test abs(q1.momentum - q0.momentum) / abs(q0.momentum) < 1e-10
    @test abs(q1.excess_volume - q0.excess_volume) < 1e-12

    # Intermediate and shallow finite-depth Stokes waves
    for (d, steep, npts) in ((1.0, 0.18, 128), (0.4, 0.08, 256))
        p = ConformalEuler(length = 2π, points = npts, depth = d, gravity = 1.0, project_invariants = true)
        u_fd, c_fd, info_fd = stokes_wave(p; steepness = steep)
        @test info_fd.residual < 1e-13
        u_init = (y = copy(u_fd.y), φ = copy(u_fd.φ))
        q_init = conserved_quantities(p, u_fd)
        @test isapprox(volume(p, u_fd), 2π * d; atol = 1e-12)
        evolve!(u_fd, p, 5 * (2π / c_fd); rtol = 1e-11)
        q_end = conserved_quantities(p, u_fd)
        @test norm(u_fd.y - u_init.y) / norm(u_init.y) < 1e-9
        @test abs(q_end.energy - q_init.energy) / abs(q_init.energy) < 1e-10
        @test abs(volume(p, u_fd) - 2π * d) < 1e-12
    end
end

@testset "Exact Babenko solitary waves and Dutykh–Clamond integral identities" begin
    # Verify against Clamond & Dutykh (2013) Table 1 benchmarks:
    # 1. Moderate amplitude F = 1.066365888477383 => a / d = 0.13821893872457342
    d = 1.0
    p_m1 = ConformalEuler(length = 120.0, points = 2048, depth = d, gravity = 1.0, density = 1.0, regime_check = :off)
    u_m1, c_m1, info_m1 = solitary_wave(p_m1; froude = 1.066365888477383)
    @test info_m1.residual < 1e-13
    @test isapprox(info_m1.amplitude / d, 0.13821893872457342; rtol = 1e-10)

    # 2. Steep solitary wave F = 1.274236297977903 => a / d = 0.6819656673869145
    L = 60.0
    p = ConformalEuler(length = L, points = 4096, depth = d, gravity = 1.0, density = 1.0, regime_check = :off)
    F_ref = 1.274236297977903
    u, c_E, info = solitary_wave(p; froude = F_ref)
    @test info.residual < 1e-12
    @test isapprox(info.c_S, F_ref * sqrt(d); rtol = 1e-14)
    @test isapprox(info.amplitude / d, 0.6819656673869145; rtol = 1e-9)

    # Exact Dutykh & Clamond (2014) integral identities in the still-tail frame c_S:
    # On a finite periodic box of length L, the zero-circulation potential differs from the
    # still-tail frame by a uniform return current U_ret = c_S - c_E, shifting total impulse
    # by (c_S - c_E) * volume(p, u) = (c_S - c_E) * (L d + M_ex).
    M_ex = excess_volume(p, u)
    I_tail = momentum(p, u) + (info.c_S - c_E) * volume(p, u)
    PE = potential_energy(p, u)
    @test isapprox(I_tail, info.c_S * M_ex; rtol = 1e-13)
    @test isapprox(PE, ((info.c_S^2 - d) / 3) * M_ex; rtol = 1e-11)

    # Propagate a moderate solitary wave and verify exact shape and invariant preservation
    p_mod = ConformalEuler(length = 80.0, points = 512, depth = 1.0, gravity = 1.0,
                           project_invariants = true, regime_check = :off)
    u_s, c_s, info_s = solitary_wave(p_mod; froude = 1.15)
    @test info_s.residual < 1e-12
    q0 = conserved_quantities(p_mod, u_s)
    dt_run = 10.0
    u_shift = apply_symmetry(p_mod, BaseW.Translation1D(), u_s, c_s * dt_run)
    evolve!(u_s, p_mod, dt_run; rtol = 1e-12)
    q1 = conserved_quantities(p_mod, u_s)
    @test norm(u_s.y - u_shift.y) / norm(u_shift.y) < 1e-9
    @test abs(q1.energy - q0.energy) / abs(q0.energy) < 1e-10
end

@testset "Exact Crapper capillary waves including overhanging crests" begin
    # Verify exact contact limit A_* ≈ 0.454670016452011 and H_w/λ ≈ 0.729764225787729
    A_star = ConformalWaterWaves.crapper_contact_parameter(Float64)
    @test isapprox(A_star, 0.454670016452011; rtol = 1e-13)
    H_over_lam_star = 4 * A_star / (π * (1 - A_star^2))
    @test isapprox(H_over_lam_star, 0.729764225787729; rtol = 1e-13)

    # Single-valued Crapper wave (A = 0.25 < √2 - 1)
    dom_cap = BaseW.PeriodicBoxDomain(2π, 256; depth = Inf, gravity = 1e-30, density = 1.0)
    p_cap = ConformalEuler(dom_cap; tension = 1.0, regime_check = :warn)
    u_sv, c_sv, info_sv = crapper_wave(p_cap; parameter = 0.25)
    @test !info_sv.overturning
    @test info_sv.min_x_alpha > 0
    @test length(surface_elevation(p_cap, u_sv)) == 256

    # Overhanging multi-valued Crapper wave (A = 0.43 > √2 - 1 ≈ 0.41421)
    u_ov, c_ov, info_ov = crapper_wave(p_cap; parameter = 0.43)
    @test info_ov.overturning
    @test info_ov.min_x_alpha < -0.04
    @test_throws BaseW.OverturningSurfaceError surface_elevation(p_cap, u_ov)
    @test_throws BaseW.OverturningSurfaceError probe_values(p_cap, u_ov, [0.5, 1.0])

    # Parametric verbs succeed on overhanging waves
    xs, ys = surface_nodes(p_cap, u_ov)
    @test length(xs) == 256 && length(ys) == 256
    @test length(normal_velocity(p_cap, u_ov)) == 256
    us, vs = surface_velocity(p_cap, u_ov)
    @test all(isfinite, us) && all(isfinite, vs)

    # Time evolution of overhanging Crapper wave stays steady and preserves invariants!
    u_ov0 = (y = copy(u_ov.y), φ = copy(u_ov.φ))
    q0 = conserved_quantities(p_cap, u_ov)
    T_cap = 2π / c_ov
    evolve!(u_ov, p_cap, T_cap; rtol = 1e-10)
    q1 = conserved_quantities(p_cap, u_ov)
    @test norm(u_ov.y - u_ov0.y) / norm(u_ov0.y) < 1e-8
    @test abs(q1.energy - q0.energy) / abs(q0.energy) < 1e-9
    @test abs(q1.momentum - q0.momentum) / abs(q0.momentum) < 1e-9
end

@testset "Peregrine breather and random sea initialization" begin
    p = ConformalEuler(length = 40π, points = 512, depth = Inf, gravity = 1.0, regime_check = :warn)
    u_pb, info_pb = peregrine_breather(p; amplitude = 0.05, carrier_mode = 20, focus_distance = 5.0)
    @test info_pb.steepness > 0
    q0 = conserved_quantities(p, u_pb)
    evolve!(u_pb, p, 2.0; rtol = 1e-11)
    q1 = conserved_quantities(p, u_pb)
    @test abs(q1.energy - q0.energy) / abs(q0.energy) < 1e-8

    p_sea = ConformalEuler(length = 2π, points = 128, depth = 1.5, gravity = 9.81, regime_check = :warn)
    S_sea(k) = (2 <= k <= 8) ? 2e-4 / k^3 : 0.0
    u_sea, info_sea = random_sea(p_sea, S_sea; rng = MersenneTwister(7))
    @test info_sea.significant_height > 0
    @test iszero(u_sea.φ[1])
end

include("wave_builder_regressions.jl")

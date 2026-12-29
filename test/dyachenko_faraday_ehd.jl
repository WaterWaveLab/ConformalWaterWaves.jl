# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "DyachenkoConformalEuler vs deep ConformalEuler" begin
    # 1. Steep exact Stokes wave evolved in both formulations must match to < 1e-11
    p_sf = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0)
    p_rv = DyachenkoConformalEuler(length = 2π, points = 128, gravity = 1.0)

    u_sf, c_st, _ = stokes_wave(p_sf; steepness = 0.25)
    u_rv = conformal_state(p_rv, u_sf)
    @test isapprox(energy(p_rv, u_rv), energy(p_sf, u_sf); rtol = 1e-13)
    @test isapprox(momentum(p_rv, u_rv), momentum(p_sf, u_sf); rtol = 1e-13)

    T_run = 3 * (2π / c_st)
    evolve!(u_sf, p_sf, T_run; rtol = 1e-11)
    evolve!(u_rv, p_rv, T_run; rtol = 1e-11)

    u_sf_from_rv = conformal_state(p_sf, p_rv, u_rv)
    @test norm(u_sf_from_rv.y - u_sf.y) / norm(u_sf.y) < 1e-9
    @test norm(u_sf_from_rv.φ - u_sf.φ) / norm(u_sf.φ) < 1e-9
    @test isapprox(energy(p_rv, u_rv), energy(p_sf, u_sf); rtol = 1e-10)

    # 2. Unsteady multi-harmonic deep-water packet evolved in both formulations
    u_pkt = conformal_state(p_sf, x -> 0.08 * cos(x) + 0.03 * sin(2x) - 0.01 * cos(3x),
                            x -> 0.06 * sin(x) + 0.02 * cos(2x); mean_level = 0.0)
    u_pkt_rv = conformal_state(p_rv, u_pkt)
    evolve!(u_pkt, p_sf, 4.0; rtol = 1e-11)
    evolve!(u_pkt_rv, p_rv, 4.0; rtol = 1e-11)
    xs_sf, ys_sf = surface_nodes(p_sf, u_pkt)
    xs_rv, ys_rv = surface_nodes(p_rv, u_pkt_rv)
    @test maximum(abs, xs_sf - xs_rv) < 1e-9
    @test maximum(abs, ys_sf - ys_rv) < 1e-9
end

@testset "FaradayConformalEuler: Mathieu Floquet tongues and nonlinear onset" begin
    # Verify exact Benjamin-Ursell (1954) scaling p_m = 4 ω_m^2 / ω_F^2, q_m = 2 a k tanh(kd) / ω_F^2
    # At subharmonic resonance p_1 = 1 (ω_F = 2 ω_1), small forcing amplitude a > 0 produces
    # positive Floquet growth rate σ ≈ q_1 * ω_F / 4 = a * k * tanh(kd) / (2 ω_F) = a * ω_1 / (4 g)
    g0 = 1.0
    d = 1.0
    k1 = 1.0
    ω1 = sqrt(g0 * k1 * tanh(k1 * d))
    ωF_sub = 2 * ω1
    a_small = 0.08
    p_sub = FaradayConformalEuler(length = 2π, points = 32, depth = d, gravity = g0,
                                  amplitude = a_small, frequency = ωF_sub, regime_check = :off)
    fl_sub = faraday_floquet(p_sub, k1; steps = 512)
    σ_asymp = (a_small / g0) * ω1 / 4
    @test fl_sub.growth_rate > 0
    @test isapprox(fl_sub.growth_rate, σ_asymp; rtol = 0.02)
    # Subharmonic multipliers are real and NEGATIVE (period-2T response: μ_1 < -1)
    @test maximum(real, fl_sub.multipliers) < 0 || minimum(real, fl_sub.multipliers) < -1.0

    # Seed the growing monodromy eigenvector for clean exponential growth measurement.
    vals_fl, vecs_fl = eigen(fl_sub.monodromy)
    idx_grow = argmax(abs.(vals_fl))
    ev_grow = real.(vecs_fl[:, idx_grow])
    u_seed = conformal_state(p_sub, x -> 1e-7 * ev_grow[1] * cos(x), x -> 1e-7 * ev_grow[2] * cos(x))
    T_F = 2π / ωF_sub
    amp0 = hypot(abs(u_seed.y[2]), abs(u_seed.φ[2]))
    evolve!(u_seed, p_sub, 4 * T_F; rtol = 1e-12)
    amp4 = hypot(abs(u_seed.y[2]), abs(u_seed.φ[2]))
    σ_measured = log(amp4 / amp0) / (4 * T_F)
    @test isapprox(σ_measured, fl_sub.growth_rate; rtol = 1e-5)

    # Damped threshold: linear damping γ reduces growth rate by exact shift γ.
    # So onset occurs at a_c ≈ 4 g γ / ω_1 (equivalent to Q ≃ 2 δ in Kumar & Tuckerman 1994)
    γ_damp = 0.015
    p_below = FaradayConformalEuler(length = 2π, points = 32, depth = d, gravity = g0,
                                    amplitude = 0.5 * (4 * g0 * γ_damp / ω1), frequency = ωF_sub,
                                    damping = γ_damp, regime_check = :off)
    p_above = FaradayConformalEuler(length = 2π, points = 32, depth = d, gravity = g0,
                                    amplitude = 1.5 * (4 * g0 * γ_damp / ω1), frequency = ωF_sub,
                                    damping = γ_damp, regime_check = :off)
    @test faraday_floquet(p_below, k1).growth_rate < 0
    @test faraday_floquet(p_above, k1).growth_rate > 0

    # Harmonic tongue p_1 = 4 (ω_F = ω_1): positive real multiplier μ > 1 at moderate amplitude
    p_harm = FaradayConformalEuler(length = 2π, points = 32, depth = d, gravity = g0,
                                   amplitude = 0.5, frequency = ω1, regime_check = :off)
    fl_harm = faraday_floquet(p_harm, k1)
    @test fl_harm.growth_rate > 0
    @test maximum(real, fl_harm.multipliers) > 1.0

    # Custom gravity_law(t) matches cosine formula identically
    p_custom = FaradayConformalEuler(length = 2π, points = 32, depth = d, gravity = g0,
                                     gravity_law = t -> g0 + a_small * cos(ωF_sub * t),
                                     regime_check = :off)
    fl_custom = faraday_floquet(p_custom, k1; period = T_F, steps = 512)
    @test isapprox(fl_custom.growth_rate, fl_sub.growth_rate; rtol = 1e-12)
end

@testset "ElectrohydrodynamicConformalEuler: welding, dispersion, threshold, and energy" begin
    g, ρ, σ, ε = 1.0, 1.0, 0.25, 1.0
    # Continuous critical field: χ_c = 2 √(g σ / ρ) = 2 * 0.5 = 1.0 => E_c = √(ρ χ_c / ε) = 1.0
    # Critical wavenumber k_c = √(ρ g / σ) = 2.0 (which IS on our 2π box grid!)
    p_ehd_sub = ElectrohydrodynamicConformalEuler(length = 2π, points = 64, depth = Inf,
                                                  gravity = g, density = ρ, tension = σ,
                                                  permittivity = ε, chi = 0.6, regime_check = :warn)
    @test isapprox(critical_electric_field(p_ehd_sub, 2.0), 1.0; rtol = 1e-14)
    @test isapprox(critical_electric_field(p_ehd_sub), 1.0; rtol = 1e-14)

    # Verify linear dispersion relation ω^2 = (g k + (σ/ρ) k^3 - χ k^2) tanh(kd)
    for k in (1.0, 2.0, 3.0)
        ω_ref = sqrt(g * k + (σ / ρ) * k^3 - 0.6 * k^2)
        @test isapprox(dispersion_frequency(p_ehd_sub, k), ω_ref; rtol = 1e-14)
    end

    # Supercritical field χ = 1.2 > χ_c = 1.0 makes k = 2 linearly unstable (pure imaginary ω).
    p_ehd_sup = ElectrohydrodynamicConformalEuler(length = 2π, points = 64, depth = Inf,
                                                  gravity = g, density = ρ, tension = σ,
                                                  permittivity = ε, chi = 1.2, regime_check = :off)
    ω_unstab = dispersion_frequency(p_ehd_sup, 2.0)
    @test ω_unstab isa Complex
    @test isapprox(imag(ω_unstab), sqrt(1.2 * 4 - (g * 2 + σ * 8)); rtol = 1e-13)

    # Conformal welding accuracy and exact nonlinear EHD Hamiltonian conservation.
    for d in (Inf, 1.2)
        p = ElectrohydrodynamicConformalEuler(length = 2π, points = 64, depth = d,
                                             gravity = g, density = ρ, tension = σ,
                                             permittivity = ε, chi = 0.65, regime_check = :warn)
        u = conformal_state(p, x -> 0.08 * cos(x) + 0.02 * sin(2x),
                            x -> 0.05 * sin(x) - 0.01 * cos(2x); mean_level = 0.0)
        w = ConformalWaterWaves.solve_weld(p, u)
        @test w.stats.converged
        @test w.stats.residual < 1e-13
        @test w.stats.min_derivative > 0

        # The electric energy contributes to the conserved Hamiltonian.
        q0 = conserved_quantities(p, u)
        evolve!(u, p, 3.0; rtol = 1e-11)
        q1 = conserved_quantities(p, u)
        @test abs(q1.excess_volume - q0.excess_volume) < 1e-12
        @test abs(q1.momentum - q0.momentum) / max(abs(q0.momentum), 1e-12) < 1e-10
        @test abs(q1.energy - q0.energy) / abs(q0.energy) < 1e-10
    end
end

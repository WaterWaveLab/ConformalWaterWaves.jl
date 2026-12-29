# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Volume-preserving damping and exact energy dissipation balance" begin
    # Verify that damping_mean keeps excess_volume strictly constant AND
    # dE/dt == damping_power(p, u) over a nonlinear damped wave.
    for d in (Inf, 1.0)
        p = ConformalEuler(length = 2π, points = 64, depth = d, gravity = 1.0, density = 1.0,
                           tension = 0.05, nu_hi = 0.08, k_hi = 4.0, p_hi = 2,
                           nu_lo = 0.02, k_lo = 2.0, p_lo = 2, regime_check = :warn)
        u = conformal_state(p, x -> 0.07 * cos(x) + 0.02 * sin(2x) + 0.01 * cos(3x),
                            x -> 0.05 * sin(x) - 0.015 * cos(2x); mean_level = 0.0)
        ex0 = excess_volume(p, u)
        E0 = energy(p, u)
        ts = collect(range(0.0, 1.0; length = 101))
        diss = 0.0
        prev_p = damping_power(p, u)
        @test prev_p < 0
        for i in 2:length(ts)
            evolve!(u, p, (ts[i - 1], ts[i]); rtol = 1e-11)
            cur_p = damping_power(p, u)
            diss += 0.5 * (prev_p + cur_p) * (ts[i] - ts[i - 1])
            prev_p = cur_p
        end
        ex1 = excess_volume(p, u)
        E1 = energy(p, u)
        @test abs(ex1 - ex0) < 1e-12
        @test abs((E1 - E0) - diss) / abs(diss) < 1e-4
    end
end

@testset "Deterministic surface pressure work balance" begin
    # Prescribed travelling surface pressure p_s(x, t) = p0 * cos(x - 0.8 t)
    p0 = 0.03
    press(x, t) = p0 * cos(x - 0.8 * t)
    p = ConformalEuler(length = 2π, points = 64, depth = 1.2, gravity = 1.0, density = 1.0,
                       pressure = press, pressure_space = :physical, regime_check = :warn)
    u = conformal_state(p, x -> 0.02 * cos(x), x -> 0.01 * sin(x); mean_level = 0.0)
    E0 = energy(p, u)
    ts = collect(range(0.0, 1.0; length = 101))
    work = 0.0
    prev_pw = diagnostics(p, u; t = 0.0).pressure_power
    for i in 2:length(ts)
        evolve!(u, p, (ts[i - 1], ts[i]); rtol = 1e-11)
        cur_pw = diagnostics(p, u; t = ts[i]).pressure_power
        work += 0.5 * (prev_pw + cur_pw) * (ts[i] - ts[i - 1])
        prev_pw = cur_pw
    end
    E1 = energy(p, u)
    @test abs((E1 - E0) - work) / max(abs(work), 1e-8) < 1e-4
end

@testset "Stochastic white-noise Ornstein-Uhlenbeck stationary statistics" begin
    # Linear damped mode driven by white-noise pressure:
    # dy/dt = -γ y + G φ,  dφ/dt = -γ φ - g y - (σ/ρ) dW_t
    # Identical noise histories isolate the quadratic energy scaling in σ.
    γ = 0.5
    σ_n = 0.04
    p_n = ConformalEuler(length = 2π, points = 16, depth = Inf, gravity = 1.0, density = 1.0,
                         nonlinear = false, damping = γ, sigma = σ_n, k_force = (1.0, 1.0),
                         regime_check = :off)
    rng = MersenneTwister(2026)
    n_ens = 40
    E_samples = Float64[]
    for _ in 1:n_ens
        u = conformal_state(p_n, 0.0, 0.0)
        evolve!(u, p_n, 8.0; step = 0.02, rng = rng)
        push!(E_samples, energy(p_n, u))
    end
    E_mean = sum(E_samples) / n_ens
    @test E_mean > 0
    # Unforced modes must stay identically zero
    u_chk = conformal_state(p_n, 0.0, 0.0)
    evolve!(u_chk, p_n, 1.0; step = 0.02, rng = MersenneTwister(99))
    @test all(iszero, u_chk.y[3:end])
    @test all(iszero, u_chk.φ[3:end])

    # Scaling check: doubling σ_n quadruples stationary energy on identical seed.
    p_n2 = ConformalEuler(length = 2π, points = 16, depth = Inf, gravity = 1.0, density = 1.0,
                          nonlinear = false, damping = γ, sigma = 2 * σ_n, k_force = (1.0, 1.0),
                          regime_check = :off)
    u1 = conformal_state(p_n, 0.0, 0.0)
    u2 = conformal_state(p_n2, 0.0, 0.0)
    evolve!(u1, p_n, 2.0; step = 0.02, rng = MersenneTwister(17))
    evolve!(u2, p_n2, 2.0; step = 0.02, rng = MersenneTwister(17))
    @test isapprox(energy(p_n2, u2), 4 * energy(p_n, u1); rtol = 1e-12)
end

@testset "Energy Relaxation, EvolutionRestart continuity, and zero-allocation warm CPU step!" begin
    p = ConformalEuler(length = 2π, points = 64, depth = 1.0, gravity = 1.0)
    u, c, _ = stokes_wave(p; steepness = 0.15)
    E0 = energy(p, u)

    # 1. Ketcheson Relaxation preserves energy to machine precision even at coarse step.
    u_rel = (y = copy(u.y), φ = copy(u.φ))
    evolve!(u_rel, p, 2.0; step = 0.05, method = Relaxation(LawsonDP54()))
    @test abs(energy(p, u_rel) - E0) / abs(E0) < 1e-13

    # 2. EvolutionRestart bitwise continuity across split vs uninterrupted run
    u_full = (y = copy(u.y), φ = copy(u.φ))
    u_split = (y = copy(u.y), φ = copy(u.φ))
    evolve!(u_full, p, 1.0; rtol = 1e-10)
    res1 = evolve!(u_split, p, 1.0; rtol = 1e-10, stop_after = 5)
    @test res1.restart isa EvolutionRestart
    evolve!(u_split, p, res1.restart)
    @test norm(u_split.y - u_full.y) < 1e-13
    @test norm(u_split.φ - u_full.φ) < 1e-13

    # Measure only the specialised, warmed step. Julia 1.10 otherwise
    # boxes the state and time increment in the loop over numeric types.
    function warm_step_bytes!(u, stepper, dt)
        step!(u, stepper, dt)
        return @allocated step!(u, stepper, dt)
    end

    for T in (Float32, Float64)
        p_t = ConformalEuler(BaseW.PeriodicBoxDomain(2T(π), 32; depth = T(1), gravity = T(1)))
        u_t = conformal_state(p_t, x -> T(0.02) * cos(x), x -> T(0.01) * sin(x))
        s_t = TimeStepper(p_t, u_t; method = ETDRK43())
        allocs = warm_step_bytes!(u_t, s_t, T(0.01))
        @test allocs == 0

        p_d = DyachenkoConformalEuler(BaseW.PeriodicBoxDomain(2T(π), 32; depth = T(Inf), gravity = T(1)))
        u_d = conformal_state(p_d, x -> T(0.02) * cos(x), x -> T(0.01) * sin(x))
        s_d = TimeStepper(p_d, u_d; method = ETDRK43())
        allocs_d = warm_step_bytes!(u_d, s_d, T(0.01))
        @test allocs_d == 0
    end
end

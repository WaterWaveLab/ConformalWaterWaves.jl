# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using DoubleFloats
using GenericFFT
using JLArrays

@testset "Full WaterWaveTestSuite.check_solver across Float32, Float64, Double64, BigFloat" begin
    # Exact travelling Stokes wave on deep water across 4 floating-point precisions.
    function make_stokes(T)
        dom = BaseW.PeriodicBoxDomain(2T(π), 64; depth = T(Inf), gravity = T(1), density = T(1))
        p = ConformalEuler(dom; regime_check = :off)
        u, _, _ = stokes_wave(p; steepness = T(2)/25)
        return p, u
    end

    # Compute exact speed in BigFloat (256-bit) once for reference shifts
    p_big, u_big = make_stokes(BigFloat)
    _, c_big, _ = stokes_wave(p_big; steepness = BigFloat(2)/25)

    function exact_stokes(T, t)
        p, u = make_stokes(T)
        u_sh = apply_symmetry(p, BaseW.Translation1D(), u, T(c_big) * T(t))
        return surface_elevation(p, u_sh)
    end

    # Extra capability checks matching capabilities(ConformalEuler)
    p64, u64 = make_stokes(Float64)
    p_cap = ConformalEuler(BaseW.PeriodicBoxDomain(2π, 128; depth = Inf, gravity = 1e-30);
                           tension = 1.0, regime_check = :off)
    u_ov, _, info_ov = crapper_wave(p_cap; parameter = 0.43)
    ov_res = WaterWaveTestSuite.Result(
        :overturning,
        info_ov.overturning && info_ov.min_x_alpha < 0 ? :pass : :fail,
        info_ov.min_x_alpha, 0.0, "Overhanging Crapper wave has negative horizontal stretch.", (;),
    )
    u_rest = conformal_state(p64, 0.0, 0.0)
    evolve!(u_rest, p64, 0.5; step = 0.05)
    wb_err = norm(u_rest.y) + norm(u_rest.φ)
    wb_res = WaterWaveTestSuite.Result(
        :well_balanced,
        wb_err == 0.0 ? :pass : :fail,
        wb_err, 0.0, "Still water remains identically at rest.", (;),
    )

    atol_ladder(T) = T === Float32 ? Float32(1e-4) :
                     T === Float64 ? 1e-8 :
                     T === Double64 ? Double64(1e-13) : BigFloat(1e-22)

    rep = check_solver(
        make_stokes;
        times = [0.25, 0.5],
        atol = atol_ladder,
        exact = exact_stokes,
        T = Float64,
        observe = (p, u) -> surface_elevation(p, u),
        precision_types = (Float32, Float64, Double64, BigFloat),
        extra = (overturning = ov_res, well_balanced = wb_res),
    )
    @test passed(rep)
end

@testset "Temporal convergence orders (4, 5, 8) and spectral convergence" begin
    # Measure pure temporal convergence of the semi-discrete conformal Euler ODE
    # against a tightly refined LawsonVerner(8) reference on the same spatial grid.
    p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0)
    u0 = conformal_state(p, x -> 0.12 * cos(x) + 0.03 * sin(2x),
                         x -> 0.08 * sin(x) - 0.02 * cos(2x); mean_level = 0.0)
    T_end = 1.2
    u_exact = (y = copy(u0.y), φ = copy(u0.φ))
    evolve!(u_exact, p, T_end; step = 0.005, method = LawsonVerner(8))

    for (method, expected_order, steps) in (
        (ETDRK43(), 4.0, [0.20, 0.10, 0.05, 0.025]),
        (LawsonDP54(), 5.0, [0.20, 0.10, 0.05, 0.025]),
        (LawsonVerner(8), 8.0, [0.30, 0.20, 0.15, 0.10]),
    )
        errs = Float64[]
        for h in steps
            u = (y = copy(u0.y), φ = copy(u0.φ))
            evolve!(u, p, T_end; step = h, method = method)
            push!(errs, norm(u.y - u_exact.y) + norm(u.φ - u_exact.φ))
        end
        # Check observed convergence slope on consecutive steps
        slopes = [log(errs[i] / errs[i + 1]) / log(steps[i] / steps[i + 1]) for i in 1:length(steps)-1]
        @test slopes[end] > expected_order - 0.5
    end

    # Exponential spectral convergence of evolved finite-depth steep Stokes wave with grid N
    pRef = ConformalEuler(length = 2π, points = 128, depth = 1.0, gravity = 1.0, regime_check = :off)
    _, cRef, _ = stokes_wave(pRef; steepness = 0.14)
    T_spec = 1.0
    errs_N = Float64[]
    Ns = [16, 32, 64, 96]
    for N in Ns
        pN = ConformalEuler(length = 2π, points = N, depth = 1.0, gravity = 1.0, regime_check = :off)
        uN, _, _ = stokes_wave(pN; steepness = 0.14)
        η0 = surface_elevation(pN, uN)
        evolve!(uN, pN, T_spec; rtol = 1e-13)
        uN_ex = apply_symmetry(pN, BaseW.Translation1D(), uN, -cRef * T_spec)
        η1 = surface_elevation(pN, uN_ex)
        push!(errs_N, maximum(abs, η1 .- η0))
    end
    @test errs_N[end] < 1e-12
    @test errs_N[end] < 1e-8 * errs_N[1]
end

@testset "JLArrays scalar-free host-bridge compatibility" begin
    JLArrays.allowscalar(false)
    try
        p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0)
        u_cpu = conformal_state(p, x -> 0.04 * cos(x), x -> 0.02 * sin(x); mean_level = 0.0)
        u_jl = (y = JLArray(copy(u_cpu.y)), φ = JLArray(copy(u_cpu.φ)))
        evolve!(u_cpu, p, 0.5; step = 0.05, method = ETDRK43())
        evolve!(u_jl, p, 0.5; step = 0.05, method = ETDRK43())
        @test u_jl.y isa JLArray
        @test u_jl.φ isa JLArray
        @test norm(Array(u_jl.y) - u_cpu.y) < 1e-13
        @test norm(Array(u_jl.φ) - u_cpu.φ) < 1e-13
    finally
        JLArrays.allowscalar(true)
    end
end

@testset "Regime validity guardrails (:strict, :warn, :off)" begin
    # 1. Surface touching bed must raise RegimeValidityError in :strict
    p_strict = ConformalEuler(length = 2π, points = 32, depth = 0.2, gravity = 1.0, regime_check = :strict)
    @test_throws BaseW.RegimeValidityError conformal_state(p_strict, x -> -0.25 * cos(x), 0.0)

    # 2. Unresolved spectral tail triggers RegimeValidityError in :strict, warning in :warn, silent in :off
    p_tail_s = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0, regime_check = :strict)
    p_tail_w = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0, regime_check = :warn)
    p_tail_o = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0, regime_check = :off)
    @test_throws BaseW.RegimeValidityError conformal_state(p_tail_s, x -> 0.01 * cos(14x), 0.0)
    u_w = @test_logs (:warn, r"spectral") conformal_state(p_tail_w, x -> 0.01 * cos(14x), 0.0)
    u_o = @test_logs conformal_state(p_tail_o, x -> 0.01 * cos(14x), 0.0)
    @test norm(u_w.y - u_o.y) == 0.0

    # 3. Linear regime_check stops steep waves (> 10% slope)
    p_lin_s = ConformalEuler(length = 2π, points = 32, depth = Inf, gravity = 1.0,
                             nonlinear = false, regime_check = :strict)
    @test_throws BaseW.RegimeValidityError conformal_state(p_lin_s, x -> 0.2 * cos(x), 0.0)
end

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Exact analytic conformal strip map over variable bed" begin
    # The map Z(w) = w + i m + r₁ exp(iw) + r₂ exp(−iw) gives both
    # boundary traces explicitly on the strip −D ⩽ β ⩽ 0.
    D_true = 1.0
    m_off = 0.15
    r1 = 0.04
    r2 = 0.03
    X_exact(α, β) = α + (r1 * exp(-β) + r2 * exp(β)) * cos(α)
    Y_exact(α, β) = β + m_off + (r1 * exp(-β) - r2 * exp(β)) * sin(α)
    # Bed curve at β = -D_true: x_b(α) = X_exact(α, -D), h(α) = -Y_exact(α, -D) > 0.
    # Invert x_b(α) = X_exact(α, -D) by Newton to define physical b(x) = -Y_exact(α(x), -D).
    c_bed_x = r1 * exp(D_true) + r2 * exp(-D_true)
    c_bed_y = r1 * exp(D_true) - r2 * exp(-D_true)
    function bed_alpha_from_x(x)
        α = x
        for _ in 1:30
            f = α + c_bed_x * cos(α) - x
            df = 1 - c_bed_x * sin(α)
            α -= f / df
            abs(f) < 1e-15 && break
        end
        return α
    end
    bed_fn(x) = begin
        α = bed_alpha_from_x(x)
        return D_true - m_off - c_bed_y * sin(α)
    end
    bed_x_fn(x) = begin
        α = bed_alpha_from_x(x)
        dx_dα = 1 - c_bed_x * sin(α)
        dh_dα = -c_bed_y * cos(α)
        return dh_dα / dx_dα
    end

    # Complex potential W(w) = a1 * cos(w + i * D_true) satisfies Im(W'(α - i D)) = 0 (impermeable bed!)
    # Check: W(α + i β) = a1 * (cos α cosh(β + D) - i sin α sinh(β + D))
    # => Φ(α, β) = a1 * cos(α) * cosh(β + D), Ψ(α, β) = -a1 * sin(α) * sinh(β + D)
    # At β = -D: Φ_β = a1 * cos(α) * sinh(0) = 0.
    # At β = 0: φ(α) = a1 * cos(α) * cosh(D), G(α) = Φ_β(α, 0) = a1 * cos(α) * sinh(D).
    a1 = 0.25
    p = VariableBedConformalEuler(bed_fn; bed_x = bed_x_fn, length = 2π, points = 64,
                                  depth = D_true - m_off, gravity = 1.0, density = 1.0,
                                  K_bed = 31, regime_check = :warn)
    u = conformal_state(p, α -> Y_exact(α, 0.0), α -> a1 * cos(α) * cosh(D_true); space = :labels)
    geom = ConformalWaterWaves.evaluate_geometry(p, u)
    @test isapprox(geom.D, D_true; atol = 1e-13)
    @test geom.bed_stats.converged
    @test geom.bed_stats.unprojected_residual < 1e-13

    # Verify surface nodes, bed nodes, and conformal normal flux against exact analytic formulas
    xs, ys = surface_nodes(p, u)
    xb, yb = bed_nodes(p, u)
    αs = [(2π / 64) * j for j in 0:63]
    @test maximum(abs, xs .- X_exact.(αs, 0.0)) < 1e-13
    @test maximum(abs, ys .- Y_exact.(αs, 0.0)) < 1e-13
    @test maximum(abs, xb .- X_exact.(αs, -D_true)) < 1e-13
    @test maximum(abs, yb .- Y_exact.(αs, -D_true)) < 1e-13
    αM = [(2π / p.M) * j for j in 0:(p.M - 1)]
    G_exact_M = [a1 * cos(α) * sinh(D_true) for α in αM]
    @test maximum(abs, geom.G .- G_exact_M) < 1e-13

    # Verify interior velocity against exact analytic W'(w) / Z'(w)
    # W'(w) = -a1 * sin(w + i D) = Φ_α - i Φ_β, Z'(w) = X_α + i Y_α
    # => u - i v = (Φ_α - i Φ_β)/(X_α + i Y_α) => u = (Φ_α X_α - Φ_β Y_α)/J, v = (Φ_α Y_α + Φ_β X_α)/J
    β_test = -0.45
    α_test = 0.85
    X_pt, Y_pt = X_exact(α_test, β_test), Y_exact(α_test, β_test)
    u_int, v_int = only(subsurface_velocity(p, u, [(X_pt, Y_pt)]))
    Φα = -a1 * sin(α_test) * cosh(β_test + D_true)
    Φβ = a1 * cos(α_test) * sinh(β_test + D_true)
    Xα = 1 - (r1 * exp(-β_test) + r2 * exp(β_test)) * sin(α_test)
    Yα = (r1 * exp(-β_test) - r2 * exp(β_test)) * cos(α_test)
    J_pt = Xα^2 + Yα^2
    u_ref = (Φα * Xα - Φβ * Yα) / J_pt
    v_ref = (Φα * Yα + Φβ * Xα) / J_pt
    @test isapprox(u_int, u_ref; atol = 1e-12)
    @test isapprox(v_int, v_ref; atol = 1e-12)
end

@testset "Flat-bed Stokes wave in VariableBedConformalEuler: :mean vs :anchor gauges" begin
    d = 1.0
    p_flat = ConformalEuler(length = 2π, points = 64, depth = d, gravity = 1.0)
    u_ref, c_ref, _ = stokes_wave(p_flat; steepness = 0.12)
    T_run = 3 * (2π / c_ref)

    for gauge in (:mean, :anchor)
        p_vb = VariableBedConformalEuler(x -> d; bed_x = x -> 0.0, length = 2π, points = 64,
                                         depth = d, gravity = 1.0, gauge = gauge)
        u_vb = (y = copy(u_ref.y), φ = copy(u_ref.φ))
        q0 = conserved_quantities(p_vb, u_vb)
        evolve!(u_vb, p_vb, T_run; rtol = 1e-10)
        q1 = conserved_quantities(p_vb, u_vb)
        # Zero spurious phase drift: returns to exact initial profile after 3 full periods.
        @test norm(u_vb.y - u_ref.y) / norm(u_ref.y) < 1e-8
        @test norm(u_vb.φ - u_ref.φ) / norm(u_ref.φ) < 1e-8
        @test abs(q1.energy - q0.energy) / abs(q0.energy) < 1e-10
        @test abs(q1.excess_volume - q0.excess_volume) < 1e-12
    end
end

@testset "Smooth mound shoaling: volume, energy conservation, and mirror symmetry" begin
    # Symmetric submerged mound b(x) = 1.0 - 0.25 * exp(-2 * sin((x - π)/2)^2)
    bed_mound(x) = 1.0 - 0.25 * exp(-2 * sin((x - π) / 2)^2)
    bed_mound_x(x) = 0.25 * exp(-2 * sin((x - π) / 2)^2) * sin(x - π)

    p_mean = VariableBedConformalEuler(bed_mound; bed_x = bed_mound_x, length = 2π, points = 64,
                                       depth = 1.0, gravity = 1.0, gauge = :mean, regime_check = :warn)
    p_anch = VariableBedConformalEuler(bed_mound; bed_x = bed_mound_x, length = 2π, points = 64,
                                       depth = 1.0, gravity = 1.0, gauge = :anchor, regime_check = :warn)

    # Even standing wave above even mound must stay symmetric and conserve volume and energy
    u_m = conformal_state(p_mean, x -> 0.04 * cos(x), x -> 0.0; space = :graph, mean_level = 0.0)
    u_a = conformal_state(p_anch, x -> 0.04 * cos(x), x -> 0.0; space = :graph, mean_level = 0.0)
    q0_m = conserved_quantities(p_mean, u_m)
    q0_a = conserved_quantities(p_anch, u_a)
    @test isapprox(q0_m.energy, q0_a.energy; rtol = 1e-12)
    @test isapprox(volume(p_mean, u_m), volume(p_anch, u_a); rtol = 1e-12)

    evolve!(u_m, p_mean, 2.5; rtol = 1e-10)
    evolve!(u_a, p_anch, 2.5; rtol = 1e-10)
    q1_m = conserved_quantities(p_mean, u_m)
    q1_a = conserved_quantities(p_anch, u_a)

    @test abs(q1_m.energy - q0_m.energy) / abs(q0_m.energy) < 1e-9
    @test abs(q1_a.energy - q0_a.energy) / abs(q0_a.energy) < 1e-9
    @test abs(volume(p_mean, u_m) - volume(p_mean, u_m; t = 0.0)) < 1e-12
    @test abs(q1_m.excess_volume - q0_m.excess_volume) < 1e-12

    # Physical elevation sampled at common physical positions must be gauge-invariant.
    xs_probe = collect(range(0.0, 2π; length = 33))[1:32]
    η_m = [r.y for r in probe_values(p_mean, u_m, xs_probe)]
    η_a = [r.y for r in probe_values(p_anch, u_a, xs_probe)]
    @test maximum(abs, η_m - η_a) < 1e-8

    # Reflection symmetry check: η(2π - x) == η(x)
    η_mirror = [r.y for r in probe_values(p_mean, u_m, [mod(2π - x, 2π) for x in xs_probe])]
    @test maximum(abs, η_m - η_mirror) < 1e-10
end

@testset "Moving bed: rigid piston exact solution and corrugated power balance" begin
    # 1. Exact uniform vertical piston: b(x, t) = d0 - a * sin(ω t)
    # The water layer moves rigidly upward by δ(t) = a * sin(ω t), so y(t) = a * sin(ω t),
    # and the total water volume stays constant = L * d0.
    d0, amp, ωp = 1.0, 0.08, 1.5
    p_piston = VariableBedConformalEuler(
        (x, t) -> d0 - amp * sin(ωp * t);
        bed_x = (x, t) -> 0.0,
        bed_t = (x, t) -> -amp * ωp * cos(ωp * t),
        bed_xt = (x, t) -> 0.0,
        bed_tt = (x, t) -> amp * ωp^2 * sin(ωp * t),
        moving = true, length = 2π, points = 32, depth = d0, gravity = 9.81, density = 1000.0,
    )
    u_p = conformal_state(p_piston, 0.0, 0.0; t = 0.0)
    V0 = volume(p_piston, u_p; t = 0.0)
    t_end = 1.2
    evolve!(u_p, p_piston, (0.0, t_end); rtol = 1e-10)
    @test isapprox(real(u_p.y[1]), amp * sin(ωp * t_end); atol = 1e-9)
    @test isapprox(volume(p_piston, u_p; t = t_end), V0; rtol = 1e-10)
    # Bed pressure on a rigidly accelerating slab: p_tot = ρ (g + δ''(t)) d0
    # where δ''(t) = -amp * ωp^2 * sin(ωp * t).
    _, _, ptot = bed_pressure(p_piston, u_p; t = t_end)
    pb_exact = 1000.0 * (9.81 - amp * ωp^2 * sin(ωp * t_end)) * d0
    @test maximum(abs, ptot .- pb_exact) / abs(pb_exact) < 1e-8

    # 2. Spatially localized moving seafloor uplift: verify exact volume conservation AND
    # exact mechanical power balance dℋ/dt = ∫_0^L p_dyn (-b_t) dX and dE_domain/dt = ∫_0^L p_tot (-b_t) dX.
    env(t) = 0.06 * sin(1.2 * t)^2
    env_t(t) = 0.06 * 2.4 * sin(1.2 * t) * cos(1.2 * t)
    env_tt(t) = 0.06 * 2.88 * cos(2.4 * t)
    shape(x) = cos(x) + 0.3 * cos(2x)
    shape_x(x) = -sin(x) - 0.6 * sin(2x)

    p_mv = VariableBedConformalEuler(
        (x, t) -> 1.0 - env(t) * shape(x);
        bed_x = (x, t) -> -env(t) * shape_x(x),
        bed_t = (x, t) -> -env_t(t) * shape(x),
        bed_xt = (x, t) -> -env_t(t) * shape_x(x),
        bed_tt = (x, t) -> -env_tt(t) * shape(x),
        moving = true, length = 2π, points = 64, depth = 1.0, gravity = 1.0, density = 1.0,
        regime_check = :warn,
    )
    u_mv = conformal_state(p_mv, x -> 0.02 * sin(x), x -> 0.01 * cos(x); t = 0.0)
    V_mv0 = volume(p_mv, u_mv; t = 0.0)
    E_mv0 = energy(p_mv, u_mv; t = 0.0)
    ts = collect(range(0.0, 1.0; length = 801))
    work_dyn = 0.0
    prev_power = 0.0
    for idx in 1:length(ts)
        t_cur = ts[idx]
        if idx > 1
            evolve!(u_mv, p_mv, (ts[idx - 1], t_cur); rtol = 1e-11)
        end
        g_cur = ConformalWaterWaves.evaluate_geometry(p_mv, u_mv; t = t_cur)
        xb_N, pdyn_cur, _ = bed_pressure(p_mv, u_mv; t = t_cur)
        N = p_mv.N
        Ab_N = ConformalWaterWaves.synth_real(
            ConformalWaterWaves.analyse_real(g_cur.A_b, cld(N, 2)), N)
        bt_N = [-env_t(t_cur) * shape(x) for x in xb_N]
        # Exact power identity for surface-referenced Hamiltonian ℋ: dℋ/dt = ∫ p_dyn (-b_t) dX.
        power = (2π / N) * sum(pdyn_cur[j] * (-bt_N[j]) * Ab_N[j] for j in 1:N)
        if idx > 1
            work_dyn += 0.5 * (prev_power + power) * (ts[idx] - ts[idx - 1])
        end
        prev_power = power
    end
    V_mv1 = volume(p_mv, u_mv; t = ts[end])
    E_mv1 = energy(p_mv, u_mv; t = ts[end])
    @test abs(V_mv1 - V_mv0) < 1e-10
    @test abs((E_mv1 - E_mv0) - work_dyn) / max(abs(work_dyn), 1e-8) < 1e-4
end

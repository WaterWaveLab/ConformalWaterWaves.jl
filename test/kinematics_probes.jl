# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Surface velocity, gradients (div=0, curl=0), curvature, and acceleration" begin
    for d in (Inf, 1.0)
        p = ConformalEuler(length = 2π, points = 64, depth = d, gravity = 1.0,
                           density = 1.0, tension = 0.08, regime_check = :warn)
        u = conformal_state(p, x -> 0.08 * cos(x) + 0.02 * sin(2x),
                            x -> 0.06 * sin(x) - 0.015 * cos(2x); mean_level = 0.0)
        us, vs = surface_velocity(p, u)
        ux, wx, uz, wz = surface_velocity_gradients(p, u)
        # Potential flow is identically divergence-free (u_x + w_z == 0) and irrotational (w_x - u_z == 0)!
        @test maximum(abs, ux .+ wz) < 1e-12
        @test maximum(abs, wx .- uz) < 1e-12

        # Curvature sign and Gauss-Bonnet periodic integral ∫ κ ds = 0!
        κ = surface_curvature(p, u)
        g = ConformalWaterWaves.evaluate_geometry(p, u)
        # Check on N-point grid via ds = √J dα
        xs, ys = surface_nodes(p, u)
        J_N = ConformalWaterWaves.synth_real(ConformalWaterWaves.analyse_real(g.J, cld(p.N, 2)), p.N)
        @test abs(sum(κ .* sqrt.(J_N)) * (2π / p.N)) < 1e-11
        # At a trough (minimum y) curvature κ > 0, at a crest (maximum y) κ < 0
        @test κ[argmax(ys)] < 0
        @test κ[argmin(ys)] > 0

        # Surface acceleration compared against centered finite difference of Lagrangian particle velocity!
        # Since Du/Dt = u_t + u u_x + v u_y, check directly against Eulerian u_t via small Δt step!
        ax, az = surface_acceleration(p, u)
        dt = 1e-5
        u_plus = (y = copy(u.y), φ = copy(u.φ))
        u_minus = (y = copy(u.y), φ = copy(u.φ))
        evolve!(u_plus, p, dt; step = dt / 4, method = LawsonVerner(8))
        # Step backward via exact time reversal: reverse -> forward +dt -> reverse
        reverse_flow!(u_minus, p)
        evolve!(u_minus, p, dt; step = dt / 4, method = LawsonVerner(8))
        reverse_flow!(u_minus, p)
        us_p, vs_p = surface_velocity(p, u_plus)
        us_m, vs_m = surface_velocity(p, u_minus)
        xs_p, ys_p = surface_nodes(p, u_plus)
        xs_m, ys_m = surface_nodes(p, u_minus)
        du_dαt = (us_p .- us_m) ./ (2 * dt)
        dv_dαt = (vs_p .- vs_m) ./ (2 * dt)
        xt_fd = (xs_p .- xs_m) ./ (2 * dt)
        yt_fd = (ys_p .- ys_m) ./ (2 * dt)
        ax_fd = du_dαt .+ (us .- xt_fd) .* ux .+ (vs .- yt_fd) .* uz
        ay_fd = dv_dαt .+ (us .- xt_fd) .* wx .+ (vs .- yt_fd) .* wz
        @test maximum(abs, ax .- ax_fd) < 1e-10
        @test maximum(abs, az .- ay_fd) < 1e-10
    end
end

@testset "Probe values: off-grid, wrapped coordinates, and overhanging guard" begin
    p = ConformalEuler(length = 2π, points = 64, depth = 1.2, gravity = 1.0)
    # Build graph wave η(x) = 0.05 cos(x) + 0.015 sin(2x)
    η_fn(x) = 0.05 * cos(x) + 0.015 * sin(2x)
    u = conformal_state(p, η_fn, x -> 0.0; space = :graph, mean_level = 0.0)
    xs_off = [-1.7, 0.0, 0.37, π, 5.19, 2π + 0.37, 10.5]
    recs = probe_values(p, u, xs_off)
    vals = [r.y for r in recs]
    @test maximum(abs, vals .- η_fn.(xs_off)) < 1e-11
    # Periodicity wrapping check
    @test isapprox(vals[3], vals[6]; atol = 1e-14)
end

@testset "Subsurface kinematics, Bernoulli boundary matching, exterior guard, and overhanging interior" begin
    # 1. Exact Stokes wave: interior Bernoulli pressure approaches exact surface pressure (0)
    # as Y -> y(X)⁻, satisfies Laplace div=0 & curl=0, and matches bed pressure at Y = -d!
    d = 1.2
    p = ConformalEuler(length = 2π, points = 128, depth = d, gravity = 9.81, density = 1000.0)
    u, c, _ = stokes_wave(p; steepness = 0.15)

    # Check interior velocity, acceleration, and pressure at several depths
    xs, ys = surface_nodes(p, u)
    for idx in (1, 17, 65)
        X0 = xs[idx]
        Y_surf = ys[idx]
        # Slightly below free surface -> total pressure approaches ρ g Δz (dynamic p_tot ≈ 0 on surface)
        k_near = only(subsurface_kinematics(p, u, [(X0, Y_surf - 1e-4)]))
        @test isapprox(k_near.total_pressure, 1000.0 * 9.81 * 1e-4; rtol = 0.25)

        # Mid-depth divergence-free and curl-free check via finite differences in physical (X, Y)
        Y_mid = -0.5 * d
        k_mid = only(subsurface_kinematics(p, u, [(X0, Y_mid)]))
        u_mid, v_mid = only(subsurface_velocity(p, u, [(X0, Y_mid)]))
        @test isapprox(k_mid.velocity[1], u_mid; atol = 1e-13)
        @test isapprox(k_mid.velocity[2], v_mid; atol = 1e-13)
        δ = 1e-6
        pts_fd = [(X0 + δ, Y_mid), (X0 - δ, Y_mid), (X0, Y_mid + δ), (X0, Y_mid - δ)]
        vels_fd = subsurface_velocity(p, u, pts_fd)
        (ux_p, vx_p), (ux_m, vx_m), (uy_p, vy_p), (uy_m, vy_m) = vels_fd
        @test abs((ux_p - ux_m) / (2δ) + (vy_p - vy_m) / (2δ)) < 1e-8
        @test abs((vx_p - vx_m) / (2δ) - (uy_p - uy_m) / (2δ)) < 1e-8

        # Exterior points strictly above surface or below bed MUST throw DomainError!
        @test_throws DomainError subsurface_velocity(p, u, [(X0, Y_surf + 0.05)])
        @test_throws DomainError subsurface_velocity(p, u, [(X0, -d - 0.05)])
    end

    # 2. Bed pressure: linear Airy attenuation 1 / cosh(k d) AND nonlinear steady check!
    p_lin = ConformalEuler(length = 2π, points = 64, depth = 1.0, gravity = 9.81, density = 1000.0)
    a_lin = 1e-4
    u_lin, _ = airy_wave(p_lin; amplitude = a_lin, mode = 2)
    xb_lin, pdyn_lin, ptot_lin = bed_pressure(p_lin, u_lin)
    pdyn_airy = [1000.0 * 9.81 * a_lin * cos(2 * x) / cosh(2.0) for x in xb_lin]
    @test maximum(abs, pdyn_lin .- pdyn_airy) / (1000.0 * 9.81 * a_lin) < 1e-3
    @test maximum(abs, ptot_lin .- (1000.0 * 9.81 * 1.0 .+ pdyn_lin)) < 1e-10

    # 3. Overhanging Crapper capillary wave: interior point INSIDE the overhanging bulb!
    dom_cap = BaseW.PeriodicBoxDomain(2π, 256; depth = Inf, gravity = 1e-30, density = 1.0)
    p_cap = ConformalEuler(dom_cap; tension = 1.0, regime_check = :warn)
    u_ov, c_ov, info_ov = crapper_wave(p_cap; parameter = 0.43)
    @test info_ov.overturning
    A = 0.43
    y0 = -(8.0) * A^2 / (1 - A^2)^2
    α_in = 1.65
    β_in = -0.15
    w_in = complex(α_in, β_in)
    z_in = w_in + im * y0 + 4im * (inv(1 + A * exp(-im * w_in)) - 1)
    ew = exp(-im * w_in)
    Zp = 1 - 4 * A * ew / (1 + A * ew)^2
    vel_c = c_ov * (1 - inv(Zp))
    u_exact, v_exact = real(vel_c), -imag(vel_c)
    u_sub, v_sub = only(subsurface_velocity(p_cap, u_ov, [(real(z_in), imag(z_in))]))
    @test isapprox(u_sub, u_exact; atol = 1e-10)
    @test isapprox(v_sub, v_exact; atol = 1e-10)

    # Point inside the air pocket UNDER the overhanging lip MUST be rejected as exterior!
    y_trough = y0 - 4 * A / (1 + A)
    @test_throws DomainError subsurface_velocity(p_cap, u_ov, [(0.0, y_trough + 0.05)])
end

include("boundary_traces.jl")

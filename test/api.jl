# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Aqua
using ExplicitImports

@testset "Package hygiene and exports" begin
    Aqua.test_all(ConformalWaterWaves; ambiguities = false, persistent_tasks = false)
    @test isempty(Test.detect_ambiguities(ConformalWaterWaves))
    @test ExplicitImports.check_no_implicit_imports(ConformalWaterWaves) === nothing
    @test ExplicitImports.check_no_stale_explicit_imports(ConformalWaterWaves) === nothing

    required_exports = [
        :AbstractConformalProblem, :SurfaceState, :AnalyticState,
        :ConformalEuler, :VariableBedConformalEuler, :DyachenkoConformalEuler,
        :FaradayConformalEuler, :ElectrohydrodynamicConformalEuler,
        :conformal_state, :time_problem,
        :airy_wave, :stokes_wave, :crapper_wave, :solitary_wave,
        :peregrine_breather, :random_sea,
        :dispersion_frequency, :faraday_floquet, :critical_electric_field, :damping_power,
        :surface_velocity, :surface_velocity_gradients, :surface_acceleration, :surface_curvature,
        :bed_nodes, :bed_pressure, :probe_values,
        :domain, :bathymetry, :surface_representation, :capabilities,
        :surface_nodes, :surface_elevation, :surface_potential, :normal_velocity,
        :dirichlet_neumann, :subsurface_velocity, :subsurface_kinematics,
        :volume, :excess_volume, :kinetic_energy, :potential_energy, :energy, :momentum,
        :conserved_quantities, :diagnostics, :evolve!, :reverse_flow!, :time_reversal_check,
        :symmetries, :apply_symmetry, :symmetry_generator,
        :residual, :jacobian_action, :adjoint_action, :taylor_jet,
    ]
    exported = names(ConformalWaterWaves)
    for sym in required_exports
        @test sym in exported
    end
end

@testset "Constructors, compact show, and argument guards" begin
    p_flat = ConformalEuler(length = 2π, points = 32, depth = 1.5, gravity = 9.81, tension = 0.072)
    p_bed = VariableBedConformalEuler(x -> 1.0 + 0.1 * cos(x); length = 2π, points = 32, depth = 1.0)
    p_mov = VariableBedConformalEuler((x, t) -> 1.0 + 0.05 * sin(t);
        bed_t = (x, t) -> 0.05 * cos(t), moving = true, length = 2π, points = 32, depth = 1.0)
    p_dya = DyachenkoConformalEuler(length = 2π, points = 33, gravity = 1.0)
    p_far = FaradayConformalEuler(length = 2π, points = 32, depth = 1.0, amplitude = 0.2, frequency = 2.0)
    p_ehd = ElectrohydrodynamicConformalEuler(length = 2π, points = 32, depth = Inf,
        gravity = 1.0, tension = 0.25, chi = 0.4)

    for p in (p_flat, p_bed, p_mov, p_dya, p_far, p_ehd)
        s = sprint(show, p)
        @test !isempty(s)
        @test occursin("points", s)
        @test surface_representation(p) == BaseW.ParametricSurface()
        @test domain(p) isa BaseW.PeriodicBoxDomain{1}
    end

    @test bathymetry(p_flat, 0.5) == 1.5
    @test isapprox(bathymetry(p_bed, 0.0), 1.1; atol = 1e-15)
    @test length(bathymetry(p_bed)) == 32
    @test isapprox(bathymetry(p_mov, 0.0, π / 2), 1.05; atol = 1e-15)

    # Capabilities contracts across problem variants
    c_flat = capabilities(p_flat)
    @test c_flat.surface == BaseW.ParametricSurface()
    @test c_flat.overturning
    @test c_flat.surface_tension
    @test c_flat.arbitrary_precision
    @test c_flat.conserves_energy
    @test c_flat.conserves_momentum
    @test c_flat.time_reversible
    @test !c_flat.variable_bed
    @test !c_flat.moving_bed

    c_bed = capabilities(p_bed)
    @test c_bed.variable_bed
    @test !c_bed.moving_bed
    @test c_bed.conserves_energy
    @test !c_bed.conserves_momentum

    c_mov = capabilities(p_mov)
    @test c_mov.variable_bed
    @test c_mov.moving_bed
    @test !c_mov.conserves_energy
    @test !c_mov.time_reversible

    c_far = capabilities(p_far)
    @test !c_far.conserves_energy
    @test c_far.conserves_momentum

    c_damped = capabilities(ConformalEuler(points = 32, nu_hi = 0.01))
    @test !c_damped.conserves_energy
    @test !c_damped.conserves_momentum
    @test !c_damped.time_reversible

    # Argument validation guards
    @test_throws ArgumentError ConformalEuler(points = 2)
    @test_throws ArgumentError ConformalEuler(points = 16, padding = 1)
    @test_throws ArgumentError ConformalEuler(points = 16, tension = -1.0)
    @test_throws ArgumentError ConformalEuler(points = 16, regime_check = :bogus)
    @test_throws ArgumentError ConformalEuler(points = 16, pressure_space = :bogus)
    @test_throws ArgumentError VariableBedConformalEuler(x -> 1.0; depth = Inf)
    @test_throws ArgumentError VariableBedConformalEuler(x -> 1.0; gauge = :bogus)
    @test_throws ArgumentError VariableBedConformalEuler((x, t) -> 1.0; moving = true)
    @test_throws ArgumentError DyachenkoConformalEuler(depth = 1.0)
    @test_throws ArgumentError ElectrohydrodynamicConformalEuler(chi = 0.5, electric_field = 1.0)
    @test_throws ArgumentError ElectrohydrodynamicConformalEuler(permittivity = 0.0)
    @test_throws ArgumentError ElectrohydrodynamicConformalEuler(chi = -0.1)

    # State validation guards (disjointness, lengths, zero modes, finiteness)
    p32 = ConformalEuler(points = 32, depth = Inf, gravity = 1.0)
    u_good = conformal_state(p32, x -> 0.01 * cos(x), x -> 0.01 * sin(x))
    @test length(u_good.y) == 16
    @test iszero(u_good.φ[1])
    @test_throws ArgumentError ConformalWaterWaves.check_state(p32, (y = u_good.y, φ = u_good.y))
    bad_phi0 = (y = copy(u_good.y), φ = copy(u_good.φ))
    bad_phi0.φ[1] = 1.0 + 0im
    @test_throws ArgumentError ConformalWaterWaves.check_state(p32, bad_phi0)
    bad_y0 = (y = copy(u_good.y), φ = copy(u_good.φ))
    bad_y0.y[1] = 0.0 + 0.1im
    @test_throws ArgumentError ConformalWaterWaves.check_state(p32, bad_y0)
    bad_nan = (y = copy(u_good.y), φ = copy(u_good.φ))
    bad_nan.y[2] = ComplexF64(NaN, 0.0)
    @test_throws ArgumentError ConformalWaterWaves.check_state(p32, bad_nan)
    @test_throws DimensionMismatch ConformalWaterWaves.check_state(p32, (y = zeros(ComplexF64, 5), φ = zeros(ComplexF64, 5)))

    # AnalyticState guards
    @test_throws ArgumentError ConformalWaterWaves.check_state(p_dya, (R = zeros(ComplexF64, 17), V = zeros(ComplexF64, 17)))
    R_ok = zeros(ComplexF64, 17); R_ok[1] = 1
    V_bad = zeros(ComplexF64, 17); V_bad[1] = 0.1
    @test_throws ArgumentError ConformalWaterWaves.check_state(p_dya, (R = R_ok, V = V_bad))

    # Bidirectional deep SurfaceState <-> AnalyticState conversion round-trip
    p_deep33 = ConformalEuler(points = 33, depth = Inf, gravity = 1.0)
    u33 = conformal_state(p_deep33, x -> 0.04 * cos(x) + 0.01 * cos(2x),
                          x -> 0.04 * sin(x) - 0.005 * sin(2x); mean_level = 0.0)
    rv33 = conformal_state(p_dya, u33)
    u33_back = conformal_state(p_deep33, p_dya, rv33)
    @test norm(u33_back.y - u33.y) < 1e-13
    @test norm(u33_back.φ - u33.φ) < 1e-13

    # Graph pullback vs conformal-label construction
    η_fn(x) = 0.05 * cos(x)
    φ_fn(x) = 0.05 * sin(x)
    u_gr = conformal_state(p_deep33, η_fn, φ_fn; space = :graph, mean_level = 0.0)
    xs_gr, ys_gr = surface_nodes(p_deep33, u_gr)
    @test maximum(abs, ys_gr .- η_fn.(xs_gr)) < 1e-11
end

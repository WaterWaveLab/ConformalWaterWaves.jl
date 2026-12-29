# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using ConformalWaterWaves
using DoubleFloats
using GenericFFT
using LinearAlgebra: norm
using Printf
using WaterWaveBase: PeriodicBoxDomain, Translation1D
using WaveTimeSteppers: ETDRK43, LawsonDP54, LawsonVerner

const DATA_DIR = joinpath(@__DIR__, "data")
mkpath(DATA_DIR)

# 1. Subsurface velocity & dynamic pressure field + seabed pressure beneath steep finite-depth wave
let
    d = 1.2
    p = ConformalEuler(length = 2π, points = 128, depth = d, gravity = 9.81, density = 1000.0)
    u, c, info = stokes_wave(p; steepness = 0.16)
    xs, ys = surface_nodes(p, u)
    xb, pdyn_b, ptot_b = bed_pressure(p, u)
    # Compare against linear Airy seabed pressure using leading harmonic amplitude
    a1 = 2 * abs(u.y[2])
    open(joinpath(DATA_DIR, "bed_pressure.csv"), "w") do io
        println(io, "x,p_bed_exact,p_bed_airy,p_hydrostatic")
        p_hyd = 1000.0 * 9.81 * d
        for j in eachindex(xb)
            p_airy = p_hyd + 1000.0 * 9.81 * a1 * cos(xb[j]) / cosh(d)
            @printf(io, "%.10f,%.6f,%.6f,%.6f\n", xb[j], ptot_b[j], p_airy, p_hyd)
        end
    end

    # Exact free-surface profile above the subsurface field
    open(joinpath(DATA_DIR, "subsurface_surface.csv"), "w") do io
        println(io, "x,y")
        for j in eachindex(xs)
            @printf(io, "%.10f,%.10f\n", xs[j], ys[j])
        end
    end

    # Interior grid of dynamic pressure p_dyn and velocity (u, v)
    open(joinpath(DATA_DIR, "subsurface_field.csv"), "w") do io
        println(io, "X,Y,u,v,p_dyn")
        x_pts = collect(range(0.0, 2π; length = 65))[1:64]
        y_tops = [r.y for r in probe_values(p, u, x_pts)]
        pts = Tuple{Float64, Float64}[]
        for (ix, X) in enumerate(x_pts)
            y_top = y_tops[ix]
            for s in range(0.02, 0.98; length = 25)
                push!(pts, (X, -d + s * (y_top + d)))
            end
        end
        recs = subsurface_kinematics(p, u, pts)
        for (pt, k) in zip(pts, recs)
            @printf(io, "%.8f,%.8f,%.8f,%.8f,%.6f\n", pt[1], pt[2], k.velocity[1], k.velocity[2], k.pressure)
        end
    end
end

# 2. Four-precision convergence ladder (Float32, Float64, Double64, BigFloat)
prec_rows = Tuple{String, Int, Float64}[]
let
    p_ref = ConformalEuler(
        PeriodicBoxDomain(2 * BigFloat(π), 64; depth = BigFloat(Inf),
                          gravity = BigFloat(1), density = BigFloat(1));
        regime_check = :off,
    )
    u_ref, c_ref, _ = stokes_wave(p_ref; steepness = BigFloat(1) / 25)
    t_end = BigFloat(1) / 2
    u_exact = apply_symmetry(p_ref, Translation1D(), u_ref, c_ref * t_end)
    y_exact = surface_elevation(p_ref, u_exact)

    open(joinpath(DATA_DIR, "precision_ladder.csv"), "w") do io
        println(io, "precision,bits,rel_error")
        for (label, T, rt) in (
            ("Float32", Float32, Float32(1e-5)),
            ("Float64", Float64, 1e-13),
            ("Double64", Double64, Double64(1e-26)),
            ("BigFloat", BigFloat, BigFloat(1e-34)),
        )
            dom = PeriodicBoxDomain(2 * T(π), 64; depth = T(Inf), gravity = T(1), density = T(1))
            p = ConformalEuler(dom; regime_check = :off)
            u, _, _ = stokes_wave(p; steepness = T(1) / 25)
            evolve!(u, p, T(1) / 2; rtol = rt)
            y_num = BigFloat.(surface_elevation(p, u))
            err = Float64(norm(y_num - y_exact) / norm(y_exact))
            push!(prec_rows, (label, Base.precision(T), err))
            @printf(io, "%s,%d,%.6e\n", label, Base.precision(T), err)
        end
    end
end

# 3. Temporal convergence orders (ETDRK43 order 4, LawsonDP54 order 5, LawsonVerner(8) order 8)
let
    p = ConformalEuler(length = 2π, points = 32, depth = 1.0, gravity = 1.0)
    u0 = conformal_state(p, x -> 0.12 * cos(x) + 0.03 * sin(2x),
                         x -> 0.08 * sin(x) - 0.02 * cos(2x); mean_level = 0.0)
    T_end = 1.2
    u_ex = (y = copy(u0.y), φ = copy(u0.φ))
    evolve!(u_ex, p, T_end; step = 0.005, method = LawsonVerner(8))
    open(joinpath(DATA_DIR, "temporal_order.csv"), "w") do io
        println(io, "method,step,error")
        for (name, meth, steps) in (
            ("ETDRK43", ETDRK43(), [0.20, 0.10, 0.05, 0.025]),
            ("LawsonDP54", LawsonDP54(), [0.20, 0.10, 0.05, 0.025]),
            ("LawsonVerner8", LawsonVerner(8), [0.30, 0.20, 0.15, 0.10]),
        )
            for h in steps
                u = (y = copy(u0.y), φ = copy(u0.φ))
                evolve!(u, p, T_end; step = h, method = meth)
                err = norm(u.y - u_ex.y) + norm(u.φ - u_ex.φ)
                @printf(io, "%s,%.6f,%.6e\n", name, h, err)
            end
        end
    end
end

# 4. Write shared docs/numbers.json consumed by both Typst manual and web pages
let
    A_star = ConformalWaterWaves.crapper_contact_parameter(Float64)
    H_star = 4 * A_star / (π * (1 - A_star^2))
    p_st = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0, project_invariants = true)
    u_st, c_st, _ = stokes_wave(p_st; steepness = 0.25)
    q0 = conserved_quantities(p_st, u_st)
    u_cp = (y = copy(u_st.y), φ = copy(u_st.φ))
    evolve!(u_cp, p_st, 20 * (2π / c_st); rtol = 1e-12)
    q1 = conserved_quantities(p_st, u_cp)
    stokes_e_drift = abs(q1.energy - q0.energy) / abs(q0.energy)

    p_sol = ConformalEuler(length = 60.0, points = 4096, depth = 1.0, gravity = 1.0, regime_check = :off)
    u_sol, _, info_sol = solitary_wave(p_sol; froude = 1.274236297977903)
    sol_amp_err = abs(info_sol.amplitude - 0.6819656673869145)

    p_ehd = ElectrohydrodynamicConformalEuler(length = 2π, points = 64, depth = Inf,
                                              gravity = 1.0, tension = 0.25, chi = 0.65, regime_check = :warn)
    u_ehd = conformal_state(p_ehd, x -> 0.08 * cos(x) + 0.02 * sin(2x), x -> 0.05 * sin(x); mean_level = 0.0)
    weld_res = diagnostics(p_ehd, u_ehd).weld_stats.residual

    open(joinpath(@__DIR__, "numbers.json"), "w") do io
        println(io, "{")
        @printf(io, "  \"crapperContactA\": {\"value\": %.12f, \"digits\": 6},\n", A_star)
        @printf(io, "  \"crapperContactSteepness\": {\"value\": %.12f, \"digits\": 6},\n", H_star)
        @printf(io, "  \"stokesSpeed25\": {\"value\": %.12f, \"digits\": 6},\n", c_st)
        @printf(io, "  \"stokesEnergyDrift20\": {\"value\": \"%.2e\", \"digits\": 0},\n", stokes_e_drift)
        @printf(io, "  \"solitaryAmpBenchmark\": {\"value\": %.12f, \"digits\": 6},\n", info_sol.amplitude)
        @printf(io, "  \"solitaryAmpError\": {\"value\": \"%.2e\", \"digits\": 0},\n", sol_amp_err)
        @printf(io, "  \"weldResidual\": {\"value\": \"%.2e\", \"digits\": 0},\n", weld_res)
        println(io, "  \"precisionLadder\": {")
        println(io, "    \"header\": [\"Precision\", \"Significand bits\", \"Relative elevation error\"],")
        println(io, "    \"digits\": [0, 0, 0],")
        println(io, "    \"rows\": [")
        for (idx, (lbl, bits, err)) in enumerate(prec_rows)
            comma = idx == length(prec_rows) ? "" : ","
            @printf(io, "      [\"%s\", %d, \"%.2e\"]%s\n", lbl, bits, err, comma)
        end
        println(io, "    ]")
        println(io, "  }")
        println(io, "}")
    end
end

println("measure_benchmarks.jl complete.")

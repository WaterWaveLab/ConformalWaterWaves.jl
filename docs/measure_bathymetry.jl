# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using ConformalWaterWaves
using Printf

const DATA_DIR = joinpath(@__DIR__, "data")
mkpath(DATA_DIR)

# 1. Nonlinear shoaling over a smooth submerged mound (:mean vs :anchor gauges)
let
    b(x) = 1.0 - 0.28 * exp(-2 * sin((x - π) / 2)^2)
    bx(x) = 0.28 * exp(-2 * sin((x - π) / 2)^2) * sin(x - π)
    p_m = VariableBedConformalEuler(b; bed_x = bx, length = 2π, points = 96,
                                    depth = 1.0, gravity = 1.0, gauge = :mean, regime_check = :warn)
    p_a = VariableBedConformalEuler(b; bed_x = bx, length = 2π, points = 96,
                                    depth = 1.0, gravity = 1.0, gauge = :anchor, regime_check = :warn)
    u_m = conformal_state(p_m, x -> 0.06 * cos(x), x -> 0.04 * sin(x); space = :graph, mean_level = 0.0)
    u_a = conformal_state(p_a, x -> 0.06 * cos(x), x -> 0.04 * sin(x); space = :graph, mean_level = 0.0)
    xs_grid = collect(range(0.0, 2π; length = 129))[1:128]

    open(joinpath(DATA_DIR, "bathymetry_shoaling.csv"), "w") do io
        println(io, "t,x,eta_mean,eta_anchor,bed_y")
        for t_snap in (0.0, 1.5, 3.0)
            if t_snap > 0
                evolve!(u_m, p_m, 1.5; rtol = 1e-11)
                evolve!(u_a, p_a, 1.5; rtol = 1e-11)
            end
            ηm = [r.y for r in probe_values(p_m, u_m, xs_grid)]
            ηa = [r.y for r in probe_values(p_a, u_a, xs_grid)]
            for j in eachindex(xs_grid)
                @printf(io, "%.2f,%.10f,%.12f,%.12f,%.10f\n", t_snap, xs_grid[j], ηm[j], ηa[j], -b(xs_grid[j]))
            end
        end
    end
end

# 2. Moving seabed uplift mechanical power balance Δℋ(t) vs ∫ p_b (-b_t) dX dt
let
    env(t) = 0.06 * sin(1.2 * t)^2
    env_t(t) = 0.06 * 2.4 * sin(1.2 * t) * cos(1.2 * t)
    env_tt(t) = 0.06 * 2.88 * cos(2.4 * t)
    sh(x) = cos(x) + 0.25 * cos(2x)
    sh_x(x) = -sin(x) - 0.5 * sin(2x)
    p = VariableBedConformalEuler(
        (x, t) -> 1.0 - env(t) * sh(x);
        bed_x = (x, t) -> -env(t) * sh_x(x),
        bed_t = (x, t) -> -env_t(t) * sh(x),
        bed_xt = (x, t) -> -env_t(t) * sh_x(x),
        bed_tt = (x, t) -> -env_tt(t) * sh(x),
        moving = true, length = 2π, points = 64, depth = 1.0, gravity = 1.0, density = 1.0,
        regime_check = :warn,
    )
    u = conformal_state(p, x -> 0.02 * sin(x), x -> 0.01 * cos(x); t = 0.0)
    E0 = energy(p, u; t = 0.0)
    V0 = volume(p, u; t = 0.0)
    ts = collect(range(0.0, 2.0; length = 201))
    work = 0.0
    prev_pw = 0.0
    open(joinpath(DATA_DIR, "bathymetry_moving_power.csv"), "w") do io
        println(io, "t,delta_energy,cum_work,volume_err")
        for idx in eachindex(ts)
            tc = ts[idx]
            idx > 1 && evolve!(u, p, (ts[idx - 1], tc); rtol = 1e-11)
            g = ConformalWaterWaves.evaluate_geometry(p, u; t = tc)
            xb, pdyn, _ = bed_pressure(p, u; t = tc, n = p.M)
            pw = (2π / p.M) * sum(pdyn[j] * (env_t(tc) * sh(xb[j])) * g.A_b[j] for j in 1:p.M)
            if idx > 1
                work += 0.5 * (prev_pw + pw) * (tc - ts[idx - 1])
            end
            prev_pw = pw
            dE = energy(p, u; t = tc) - E0
            dV = abs(volume(p, u; t = tc) - V0)
            @printf(io, "%.4f,%.10e,%.10e,%.6e\n", tc, dE, work, dV)
        end
    end
end

println("measure_bathymetry.jl complete.")

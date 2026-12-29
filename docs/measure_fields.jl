# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using ConformalWaterWaves
using LinearAlgebra: norm
using Printf

const DATA_DIR = joinpath(@__DIR__, "data")
mkpath(DATA_DIR)

# 1. DyachenkoConformalEuler vs deep ConformalEuler on a steep unsteady packet
let
    p_sf = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0)
    p_rv = DyachenkoConformalEuler(length = 2π, points = 128, gravity = 1.0)
    u_sf = conformal_state(p_sf, x -> 0.08 * cos(x) + 0.03 * sin(2x) - 0.01 * cos(3x),
                           x -> 0.06 * sin(x) + 0.02 * cos(2x); mean_level = 0.0)
    u_rv = conformal_state(p_rv, u_sf)
    open(joinpath(DATA_DIR, "dyachenko_compare.csv"), "w") do io
        println(io, "t,rel_diff,energy_sf_err,energy_rv_err")
        e0 = energy(p_sf, u_sf)
        println(io, "0.0,0.0,0.0,0.0")
        for k in 1:20
            t = 0.25 * k
            evolve!(u_sf, p_sf, 0.25; rtol = 1e-12)
            evolve!(u_rv, p_rv, 0.25; rtol = 1e-12)
            u_back = conformal_state(p_sf, p_rv, u_rv)
            rd = norm(u_back.y - u_sf.y) / norm(u_sf.y)
            es = abs(energy(p_sf, u_sf) - e0) / abs(e0)
            er = abs(energy(p_rv, u_rv) - e0) / abs(e0)
            @printf(io, "%.2f,%.6e,%.6e,%.6e\n", t, rd, es, er)
        end
    end
end

# 2. Faraday Mathieu Floquet stability map (p_1, q_1) -> growth_rate
let
    d = 1.0
    g0 = 1.0
    k1 = 1.0
    ω1 = sqrt(g0 * k1 * tanh(k1 * d))
    ps = range(0.2, 5.2; length = 101)
    qs = range(0.0, 1.4; length = 57)
    open(joinpath(DATA_DIR, "faraday_tongues.csv"), "w") do io
        println(io, "p_mathieu,q_mathieu,growth_rate")
        for pm in ps
            ωF = 2 * ω1 / sqrt(pm)
            for qm in qs
                aF = qm * ωF^2 / (2 * k1 * tanh(k1 * d))
                pf = FaradayConformalEuler(length = 2π, points = 16, depth = d, gravity = g0,
                                           amplitude = aF, frequency = ωF, regime_check = :off)
                fl = faraday_floquet(pf, k1; steps = 256)
                @printf(io, "%.6f,%.6f,%.8e\n", pm, qm, max(0.0, fl.growth_rate))
            end
        end
    end
end

# 3. Electrohydrodynamic dispersion shift & nonlinear conformal welding conservation
let
    g, ρ, σ, ε = 1.0, 1.0, 0.25, 1.0
    open(joinpath(DATA_DIR, "ehd_dispersion.csv"), "w") do io
        println(io, "chi,k,omega_re,omega_im")
        for χ in (0.0, 0.5, 0.9, 1.0, 1.15)
            pe = ElectrohydrodynamicConformalEuler(length = 2π, points = 32, depth = Inf,
                                                   gravity = g, density = ρ, tension = σ,
                                                   permittivity = ε, chi = χ, regime_check = :off)
            for k in range(0.05, 4.5; length = 120)
                ω = dispersion_frequency(pe, k)
                @printf(io, "%.2f,%.6f,%.10f,%.10f\n", χ, k, real(ω), imag(ω))
            end
        end
    end

    pe = ElectrohydrodynamicConformalEuler(length = 2π, points = 64, depth = Inf,
                                           gravity = g, density = ρ, tension = σ,
                                           permittivity = ε, chi = 0.65, regime_check = :warn)
    ue = conformal_state(pe, x -> 0.08 * cos(x) + 0.02 * sin(2x),
                         x -> 0.05 * sin(x) - 0.01 * cos(2x); mean_level = 0.0)
    q0 = conserved_quantities(pe, ue)
    open(joinpath(DATA_DIR, "ehd_conservation.csv"), "w") do io
        println(io, "t,energy_rel_err,momentum_rel_err,weld_residual")
        d0 = diagnostics(pe, ue)
        @printf(io, "0.0,0.0,0.0,%.6e\n", d0.weld_stats.residual)
        for k in 1:20
            evolve!(ue, pe, 0.25; rtol = 1e-12)
            qk = conserved_quantities(pe, ue)
            dk = diagnostics(pe, ue)
            @printf(io, "%.2f,%.6e,%.6e,%.6e\n", 0.25 * k,
                    abs(qk.energy - q0.energy) / abs(q0.energy),
                    abs(qk.momentum - q0.momentum) / max(abs(q0.momentum), 1e-12),
                    dk.weld_stats.residual)
        end
    end
end

println("measure_fields.jl complete.")

# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using ConformalWaterWaves
using LinearAlgebra: norm
using Printf
using WaterWaveBase: PeriodicBoxDomain

const DATA_DIR = joinpath(@__DIR__, "data")
mkpath(DATA_DIR)

# 1. Cover figure data: overhanging Crapper wave (A = 0.43) + interior conformal grid & speed
let
    dom = PeriodicBoxDomain(2π, 256; depth = Inf, gravity = 1e-30, density = 1.0)
    p = ConformalEuler(dom; tension = 1.0, regime_check = :warn)
    A = 0.43
    u, c, info = crapper_wave(p; parameter = A)
    xs, ys = surface_nodes(p, u)
    open(joinpath(DATA_DIR, "cover_overturn.csv"), "w") do io
        println(io, "alpha,x,y")
        for j in 1:length(xs)
            α = (2π / length(xs)) * (j - 1)
            @printf(io, "%.12f,%.12f,%.12f\n", α, xs[j], ys[j])
        end
    end

    # Interior conformal grid & exact speed |u| evaluated directly via eval_conformal_map + velocity
    y0 = info.mean_elevation
    open(joinpath(DATA_DIR, "cover_grid.csv"), "w") do io
        println(io, "alpha,beta,x,y,speed")
        αs = range(0.0, 2π; length = 121)
        βs = range(-1.8, 0.0; length = 41)
        for β in βs, α in αs
            w = complex(α, β)
            ew = exp(-im * w)
            z = w + im * y0 + 4im * (inv(1 + A * ew) - 1)
            Zp = 1 - 4 * A * ew / (1 + A * ew)^2
            spd = abs(c * (1 - inv(Zp)))
            @printf(io, "%.10f,%.10f,%.10f,%.10f,%.10f\n", α, β, real(z), imag(z), spd)
        end
    end
end

# 2. Exact Stokes wave + Babenko solitary wave + 20-period conservation trace
let
    p_st = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0, density = 1.0, project_invariants = true)
    u_st, c_st, info_st = stokes_wave(p_st; steepness = 0.25)
    xs_st, ys_st = surface_nodes(p_st, u_st)
    open(joinpath(DATA_DIR, "stokes_profile.csv"), "w") do io
        println(io, "x,y")
        for j in eachindex(xs_st)
            @printf(io, "%.12f,%.12f\n", xs_st[j], ys_st[j])
        end
    end

    q0 = conserved_quantities(p_st, u_st)
    T_per = 2π / c_st
    u_run = (y = copy(u_st.y), φ = copy(u_st.φ))
    open(joinpath(DATA_DIR, "stokes_conservation.csv"), "w") do io
        println(io, "period,energy_rel_err,momentum_rel_err,excess_vol_err")
        println(io, "0.0,0.0,0.0,0.0")
        for k in 1:20
            evolve!(u_run, p_st, T_per; rtol = 1e-12)
            qk = conserved_quantities(p_st, u_run)
            e_err = abs(qk.energy - q0.energy) / abs(q0.energy)
            m_err = abs(qk.momentum - q0.momentum) / abs(q0.momentum)
            v_err = abs(qk.excess_volume - q0.excess_volume)
            @printf(io, "%.1f,%.6e,%.6e,%.6e\n", Float64(k), e_err, m_err, v_err)
        end
    end

    # Babenko solitary wave benchmark (Clamond & Dutykh 2013 Table 1: F = 1.274236297977903)
    p_sol = ConformalEuler(length = 60.0, points = 4096, depth = 1.0, gravity = 1.0, density = 1.0, regime_check = :off)
    u_sol, c_sol, info_sol = solitary_wave(p_sol; froude = 1.274236297977903)
    xs_sol, ys_sol = surface_nodes(p_sol, u_sol)
    open(joinpath(DATA_DIR, "solitary_profile.csv"), "w") do io
        println(io, "x,y")
        for j in eachindex(xs_sol)
            x_c = xs_sol[j] - 30.0
            if abs(x_c) <= 15.0
                @printf(io, "%.12f,%.12f\n", x_c, ys_sol[j])
            end
        end
    end
end

# 3. Crapper family profiles + stationarity curve F(θ) = 2 sin(θ)/θ - cos(θ)
let
    dom = PeriodicBoxDomain(2π, 256; depth = Inf, gravity = 1e-30, density = 1.0)
    p = ConformalEuler(dom; tension = 1.0, regime_check = :off)
    A_star = ConformalWaterWaves.crapper_contact_parameter(Float64)
    As = [0.20, 0.35, sqrt(2) - 1, 0.43, A_star - 1e-6]
    open(joinpath(DATA_DIR, "crapper_family.csv"), "w") do io
        println(io, "A,x,y")
        for A in As
            u, _, _ = crapper_wave(p; parameter = A)
            xs, ys = surface_nodes(p, u)
            for j in eachindex(xs)
                @printf(io, "%.8f,%.10f,%.10f\n", A, xs[j], ys[j])
            end
        end
    end

    open(joinpath(DATA_DIR, "crapper_stationarity.csv"), "w") do io
        println(io, "theta,F_theta")
        for θ in range(0.05, π; length = 200)
            Fθ = 2 * sin(θ) / θ - cos(θ)
            @printf(io, "%.10f,%.10f\n", θ, Fθ)
        end
    end
end

println("measure_waves.jl complete.")

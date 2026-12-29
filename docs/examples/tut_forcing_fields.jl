# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

# Act 1: Hand-checkable Faraday subharmonic resonance and EHD critical electric field
ff_d = 1.0
ff_g = 1.0
ff_ω1 = sqrt(ff_g * 1.0 * tanh(ff_d))
ff_aF = 0.25
ff_p_far = FaradayConformalEuler(length = 2π, points = 32, depth = ff_d, gravity = ff_g,
    amplitude = ff_aF, frequency = 2 * ff_ω1, regime_check = :off)
ff_fl = faraday_floquet(ff_p_far, 1.0; steps = 512)
ff_σ_hand = (ff_aF / ff_g) * ff_ω1 / 4
@assert isapprox(ff_fl.growth_rate, ff_σ_hand; rtol = 0.03)
ff_p_ehd = ElectrohydrodynamicConformalEuler(length = 2π, points = 64, depth = Inf,
    gravity = 1.0, density = 1.0, tension = 0.25, permittivity = 1.0, chi = 0.6,
    regime_check = :warn)
ff_Ec = critical_electric_field(ff_p_ehd)
@assert isapprox(ff_Ec, 1.0; rtol = 1e-14)
println("Act 1: Faraday Floquet σ       = ", round(ff_fl.growth_rate; digits = 6), " s⁻¹")
println("Act 1: Asymptotic aω₁/(4g)     = ", round(ff_σ_hand; digits = 6), " s⁻¹")
println("Act 1: EHD critical field E_c  = ", round(ff_Ec; digits = 6), " V/m")
##
# Act 2: Nonlinear Faraday exponential growth vs linear Floquet rate
function ff_faraday_growth_run()
    u = conformal_state(ff_p_far, x -> 1e-7 * cos(x), 0.0)
    T_F = 2π / (2 * ff_ω1)
    evolve!(u, ff_p_far, 10 * T_F; rtol = 1e-11)
    a10 = hypot(abs(u.y[2]), abs(u.φ[2]) * tanh(ff_d) / ff_ω1)
    evolve!(u, ff_p_far, (10 * T_F, 18 * T_F); rtol = 1e-11)
    a18 = hypot(abs(u.y[2]), abs(u.φ[2]) * tanh(ff_d) / ff_ω1)
    return log(a18 / a10) / (8 * T_F)
end
ff_σ_nl = ff_faraday_growth_run()
@assert isapprox(ff_σ_nl, ff_fl.growth_rate; rtol = 1e-2)
println("Act 2: Nonlinear measured growth σ   = ", round(ff_σ_nl; digits = 6), " s⁻¹")
println("Act 2: Linear Floquet rate σ         = ", round(ff_fl.growth_rate; digits = 6), " s⁻¹")
##
# Act 3: Controlled breakdown: supercritical electric field destabilizes k = 2
ff_p_sup = ElectrohydrodynamicConformalEuler(length = 2π, points = 64, depth = Inf,
    gravity = 1.0, density = 1.0, tension = 0.25, permittivity = 1.0, chi = 1.25,
    regime_check = :off)
ff_ω_sup = dispersion_frequency(ff_p_sup, 2.0)
@assert ff_ω_sup isa Complex && imag(ff_ω_sup) > 0
println("Act 3: Supercritical χ = 1.25 > χ_c  = 1.0")
println("Act 3: Complex dispersion ω(k = 2)   = ", round(imag(ff_ω_sup); digits = 6), "i rad/s")
##
# Act 4: Principled recovery: subcritical nonlinear EHD welding and energy conservation
function ff_ehd_conserve_check()
    u = conformal_state(ff_p_ehd, x -> 0.07 * cos(x) + 0.02 * sin(2x),
                        x -> 0.04 * sin(x); mean_level = 0.0)
    q0 = conserved_quantities(ff_p_ehd, u)
    d0 = diagnostics(ff_p_ehd, u)
    evolve!(u, ff_p_ehd, 2.5; rtol = 1e-11)
    q1 = conserved_quantities(ff_p_ehd, u)
    return (weld_res = d0.weld_stats.residual,
            dE = abs(q1.energy - q0.energy) / abs(q0.energy),
            dM = abs(q1.momentum - q0.momentum) / max(abs(q0.momentum), 1e-12))
end
ff_ehd = ff_ehd_conserve_check()
@assert ff_ehd.weld_res < 1e-13
@assert ff_ehd.dE < 1e-10
println("Act 4: Conformal welding residual    = ", round(ff_ehd.weld_res; sigdigits = 3))
println("Act 4: Nonlinear EHD energy drift    = ", round(ff_ehd.dE; sigdigits = 3))
println("Act 4: Nonlinear EHD momentum drift  = ", round(ff_ehd.dM; sigdigits = 3))
##
# Act 5: Boundary exercise: volume-preserving damping and exact energy dissipation budget
function ff_damped_budget()
    p = ConformalEuler(length = 2π, points = 64, depth = 1.0,
        gravity = 1.0, density = 1.0, tension = 0.05,
        nu_hi = 0.08, k_hi = 4.0, p_hi = 2, regime_check = :warn)
    u = conformal_state(p, x -> 0.06 * cos(x) + 0.02 * sin(2x),
                        x -> 0.04 * sin(x); mean_level = 0.0)
    ex0 = excess_volume(p, u)
    E0 = energy(p, u)
    ts = collect(range(0.0, 1.0; length = 101))
    loss = 0.0
    prev = damping_power(p, u)
    for i in 2:length(ts)
        evolve!(u, p, (ts[i - 1], ts[i]); rtol = 1e-11)
        cur = damping_power(p, u)
        loss += 0.5 * (prev + cur) * (ts[i] - ts[i - 1])
        prev = cur
    end
    return (dex = abs(excess_volume(p, u) - ex0),
            rel = abs((energy(p, u) - E0) - loss) / abs(loss))
end
ff_bud = ff_damped_budget()
@assert ff_bud.dex < 1e-12
@assert ff_bud.rel < 1e-3
println("Act 5: Damped excess-volume drift    = ", round(ff_bud.dex; sigdigits = 3), " m²")
println("Act 5: Dissipation budget rel error  = ", round(ff_bud.rel; sigdigits = 3))

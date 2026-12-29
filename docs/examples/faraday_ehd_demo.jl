# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

ex6_ω1 = sqrt(tanh(1.0))
ex6_pf = FaradayConformalEuler(length = 2π, points = 32, depth = 1.0,
    gravity = 1.0, amplitude = 0.08, frequency = 2 * ex6_ω1,
    regime_check = :off)
ex6_fl = faraday_floquet(ex6_pf, 1.0; steps = 512)
ex6_pe = ElectrohydrodynamicConformalEuler(length = 2π, points = 64,
    depth = Inf, gravity = 1.0, tension = 0.25, chi = 0.6,
    regime_check = :warn)
ex6_Ec = critical_electric_field(ex6_pe)
ex6_ue = conformal_state(ex6_pe, x -> 0.06 * cos(x), x -> 0.03 * sin(x);
    mean_level = 0.0)
ex6_e0 = energy(ex6_pe, ex6_ue)
evolve!(ex6_ue, ex6_pe, 2.0; rtol = 1e-11)
ex6_dE = abs(energy(ex6_pe, ex6_ue) - ex6_e0) / abs(ex6_e0)
@assert ex6_fl.growth_rate > 0 && isapprox(ex6_Ec, 1.0; rtol = 1e-14)
@assert ex6_dE < 1e-10
println("Subharmonic Floquet σ   = ", round(ex6_fl.growth_rate; digits = 6), " s⁻¹")
println("Critical electric field = ", round(ex6_Ec; digits = 6), " V/m")
println("EHD energy drift        = ", round(ex6_dE; sigdigits = 3))

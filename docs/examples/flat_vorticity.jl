# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

ex2_p = ConformalEuler(length = 2π, points = 64, depth = 1.0, gravity = 1.0,
                       tension = 0.05, vorticity = 0.5, regime_check = :warn)
ex2_ω_plus = dispersion_frequency(ex2_p, 1.0; direction = 1)
ex2_ω_minus = dispersion_frequency(ex2_p, 1.0; direction = -1)
ex2_u = conformal_state(ex2_p, x -> 0.05 * cos(x) + 0.01 * sin(2x),
                        x -> 0.04 * sin(x); mean_level = 0.0)
ex2_q0 = conserved_quantities(ex2_p, ex2_u)
evolve!(ex2_u, ex2_p, 2.0; rtol = 1e-11)
ex2_q1 = conserved_quantities(ex2_p, ex2_u)
ex2_dE = abs(ex2_q1.energy - ex2_q0.energy) / abs(ex2_q0.energy)
@assert ex2_ω_plus < abs(ex2_ω_minus) && ex2_dE < 1e-10
println("Rightward frequency ω+ = ", round(ex2_ω_plus; digits = 6), " rad/s")
println("Leftward frequency  ω- = ", round(ex2_ω_minus; digits = 6), " rad/s")
println("Rotational energy drift= ", round(ex2_dE; sigdigits = 3))

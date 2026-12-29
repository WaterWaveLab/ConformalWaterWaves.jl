# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

ex4_b(x) = 1.0 - 0.25 * exp(-2 * sin((x - π) / 2)^2)
ex4_bx(x) = 0.25 * exp(-2 * sin((x - π) / 2)^2) * sin(x - π)
ex4_p = VariableBedConformalEuler(ex4_b; bed_x = ex4_bx, length = 2π,
    points = 64, depth = 1.0, gravity = 1.0, regime_check = :warn)
ex4_u = conformal_state(ex4_p, x -> 0.04 * cos(x), 0.0;
    space = :graph, mean_level = 0.0)
ex4_q0 = conserved_quantities(ex4_p, ex4_u)
evolve!(ex4_u, ex4_p, 2.0; rtol = 1e-10)
ex4_q1 = conserved_quantities(ex4_p, ex4_u)
ex4_dE = abs(ex4_q1.energy - ex4_q0.energy) / abs(ex4_q0.energy)
ex4_D = diagnostics(ex4_p, ex4_u).strip_depth
@assert ex4_dE < 1e-9
println("Static mound energy drift = ", round(ex4_dE; sigdigits = 3))
println("Conformal strip depth D   = ", round(ex4_D; digits = 6))

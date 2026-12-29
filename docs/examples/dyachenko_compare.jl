# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves
using LinearAlgebra: norm

ex5_ps = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0)
ex5_pr = DyachenkoConformalEuler(length = 2π, points = 128, gravity = 1.0)
ex5_us, ex5_c, _ = stokes_wave(ex5_ps; steepness = 0.22)
ex5_ur = conformal_state(ex5_pr, ex5_us)
evolve!(ex5_us, ex5_ps, 2π / ex5_c; rtol = 1e-11)
evolve!(ex5_ur, ex5_pr, 2π / ex5_c; rtol = 1e-11)
ex5_back = conformal_state(ex5_ps, ex5_pr, ex5_ur)
ex5_diff = norm(ex5_back.y - ex5_us.y) / norm(ex5_us.y)
@assert ex5_diff < 1e-9
println("Relative (y, φ) vs (R, V) y-diff = ", round(ex5_diff; sigdigits = 3))

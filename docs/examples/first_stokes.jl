# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

ex1_p = ConformalEuler(length = 2π, points = 128, depth = Inf,
    gravity = 1.0, project_invariants = true)
ex1_u, ex1_c, ex1_info = stokes_wave(ex1_p; steepness = 0.25)
ex1_u0 = (y = copy(ex1_u.y), φ = copy(ex1_u.φ))
ex1_q0 = conserved_quantities(ex1_p, ex1_u)
evolve!(ex1_u, ex1_p, 20 * (2π / ex1_c); rtol = 1e-12)
ex1_q1 = conserved_quantities(ex1_p, ex1_u)
ex1_e_err = abs(ex1_q1.energy - ex1_q0.energy) / abs(ex1_q0.energy)
ex1_y_err = maximum(abs,
    surface_elevation(ex1_p, ex1_u) .- surface_elevation(ex1_p, ex1_u0))
@assert ex1_info.residual < 1e-13 && ex1_e_err < 1e-10 && ex1_y_err < 1e-8
println("Phase speed c             = ", round(ex1_c; digits = 8))
println("20-period energy drift    = ", round(ex1_e_err; sigdigits = 3))
println("20-period elevation error = ", round(ex1_y_err; sigdigits = 3))

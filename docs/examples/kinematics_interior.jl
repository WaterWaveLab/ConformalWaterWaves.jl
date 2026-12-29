# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

ex7_p = ConformalEuler(length = 2π, points = 128, depth = 1.2,
    gravity = 9.81, density = 1000.0)
ex7_u, ex7_c, _ = stokes_wave(ex7_p; steepness = 0.16)
ex7_xs, ex7_ys = surface_nodes(ex7_p, ex7_u)
ex7_k = only(subsurface_kinematics(ex7_p, ex7_u, [(ex7_xs[1], -0.6)]))
_, _, ex7_ptot = bed_pressure(ex7_p, ex7_u)
@assert isfinite(ex7_k.total_pressure) && ex7_ptot[1] > ex7_k.total_pressure > 0
println("Mid-depth speed u      = ", round(ex7_k.velocity[1]; digits = 6), " m/s")
println("Mid-depth pressure     = ", round(ex7_k.total_pressure; digits = 2), " Pa")
println("Peak seabed pressure   = ", round(maximum(ex7_ptot); digits = 2), " Pa")

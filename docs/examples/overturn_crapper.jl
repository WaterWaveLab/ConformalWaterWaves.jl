# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves
using WaterWaveBase: OverturningSurfaceError, PeriodicBoxDomain

ex3_dom = PeriodicBoxDomain(2π, 256; depth = Inf,
    gravity = 1e-30, density = 1.0)
ex3_p = ConformalEuler(ex3_dom; tension = 1.0, regime_check = :warn)
ex3_u, ex3_c, ex3_info = crapper_wave(ex3_p; parameter = 0.43)
ex3_x, ex3_y = surface_nodes(ex3_p, ex3_u)
ex3_caught = try
    surface_elevation(ex3_p, ex3_u)
    false
catch err
    err isa OverturningSurfaceError
end
@assert ex3_info.overturning && ex3_info.min_x_alpha < 0
@assert ex3_caught && length(ex3_x) == 256
println("Steepness H_w / λ   = ", round(ex3_info.steepness; digits = 6))
println("Minimum stretch x_α = ", round(ex3_info.min_x_alpha; digits = 6))
println("Wave speed c        = ", round(ex3_c; digits = 6))
println("Graph error caught  = ", ex3_caught)

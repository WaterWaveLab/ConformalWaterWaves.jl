# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves
using WaveTimeSteppers: Relaxation, LawsonDP54

ex9_p = ConformalEuler(length = 2π, points = 64, depth = 1.0, gravity = 1.0)
ex9_u, _, _ = stokes_wave(ex9_p; steepness = 0.14)
ex9_e0 = energy(ex9_p, ex9_u)
evolve!(ex9_u, ex9_p, 2.0; step = 0.05, method = Relaxation(LawsonDP54()))
ex9_drift = abs(energy(ex9_p, ex9_u) - ex9_e0) / abs(ex9_e0)
@assert ex9_drift < 1e-13
println("Relaxation energy drift = ", round(ex9_drift; sigdigits = 3))

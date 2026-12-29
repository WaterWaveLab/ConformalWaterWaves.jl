# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves

ex8_p = ConformalEuler(length = 2π, points = 24, depth = 1.0, gravity = 1.0,
                       tension = 0.05, regime_check = :off)
ex8_u = conformal_state(ex8_p, x -> 0.04 * cos(x) + 0.01 * sin(2x),
                        x -> 0.03 * sin(x) - 0.008 * cos(2x); mean_level = 0.0)
ex8_nk = length(ex8_p.k)
ex8_v = (y = ComplexF64[j == 1 ? 0.01 : 0.02 / j^2 for j in 1:ex8_nk],
         φ = ComplexF64[j == 1 ? 0.0 : -0.015im / j^2 for j in 1:ex8_nk])
ex8_w = (y = ComplexF64[j == 1 ? -0.02 : (0.01 + 0.015im) / j^2 for j in 1:ex8_nk],
         φ = ComplexF64[j == 1 ? 0.0 : (0.012 - 0.01im) / j^2 for j in 1:ex8_nk])
ex8_in(a, b) = real(a.y[1]) * real(b.y[1]) +
    2 * sum(real(conj(a.y[j]) * b.y[j] + conj(a.φ[j]) * b.φ[j])
            for j in 2:length(a.y))
ex8_err = abs(ex8_in(jacobian_action(ex8_p, ex8_u, ex8_v), ex8_w) -
              ex8_in(ex8_v, adjoint_action(ex8_p, ex8_u, ex8_w)))
@assert ex8_err < 1e-13
println("Parseval adjoint residual = ", round(ex8_err; sigdigits = 3))

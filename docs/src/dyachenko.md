<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Dyachenko variables

Evolve exact deep-water gravity waves in the polynomial analytic variables ``R = 1/Z_{\alpha}`` and ``V = i F_{\alpha}/Z_{\alpha}`` using [`DyachenkoConformalEuler`](@ref).

Introduced in [Zakharov2002](@cite), pp. 285 to 287, and analyzed in [Dyachenko2015](@cite) and [Lushnikov2017](@cite), the `(R, V)` system eliminates all divisions by the surface Jacobian ``J = x_{\alpha}^2 + y_{\alpha}^2``, leaving purely quadratic and cubic products projected onto nonpositive Fourier modes by the Szegő operator ``P^{-}``. Because ``R`` and ``V`` are analytic in the lower half-plane, their conversion to and from deep-water `(y, φ)` states is triangular and exact up to the retained bandwidth; see [sec-dyachenko-faraday](@manual) and [app-errata](@manual) for the restored factor of two in ``U = 2 P^{-}(\mathrm{Re}(V\overline{R}))``.

## Bidirectional conversion and steep-wave equivalence

Use [`conformal_state`](@ref) to convert any deep-water `SurfaceState` into an `AnalyticState = (R = ..., V = ...)` and back. Because `(R, V)` eliminates the vertical translation origin from `y`, pass the target displaced area in `m²` via `excess_volume_target` when reconstructing non-zero mean elevations. Both [`ConformalEuler`](@ref) and [`DyachenkoConformalEuler`](@ref) evolve the exact same physical deep-water Euler equations, agreeing on the steep five-second packet below to ``2.8 \times 10^{-10}`` in elevation norm while conserving energy to ``10^{-15}``.

[dyachenko_compare](@example)

[Left, relative elevation-mode difference and energy drift between deep ConformalEuler and DyachenkoConformalEuler on a focusing wave; right, linear Faraday Mathieu stability tongues in the forcing plane.](@drawing:dyachenko_faraday)

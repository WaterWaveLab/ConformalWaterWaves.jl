<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 4: Subsurface fields, differentiable operators, and precision

Reconstruct interior fluid velocities and seabed pressures beneath steep waves, verify equivalence with the polynomial Dyachenko `(R, V)` equations, verify exact matrix-free tangents, Parseval adjoints, and Taylor jets, and compare single and double floating-point accuracy.

This fourth tutorial brings together interior conformal inversion ([sec-kinematics](@manual)), polynomial deep-water evolution ([sec-dyachenko-faraday](@manual)), and exact differentiable operators ([sec-operators](@manual)). Run all five parts in order in a fresh Julia session, or run `make tutorials`.

## Verify linear seabed pressure attenuation

Beneath a small-amplitude periodic wave of wavenumber ``k`` in water of depth ``d``, linear potential theory predicts dynamic seabed pressure attenuation by the exact factor ``1 / \cosh(k d)``. Sampling [`bed_pressure`](@ref) on [`bed_nodes`](@ref) reproduces this formula directly from the conformal Bernoulli pressure solver, which extends seamlessly to steep nonlinear waves as in [Clamond2013a](@cite).

[tut_precision_operators-1](@example)

[At 2 rad/m the peak dynamic pressure at the bed is about 27 percent of the hydrostatic amplitude. The right panel shows this ratio for seven waves of equal amplitude. The small difference at 7 rad/m is visible because the linear signal is so weak.](@drawing:bed_filter)

## Cross-check subsurface gradients and Dyachenko evolution

Construct a steep deep-water Stokes wave (`steepness = 0.20`), inspect [`surface_velocity_gradients`](@ref) to confirm exact incompressibility ``u_x + v_y = 0`` and irrotationality ``v_x - u_y = 0``, and convert the state into polynomial `(R, V)` variables with [`DyachenkoConformalEuler`](@ref) following [Zakharov2002](@cite), pp. 285 to 287. Advancing both independent formulations for one full period confirms agreement to better than nine digits.

[tut_precision_operators-2](@example)

See [the subsurface kinematics and seabed pressure figure](kinematics.md#fig-subsurface) for the reconstructed orbital velocity vectors, interior dynamic pressure contours, and nonlinear seabed pressure curve.

## Trigger exterior-domain and spectral-tail guardrails

Two silent pitfalls threaten interior inversion and coarse spectral grids. Querying [`subsurface_velocity`](@ref) at a point above the free surface must never extrapolate harmonic series outside the fluid strip; the certified interior membership classifier raises `DomainError` immediately. Likewise, exciting high wavenumbers near the truncation limit triggers `RegimeValidityError` under `regime_check = :strict` before aliasing contaminates the run.

[tut_precision_operators-3](@example)

Move the query 0.1 m below the first surface node. The call `subsurface_velocity(po_p_deep, po_u_st, [(po_xs[1], po_ys[1] - 0.1)])` gives a horizontal velocity near 0.223 m/s and a vertical velocity near zero. For the separate test of mode fourteen, repeat the construction with `points = 64`. The initial mode then lies below the upper third of the spectrum.

## Verify exact tangents, discrete Parseval adjoints, and Taylor jets

For sensitivity analysis, continuation, and optimization, [`jacobian_action`](@ref), [`adjoint_action`](@ref), and [`taylor_jet`](@ref) differentiate the exact nonlinear conformal residual without forming dense matrices, following [Beyn2014a](@cite) and [Griewank2003](@cite). Under the exact Parseval inner product on the retained half-spectrum (weight one on the mean mode, weight two on positive modes), the adjoint identity holds to machine precision, the directional derivative matches centered finite differences, and the third-order Taylor jet matches the nonlinear residual to ``O(s^4)``; see [sec-operators](@manual) for the complete derivation.

[tut_precision_operators-4](@example)

Repeat the centred difference with the same direction and 24 points in `Float32` and `Float64`. The example reports the larger of the absolute errors in elevation and potential. For the figures, divide each elevation mode error by the Euclidean norm of the full elevation tangent. The relative tangent error is the square root of the sum of these squared ratios.

[The perturbation shrinks from left to right. Roundoff overtakes the error of the centred difference earlier in single precision. At the final single-precision point the two elevation residuals round to the same value and the difference quotient vanishes.](@drawing:tangent_window)

[The curves nearly coincide at the largest step. At the tutorial step of one millionth, the single-precision errors have grown across the spectrum while the double-precision errors remain small.](@animation:tangent_modes)

See [the four-precision and temporal-order figure](operators.md#fig-precision_operators) for the full precision ladder from `Float32` to `BigFloat` and the fourth-, fifth-, and eighth-order convergence curves.

## Compare Float32 and Float64 on an exact Stokes trajectory

Finally, solve the same exact Stokes propagation in `Float32` and `Float64` using the identical problem constructor with typed `PeriodicBoxDomain`. Loading `DoubleFloats` and `GenericFFT` extends the exact same code to `Double64` and `BigFloat` without modifying a single solver line. Before using the results for optimization, check incompressibility and irrotationality on surface gradients, respect the interior domain bounds of conformal inversion, pair `adjoint_action` with the exact half-spectrum Parseval inner product, confirm temporal and spatial convergence before loosening tolerances, and escalate precision whenever roundoff approaches the target residual.

[tut_precision_operators-5](@example)

The propagation test changes the relative time integration tolerance along with the precision. The preceding derivative check isolates the effect of arithmetic precision at fixed perturbation size.

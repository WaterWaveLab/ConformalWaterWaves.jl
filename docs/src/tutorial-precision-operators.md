<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 4: Subsurface fields, differentiable operators, and precision

Reconstruct interior fluid velocities and seabed pressures beneath steep waves, verify equivalence with the polynomial Dyachenko `(R, V)` equations, verify exact matrix-free tangents, Parseval adjoints, and Taylor jets, and compare single and double floating-point accuracy.

This fourth tutorial brings together interior conformal inversion ([sec-kinematics](@manual)), polynomial deep-water evolution ([sec-dyachenko-faraday](@manual)), and exact differentiable operators ([sec-operators](@manual)). Run all five parts in order in a fresh Julia session, or run `make tutorials`.

## Verify linear seabed pressure attenuation

Beneath a small-amplitude periodic wave of wavenumber ``k`` in water of depth ``d``, linear potential theory predicts dynamic seabed pressure attenuation by the exact factor ``1 / \cosh(k d)``. Sampling [`bed_pressure`](@ref) on [`bed_nodes`](@ref) reproduces this formula directly from the conformal Bernoulli pressure solver, which extends seamlessly to steep nonlinear waves as in [Clamond2013a](@cite).

[tut_precision_operators-1](@example)

## Cross-check subsurface gradients and Dyachenko evolution

Construct a steep deep-water Stokes wave (`steepness = 0.20`), inspect [`surface_velocity_gradients`](@ref) to confirm exact incompressibility ``u_x + v_y = 0`` and irrotationality ``v_x - u_y = 0``, and convert the state into polynomial `(R, V)` variables with [`DyachenkoConformalEuler`](@ref) following [Zakharov2002](@cite), pp. 285 to 287. Advancing both independent formulations for one full period confirms agreement to better than nine digits.

[tut_precision_operators-2](@example)

See [the subsurface kinematics and seabed pressure figure](kinematics.md#fig-subsurface) for the reconstructed orbital velocity vectors, interior dynamic pressure contours, and nonlinear seabed pressure curve.

## Trigger exterior-domain and spectral-tail guardrails

Two silent pitfalls threaten interior inversion and coarse spectral grids. Querying [`subsurface_velocity`](@ref) at a point above the free surface must never extrapolate harmonic series outside the fluid strip; the certified interior membership classifier raises `DomainError` immediately. Likewise, exciting high wavenumbers near the truncation limit triggers `RegimeValidityError` under `regime_check = :strict` before aliasing contaminates the run.

[tut_precision_operators-3](@example)

## Verify exact tangents, discrete Parseval adjoints, and Taylor jets

For sensitivity analysis, continuation, and optimization, [`jacobian_action`](@ref), [`adjoint_action`](@ref), and [`taylor_jet`](@ref) differentiate the exact nonlinear conformal residual without forming dense matrices, following [Beyn2014a](@cite) and [Griewank2003](@cite). Under the exact Parseval inner product on the retained half-spectrum (weight one on the mean mode, weight two on positive modes), the adjoint identity holds to machine precision, the directional derivative matches centered finite differences, and the third-order Taylor jet matches the nonlinear residual to ``O(s^4)``; see [sec-operators](@manual) for the complete derivation.

[tut_precision_operators-4](@example)

See [the four-precision and temporal-order figure](operators.md#fig-precision_operators) for the full precision ladder from `Float32` to `BigFloat` and the fourth-, fifth-, and eighth-order convergence curves.

## Compare Float32 and Float64 on an exact Stokes trajectory

Finally, solve the same exact Stokes propagation in `Float32` and `Float64` using the identical problem constructor with typed `PeriodicBoxDomain`. Loading `DoubleFloats` and `GenericFFT` extends the exact same code to `Double64` and `BigFloat` without modifying a single solver line. Before deploying an optimization or multi-precision workflow, verify five habits: check incompressibility and irrotationality on surface gradients, respect the interior domain bounds of conformal inversion, pair `adjoint_action` with the exact half-spectrum Parseval inner product, confirm temporal and spatial convergence before loosening tolerances, and escalate precision whenever roundoff approaches the target residual.

[tut_precision_operators-5](@example)

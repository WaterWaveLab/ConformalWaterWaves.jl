<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Unexpected results

Diagnose common geometric, spectral, and precision pitfalls before adjusting solver tolerances or increasing resolution.

## `OverturningSurfaceError` from `surface_elevation` or `probe_values`

Whenever the horizontal stretch touches or crosses zero (`min(x_α) ⩽ 0`), the surface reaches a vertical tangent or folds past it so no smoothly invertible single-valued graph ``y = \eta(x)`` exists. Both [`surface_elevation`](@ref) and [`probe_values`](@ref) run a continuous positivity check on ``x_{\alpha}`` and throw `OverturningSurfaceError`. Switch to [`surface_nodes`](@ref), [`surface_velocity`](@ref), [`normal_velocity`](@ref), or [`subsurface_kinematics`](@ref), all of which work natively on multi-valued parametric curves.

## `RegimeValidityError` from `conformal_state` or `evolve!`

Under the default `regime_check = :strict`, the solver stops whenever the free surface approaches seabed contact, the conformal Jacobian stretch ratio collapses, the upper-third Fourier spectral tail exceeds one per cent of modal power, or a linear (`nonlinear = false`) run exceeds ten per cent steepness. Inspect [`diagnostics`](@ref) to identify which indicator triggered, raise `points` or `K_bed`, switch `nonlinear = true`, or pass `regime_check = :warn` for exploratory tests on valid geometry.

## `DomainError` from `subsurface_velocity` or `subsurface_kinematics`

Interior conformal inversion classifies every query point ``(X, Y)`` against the exact periodic free surface and seabed (including overhanging bulbs and air pockets beneath capillary lips). Any point outside the fluid layer throws `DomainError`. Check the local surface bounds with [`surface_nodes`](@ref) and seabed bounds with [`bed_nodes`](@ref).

## Boundary solver failure on extreme bathymetry or electric fields

If `VariableBedConformalEuler` or `ElectrohydrodynamicConformalEuler` reports that the implicit bed or conformal-welding solver did not reach tolerance, inspect `diagnostics(p, u).bed_stats` or `weld_stats`. Steep bottom topography requires raising `K_bed`, `points`, or `padding` and supplying analytic `bed_x` (and `bed_t` when `moving = true`); electrohydrodynamic runs near or above [`critical_electric_field`](@ref) require raising `points` or operating below the linear instability threshold.

## Extended precision requires GenericFFT

Constructing solvers in `Double64` or `BigFloat` requires loading `GenericFFT` (and `DoubleFloats` for `Double64`) before building the problem, because `FFTW` handles `Float32` and `Float64` exclusively. See [sec-operators](@manual) for four-precision setup and timing advice.

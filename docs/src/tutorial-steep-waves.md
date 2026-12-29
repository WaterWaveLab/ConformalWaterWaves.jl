<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 1: Steep waves, Stokes theory, and overturning troughs

Decide when linear Airy theory breaks down, measure the exact nonlinear speed and energy conservation of steep Stokes waves, and follow a multi-valued overhanging capillary wave past the vertical-tangency barrier without dividing by the surface slope.

This first tutorial uses only `ConformalWaterWaves` and `WaterWaveBase` (importing `OverturningSurfaceError`) with zero extra dependencies. Run all five parts in order inside a fresh Julia session, or execute the full script standalone with `make tutorials`. Every mathematical claim links directly to its proving section in the manual.

## Verify the linear gravity baseline

Begin with a gentle periodic wave of amplitude ``10^{-4}\,\mathrm{m}`` on deep water with gravity ``g = 9.81\,\mathrm{m}/\mathrm{s}^2`` and density ``\rho = 1000\,\mathrm{kg}/\mathrm{m}^3``. Linear water-wave theory, formulated in [Airy1845](@cite) and summarized in [Whitham1974](@cite), p. 403, predicts the angular frequency ``\omega = \sqrt{g k}`` and exact quadratic mechanical energy. Checking [`airy_wave`](@ref) and [`conserved_quantities`](@ref) against this hand prediction establishes the coordinate and unit conventions proved in [sec-first](@manual).

[tut_steep_waves-1](@example)

## Confront Airy and Stokes speeds on a steep wave

Raise the steepness to ``k H_w / 2 = 0.25`` in unit-gravity deep water and compute the exact steady periodic gravity wave with [`stokes_wave`](@ref), using the conformal Petviashvili algorithm of [Clamond2018b](@cite), pp. 500 to 504 (with the corrected trough argument ``\pi/k`` documented in [app-errata](@manual)). Linear theory predicts unit speed and third-order perturbation theory of [Stokes1847](@cite) predicts ``1 + (k H_w / 2)^2 / 2 = 1.03125``. The computed wave travels faster still. After ten periods the maximum elevation error is below `10⁻⁸` m and the relative energy drift is below `10⁻¹⁰`.

[tut_steep_waves-2](@example)

[At steepness 0.25 the Stokes wave has a sharper crest than a sinusoid of the same height and wavelength. The speed deficit is the computed speed minus each prediction. Even the third-order estimate falls short by about 0.00050 m/s.](@drawing:steep_speed)

See [the steady-wave conservation figure](flat-euler.md#fig-stokes_solitary) for the multi-period Hamiltonian and momentum error traces of this steep wave alongside the exact solitary-wave profile.

## Trigger the overturning barrier on a Crapper wave

Pure deep-water capillary waves admit the exact closed-form family of [Crapper1957](@cite), pp. 534 to 539, built by [`crapper_wave`](@ref). Once the amplitude parameter exceeds ``A = \sqrt{2} - 1 \approx 0.41421`` (steepness ``H_w / \lambda = 2/\pi \approx 0.63662``), the horizontal stretch ``x_{\alpha}`` becomes negative on part of the profile and the trough pinches inward and overhangs. Choosing ``A = 0.43`` produces a smooth multi-valued wave where calling [`surface_elevation`](@ref) raises `OverturningSurfaceError` because no single-valued graph ``y = \eta(x)`` exists; see [sec-overturning](@manual) for the certified single-valuedness test and the corrected maximum-amplitude stationarity proof.

[tut_steep_waves-3](@example)

[The horizontal scale is enlarged to show the folds of the Crapper trough. On each dashed segment the horizontal position decreases as the conformal label increases. A vertical line through a fold meets the surface three times.](@drawing:trough_fold)

## Recover with parametric nodes and evolve the overhang

Switch from graph elevation to the native `ParametricSurface` observer [`surface_nodes`](@ref), which returns the ordered curve ``(x(\alpha), y(\alpha))`` across the overhanging bulb with no division by ``x_{\alpha}``. Advancing the overhanging wave for one full period confirms that [`ConformalEuler`](@ref) preserves both the parametric curve and the capillary Hamiltonian energy cleanly through the multi-valued regime.

[tut_steep_waves-4](@example)

[The trough moves to the right at 0.8294 m/s. The dashed segments travel with it and mark negative horizontal stretch. The two axes now have the same scale.](@animation:capillary_passage)

## Verify a finite-depth steep wave before production runs

Close with a steep finite-depth gravity wave in water of depth ``d = 0.6\,\mathrm{m}``. Running [`diagnostics`](@ref) verifies all four production criteria together: every length is in metres and every time in seconds, the instantaneous conformal strip depth ``D = d + \langle y\rangle`` and physical bed clearance stay strictly positive, the certified single-valuedness flag confirms whether graph sampling is safe, and the upper-third spectral tail ratio stays near machine precision.

[tut_steep_waves-5](@example)

The strip depth is the vertical distance between the edges of the unmapped strip. The minimum clearance measures the smallest sampled vertical gap between the physical surface and the bed. Both must stay positive.

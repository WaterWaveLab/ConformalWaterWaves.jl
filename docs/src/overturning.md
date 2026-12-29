<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Overturning and steady waves

Follow strictly multi-valued overhanging capillary troughs past ``x_{\alpha} = 0`` up to self-contact using [`crapper_wave`](@ref) and certified parametric geometry, alongside exact Stokes waves, Babenko solitary waves, and Peregrine breathers.

Because [`ConformalEuler`](@ref) evolves ``(y(\alpha, t), \varphi(\alpha, t))`` as functions of the conformal label ``\alpha`` and reconstructs ``x(\alpha, t) = \alpha + C_D y``, the equations remain smooth and nonsingular even when the surface folds over itself and ``x_{\alpha}(\alpha, t) < 0``. Every model exposes `surface_representation(p) == ParametricSurface()`, separating parametric queries such as [`surface_nodes`](@ref) from single-valued graph queries such as [`surface_elevation`](@ref) and [`probe_values`](@ref).

## Crapper overturning threshold and self-contact proof

In pure deep-water capillary flow, the exact closed-form wave of [Crapper1957](@cite), pp. 534 to 539, first develops a vertical tangent at ``A = \sqrt{2} - 1`` (steepness ``H_w / \lambda = 2/\pi \approx 0.63662``) and traps an enclosed air bubble at the self-contact limit ``A_{\star} = `` [crapperContactA](@number) (``H_w / \lambda = `` [crapperContactSteepness](@number)). Because `PeriodicBoxDomain` requires a strictly positive gravity, pure capillary runs pass a negligible value such as `gravity = 1e-30` (so ``g / ((\sigma/\rho) k^2) = 10^{-30}``). As proved in [sec-overturning](@manual) and [app-errata](@manual), the stationarity condition of ``F(\theta) = 2\sin\theta/\theta - \cos\theta`` on p. 538 of [Crapper1957](@cite) attains a strict maximum (not a minimum as printed) at ``\theta_{\star} \approx 2.081576``.

[overturn_crapper](@example)

[Crapper capillary profiles from gentle waves across vertical tangency to self-contact, paired with the stationarity curve proving the contact maximum.](@drawing:crapper_overhang)

## Certified single-valuedness detection

Before interpolating onto a physical horizontal grid, [`surface_elevation`](@ref) and [`probe_values`](@ref) run a continuous certificate bounding the piecewise linear interpolation remainder of ``x_{\alpha}(\alpha)`` via its trigonometric second derivative ``\max\lvert x_{\alpha\alpha\alpha}\rvert``. Whenever ``x_{\alpha}`` touches or crosses zero anywhere between grid nodes, both calls raise `OverturningSurfaceError` and direct the caller to [`surface_nodes`](@ref).

<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Subsurface kinematics and pressure

Evaluate surface velocities, velocity gradients, curvature, Lagrangian particle accelerations, off-grid physical wave gauges, interior fluid velocities, dynamic pressures, and seabed pressures directly from the conformal map.

Because both the conformal coordinate map ``Z(w) = X + i Y`` and the complex velocity potential ``F(w) = \Phi + i \Psi`` are analytic inside the strip ``-D \leqslant \beta \leqslant 0``, interior evaluation reduces to a certified membership check, two-dimensional Newton inversion ``Z(\alpha, \beta) = X + i Y``, and direct evaluation of the strip transfer kernels without ever differentiating numerical grids; see [sec-kinematics](@manual) for the exact formulas and the sign correction to earlier velocity-field notes.

## Surface and interior reconstruction

Call [`surface_velocity`](@ref), [`surface_velocity_gradients`](@ref), [`surface_curvature`](@ref), and [`surface_acceleration`](@ref) for exact parametric surface kinematics, and [`subsurface_velocity`](@ref) or [`subsurface_kinematics`](@ref) at any interior or boundary physical point ``(X, Y)`` (including points on the seabed and points inside an overhanging capillary bulb, such as ``(0.12519, -2.85030)`` for the ``A = 0.43`` Crapper wave). Exterior queries strictly above the free surface or below the seabed raise `DomainError`. Dynamic pressure ``p_{\mathrm{dyn}}`` and total gauge pressure ``p_{\mathrm{total}} = p_{\mathrm{atm}} - \rho\chi/2 - \rho g_{\mathrm{eff}}(t) Y + p_{\mathrm{dyn}}`` (with `p_atm = 0` by default and ``\chi = 0`` outside `ElectrohydrodynamicConformalEuler`) assume inviscid irrotational flow without white noise, spectral dissipation, or vorticity. Call [`bed_nodes`](@ref) and [`bed_pressure`](@ref) to obtain seabed coordinates and dynamic plus hydrostatic bottom pressure following [Clamond2013a](@cite).

[kinematics_interior](@example)

[Subsurface velocity vectors, dynamic pressure contours, and seabed pressure comparison beneath a steep finite-depth wave.](@drawing:subsurface)

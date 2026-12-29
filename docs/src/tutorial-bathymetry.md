<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 2: Variable and moving bathymetry

Verify static seabed mapping without spurious phase drift, compare the mean and anchor horizontal gauges over a submerged mound, and confirm exact mechanical power closure over a deforming moving seafloor.

This second tutorial builds on [Tutorial 1](tutorial-steep-waves.md) and exercises [`VariableBedConformalEuler`](@ref) across flat, corrugated, and time-dependent seabeds. Run all five parts sequentially in a fresh Julia session, or execute the full script standalone with `make tutorials`. Every derivation and proof lives in [sec-bathymetry](@manual).

## Confirm exact flat-bed consistency inside the variable-bed solver

Before introducing topography, pass a constant depth ``b(x) \equiv d`` into [`VariableBedConformalEuler`](@ref) and evolve an exact finite-depth Stokes wave from [`stokes_wave`](@ref) for two full periods. Because the strip transport velocity incorporates the corrected mean shift of [Viotti2014](@cite), pp. 111 to 115, the wave returns to its initial shape with zero spurious frequency drift.

[tut_bathymetry-1](@example)

## Compare the mean and anchor gauges over a submerged mound

Place a smooth periodic mound ``b(x) = 1 - 0.25\exp(-2\sin^2((x - \pi)/2))`` beneath an initial standing wave and evolve two identical physical states under `gauge = :mean` and `gauge = :anchor`. While the conformal labels drift differently in the two gauges, sampling physical positions with [`probe_values`](@ref) confirms that the physical free surface is gauge-invariant and conserves both volume and mechanical energy; see [sec-bathymetry](@manual) for the implicit bed solver following [Ruban2004](@cite) and [Wilkening2023](@cite).

[tut_bathymetry-2](@example)

See [the shoaling and moving-bed power figure](bathymetry.md#fig-bathymetry) for the evolving free-surface snapshots over the mound and the time trace of mechanical energy change against integrated bottom-pressure work.

## Catch a missing time derivative on a moving seabed

When `moving = true`, the kinematic seabed boundary condition injects the conformal normal flux ``f = -b_t(x_b, t)\,x_{b,\alpha}`` into both the Dirichlet–Neumann operator and the strip transport velocity, following [Ruban2005](@cite), pp. 2 to 5. Attempting to build a moving-bed solver without supplying `bed_t(x, t)` at fixed horizontal position is rejected immediately with an `ArgumentError` rather than silently evolving with zero vertical bed velocity.

[tut_bathymetry-3](@example)

## Recover with exact moving-bed mechanical power closure

Supply `bed(x, t)` together with its analytic partial derivatives `bed_x`, `bed_t`, `bed_xt`, and `bed_tt` for a spatially varying seafloor uplift. Integrating the net bottom pressure work ``\int_0^L (p_b(X, t) - \rho g b(X, t))(-b_t(X, t))\,dX`` evaluated via [`bed_pressure`](@ref) matches the net change in surface-referenced Hamiltonian ``\Delta\mathcal{H}`` while keeping the total fluid volume strictly constant; see [thm-moving-power](@manual) for the full proof.

[tut_bathymetry-4](@example)

## Check the rigid vertical piston against the exact pressure law

Finish with an exact analytical moving-bed benchmark: a spatially uniform vertical piston ``b(x, t) = d_0 - a\sin(\omega t)`` translates the entire fluid layer rigidly with vertical acceleration ``-a\omega^2\sin(\omega t)``, yielding the exact uniform seabed pressure ``p_b(t) = \rho (g - a\omega^2\sin(\omega t)) d_0``. Before trusting a coastal shoaling or seafloor-uplift simulation, verify five items: positive depth ``b(x, t) > 0`` everywhere, analytic `bed_t` supplied whenever `moving = true`, sufficient bed bandwidth `K_bed` so the unprojected bed residual stays near machine precision, conserved volume on zero-mean deformations, and energy change matching integrated seabed pressure work.

[tut_bathymetry-5](@example)

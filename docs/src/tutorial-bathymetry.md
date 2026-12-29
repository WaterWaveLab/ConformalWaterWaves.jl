<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 2: Variable and moving bathymetry

Verify static seabed mapping without spurious phase drift, compare the mean and anchor horizontal gauges over a submerged mound, and confirm exact mechanical power closure over a deforming moving seafloor.

This second tutorial builds on [Tutorial 1](tutorial-steep-waves.md) and exercises [`VariableBedConformalEuler`](@ref) across flat, corrugated, and time-dependent seabeds. Run all five parts sequentially in a fresh Julia session, or execute the full script standalone with `make tutorials`. Every derivation and proof lives in [sec-bathymetry](@manual).

## Confirm exact flat-bed consistency inside the variable-bed solver

Before introducing topography, pass a constant depth ``b(x) \equiv d`` into [`VariableBedConformalEuler`](@ref) and evolve an exact finite-depth Stokes wave from [`stokes_wave`](@ref) for two full periods. Because the strip transport velocity incorporates the corrected mean shift of [Viotti2014](@cite), pp. 111 to 115, the maximum elevation error after two periods stays below `10⁻⁸` m.

[tut_bathymetry-1](@example)

## Compare the mean and anchor gauges over a submerged mound

Place a smooth periodic mound ``b(x) = 1 - 0.25\exp(-2\sin^2((x - \pi)/2))`` beneath an initial standing wave and evolve two identical physical states under `gauge = :mean` and `gauge = :anchor`. While the conformal labels drift differently in the two gauges, sampling physical positions with [`probe_values`](@ref) confirms that the physical free surface is gauge-invariant and conserves both volume and mechanical energy; see [sec-bathymetry](@manual) for the implicit bed solver following [Ruban2004](@cite) and [Wilkening2023](@cite).

The two gauges set the origin of the horizontal labels. The mean gauge sets the average horizontal displacement to zero. The anchor gauge places the periodic seam on the bed at horizontal position zero.

[tut_bathymetry-2](@example)

[The conformal map bends a uniform grid around the mound. Follow a grid line from a circle on the initial surface to a triangle on the bed. Both points have the same conformal label, even when their horizontal positions differ.](@drawing:mound_strip)

For a travelling wave, repeat the experiment with `bh_p_mean` and the same initial elevation. Replace the zero surface potential in `conformal_state` by `x -> 0.04 * sin(x) / sqrt(tanh(1.0))`. This launches a right-going wave in linear theory over a flat bed of unit depth. Here the wave evolves over the mound under the full nonlinear equations.

[The crest crosses the summit near 3.6 s. Arrows give the fluid velocity at fixed points. An arrow spanning 0.1 m along either axis represents 0.018 m/s.](@animation:mound_passage)

See [the shoaling and moving-bed power figure](bathymetry.md#fig-bathymetry) for the evolving free-surface snapshots over the mound and the time trace of mechanical energy change against integrated bottom-pressure work.

## Catch a missing time derivative on a moving seabed

When `moving = true`, the kinematic seabed boundary condition injects the conformal normal flux ``f = -b_t(x_b, t)\,x_{b,\alpha}`` into both the Dirichlet–Neumann operator and the strip transport velocity, following [Ruban2005](@cite), pp. 2 to 5. Attempting to build a moving-bed solver without supplying `bed_t(x, t)` at fixed horizontal position is rejected immediately with an `ArgumentError` rather than silently evolving with zero vertical bed velocity.

[tut_bathymetry-3](@example)

## Recover with exact moving-bed mechanical power closure

Supply `bed(x, t)` together with its analytic partial derivatives `bed_x`, `bed_t`, `bed_xt`, and `bed_tt` for a spatially varying seafloor uplift. Integrating the net bottom pressure work ``\int_0^L (p_b(X, t) - \rho g b(X, t))(-b_t(X, t))\,dX`` evaluated via [`bed_pressure`](@ref) matches the net change in surface-referenced Hamiltonian ``\Delta\mathcal{H}`` while keeping the total fluid volume strictly constant; see [thm-moving-power](@manual) for the full proof.

The bed elevation is the negative of the depth function. Multiply the dynamic pressure `pdyn` by the upward bed velocity `-bed_t(x, t)`. A positive product transfers energy to the water.

[tut_bathymetry-4](@example)

[The moving bed starts to extract energy near 0.71 s. At this instant the accumulated pressure work and the independently computed energy change both peak.](@drawing:bed_exchange)

## Check the rigid vertical piston against the exact pressure law

Finish with an exact analytical moving-bed benchmark: a spatially uniform vertical piston ``b(x, t) = d_0 - a\sin(\omega t)`` translates the entire fluid layer rigidly with vertical acceleration ``-a\omega^2\sin(\omega t)``, yielding the exact uniform seabed pressure ``p_b(t) = \rho (g - a\omega^2\sin(\omega t)) d_0``. Before trusting a coastal shoaling or seafloor-uplift simulation, verify five items: positive depth ``b(x, t) > 0`` everywhere, analytic `bed_t` supplied whenever `moving = true`, sufficient bed bandwidth `K_bed` so the unprojected bed residual stays near machine precision, conserved volume on zero-mean deformations, and energy change matching integrated seabed pressure work.

[tut_bathymetry-5](@example)

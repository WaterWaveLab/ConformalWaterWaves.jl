// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)

= Four guided tutorials <tutorials>

Each of the four tutorials has five examples. Start each tutorial in a fresh Julia session and run its examples in order, or use `make tutorials` to run all four scripts. Begin with a prediction you can check by hand. When a familiar approximation fails, look for a quantity that you can still measure reliably.

== Tutorial 1: Steep waves, Stokes theory, and overturning troughs <tut-steep>

This tutorial compares linear gravity theory (@Airy1845), exact periodic Stokes waves (@Clamond2018b), and overhanging pure capillary waves (@Crapper1957), showing where graph elevation throws `OverturningSurfaceError` and how `surface_nodes` evolves smoothly past the vertical tangent.

Start with a small-amplitude linear gravity wave on deep water and verify the dispersion frequency against the hand formula $sqrt(g k)$.

#example("tut_steep_waves-1")

Set gravity, density and wavenumber to one in SI units. The linear speed is now 1 m/s. Increase the steepness to $k H_w \/ 2 = 0.25$ and compare the computed speed with both predictions. Check energy conservation over ten periods.

#example("tut_steep_waves-2")

#drawing("steep_speed", placement:none, width:98%, caption:[At steepness 0.25 the Stokes wave has a sharper crest than a sinusoid of the same height and wavelength. The speed deficit is the computed speed minus each prediction. Even the third-order estimate falls short by about 0.00050 m/s.]) <fig-steep_speed>

For the capillary wave, use Crapper’s amplitude parameter $A = 0.43 > sqrt(2) - 1$. The reported steepness is now the ratio of height to wavelength. Where horizontal stretch $x_alpha$ is negative, the curve doubles back and `surface_elevation` raises `OverturningSurfaceError`.

#example("tut_steep_waves-3")

#drawing("trough_fold", placement:none, width:98%, caption:[The horizontal scale is enlarged to show the folds of the Crapper trough. On each dashed segment the horizontal position decreases as the conformal label increases. A vertical line through a fold meets the surface three times.]) <fig-trough_fold>

Follow the curve in label order with `surface_nodes`. After one full period, compare the energy and the positions of the nodes with their initial values.

#example("tut_steep_waves-4")

#animation("capillary_passage", placement:none, width:98%, caption:[The trough moves to the right at 0.8294 m/s. The dashed segments travel with it and mark negative horizontal stretch. The two axes now have the same scale. (Animated on the online tutorial page.)]) <fig-capillary_passage>

Finish with a steep finite-depth gravity wave ($d = 0.6$ m) and check all four production diagnostics (strip depth, bed clearance, single-valuedness, and upper-third spectral tail) together.

#example("tut_steep_waves-5")

The strip depth is the vertical distance between the edges of the unmapped strip. The minimum clearance measures the smallest sampled vertical gap between the physical surface and the bed. Both must stay positive.

== Tutorial 2: Variable and moving bathymetry <tut-bathymetry>

This tutorial tests flat-bed consistency inside `VariableBedConformalEuler`, verifies physical gauge invariance between `:mean` and `:anchor` over a submerged mound (@Viotti2014; @Wilkening2023), catches missing `bed_t` on moving beds, and closes the exact moving-bed mechanical power balance of @thm-moving-power alongside the exact vertical piston pressure law.

Verify first that a constant bed inside `VariableBedConformalEuler` reproduces the initial Stokes profile to within $10^(-8)$ m after two periods.

#example("tut_bathymetry-1")

Start a standing wave over the mound. Compare the elevations in the two gauges at the same physical probe positions and check the energy.

The two gauges set the origin of the horizontal labels. The mean gauge sets the average horizontal displacement to zero. The anchor gauge places the periodic seam on the bed at horizontal position zero.

#example("tut_bathymetry-2")

#drawing("mound_strip", placement:none, width:98%, caption:[The conformal map bends a uniform grid around the mound. Follow a grid line from a circle on the initial surface to a triangle on the bed. Both points have the same conformal label, even when their horizontal positions differ.]) <fig-mound_strip>

For a travelling wave, repeat the experiment with `bh_p_mean` and the same initial elevation. Replace the zero surface potential in `conformal_state` by `x -> 0.04 * sin(x) / sqrt(tanh(1.0))`. This launches a right-going wave in linear theory over a flat bed of unit depth. Here the wave evolves over the mound under the full nonlinear equations.

#animation("mound_passage", placement:none, width:98%, caption:[The crest crosses the summit near 3.6 s. Arrows give the fluid velocity at fixed points. An arrow spanning 0.1 m along either axis represents 0.018 m/s. (Animated on the online tutorial page.)]) <fig-mound_passage>

Confirm that declaring `moving = true` without supplying the partial time derivative `bed_t` is rejected immediately at construction time.

#example("tut_bathymetry-3")

Supply the full moving-bed derivatives for a periodic seabed uplift and close the exact volume conservation and mechanical power balance $Delta cal(H) = integral (p_b - rho g b)(-b_t) d X d t$ of @thm-moving-power using only the public functions.

The bed elevation is the negative of the depth function. Multiply the dynamic pressure `pdyn` by the upward bed velocity `-bed_t(x, t)`. A positive product transfers energy to the water.

#example("tut_bathymetry-4")

#drawing("bed_exchange", placement:none, width:98%, caption:[The moving bed starts to extract energy near 0.71 s. At this instant the accumulated pressure work and the independently computed energy change both peak.]) <fig-bed_exchange>

Close with a rigid vertical piston oscillating sinusoidally, checking the computed seabed total pressure against the exact accelerated hydrostatic formula $rho (g - a omega^2 sin(omega t)) d_0$.

#example("tut_bathymetry-5")

== Tutorial 3: Faraday forcing, electric fields, and dissipative balances <tut-forcing>

This tutorial confirms subharmonic Faraday amplification against exact Mathieu Floquet theory (@Benjamin1954a), detects supercritical electrohydrodynamic instability above `critical_electric_field` (@Taylor1965), checks nonlinear conformal-welding energy conservation (@Yang2020; @Gao2023a), and verifies volume-preserving spectral damping (@prop-damping-mean).

At resonance $omega_F = 2 omega_1$, compare the Faraday growth rate with $a_F omega_1 \/ (4 g_0)$. For the conducting liquid, use @eq-ehd-crit to predict $E_c = 1$ V/m.

#example("tut_forcing_fields-1")

#drawing("forcing_clock", placement:none, width:98%, caption:[The circles sample the elevation at the origin whenever the effective gravity reaches a maximum. The sign alternates. The surface completes four oscillations in eight forcing cycles.]) <fig-forcing_clock>

Start with a cosine of amplitude $10^(-7)$ m and zero potential. Advance through eighteen forcing cycles. Measure the logarithmic growth rate of the first mode between cycles ten and eighteen, at the same phase of the drive. Compare it with the prediction from `faraday_floquet`.

The second entries of `u.y` and `u.φ` store the first Fourier mode. In the linear limit, multiplying its potential by `tanh(ff_d)` gives the elevation rate for this unit wavenumber. Dividing by `ff_ω1` gives a length, so `hypot` can combine it with the elevation.

#example("tut_forcing_fields-2")

#animation("faraday_growth", placement:none, width:98%, caption:[The standing wave grows while its nodes stay nearly fixed. The circles mark the antinodes. Compare cycles seventeen and eighteen with the dashed profile from cycle ten to see the reversal and the gain in amplitude. (Animated on the online tutorial page.)]) <fig-faraday_growth>

Raise the electric parameter above the critical threshold $chi_c = 1.0$ and confirm that `dispersion_frequency` returns a complex unstable frequency on mode $k = 2$.

The electric parameter is the squared field strength times the permittivity divided by the density. Here the critical parameter is 1 m²/s² and the critical field is 1 V/m.

#example("tut_forcing_fields-3")

#drawing("electric_band", placement:none, width:98%, caption:[The critical field reaches its minimum of 1 V/m at 2 rad/m. At the stronger field the restoring term is negative in the shaded band. The integer modes two and three grow, while modes one and four are neutral.]) <fig-electric_band>

Return to a subcritical vertical electric field ($chi = 0.6$) and verify both the conformal welding residual and nonlinear conservation of energy and horizontal momentum.

The liquid and the dielectric each have their own conformal map. Welding pairs the labels that reach the same physical point on the interface.

#example("tut_forcing_fields-4")

Add high-wavenumber spectral dissipation (`nu_hi`, `k_hi`, `p_hi`) and verify both strict physical volume conservation (@prop-damping-mean) and exact closure of the energy dissipation budget via `damping_power`.

#example("tut_forcing_fields-5")

== Tutorial 4: Subsurface fields, differentiable operators, and precision <tut-operators>

This tutorial validates seabed pressure attenuation, surface velocity gradients, and `DyachenkoConformalEuler` equivalence (@Zakharov2002), triggers exterior-domain and spectral-tail guardrails, checks `jacobian_action`, `adjoint_action`, and `taylor_jet` (@prop-parseval-adjoint), and compares single and double floating-point accuracy.

Compare the dynamic seabed pressure of a small-amplitude finite-depth wave against the exact linear Airy attenuation factor $1 \/ cosh(k d)$.

#example("tut_precision_operators-1")

#drawing("bed_filter", placement:none, width:98%, caption:[At 2 rad/m the peak dynamic pressure at the bed is about 27 percent of the hydrostatic amplitude. The right panel shows this ratio for seven waves of equal amplitude. The small difference at 7 rad/m is visible because the linear signal is so weak.]) <fig-bed_filter>

Verify that surface velocity gradients on a steep deep-water wave are divergence-free and curl-free to machine precision, and confirm agreement between `ConformalEuler` and `DyachenkoConformalEuler`.

#example("tut_precision_operators-2")

Trigger both geometric and spectral guardrails: querying `subsurface_velocity` above the free surface raises `DomainError`, and an unresolved high-mode spectrum triggers `RegimeValidityError`.

#example("tut_precision_operators-3")

Move the query 0.1 m below the first surface node. The call `subsurface_velocity(po_p_deep, po_u_st, [(po_xs[1], po_ys[1] - 0.1)])` gives a horizontal velocity near 0.223 m/s and a vertical velocity near zero. For the separate test of mode fourteen, repeat the construction with `points = 64`. The initial mode then lies below the upper third of the spectrum.

Verify the Parseval adjoint identity $chevron.l J v, w chevron.r = chevron.l v, J^* w chevron.r$, finite-difference agreement of `jacobian_action`, and third-order accuracy of `taylor_jet`.

#example("tut_precision_operators-4")

Repeat the centred difference with the same direction and 24 points in `Float32` and `Float64`. The example reports the larger of the absolute errors in elevation and potential. For the figures, divide each elevation mode error by the Euclidean norm of the full elevation tangent. The relative tangent error is the square root of the sum of these squared ratios.

#drawing("tangent_window", placement:none, width:98%, caption:[The perturbation shrinks from left to right. Roundoff overtakes the error of the centred difference earlier in single precision. At the final single-precision point the two elevation residuals round to the same value and the difference quotient vanishes.]) <fig-tangent_window>

#animation("tangent_modes", placement:none, width:98%, caption:[The curves nearly coincide at the largest step. At the tutorial step of one millionth, the single-precision errors have grown across the spectrum while the double-precision errors remain small. (Animated on the online tutorial page.)]) <fig-tangent_modes>

Compare the propagation error of an identical deep-water Stokes wave integrated in `Float32` versus `Float64`.

#example("tut_precision_operators-5")

The propagation test changes the relative time integration tolerance along with the precision. The preceding derivative check isolates the effect of arithmetic precision at fixed perturbation size.

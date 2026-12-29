// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Four guided tutorials <tutorials>

Each tutorial below walks through one concrete scientific or numerical decision in five steps: a hand-checkable baseline, a quantitative confrontation revealing nonlinear physics, a controlled breakdown caught by the library, a principled recovery backed by assertions, and a boundary checklist for real records. Every block is synchronized with the online tutorial pages; execute the five acts of each tutorial sequentially in one fresh Julia session (or run all four full scripts via `make tutorials`).

== Tutorial 1: Steep waves, Stokes theory, and overturning troughs <tut-steep>

This tutorial compares linear gravity theory (@Airy1845), exact periodic Stokes waves (@Clamond2018b), and overhanging pure capillary waves (@Crapper1957), showing where graph elevation throws `OverturningSurfaceError` and how `surface_nodes` evolves smoothly past the vertical tangent.

Start with a small-amplitude linear gravity wave on deep water and verify the dispersion frequency against the hand formula $sqrt(g k)$.

#example("tut_steep_waves-1")

Increase the steepness to $k H_w \/ 2 = 0.25$ and observe the nonlinear phase-speed increase above both linear Airy theory and third-order Stokes theory, together with ten-period Hamiltonian conservation.

#example("tut_steep_waves-2")

Switch to a pure capillary Crapper wave at $A = 0.43 > sqrt(2) - 1$, where the overhanging trough causes single-valued graph sampling (`surface_elevation`) to raise `OverturningSurfaceError`.

#example("tut_steep_waves-3")

Recover with the parametric coordinate verbs (`surface_nodes`, `diagnostics`) and advance the overhanging wave for one full period while checking both energy and node-position preservation.

#example("tut_steep_waves-4")

Finish with a steep finite-depth gravity wave ($d = 0.6$ m) and check all four production diagnostics (strip depth, bed clearance, single-valuedness, and upper-third spectral tail) together.

#example("tut_steep_waves-5")

== Tutorial 2: Variable and moving bathymetry <tut-bathymetry>

This tutorial tests flat-bed consistency inside `VariableBedConformalEuler`, verifies physical gauge invariance between `:mean` and `:anchor` over a submerged mound (@Viotti2014; @Wilkening2023), catches missing `bed_t` on moving beds, and closes the exact moving-bed mechanical power balance of @thm-moving-power alongside the exact vertical piston pressure law.

Verify first that a constant bed inside `VariableBedConformalEuler` reproduces a flat-bed finite-depth Stokes wave with zero spurious phase drift.

#example("tut_bathymetry-1")

Place a smooth submerged mound beneath the wave and confirm that the `:mean` and `:anchor` gauges produce identical physical free-surface elevations at fixed Eulerian probes while conserving energy.

#example("tut_bathymetry-2")

Confirm that declaring `moving = true` without supplying the partial time derivative `bed_t` is rejected immediately at construction time.

#example("tut_bathymetry-3")

Supply the full moving-bed derivatives for a periodic seabed uplift and close the exact volume conservation and mechanical power balance $Delta cal(H) = integral (p_b - rho g b)(-b_t) d X d t$ of @thm-moving-power using only exported public verbs.

#example("tut_bathymetry-4")

Close with a rigid vertical piston oscillating sinusoidally, checking the computed seabed total pressure against the exact accelerated hydrostatic formula $rho (g - a omega^2 sin(omega t)) d_0$.

#example("tut_bathymetry-5")

== Tutorial 3: Faraday forcing, electric fields, and dissipative balances <tut-forcing>

This tutorial confirms subharmonic Faraday amplification against exact Mathieu Floquet theory (@Benjamin1954a), detects supercritical electrohydrodynamic instability above `critical_electric_field` (@Taylor1965), checks nonlinear conformal-welding energy conservation (@Yang2020; @Gao2023a), and verifies volume-preserving spectral damping (@prop-damping-mean).

Compute the linear Faraday Floquet exponent at the primary subharmonic resonance $omega_F = 2 omega_1$ alongside the analytical electrohydrodynamic critical field $E_c$.

#example("tut_forcing_fields-1")

Seed a tiny initial perturbation and verify that full nonlinear Faraday evolution amplifies at the linear Floquet exponential growth rate.

#example("tut_forcing_fields-2")

Raise the electric parameter above the critical threshold $chi_c = 1.0$ and confirm that `dispersion_frequency` returns a complex unstable frequency on mode $k = 2$.

#example("tut_forcing_fields-3")

Return to a subcritical vertical electric field ($chi = 0.6$) and verify both the conformal welding residual and nonlinear conservation of energy and horizontal momentum.

#example("tut_forcing_fields-4")

Add high-wavenumber spectral dissipation (`nu_hi`, `k_hi`, `p_hi`) and verify both strict physical volume conservation (@prop-damping-mean) and exact closure of the energy dissipation budget via `damping_power`.

#example("tut_forcing_fields-5")

== Tutorial 4: Subsurface fields, differentiable operators, and precision <tut-operators>

This tutorial validates seabed pressure attenuation, surface velocity gradients, and `DyachenkoConformalEuler` equivalence (@Zakharov2002), triggers exterior-domain and spectral-tail guardrails, checks `jacobian_action`, `adjoint_action`, and `taylor_jet` (@prop-parseval-adjoint), and compares single and double floating-point accuracy.

Compare the dynamic seabed pressure of a small-amplitude finite-depth wave against the exact linear Airy attenuation factor $1 \/ cosh(k d)$.

#example("tut_precision_operators-1")

Verify that surface velocity gradients on a steep deep-water wave are divergence-free and curl-free to machine precision, and confirm agreement between `ConformalEuler` and `DyachenkoConformalEuler`.

#example("tut_precision_operators-2")

Trigger both geometric and spectral guardrails: querying `subsurface_velocity` above the free surface raises `DomainError`, and an unresolved high-mode spectrum triggers `RegimeValidityError`.

#example("tut_precision_operators-3")

Verify the Parseval adjoint identity $chevron.l J v, w chevron.r = chevron.l v, J^* w chevron.r$, finite-difference agreement of `jacobian_action`, and third-order accuracy of `taylor_jet`.

#example("tut_precision_operators-4")

Compare the propagation error of an identical deep-water Stokes wave integrated in `Float32` versus `Float64`.

#example("tut_precision_operators-5")

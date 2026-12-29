<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Variable and moving bathymetry

Propagate exact nonlinear periodic waves over static submerged topography and time-dependent deforming seabeds using [`VariableBedConformalEuler`](@ref).

Following [Ruban2004](@cite), [Ruban2005](@cite), [Viotti2014](@cite), and [Wilkening2023](@cite), the physical fluid strip between ``Y = -b(X, t)`` and the free surface is mapped onto a uniform strip ``-D(t) \leqslant \beta \leqslant 0`` with instantaneous conformal depth ``D(t) = \langle y + h\rangle``, where ``h(\alpha, t) = b(x_b(\alpha, t), t)`` is solved implicitly at every stage by Anderson acceleration with damped Newton–GMRES fallback; see [sec-bathymetry](@manual) for the complete derivation and all five verified corrections to the equations of [Viotti2014](@cite).

## Static bathymetry and horizontal gauges

Choose `gauge = :mean` (fixing zero mean horizontal conformal shift) or `gauge = :anchor` (fixing the seam between the last and first conformal labels). Both gauges incorporate the exact mean tangential transport shift so flat-bed steady waves experience zero spurious frequency drift, and both produce identical physical elevations at physical gauges queried by [`probe_values`](@ref).

[bathymetry_shoaling](@example)

[Nonlinear shoaling over a smooth submerged mound and exact moving-bed mechanical power balance.](@drawing:bathymetry)

## Moving bathymetry and exact power balance

Set `moving = true` and supply `bed(x, t)` alongside its fixed-``x`` partial time derivative `bed_t(x, t)` (plus optional `bed_x`, `bed_xt`, and `bed_tt` for exact bed pressure and acceleration). The conformal bed normal flux ``f = -b_t x_{b,\alpha}`` drives both the Dirichlet–Neumann operator and the tangential map velocity, keeping total fluid volume conserved while satisfying the exact mechanical energy identity ``d\mathcal{H}/dt = \int_0^L (p_b - \rho g b)(-b_t)\,dX`` proved in [thm-moving-power](@manual).

## Notation for variable and moving beds

[bathymetry](@notation)

<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 3: Faraday forcing, electric fields, and dissipative balances

Measure parametric Faraday growth rates against exact Mathieu Floquet theory, locate the electrohydrodynamic instability threshold of a conducting liquid, verify conformal welding energy conservation, and close a nonlinear damped energy budget.

This third tutorial exercises [`FaradayConformalEuler`](@ref), [`ElectrohydrodynamicConformalEuler`](@ref), and volume-preserving spectral damping in [`ConformalEuler`](@ref). Run all five parts in order in a fresh Julia session, or run `make tutorials`. Every derivation and theorem lives in [sec-dyachenko-faraday](@manual) and [sec-ehd](@manual).

## Check subharmonic Faraday growth and the EHD critical field

In a vertically vibrated tank with effective gravity ``g_{\mathrm{eff}}(t) = g_0 + a_F\cos(\omega_F t)``, tuning the forcing frequency to twice the fundamental gravity frequency ``\omega_F = 2\omega_1`` excites the primary subharmonic Faraday tongue discovered in [Faraday1831](@cite) and formulated via the Mathieu equation in [Benjamin1954a](@cite), pp. 506 to 510 (with the corrected scaling ``p_m = 4\omega_m^2/\omega_F^2`` proved in [app-errata](@manual)). For small amplitude ``a_F``, the growth rate approaches ``a_F \omega_1 / (4 g_0)``, matching [`faraday_floquet`](@ref). On a conducting liquid beneath a vertical electric field, [`critical_electric_field`](@ref) returns the exact onset threshold ``E_c = \sqrt{2\sqrt{\rho g \sigma}/\epsilon_d}`` of [Taylor1965](@cite) and [Melcher1969](@cite).

[tut_forcing_fields-1](@example)

[The circles sample the elevation at the origin whenever the effective gravity reaches a maximum. The sign alternates. The surface completes four oscillations in eight forcing cycles.](@drawing:forcing_clock)

## Confirm nonlinear Faraday amplification against Floquet theory

Start [`FaradayConformalEuler`](@ref) with a cosine of amplitude `10⁻⁷` m and zero potential. Advance through eighteen forcing cycles. Measure the logarithmic growth rate of the first mode between cycles ten and eighteen, at the same phase of the drive. Compare it with the prediction from [`faraday_floquet`](@ref).

The second entries of `u.y` and `u.φ` store the first Fourier mode. In the linear limit, multiplying its potential by `tanh(ff_d)` gives the elevation rate for this unit wavenumber. Dividing by `ff_ω1` gives a length, so `hypot` can combine it with the elevation.

[tut_forcing_fields-2](@example)

[The standing wave grows while its nodes stay nearly fixed. The circles mark the antinodes. Compare cycles seventeen and eighteen with the dashed profile from cycle ten to see the reversal and the gain in amplitude.](@animation:faraday_growth)

See [the Dyachenko and Faraday tongues figure](dyachenko.md#fig-dyachenko_faraday) for the full Mathieu instability tongues in the forcing plane alongside the deep-water variable equivalence comparison.

## Cross the supercritical electric threshold

Raising the electric parameter to ``\chi = 1.25`` above the continuous critical value ``\chi_c = 2\sqrt{g\sigma/\rho} = 1.0`` drives the squared frequency of mode ``k = 2`` negative. Calling [`dispersion_frequency`](@ref) immediately reports a purely imaginary frequency signaling exponential electrohydrodynamic instability, warning that the flat interface cannot sustain linear oscillations at that field strength.

The electric parameter is the squared field strength times the permittivity divided by the density. Here the critical parameter is 1 m²/s² and the critical field is 1 V/m.

[tut_forcing_fields-3](@example)

[The critical field reaches its minimum of 1 V/m at 2 rad/m. At the stronger field the restoring term is negative in the shaded band. The integer modes two and three grow, while modes one and four are neutral.](@drawing:electric_band)

## Recover below threshold with preconditioned conformal welding

Returning to the subcritical regime ``\chi = 0.6 < \chi_c``, initialize a steep multi-harmonic wave on [`ElectrohydrodynamicConformalEuler`](@ref). At every stage the solver closes the upper-dielectric conformal welding map of [Yang2020](@cite), [Hunt2020](@cite), and [Gao2023a](@cite) (using the corrected strip and mean terms derived in [sec-ehd](@manual)) to machine precision, conserving momentum and the total electrohydrodynamic Hamiltonian to better than ten significant digits.

The liquid and the dielectric each have their own conformal map. Welding pairs the labels that reach the same physical point on the interface.

[tut_forcing_fields-4](@example)

See [the electrohydrodynamic dispersion and welding figure](faraday-ehd.md#fig-ehd_welding) for the frequency softening curves approaching the critical electric field and the subcritical nonlinear conservation traces.

## Close the volume-preserving dissipation budget

Finish with a nonlinear capillary–gravity wave carrying high-wavenumber spectral damping. Because [`ConformalEuler`](@ref) applies the exact nonlinear mean counter-drift derived in [sec-kinematics](@manual), the physical excess volume remains conserved to machine precision while the net energy drop equals the time integral of [`damping_power`](@ref). Before publishing a driven or dissipative experiment, check five diagnostics: exact Mathieu or EHD linear stability at the chosen parameters, welding residual below ``10^{-12}``, invariant conservation when forcing and damping are switched off, volume invariance under spectral damping, and closure of the integrated power budget.

[tut_forcing_fields-5](@example)

<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Faraday and electrohydrodynamic waves

Study parametrically driven standing waves in vertically vibrated tanks with [`FaradayConformalEuler`](@ref) and conducting fluids under strong vertical electric fields with [`ElectrohydrodynamicConformalEuler`](@ref).

Both extensions preserve the exact periodic conformal strip geometry while adding time-periodic effective gravity ``g_{\mathrm{eff}}(t)`` or nonlinear electrostatic Maxwell stress ``(\chi/2) Q^2 / J`` evaluated through exact conformal welding between the lower fluid strip and the upper dielectric half-plane. See [sec-dyachenko-faraday](@manual) and [sec-ehd](@manual) for full derivations and stability theorems.

## Faraday instability tongues and Floquet exponents

In the accelerating frame of a vertically oscillated tank, linear modes obey the damped Mathieu equation of [Benjamin1954a](@cite), pp. 506 to 510, with dimensionless parameters ``p_m = 4\omega_m^2/\omega_F^2`` and ``q_m = 2 a_F\lvert k_m\rvert\tanh(\lvert k_m\rvert d)/\omega_F^2`` (restoring the factor of four missing after Eq. (2.15) of [Benjamin1954a](@cite), as proved in [app-errata](@manual)). Calling [`faraday_floquet`](@ref) integrates the fundamental matrix numerically over one forcing period to return the monodromy matrix, Floquet multipliers, and exponential growth rate.

[faraday_ehd_demo](@example)

## Electrohydrodynamic conformal welding

Under an applied uniform vertical electric field ``E_{\infty}`` in an upper dielectric of permittivity ``\epsilon_d``, the electric parameter ``\chi = \epsilon_d E_{\infty}^2 / \rho`` softens linear capillary–gravity waves according to ``\omega_k^2 = (g\lvert k\rvert + (\sigma/\rho)\lvert k\rvert^3 - \chi k^2)\tanh(\lvert k\rvert d)`` until the flat interface loses linear stability at [`critical_electric_field`](@ref), matching [Taylor1965](@cite) and [Melcher1969](@cite). Nonlinearly, the upper-to-lower label shift ``r(s_u)`` is closed with an analytic inverse preconditioner applied in ``O(M\log M)`` work per iteration following [Yang2020](@cite), [Hunt2020](@cite), and [Gao2023a](@cite) (achieving initial welding residual [weldResidual](@number) on the subcritical benchmark, with the corrected strip operators and mean terms proved in [sec-ehd](@manual)).

[Electrohydrodynamic dispersion softening toward the critical electric field alongside nonlinear Hamiltonian conservation and welding residual traces.](@drawing:ehd_welding)

## Notation for external fields and analytic variables

[fields](@notation)

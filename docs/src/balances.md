<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Forced and stochastic balances

Drive conformal waves with deterministic surface pressure, modal high- and low-wavenumber dissipation, smooth exponential spectral filters, and stochastic white-noise forcing while closing exact volume and energy budgets.

In conformal coordinates, naive modal damping ``-\gamma_k y_k`` on the elevation modes alters the physical displaced area ``L\langle y x_{\alpha}\rangle`` nonlinearly. Both [`ConformalEuler`](@ref) and [`VariableBedConformalEuler`](@ref) restore exact physical volume conservation by adding the analytical mean counter-drift derived in [sec-kinematics](@manual), paired with [`damping_power`](@ref) and the diagnostic field `pressure_power` so every deterministic forced or damped simulation can check ``d\mathcal{H}/dt`` against external power input and dissipative loss. Exponential spectral filtering follows [Hou2007](@cite), p. 381, Eq. (5), and white-noise pressure forcing (whose stochastic energy injection enters in expectation through quadratic variation rather than deterministic `pressure_power`) obeys the linear statistics of [Gardiner2004](@cite).

## Energy relaxation, restarts, and stochastic ensembles

Pass `method = Relaxation(LawsonDP54())` following [Ketcheson2019](@cite) and [Ranocha2020](@cite) to project closed conservative trajectories onto the exact initial Hamiltonian manifold, or pass `stop_after = k` (an integer step count) to pause and resume via the returned `EvolutionRestart` handle for bitwise-continuous split integrations. Supply `sigma` and `k_force` (or a modal `noise` vector in ``\mathrm{Pa}\sqrt{\mathrm{s}}``) together with a fixed `step` to integrate white-noise pressure ensembles reproducibly.

[balances_demo](@example)

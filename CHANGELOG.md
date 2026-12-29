<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.1

- Add eight new static SVG illustrations (`steep_speed`, `trough_fold`, `mound_strip`, `bed_exchange`, `forcing_clock`, `electric_band`, `bed_filter`, and `tangent_window`) and four synchronized wave animations (`capillary_passage`, `mound_passage`, `faraday_growth`, and `tangent_modes`) as looping GIFs for the online documentation paired with three-panel static key-frame SVG montages in the Typst manual across all four tutorials (`tutorial-steep-waves`, `tutorial-bathymetry`, `tutorial-forcing-fields`, and `tutorial-precision-operators`).
- Align the Faraday seed amplitude and growth-cycle window in the forcing tutorial prose and a trough comment in `docs/examples/tut_steep_waves.jl` with the executed script.

## 0.1.0

Initial public release under `AGPL-3.0-only` (with an optional commercial licence through Eudaemonic Enterprises Inc.) of WaterWaveLab's one-dimensional time-dependent conformal-mapping exact Euler water-wave library, accompanied by a 68-page printable Typst technical manual, sixteen synchronized searchable web pages with plain-text copies, ten model catalogue entries, eight house-style figures, and four five-act assertion-checked tutorials, passing 6,989 checks across eleven verification groups on both Julia 1.10 and Julia 1.13.

- Implement `ConformalEuler` for deep and finite-depth flat-bed gravity, capillary–gravity, constant-vorticity, volume-preserving damped, exponentially filtered, deterministic pressure-forced, and stochastic white-noise forced water waves, with overflow-free strip operators, invariant tangent projection (`project_invariants`), certified single-valuedness detection (`OverturningSurfaceError`), and generic `Float32`, `Float64`, `Double64`, `BigFloat`, and `JLArrays` execution.
- Implement `VariableBedConformalEuler` for static and moving periodic bathymetry in both `:mean` and `:anchor` horizontal gauges via Anderson-accelerated and Newton–GMRES implicit seabed inversion, incorporating background currents, exact moving-bed mechanical power balance, and five verified corrections to earlier stationary-bed strip equations.
- Implement `DyachenkoConformalEuler` for polynomial deep-water `(R, V)` evolution without Jacobian divisions (restoring the omitted factor of two in the primitive complex transport velocity), `FaradayConformalEuler` paired with `faraday_floquet` (restoring the omitted factor of four in the canonical Mathieu scaling), and `ElectrohydrodynamicConformalEuler` paired with `critical_electric_field` and an `O(M log M)` analytically preconditioned conformal welding solver (correcting three finite-depth strip-operator and mean-mode slips).
- Provide generic-precision wave builders (`airy_wave`, `stokes_wave` with corrected conformal trough argument, `crapper_wave` up to self-contact with proved maximum-amplitude stationarity, `solitary_wave`, `peregrine_breather`, and `random_sea`) and certified forward interior kinematics (`surface_nodes`, `surface_velocity`, `surface_velocity_gradients`, `surface_acceleration`, `probe_values`, `subsurface_velocity`, `subsurface_kinematics`, and `bed_pressure`, including inside overhanging troughs).
- Implement full `WaterWaveBase` symmetries, matrix-free `residual`, `jacobian_action`, Parseval-consistent `adjoint_action`, and `taylor_jet` operators with forward truncated-Taylor differentiation of physical pressure callbacks and scaled finite-difference fallbacks, paired with four progressive five-act tutorials synchronized between the manual and online pages.

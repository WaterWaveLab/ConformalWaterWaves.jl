<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# ConformalWaterWaves.jl agent skill

Use this guide when calling or extending `ConformalWaterWaves.jl` without opening the PDF manual.

## Conventions and limits

- The vertical coordinate `y` points upwards from still water; a flat seabed sits at `y = −d`, a variable seabed sits at `y = −b(x, t)` with positive depth `b > 0`, and `depth = Inf` selects deep water.
- Surface states use a named tuple `(y = ..., φ = ...)` of normalized nonnegative Fourier coefficients (`fft(samples) / N`, dropping the unpaired Nyquist mode on even grids) over `cld(N, 2)` modes `k_j = (j − 1) (2π / L)`. Deep-water Dyachenko states use `(R = ..., V = ...)` with `R[1] = 1` and `V[1] = 0`.
- Constructor defaults use unit scaling (`length = 2π`, `points = 128`, `depth = Inf`, `gravity = 1.0`, `density = 1.0`); keep all physical inputs in one consistent unit system (for SI metres, seconds, kilograms, and pascals, pass `gravity = 9.81, density = 1000.0`). Passing `gravity = 1e-30` with `tension > 0` constructs a pure-capillary problem cleanly without violating the positive-gravity guard of `PeriodicBoxDomain`.
- Calling `surface_elevation(p, u)` on an overturning wave (`min(x_α) ⩽ 0`) raises `OverturningSurfaceError`; switch to the parametric observers `surface_nodes`, `surface_velocity`, `surface_velocity_gradients`, `surface_acceleration`, and `subsurface_kinematics`, which remain smooth across vertical tangents and overhanging troughs.
- Calling `subsurface_velocity` or `subsurface_kinematics` at a point strictly outside the instantaneous fluid domain raises `DomainError`. Calling `bed_pressure` on an infinite-depth problem raises `ArgumentError`.

## Core call patterns

- **Constructors:** `ConformalEuler(; length = 2π, points = 128, depth = Inf, gravity = 1.0, density = 1.0, tension = 0.0, current = 0.0, vorticity = 0.0, nonlinear = true, pressure_space = :modes, ...)`, `VariableBedConformalEuler(bed; bed_x = ..., bed_t = ..., moving = false, gauge = :mean, ...)`, `DyachenkoConformalEuler(; length = 2π, points = 128, gravity = 1.0, ...)`, `FaradayConformalEuler(; amplitude = ..., frequency = ..., ...)`, and `ElectrohydrodynamicConformalEuler(; permittivity = ..., electric_field = ..., chi = ..., ...)`.
- **Wave builders and initial states:** `conformal_state(p, y_fn, φ_fn; space = :labels, mean_level = nothing, t = 0)` (pass `space = :graph` to invert physical `y(x)` graphs), `airy_wave(p; amplitude, mode = 1)`, `stokes_wave(p; steepness, ...)`, `crapper_wave(p; parameter, ...)` (or `steepness`), `solitary_wave(p; froude, ...)` (or `amplitude`), `peregrine_breather(p; ...)`, and `random_sea(p; ...)`.
- **Time integration and invariants:** Advance states in place with `evolve!(u, p, t_span; rtol = ..., method = ..., step = ...)` or build a stepper via `TimeStepper(p, u; ...)` and advance with `step!` from `WaveTimeSteppers`. Inspect `conserved_quantities(p, u; t = 0)`, `volume`, `excess_volume`, `momentum`, `energy`, `damping_power`, and `diagnostics(p, u; t = 0)` (including `diagnostics(p, u; t = 0).pressure_power`).
- **Kinematics, probes, and diagnostics:** Evaluate `surface_nodes(p, u; t = 0)`, `surface_elevation(p, u; t = 0)`, `surface_velocity`, `surface_velocity_gradients`, `surface_acceleration`, `probe_values(p, u, xs; t = 0)`, `subsurface_velocity(p, u, pts; t = 0)`, `subsurface_kinematics(p, u, pts; t = 0, p_atm = 0)`, `bed_pressure(p, u; t = 0, p_atm = 0)`, `faraday_floquet(p, k; steps = 512)`, and `critical_electric_field(p)`.
- **Symmetries and differentiable operators:** Query `symmetries(p)` (translation, reflection, shift–reflection, and time reversal when admitted by `p`; callable beds preclude inferred spatial symmetries, while static, unforced, undamped beds with zero current retain `TimeReversal`) and call `apply_symmetry`, `symmetry_generator`, `residual`, `jacobian_action`, `adjoint_action`, and `taylor_jet` (arbitrary order on flat-bed, Faraday, and Dyachenko problems; orders 0 and 1 on variable-bed and electrohydrodynamic problems; requires `vorticity = 0` and `project_invariants = false`) non-mutatingly across `Float32`, `Float64`, `Double64`, and `BigFloat`.

## Tutorials and verification

Four progressive five-act tutorials live in `docs/examples/` (`tut_steep_waves.jl`, `tut_bathymetry.jl`, `tut_forcing_fields.jl`, `tut_precision_operators.jl`) and mirror the online documentation at `https://waterwavelab.org/docs/ConformalWaterWaves/`. Install `ConformalWaterWaves`, `WaterWaveBase`, and `WaveTimeSteppers` together so every example and tutorial runs cleanly, and verify any change with `julia --startup-file=no --project=test test/runtests.jl` and `make tutorials`.

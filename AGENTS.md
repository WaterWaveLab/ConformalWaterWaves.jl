<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with ConformalWaterWaves

Keep every surface state as a named tuple of normalized nonnegative Fourier coefficients (`fft(samples) / N`, mode index `1` holding the mean and mode index `j = n + 1` holding wavenumber `k_n = 2π n / L` for `0 ⩽ n ⩽ fld(N - 1, 2)`). Four surface constructors (`ConformalEuler`, `VariableBedConformalEuler`, `FaradayConformalEuler`, and `ElectrohydrodynamicConformalEuler`) use `SurfaceState = (y = ..., φ = ...)` with real mean `y[1]` and zero gauge `φ[1] = 0`. Deep-water polynomial evolution (`DyachenkoConformalEuler`) uses `AnalyticState = (R = ..., V = ...)` in nonpositive Fourier modes with `R[1] = 1` and `V[1] = 0`. Use the verbs of `WaterWaveBase` for domain inspection, bathymetry, surface geometry, subsurface kinematics, conserved invariants, time reversal, symmetries, matrix-free tangents, discrete adjoints, Taylor jets, and evolution.

## Units, coordinates, and surface representation

Physical lengths and depths are in metres, time in seconds, gravity in `m/s²`, fluid density in `kg/m³`, surface tension in `N/m`, velocity potential in `m²/s`, pressure in `Pa`, vorticity in `s⁻¹`, electric field in `V/m`, and permittivity in `F/m`. Every model exposes `surface_representation(p) == ParametricSurface()`. Calling `surface_elevation(p, u)` or `probe_values(p, u, xs)` checks certified single-valuedness (`x_α > 0` everywhere on the continuous trigonometric polynomial) and throws `OverturningSurfaceError` on an overhanging profile, while `surface_nodes`, `surface_velocity`, `normal_velocity`, `subsurface_velocity`, `subsurface_kinematics`, `bed_nodes`, and `bed_pressure` remain exact through overhangs.

## Reusable steppers, precision, and arrays

Every problem builds a `WaveTimeSteppers.SemilinearProblem` via `time_problem(p)` and a reusable stepper via `TimeStepper(p, u)` with preallocated single-threaded FFTW plans and zero-allocation warm CPU steps in `Float32` and `Float64`. Conservative flat-bed models default to `LawsonVerner(8)` (or `ETDRK43()` / `LawsonDP54()` for damped, forced, stochastic, or variable-bed runs). Pass `method = Relaxation(LawsonDP54())` for exact energy projection, `restart` for bitwise-continuous split runs via `EvolutionRestart`, and `noise` or `sigma` with a fixed step `step` for stochastic pressure forcing. Load `GenericFFT` (and `DoubleFloats` when needed) before creating solvers in `Double64` or `BigFloat`. Device-backed arrays such as `JLArrays` transfer cleanly to the host FFT workspace on each step without claiming native GPU kernels.

## Guided tutorials

Four five-act decision-driven tutorials live under `docs/examples/`: `tut_steep_waves.jl` decides among linear Airy theory, exact Stokes waves, and overhanging Crapper capillary waves; `tut_bathymetry.jl` covers static and moving seabed mapping, gauge choice, and exact moving-bed power closure; `tut_forcing_fields.jl` analyzes Faraday Mathieu instability tongues, electrohydrodynamic conformal welding, and forced-damped energy balances; and `tut_precision_operators.jl` verifies arbitrary-precision convergence (`Float32` to `BigFloat`), interior subsurface kinematics, and discrete tangent, adjoint, and Taylor-jet operators.

Run all four standalone via `make tutorials`, or build the synchronized manual and searchable web pages via `make docs` and `make check`.

## Checks

Register `General` and `WaterWaveRegistry` once per depot, instantiate the test environment for Julia `1.10+`, and run test groups individually or together.

```sh
julia --startup-file=no --project=test -e 'using Pkg; Pkg.Registry.add("General"); Pkg.Registry.add(Pkg.RegistrySpec(url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git")); Pkg.develop(path = "."); Pkg.instantiate()'
julia --startup-file=no --project=test test/runtests.jl api strip_transforms
julia --startup-file=no --project=test test/runtests.jl flat_euler variable_bed
julia --startup-file=no --project=test test/runtests.jl dyachenko_faraday_ehd kinematics_probes
julia --startup-file=no --project=test test/runtests.jl balances_noise_restarts operators_symmetries
julia --startup-file=no --project=test test/runtests.jl solver_precision_arrays readers mpmath_oracle
make tutorials
```

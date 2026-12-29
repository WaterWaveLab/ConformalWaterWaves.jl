<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# ConformalWaterWaves.jl

How does an exact one-dimensional periodic water wave evolve when crests become too steep to describe as a single-valued graph, cross a corrugated or moving seabed, carry vertical shear, resonate in a vibrated tank, or deform under a strong vertical electric field? ConformalWaterWaves maps the fluid domain conformally onto a uniform periodic strip (or the lower half-plane in deep water) and tracks the free surface as a parametric curve `(x(α, t), y(α, t))`, avoiding slope divisions altogether.

Five constructors share one unified grammar across arbitrary floating-point precision: `ConformalEuler` for flat-bed gravity, capillary–gravity, constant-vorticity, damped, and deterministic or stochastic pressure-forced waves; `VariableBedConformalEuler` for static and moving periodic bathymetry using the corrected strip equations; `DyachenkoConformalEuler` for deep-water polynomial `(R, V)` evolution; `FaradayConformalEuler` for vertically oscillated tanks; and `ElectrohydrodynamicConformalEuler` for conducting liquids under uniform vertical electric fields via preconditioned conformal welding. Built-in wave builders generate `airy_wave`, exact periodic `stokes_wave`, exact overhanging capillary `crapper_wave`, exact `solitary_wave`, `peregrine_breather`, and `random_sea`, paired with interior conformal inversion (`subsurface_velocity`, `subsurface_kinematics`, `bed_pressure`, `probe_values`) and exact symmetries, matrix-free tangents, discrete adjoints, and Taylor jets.

The [manual](https://waterwavelab.org/docs/ConformalWaterWaves/manual.pdf) derives every formulation, conservation law, interior inversion formula, and verified correction to earlier published formulas in full. The [online pages](https://waterwavelab.org/docs/ConformalWaterWaves/) provide four progressive decision-driven tutorials, a side-by-side model catalogue, and runnable examples for every public call.

## Install

Use Julia 1.10 or later. Run this command once from any folder to add the WaterWaveLab registry and install `ConformalWaterWaves` together with `WaterWaveBase` and `WaveTimeSteppers` (used directly in the examples and tutorials).

```sh
julia --project=@conformal -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add(["ConformalWaterWaves", "WaterWaveBase", "WaveTimeSteppers"])'
```

Start Julia with `julia --project=@conformal`.

## Propagate an exact Stokes wave and inspect an overturning trough

Every surface state is a named tuple `(y = ..., φ = ...)` of normalized nonnegative Fourier coefficients (`fft(samples) / N`, dropping the Nyquist mode on even grids). Construct exact steady gravity waves with `stokes_wave`, evolve them with `evolve!`, and verify conservation of volume, momentum, and mechanical energy.

```julia
using ConformalWaterWaves
p = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0)
u, c, info = stokes_wave(p; steepness = 0.2)
q0 = conserved_quantities(p, u)
evolve!(u, p, 2π / c; rtol = 1e-10)
q1 = conserved_quantities(p, u)
@assert abs(q1.energy - q0.energy) / abs(q0.energy) < 1e-10
```

Above the vertical tangency threshold `H_w / λ = 2 / π ≈ 0.63662`, pure capillary waves fold over into multi-valued overhangs (`min(x_α) < 0`). Calling `surface_elevation` raises `OverturningSurfaceError`, whereas `surface_nodes`, `surface_velocity`, and `subsurface_kinematics` remain exact up to the self-contact limit `H_w / λ ≈ 0.72976`.

```julia
using ConformalWaterWaves
p = ConformalEuler(length = 2π, points = 256, depth = Inf, gravity = 1e-30, tension = 1.0)
u, c, info = crapper_wave(p; parameter = 0.43)
@assert info.overturning && info.min_x_alpha < 0
x, y = surface_nodes(p, u)
@assert length(x) == 256
```

## Bathymetry, polynomial deep water, Faraday forcing, and electric fields

For wave shoaling or bottom-generated waves, pass a periodic positive depth function `b(x)` (or `b(x, t)` with `moving = true` and `bed_t`) to `VariableBedConformalEuler`. For deep-water polynomial evolution without Jacobian divisions, convert any deep-water state into `(R, V)` form with `DyachenkoConformalEuler`. For vertically vibrated tanks use `FaradayConformalEuler` paired with `faraday_floquet`, and for conducting fluids under vertical electric fields use `ElectrohydrodynamicConformalEuler` paired with `critical_electric_field`.

To work through four complete physical and numerical workflows (steep and overturning waves, static and moving bathymetry, parametric and electric fields, and arbitrary-precision differentiable operators), run the guided tutorials under `docs/examples/tut_*.jl` via `make tutorials`.

## Checks and licence

Prepare the [test environment](AGENTS.md#checks) alongside the companion libraries and run individual test groups or the complete suite.

```sh
julia --project=test test/runtests.jl
```

Dr. Denys Dutykh releases ConformalWaterWaves under the [GNU Affero General Public License, version 3 only](LICENSE). See [contributing](CONTRIBUTING.md), [contributors](CONTRIBUTORS.md), [voluntary support](SUPPORT.md), and [commercial licences](COMMERCIAL.md).

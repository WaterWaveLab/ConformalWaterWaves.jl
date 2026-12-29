<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# ConformalWaterWaves.jl

Follow exact one-dimensional periodic water waves across deep water, finite depth, static and moving bathymetry, overhanging capillary troughs, constant vorticity, Faraday forcing, and vertical electric fields in time-dependent conformal coordinates.

ConformalWaterWaves maps the fluid region onto a periodic strip whose upper boundary stays fixed at ``\beta = 0`` (with instantaneous depth ``D(t)`` tracking the mean surface and seabed, or the lower half-plane in deep water) and tracks the free surface as a parametric curve `(x(α, t), y(α, t))`, eliminating slope divisions across steep and multi-valued waves. Five unified constructors cover flat beds, static and moving topography, deep-water polynomial `(R, V)` evolution, parametric vertical oscillation, and electrohydrodynamic conformal welding across arbitrary floating-point precision.

## Install

Use Julia 1.10 or later. Start Julia in any folder and run these lines once to register `WaterWaveRegistry` and install `ConformalWaterWaves` together with `WaterWaveBase` and `WaveTimeSteppers` (used directly in the examples and tutorials).

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("conformal"; shared = true)
Pkg.add(["ConformalWaterWaves", "WaterWaveBase", "WaveTimeSteppers"])
```

Start a fresh session with `julia --project=@conformal`. Every standalone example executes independently, and the five acts of each tutorial run sequentially in one fresh session.

## Propagate a steep wave and inspect an overhang

Begin with an exact deep-water periodic Stokes wave of steepness ``k H_w / 2 = 0.25`` constructed by [`stokes_wave`](@ref) using the conformal algorithm of [Clamond2018b](@cite), pp. 500 to 504, and evolved over twenty full wave periods by [`evolve!`](@ref) with invariant projection enabled (`project_invariants = true`). Because [`ConformalEuler`](@ref) integrates the strip equations of [Dyachenko1996a](@cite) and [Li2004](@cite) with zero slope division, both profile shape and mechanical energy remain preserved to high precision.

[first_stokes](@example)

[Exact overturning Crapper capillary wave at A = 0.43 with interior conformal coordinate lines and subsurface speed contours.](@drawing:cover_overturn)

Every surface state is a named tuple `(y = ..., φ = ...)` of normalized nonnegative Fourier coefficients (`fft(samples) / N`). Calling [`evolve!`](@ref) updates the arrays in place; copy both vectors first when preserving an initial state. See [sec-first](@manual) for the strip map and coordinate conventions.

## Work through four guided tutorials

Four progressive five-act tutorials pair exact hand checks, controlled breakdowns, and principled recoveries with verifiable assertions. Start with [Tutorial 1 on steep Stokes waves and overturning Crapper crests](tutorial-steep-waves.md), continue to [Tutorial 2 on static and moving bathymetry](tutorial-bathymetry.md), move to [Tutorial 3 on Faraday instability, electric fields, and dissipative balances](tutorial-forcing-fields.md), and finish with [Tutorial 4 on subsurface kinematics, differentiable operators, and multi-precision accuracy](tutorial-precision-operators.md).

## Choose a model

Ten model entries describe all five constructors and their physical regimes, conserved integrals, exact waves, and primary-source derivations from [Airy1845](@cite), [Stokes1847](@cite), [Crapper1957](@cite), [Benjamin1954a](@cite), [Taylor1965](@cite), [Dyachenko1996a](@cite), [Choi1999](@cite), [Zakharov2002](@cite), [Li2004](@cite), [Ruban2004](@cite), [Ruban2005](@cite), [Choi2009a](@cite), [Clamond2013](@cite), [Viotti2014](@cite), [Clamond2018b](@cite), [Yang2020](@cite), [Hunt2020](@cite), [Wilkening2023](@cite), and [Gao2023a](@cite). Read [the model catalogue](models.md) for side-by-side equations and assumptions.

[models](@models)

## Navigate the library

Study exact flat-bed gravity, capillary, and constant-vorticity waves in [Flat-bed Euler waves](flat-euler.md), explore multi-valued crests and exact steady waves in [Overturning and steady waves](overturning.md), map corrugated and moving seabeds in [Variable and moving bathymetry](bathymetry.md), compare deep-water polynomial variables in [Dyachenko variables](dyachenko.md), test resonant and electric forcing in [Faraday and electrohydrodynamic waves](faraday-ehd.md), reconstruct interior fields in [Subsurface kinematics and pressure](kinematics.md), differentiate conformal flows in [Symmetries, tangents, adjoints, and jets](operators.md), and close dissipative and stochastic budgets in [Forced and stochastic balances](balances.md). Consult [Unexpected results](problems.md) for troubleshooting and [Public reference](reference.md) for every exported symbol.

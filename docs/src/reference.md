<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public reference

Browse every exported type, model constructor, wave builder, diagnostic, kinematic observer, and differentiable operator in `ConformalWaterWaves.jl`. Every signature, unit convention, and runnable example is verified directly against the library at build time.

## Problem constructors and states

```@docs
ConformalWaterWaves
AbstractConformalProblem
SurfaceState
AnalyticState
ConformalEuler
VariableBedConformalEuler
DyachenkoConformalEuler
FaradayConformalEuler
ElectrohydrodynamicConformalEuler
conformal_state
```

## Wave builders and stability diagnostics

```@docs
airy_wave
stokes_wave
crapper_wave
solitary_wave
peregrine_breather
random_sea
dispersion_frequency
faraday_floquet
critical_electric_field
damping_power
```

## Geometry, surface, and subsurface kinematics

```@docs
domain
bathymetry
surface_representation
capabilities
surface_nodes
surface_elevation
surface_potential
surface_velocity
surface_velocity_gradients
surface_acceleration
surface_curvature
normal_velocity
dirichlet_neumann
bed_nodes
bed_pressure
probe_values
subsurface_velocity
subsurface_kinematics
```

## Integrals, evolution, and reversal

```@docs
volume
excess_volume
kinetic_energy
potential_energy
energy
momentum
conserved_quantities
diagnostics
time_problem
ConformalWaterWaves.TimeStepper
evolve!
reverse_flow!
time_reversal_check
```

## Symmetries, tangents, adjoints, and Taylor jets

```@docs
symmetries
apply_symmetry
symmetry_generator
residual
jacobian_action
adjoint_action
taylor_jet
```

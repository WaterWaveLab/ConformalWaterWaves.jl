# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    ConformalWaterWaves

Solve periodic water waves in one horizontal dimension with a conformal map that follows steep and overturning free surfaces.

By mapping the fluid layer conformally onto a uniform strip (or the lower
half-plane in deep water), the free surface is parameterized as a curve
`(x(α, t), y(α, t))` under the `ParametricSurface` representation of
`WaterWaveBase`, resolving steep and overturning crests without division by
horizontal slope ([Dyachenko et al. (1996)](@cite:Dyachenko1996a);
[Choi and Camassa (1999)](@cite:Choi1999);
[Zakharov, Dyachenko, and Vasilyev (2002)](@cite:Zakharov2002);
[Li, Hyman, and Choi (2004)](@cite:Li2004)). Five model constructors share one
unified grammar: [`ConformalEuler`](@ref) for flat-bed gravity,
capillary–gravity, vortical, damped, and pressure-forced waves;
[`VariableBedConformalEuler`](@ref) for static and moving bathymetry with the
corrected equations of [Viotti, Dutykh, and Dias (2014)](@cite:Viotti2014);
[`DyachenkoConformalEuler`](@ref) for deep-water polynomial `(R, V)` evolution;
[`FaradayConformalEuler`](@ref) for vertically oscillated tanks
([Benjamin and Ursell (1954)](@cite:Benjamin1954a)); and
[`ElectrohydrodynamicConformalEuler`](@ref) for conducting fluids under
vertical electric fields ([Taylor and McEwan (1965)](@cite:Taylor1965);
[Gao, Wang, and Vanden-Broeck (2023)](@cite:Gao2023a)).

Built-in generic-precision wave builders provide [`airy_wave`](@ref), exact
steady periodic [`stokes_wave`](@ref) ([Clamond and Dutykh (2018)](@cite:Clamond2018b)),
exact overhanging capillary [`crapper_wave`](@ref) ([Crapper (1957)](@cite:Crapper1957)),
exact [`solitary_wave`](@ref) ([Clamond and Dutykh (2013)](@cite:Clamond2013)),
[`peregrine_breather`](@ref) ([Shemer and Alperovich (2013)](@cite:Shemer2013b)),
and [`random_sea`](@ref), paired with interior conformal inversion for
[`subsurface_velocity`](@ref), [`subsurface_kinematics`](@ref),
[`bed_pressure`](@ref), [`probe_values`](@ref), and full `WaterWaveBase`
symmetries, matrix-free tangents, discrete adjoints, and Taylor jets.

```jldoctest
julia> using ConformalWaterWaves

julia> p = ConformalEuler(length = 2π, points = 128, depth = Inf, gravity = 1.0);

julia> u, c, _ = stokes_wave(p; steepness = 0.2);

julia> e0 = energy(p, u); evolve!(u, p, 2π / c; rtol = 1e-8);

julia> isapprox(energy(p, u), e0; rtol = 1e-7)
true
```
"""
module ConformalWaterWaves

using FFTW: FFTW, plan_rfft, plan_brfft, plan_fft!, plan_bfft!
using LinearAlgebra: dot, norm
import LinearAlgebra: mul!
using Random: AbstractRNG, Random
using WaterWaveBase: AbstractWaveProblem, PeriodicBoxDomain, ParametricSurface,
                     SolverCapabilities, OverturningSurfaceError, RegimeValidityError,
                     Translation1D, SpatialReflection, ShiftReflect,
                     TimeReversal, wave_regime, spectral_tail_ratio
import WaterWaveBase
import WaterWaveBase: domain, bathymetry, surface_representation, capabilities,
                      surface_nodes, surface_elevation, surface_potential,
                      normal_velocity, dirichlet_neumann, subsurface_velocity,
                      subsurface_kinematics, volume, excess_volume, kinetic_energy,
                      potential_energy, energy, momentum, conserved_quantities,
                      diagnostics, evolve!, reverse_flow!, time_reversal_check,
                      symmetries, apply_symmetry, symmetry_generator,
                      residual, jacobian_action, adjoint_action, taylor_jet, check_regime
using WaveTimeSteppers: ETDRK43, LawsonVerner, GeneralizedLawson,
                        Relaxation, PairLinear, SemilinearProblem,
                        WhiteNoise, EvolutionRestart
import WaveTimeSteppers: TimeStepper

export AbstractConformalProblem, SurfaceState, AnalyticState
export ConformalEuler, VariableBedConformalEuler, DyachenkoConformalEuler
export FaradayConformalEuler, ElectrohydrodynamicConformalEuler
export conformal_state, time_problem
export airy_wave, stokes_wave, crapper_wave, solitary_wave, peregrine_breather, random_sea
export dispersion_frequency, faraday_floquet, critical_electric_field, damping_power
export surface_velocity, surface_velocity_gradients, surface_acceleration, surface_curvature
export bed_nodes, bed_pressure, probe_values
export domain, bathymetry, surface_representation, capabilities
export surface_nodes, surface_elevation, surface_potential, normal_velocity
export dirichlet_neumann, subsurface_velocity, subsurface_kinematics
export volume, excess_volume, kinetic_energy, potential_energy, energy, momentum
export conserved_quantities, diagnostics, evolve!, reverse_flow!, time_reversal_check
export symmetries, apply_symmetry, symmetry_generator
export residual, jacobian_action, adjoint_action, taylor_jet

include("strip_ops.jl")
include("transforms.jl")
include("model.jl")
include("state.jl")
include("workspace.jl")
include("geometry.jl")
include("boundary_solve.jl")
include("bed.jl")
include("welding.jl")
include("forcing.jl")
include("euler.jl")
include("dyachenko.jl")
include("quantities.jl")
include("regime.jl")
include("motion.jl")
include("inversion.jl")
include("kinematics.jl")
include("steady.jl")
include("symmetries.jl")
include("pressure_taylor.jl")
include("tangent.jl")
include("adjoint.jl")
include("jets.jl")

end

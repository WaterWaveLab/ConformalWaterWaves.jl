<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Flat-bed Euler waves

Evolve exact periodic gravity, capillary–gravity, current-shifted, and constant-vorticity waves on infinite or finite flat depth using [`ConformalEuler`](@ref).

The flat-bed strip equations derived in [Dyachenko1996a](@cite), [Choi1999](@cite), and [Li2004](@cite) map the time-varying fluid domain onto the horizontal strip ``-D(t) \leqslant \beta \leqslant 0`` with width ``D(t) = d + \langle y\rangle`` (or the lower half-plane when ``d = \infty``). Every hyperbolic strip multiplier (`tanh`, `coth`, `csch`, `sech`) is evaluated in overflow-free exponential form so shallow, intermediate, and deep regimes stay accurate in `Float32`, `Float64`, `Double64`, and `BigFloat`; see [sec-flat](@manual) for the complete derivation and conservation proofs.

## Linear dispersion with shear and surface tension

Passing `tension`, `current`, and `vorticity` to [`ConformalEuler`](@ref) incorporates exact parametric capillarity, uniform background transport ``U_0``, and constant vertical shear ``U(Y) = U_0 + \Omega Y`` following [Choi2009a](@cite) and [Ribeiro2017](@cite). Calling [`dispersion_frequency`](@ref) solves the exact quadratic relation ``(\omega - U_0 k)^2 + \Omega\tanh(k d)(\omega - U_0 k) - (g k + (\sigma/\rho) k^3)\tanh(k d) = 0``, and [`airy_wave`](@ref) initializes any linear mode directly on that dispersion branch.

[flat_vorticity](@example)

## Exact Stokes and solitary benchmarks

Both [`stokes_wave`](@ref) and [`solitary_wave`](@ref) solve the exact steady conformal Babenko equations in generic precision `T`, implementing the periodic method of [Clamond2018b](@cite) (with corrected trough argument ``\pi/k``) and the solitary-wave method of [Clamond2013](@cite) and [Dutykh2013b](@cite). For the deep-water steepness benchmark ``k H_w / 2 = 0.25``, [`stokes_wave`](@ref) returns the phase speed ``c_E = `` [stokesSpeed25](@number) and preserves total Hamiltonian energy over twenty wave periods (with `project_invariants = true`) to relative error [stokesEnergyDrift20](@number), while [`solitary_wave`](@ref) reproduces the high-amplitude Froude benchmark ``F = 1.274236297977903`` with crest height [solitaryAmpBenchmark](@number) (discrepancy [solitaryAmpError](@number) against the literal-``F`` infinite-line value); see [sec-flat](@manual).

[Exact Stokes and solitary wave profiles alongside multi-period energy and momentum conservation.](@drawing:stokes_solitary)

## Notation for flat-bed conformal waves

[conformal](@notation)

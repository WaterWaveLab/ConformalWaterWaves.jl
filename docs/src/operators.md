<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Symmetries, tangents, adjoints, and jets

Apply exact continuous and discrete symmetries where admitted by the problem geometry and evaluate matrix-free Fréchet derivatives, Parseval-consistent discrete adjoints, and truncated Taylor jets across all five conformal formulations.

Every model implements the `WaterWaveBase` operator contract: [`symmetries`](@ref), [`apply_symmetry`](@ref), and [`symmetry_generator`](@ref) expose `Translation1D` on translation-invariant flat-bed models (and `SpatialReflection`, `ShiftReflect`, and `TimeReversal` when background current, shear, damping, and asymmetric loads vanish; callable beds preclude inferred spatial symmetries, while static, unforced, undamped beds with zero current retain `TimeReversal`); [`residual`](@ref) evaluates the complete deterministic time derivative; [`jacobian_action`](@ref) differentiates the residual along any tangent vector without assembling a matrix following [Beyn2014a](@cite), pp. 114 to 115 (using forward truncated Taylor arithmetic for generic physical-space pressure callbacks, with a wavenumber-scaled finite-difference fallback for opaque typed callbacks); [`adjoint_action`](@ref) applies the exact reverse-mode transpose of the implemented linearization with respect to the half-spectrum Parseval inner product following [Griewank2003](@cite), pp. 350 to 359; and [`taylor_jet`](@ref) propagates truncated Cauchy power series to arbitrary order on flat-bed, Faraday, and Dyachenko problems (and orders zero and one on variable-bed and electrohydrodynamic problems). Configurations with nonzero vorticity or `project_invariants = true` raise explicit guards in the derivative operators. See [sec-operators](@manual) for every identity and proof.

## Exact discrete operator verification

For surface models, the Parseval inner product weights the real mean mode by one and every retained positive Fourier mode by two. Under this exact real inner product, [`jacobian_action`](@ref) and [`adjoint_action`](@ref) satisfy ``\langle J(u) v, w\rangle = \langle v, J(u)^{\star} w\rangle`` to machine precision across flat beds, variable and moving beds (including implicit differentiation of the bed correspondence), Faraday forcing, and electrohydrodynamic conformal welding.

[operators_demo](@example)

## Four-precision verification ladder

Every transform, steady solver, operator action, and time integration runs unchanged across `Float32`, `Float64`, `Double64`, and `BigFloat`, using exact precision-native domain constants ``2 T(\pi)`` and exact rational steepness ``1/25`` so arithmetic precision scales cleanly down to the requested tolerance.

[precisionLadder](@table)

[Four-precision convergence ladder from Float32 to BigFloat alongside temporal order curves for fourth-, fifth-, and eighth-order exponential integrators.](@drawing:precision_operators)

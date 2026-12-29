<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verification and validation of ConformalWaterWaves.jl

ConformalWaterWaves.jl implements exact one-dimensional periodic water-wave dynamics in time-dependent conformal coordinates across five problem formulations: flat-bed conformal Euler (`ConformalEuler`), static and moving variable bathymetry (`VariableBedConformalEuler`), deep-water polynomial Dyachenko variables (`DyachenkoConformalEuler`), vertically oscillated Faraday tanks (`FaradayConformalEuler`), and conducting fluids under uniform vertical electric fields (`ElectrohydrodynamicConformalEuler`). Selected mathematical identities, exact wave builders, physical balances, and regression benchmarks are verified by automated tests against analytic solutions, independent finite-difference or spectral references, and 65-digit arbitrary-precision values computed independently with `mpmath`.

## Verification coverage

- **Public interface and strip transforms.** Constructor validation, SI unit consistency, regime guards, strip conjugation operators (`C_D`, `S_D`), strip depth derivatives, and flat-bed Dirichlet–Neumann identities are checked across finite and infinite depths (`test/api.jl`, `test/strip_transforms.jl`).
- **Flat-bed Euler, steady waves, and overturning troughs.** Exact periodic Stokes waves (via the conformal Petviashvili iteration of Clamond and Dutykh (2018) with corrected trough argument), overhanging Crapper capillary waves up to the self-contact limit `A* ≈ 0.454670`, solitary waves (Babenko–Clamond formulation), Peregrine breathers, constant vorticity, surface tension, and long-time volume, momentum, and Hamiltonian conservation are verified (`test/flat_euler.jl`).
- **Static and moving variable bathymetry.** Implicit seabed inversion, gauge invariance between `:mean` and `:anchor` horizontal gauges, flat-bed equivalence, moving-bed mechanical power balance `dℋ/dt = ∫ (p_b − ρ g b)(−b_t) dX`, background current flux, and exact rigid-piston seabed pressure are verified (`test/variable_bed.jl`).
- **Dyachenko variables, Faraday instability, and electrohydrodynamics.** Nonlinear equivalence between deep `ConformalEuler` and `DyachenkoConformalEuler`, Floquet stability tongues and nonlinear subharmonic growth rates of `FaradayConformalEuler`, preconditioned conformal welding residuals, dispersion softening toward the critical electric field `E_c`, and nonlinear electrohydrodynamic energy and momentum conservation are checked (`test/dyachenko_faraday_ehd.jl`).
- **Subsurface kinematics, probes, and seabed pressure.** Interior conformal map inversion (including inside multi-valued overhanging bulbs and along the flat seabed), exact velocity, Lagrangian acceleration, dynamic and gauge or total pressure, surface velocity gradients (`u_x + w_z = 0`, `w_x − u_z = 0`), fixed-station probes, and forward bottom-pressure evaluation are verified (`test/kinematics_probes.jl`).
- **Balances, forcing, noise, and restarts.** Spectral damping power budgets, deterministic surface-pressure work, seeded stochastic white-noise pressure evolution and reproducibility, invariant projection, zero-allocation stepping on `Float32` and `Float64`, and bitwise restart equivalence are checked (`test/balances_noise_restarts.jl`).
- **Symmetries, differentiable operators, precisions, and arrays.** Continuous translation and discrete reflection or reversal symmetries, matrix-free `residual`, `jacobian_action`, `adjoint_action` (Parseval adjoint identity to machine precision across all five formulations including damping, filters, currents, moving beds, and physical-space pressure callbacks), `taylor_jet` expansions, temporal integrator orders (`ETDRK43`, `LawsonDP54`, `LawsonVerner(8)`), four-precision convergence (`Float32`, `Float64`, `Double64`, `BigFloat`), and `JLArrays` execution are verified (`test/operators_symmetries.jl`, `test/solver_precision_arrays.jl`).
- **Independent 65-digit arbitrary-precision reference suite.** Closed-form Crapper self-contact parameters, linear and nonlinear dispersion laws, Faraday Mathieu Floquet exponents, electrohydrodynamic critical fields, static-bed steady and unsteady seabed pressures, and high-precision steady waves are checked against independently generated 65-digit `mpmath` values (`test/mpmath_oracle.jl`).
- **Docstrings, tutorials, manual, and web-page parity.** All module docstrings are verified automatically (`test/readers.jl`), all four progressive five-act tutorials (`docs/examples/tut_*.jl`) execute cleanly via `make tutorials`, and `make docs && make check` verifies shared catalogue entries, numbers, examples, links, and page structure across the Typst PDF manual and all sixteen synchronized online pages.

## Running the verification suite

Run the complete eleven-group test suite from the package root with Julia 1.10 or later:

```sh
julia --startup-file=no --project=test test/runtests.jl
```

Run a single named test group by passing its name on the command line (for example `api`, `flat_euler`, `variable_bed`, `kinematics_probes`, `operators_symmetries`, or `mpmath_oracle`):

```sh
julia --startup-file=no --project=test test/runtests.jl operators_symmetries
```

Run the four standalone progressive tutorials and rebuild and check the synchronized manual and online pages:

```sh
make tutorials
make docs && make check
```

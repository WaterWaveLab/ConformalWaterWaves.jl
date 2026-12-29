<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Choose the conformal Euler formulation for your waves. This page states what each equation describes, what assumptions hold, what stays conserved, and which exact solutions verify a run.

The ten equation entries below cover all five constructors (`ConformalEuler`, `VariableBedConformalEuler`, `DyachenkoConformalEuler`, `FaradayConformalEuler`, and `ElectrohydrodynamicConformalEuler`) together with their deep, finite-depth, capillary–gravity, constant-vorticity, forced-damped, and moving-bathymetry regimes. Angle brackets denote periodic means over the conformal period `L`, a bar (or trailing star in plain text) marks complex conjugation, and subscripts denote partial derivatives or Fourier mode indices according to context. Displayed equations show the continuum strip systems; the solvers apply padded spectral projection (`padding = 2`, exact for quadratic convolutions, with rational terms such as ``1/J`` and curvature verified by resolution checks). For complete derivations, conservation proofs, and verified corrections to earlier published formulas, see [models](@manual).

[conformal-euler-deep](@model)

[conformal-euler-finite](@model)

[conformal-euler-capillary](@model)

[conformal-euler-vorticity](@model)

[conformal-euler-forced](@model)

[variable-bed-conformal-euler](@model)

[moving-bed-conformal-euler](@model)

[dyachenko-conformal-euler](@model)

[faraday-conformal-euler](@model)

[ehd-conformal-euler](@model)

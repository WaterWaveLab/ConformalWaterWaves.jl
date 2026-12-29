// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Interior kinematics, subsurface pressure, and forced balances <sec-kinematics>

How do we reconstruct the fluid velocity, Lagrangian particle acceleration, and dynamic pressure at any interior physical point $(X, Y)$ (even inside an overhanging capillary bulb), and how do we close exact volume and energy budgets under spectral damping and surface pressure? This chapter derives forward interior conformal inversion, dynamic Bernoulli pressure reconstruction, and volume-preserving spectral dissipation.

== Interior conformal inversion and membership

Given a physical query point $(X, Y)$ (wrapped horizontally into $[0, L)$), `subsurface_velocity` and `subsurface_kinematics` first test whether $(X, Y)$ lies inside the physical fluid layer. Because overhanging troughs allow a single vertical line to cross the free surface multiple times, membership isolates every local extremum of the smooth periodic abscissa $x(alpha)$ (zeros of $x_alpha (alpha)$) before locating all real roots of $x(alpha) = X$ on $[0, L)$ and counting the signed crossing parity of $y(alpha) - Y$ (together with checking $Y gt.eq.slant -b(X, t)$ on finite depth). Any point outside the fluid region raises `DomainError` rather than extrapolating harmonic series beyond their strip of analyticity.

For every interior point, the conformal coordinate $w = alpha + i beta in S_D$ solves the holomorphic root-finding system $Z(alpha + i beta) = X + i Y$ (and for points lying directly on the seabed $Y = -b(X, t)$, including flat floors $Y = -d$, the seabed map $x_b (alpha) = X$ is inverted directly along $beta = -D$). Starting from a warm initial guess produced by inspecting the strip grid, two-dimensional Newton iteration
$ mat(X_alpha, -Y_alpha; Y_alpha, X_alpha) vec(Delta alpha, Delta beta) = -vec(X(alpha, beta) - X, Y(alpha, beta) - Y) $ <eq-newton-inv>
uses the exact Cauchy–Riemann Jacobian (whose determinant is $X_alpha^2 + Y_alpha^2 > 0$) and converges quadratically to full working precision across `Float32`, `Float64`, `Double64`, and `BigFloat`.

== Velocity, material acceleration, and Bernoulli pressure

Once $(alpha, beta)$ is known, evaluating the strip kernels of @prop-strip-map and @lem-dn-flat gives $(X_alpha, Y_alpha)$ and $(Phi_alpha, Phi_beta)$ directly in spectral accuracy without finite-difference stencils (on variable beds with nonzero background current $U_0$, the periodic potential satisfies the exact impermeable seabed flux $f_"pot" = f - U_0 partial_alpha h$). The holomorphic quotient $W_"osc" = F'(w) \/ Z'(w) = (Phi_alpha - i Phi_beta) \/ (X_alpha + i Y_alpha)$ gives the irrotational perturbation velocity, to which the background flow $(U_0 + Omega Y, 0)$ is added to obtain the physical Eulerian velocity
$ u = U_0 + Omega Y + (Phi_alpha X_alpha - Phi_beta Y_alpha) / (X_alpha^2 + Y_alpha^2), quad v = (Phi_alpha Y_alpha + Phi_beta X_alpha) / (X_alpha^2 + Y_alpha^2), $ <eq-interior-vel>
which resolves the vertical-velocity sign in conformal interior-field reconstruction (@app-errata). On the free surface $beta = 0$, differentiating $(u, v)$ analytically in $alpha$ and combining with Cauchy–Riemann yields the exact velocity-gradient tensor (`surface_velocity_gradients`) satisfying $u_X + v_Y = 0$ and $v_X - u_Y = -Omega$ to machine precision, while `normal_velocity` and `dirichlet_neumann` return the full normal velocity $(G - (U_0 + Omega y) B) \/ sqrt(J)$ and physical graph rate $(G - (U_0 + Omega y) B) \/ A$.

To compute the exact inviscid dynamic pressure and Lagrangian material acceleration $D bold(u) \/ D t = partial_t bold(u) + (bold(u) dot nabla) bold(u)$ for irrotational unforced-dissipation-free runs (with $Omega = 0$, zero spectral damping or filter, and zero white noise; unsupported rotational or dissipative queries raise an explicit error), notice that the fixed-conformal-coordinate derivative $Phi_t bar.v_(w)$ and map rate $Z_t bar.v_(w)$ are both harmonic inside $S_D$. On $beta = 0$, their traces come directly from evaluating the deterministic evolution rates $(y_t, phi_t)$ (including the uniform Bernoulli mean $b_0 (t)$); on any finite seabed $beta = -D(t)$ (flat, stationary, or moving), differentiating the moving strip boundary yields the exact effective rates $h_"eff" = dot(h) - dot(D) A_b$ and $f_"eff" = dot(f)_"pot" - dot(D) Phi_(alpha alpha) bar.v_("bed")$. Recovering the Eulerian potential derivative through the chain rule $H_"phys" := F_t bar.v_(w) - W_"osc" Z_t bar.v_(w)$ (so $"Re"(H_"phys") = partial_t Phi$ at fixed $(X, Y)$) yields exact forward material acceleration and unsteady Bernoulli pressure everywhere in the fluid and along the seabed (`bed_pressure`, supporting forward seabed-pressure evaluation alongside the steady pressure formulas of @Clamond2013a and @Clamond2013b):
$ p_"dyn" (X, Y, t) &= -rho ( "Re"(H_"phys") + (|W|^2 - U_0^2) / 2 ), \
  p_"total" (X, Y, t) &= p_"atm" - (rho chi) / 2 - rho g_"eff" (t) Y + p_"dyn" (X, Y, t), $ <eq-interior-pressure>
where $W = U_0 + W_"osc"$, the reference surface pressure defaults to `p_atm = 0` (returning gauge pressure by default, or absolute pressure when atmospheric `p_atm` is supplied), and the static electrostatic offset $-rho chi \/ 2$ is present only for `ElectrohydrodynamicConformalEuler`.

#example("kinematics_interior")

#drawing("subsurface", caption: [Left: reconstructed subsurface velocity vectors (sampled across the fluid column beneath the true free surface drawn in navy) and dynamic pressure contours $p_"dyn"$ beneath a steep finite-depth Stokes wave ($d = 1.2$ m, $L = 2 pi$ m, $N = 128$, $g = 9.81 "m" \/ "s"^2$, $rho = 1000 "kg" \/ "m"^3$, $k H_w \/ 2 = 0.16$). Right: exact nonlinear seabed dynamic pressure compared with linear Airy attenuation $1 \/ cosh(k d)$ evaluated from the leading conformal harmonic.]) <fig-subsurface>

== Volume-preserving spectral damping and forced balances

Adding linear modal damping $-gamma_n hat(y)_n$ and $-gamma_n hat(phi)_n$ ($gamma_0 = 0, gamma_n gt.eq.slant 0$ for $1 lt.eq.slant n lt.eq.slant K$) to the nonlinear conformal equations would gradually change the physical displaced area $V_"ex" = L chevron.l y A chevron.r$ because $chevron.l y A chevron.r = hat(y)_0 + sum_(n = 1)^(K) 2 k_n coth(k_n D) |hat(y)_n|^2$ depends quadratically on every damped mode. The built-in dissipation keywords assemble $gamma_n$ from a low-wavenumber sink `nu_lo` on modes $0 < k_n lt.eq.slant k_"lo"$, a high-wavenumber polynomial ramp `nu_hi` $((k_n - k_"hi") \/ (k_"max" - k_"hi"))^(p_"hi")$ for $k_n > k_"hi"$, and an optional exponential spectral filter rate `filter_strength` $(k_n \/ k_"max")^(p_"filter")$ following @Hou2007, p. 381, Eq. (5).

#proposition[
  Under modal elevation damping $dot(hat(y))_n = -gamma_n hat(y)_n$ ($1 lt.eq.slant n lt.eq.slant K$) on a flat bed of depth $d$, adding the exact mean counter-drift
  $ mu_"vol" := (sum_(n = 1)^(K) 4 gamma_n k_n coth(k_n D) |hat(y)_n|^2) / (1 - sum_(n = 1)^(K) 2 k_n^2 "csch"^2 (k_n D) |hat(y)_n|^2) $ <eq-damping-mean>
  to $dot(hat(y))_0$ keeps the physical excess volume $V_"ex" = L chevron.l y A chevron.r$ strictly constant ($d V_"ex" \/ d t = 0$), provided the denominator $Delta_"vol" = partial chevron.l y A chevron.r \/ partial hat(y)_0$ remains strictly positive.
] <prop-damping-mean>

#proof[
  Differentiate $chevron.l y A chevron.r = hat(y)_0 + sum_(n = 1)^K 2 k_n coth(k_n D) |hat(y)_n|^2$ with respect to time using $D = d + hat(y)_0$ and $(d \/ d D) (k coth(k D)) = -k^2 "csch"^2 (k D)$:
  $ d / (d t) chevron.l y A chevron.r = (1 - sum_(n = 1)^K 2 k_n^2 "csch"^2 (k_n D) |hat(y)_n|^2) dot(hat(y))_0 + sum_(n = 1)^K 4 k_n coth(k_n D) "Re"(overline(hat(y)_n) dot(hat(y))_n). $
  Setting $dot(hat(y))_n = -gamma_n hat(y)_n$ for $1 lt.eq.slant n lt.eq.slant K$ makes the second sum equal to $-sum_(n = 1)^K 4 gamma_n k_n coth(k_n D) |hat(y)_n|^2$. Equating the total derivative to zero and dividing by $Delta_"vol" > 0$ produces @eq-damping-mean immediately. Over a variable bed, the analogous sensitivity $Delta_"vol" = partial V \/ partial hat(y)_0$ solves one linearized bed system via @eq-bed-jac.
]

With deterministic surface pressure $p_s$ or spectral damping active, `damping_power(p, u)` and `diagnostics(p, u).pressure_power` evaluate the exact inner product of the Hamiltonian gradient against the deterministic dissipative and pressure-forcing rates so that $d cal(H) \/ d t$ closes quantitatively. Under stochastic white-noise pressure forcing (@Gardiner2004, where `noise` or `sigma` has units $"Pa" sqrt("s")$ and enters the potential rate divided by $rho$), `pressure_power` reports only the deterministic contribution, while stochastic energy grows in expectation through the positive quadratic-variation (Itô) drift plus zero-mean martingale fluctuations. For closed conservative models, wrapping any Runge–Kutta or Lawson method in `Relaxation` (@Ketcheson2019; @Ranocha2020) enforces exact discrete Hamiltonian invariance.

#example("balances_demo")

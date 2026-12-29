// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= First waves and conformal coordinates <sec-first>

Why replace physical Cartesian coordinates $(X, Y)$ by a moving conformal strip $(alpha, beta)$? In the physical plane, the free surface moves in time, its slope $eta_X$ diverges as a crest becomes vertical, and solving Laplace's equation inside the unknown domain requires updating the mesh at every instant. Mapping the instantaneous fluid layer conformally onto a periodic strip whose upper boundary stays fixed at $beta = 0$ (while its depth $D(t)$ tracks the mean surface and seabed) replaces the moving free boundary with a straight line, reduces the homogeneous conformal normal flux to a single diagonal Fourier multiplier in the Hamiltonian surface variables of @Zakharov1968, and represents even an overhanging wave as a smooth periodic curve $(x(alpha, t), y(alpha, t))$.

== A first exact propagation

Before unfolding the general strip equations, consider a steep periodic gravity wave of dimensionless steepness $k H_w \/ 2 = 0.25$ on infinitely deep water with period $L = 2 pi$ and unit gravity. Computing the exact steady profile via `stokes_wave` (the generic-precision conformal Petviashvili algorithm of @Clamond2018b) and advancing it for twenty full wave periods with `evolve!` and invariant projection (`project_invariants = true`) demonstrates both the parametric state representation and long-time conservation.

#example("first_stokes")

The computed phase speed $c_E approx$ #number("stokesSpeed25") exceeds both the linear Airy speed $c_0 = 1$ of @Airy1845 and the third-order approximation $1 + (k H_w \/ 2)^2 \/ 2 = 1.03125$ of @Stokes1847. Over twenty full wave periods in one adaptive integration with invariant projection enabled, the relative drift in the exact mechanical Hamiltonian remains #number("stokesEnergyDrift20"), while the periodic shape returns to itself cleanly (@fig-stokes_solitary, where the right panel samples each period sequentially and also compares the deep Stokes profile with a steep finite-depth Babenko solitary wave).

#drawing("stokes_solitary", caption: [Left: exact deep-water Stokes wave at steepness $k H_w \/ 2 = 0.25$ ($L = 2 pi$ m, $g = 1 "m" \/ "s"^2$) and exact finite-depth Babenko solitary wave at Froude number $F = 1.274236$ ($d = 1$ m, $L = 60$ m, horizontal coordinate divided by three for visual comparison). Right: period-by-period relative Hamiltonian energy and horizontal momentum drift over twenty full Stokes periods with invariant projection enabled.]) <fig-stokes_solitary>

== The periodic conformal strip map

Consider an incompressible, inviscid fluid occupying a two-dimensional vertical section periodic in the horizontal coordinate $X$ with period $L > 0$. Let the physical free surface be parameterized as a smooth closed periodic curve $(x(alpha, t), y(alpha, t))$ with $x(alpha + L, t) = x(alpha, t) + L$ and $y(alpha + L, t) = y(alpha, t)$, lying above either an infinite lower half-plane ($d = infinity$) or a seabed $Y = -b(X, t)$ of strictly positive depth $b > 0$.

#definition[
  Let $D(t) > 0$ be the instantaneous conformal strip width (or $D = infinity$ on deep water), and let $S_D = { w = alpha + i beta in CC : -D lt.eq.slant beta lt.eq.slant 0 }$ be the reference strip. A *periodic conformal map* is a holomorphic bijection $Z(w, t) = X(alpha, beta, t) + i Y(alpha, beta, t)$ from $S_D$ onto the physical fluid domain satisfying $Z(w + L, t) = Z(w, t) + L$, mapping the upper line $beta = 0$ onto the free surface $Z(alpha, 0, t) = x(alpha, t) + i y(alpha, t)$ and, when $D < infinity$, mapping the lower line $beta = -D(t)$ onto the seabed $Z(alpha, -D, t) = x_b (alpha, t) - i h(alpha, t)$ with $h(alpha, t) = b(x_b (alpha, t), t)$.
] <def-conformal-map>

Because $Z$ is holomorphic, its real and imaginary parts obey the Cauchy–Riemann relations $X_alpha = Y_beta$ and $X_beta = -Y_alpha$, and both $X - alpha$ and $Y$ are periodic harmonic functions of $(alpha, beta)$ with period $L$. Writing every $L$-periodic real function in the normalized Fourier convention
$ f(alpha) = hat(f)_0 + sum_(n = 1)^(K) (hat(f)_n e^(i k_n alpha) + overline(hat(f)_n) e^(-i k_n alpha)), quad k_n = (2 pi n) / L, $ <eq-fourier-conv>
with $N gt.eq.slant 3$ real grid nodes and $K = floor((N - 1) \/ 2)$ retained positive harmonics (dropping the unpaired Nyquist mode on even $N$ so that $N = 2 K + 1$ and $N = 2 K + 2$ carry identical degrees of freedom), separation of variables inside the strip gives the exact harmonic extension of $Y(alpha, beta, t)$ from its boundary traces $y(alpha, t)$ on $beta = 0$ and $-h(alpha, t)$ on $beta = -D$.

#proposition[
  For every wavenumber $k_n > 0$ and finite strip width $D > 0$, the Fourier modes of the interior conformal map $Z(w, t) = X + i Y$ satisfy
  $ hat(Y)_n (beta) &= (sinh(k_n (D + beta))) / (sinh(k_n D)) hat(y)_n - (sinh(-k_n beta)) / (sinh(k_n D)) hat(h)_n, \
    hat(X)_n (beta) &= -i (cosh(k_n (D + beta))) / (sinh(k_n D)) hat(y)_n - i (cosh(-k_n beta)) / (sinh(k_n D)) hat(h)_n, $ <eq-strip-interior>
  while the mean mode $n = 0$ satisfies $hat(Y)_0 (beta) = hat(y)_0 + beta$ with the strip-width closure
  $ D(t) = hat(y)_0 + hat(h)_0 = chevron.l y + h chevron.r. $ <eq-strip-depth>
  Evaluating @eq-strip-interior on $beta = 0$ and $beta = -D$ yields the boundary conjugation identities
  $ x(alpha, t) = alpha + C_D y + S_D h + x_0 (t), quad x_b (alpha, t) = alpha + S_D y + C_D h + x_0 (t), $ <eq-boundary-conj>
  where $C_D$ and $S_D$ act on nonzero modes $k != 0$ by multiplication with $-i "sgn"(k) coth(|k| D)$ and $-i "sgn"(k) "csch"(|k| D)$, respectively, and annihilate the zero mode.
] <prop-strip-map>

#proof[
  _Step 1 (Harmonic basis in the strip)._ Each nonzero Fourier mode $hat(Y)_n (beta) e^(i k_n alpha)$ solves Laplace's equation $Y_(alpha alpha) + Y_(beta beta) = 0$ precisely when $hat(Y)_n ''(beta) - k_n^2 hat(Y)_n (beta) = 0$. The unique solution taking value $hat(y)_n$ at $beta = 0$ and value $-hat(h)_n$ at $beta = -D$ is the linear combination of $sinh(k_n (D + beta))$ and $sinh(-k_n beta)$ displayed in the first line of @eq-strip-interior.

  _Step 2 (Cauchy–Riemann conjugation)._ Differentiating $hat(Y)_n (beta)$ with respect to $beta$ gives
  $ hat(Y)_n '(beta) = k_n (cosh(k_n (D + beta))) / (sinh(k_n D)) hat(y)_n + k_n (cosh(-k_n beta)) / (sinh(k_n D)) hat(h)_n. $
  By the Cauchy–Riemann equation $X_alpha = Y_beta$, the $n$-th mode of $X - alpha$ obeys $i k_n hat(X)_n (beta) = hat(Y)_n '(beta)$. Dividing both sides by $i k_n$ (using $1 \/ i = -i$) produces the second line of @eq-strip-interior. Checking the second Cauchy–Riemann equation confirms $hat(X)_n '(beta) = -i k_n hat(Y)_n (beta)$, matching $X_beta = -Y_alpha$ identically.

  _Step 3 (Zero mode and boundary limits)._ For $n = 0$, the periodicity condition $X(alpha + L, beta) - X(alpha, beta) = L$ implies $hat(X)_0 '(beta) = 0$ and $X_alpha = 1$ on the mean mode, whence $Y_beta = 1$ on the mean mode and therefore $hat(Y)_0 (beta) = hat(y)_0 + beta$. Enforcing the seabed boundary condition $hat(Y)_0 (-D) = -hat(h)_0$ gives $hat(y)_0 - D = -hat(h)_0$, which is @eq-strip-depth. Setting $beta = 0$ and $beta = -D$ in the second line of @eq-strip-interior and allowing a common horizontal translation constant $x_0 (t)$ yields @eq-boundary-conj.
]

In the infinite-depth limit $D -> infinity$, every cross-strip factor $"csch"(|k| D)$ vanishes exponentially, $coth(|k| D) -> 1$, and $C_D$ reduces to the periodic Hilbert multiplier $H$ with symbol $-i "sgn"(k)$. On any finite strip, every hyperbolic ratio in @eq-strip-interior is rewritten by factoring out $e^(|k| D)$ from both numerator and denominator, using only decaying exponentials $e^(-2 |k| D)$, $e^(-|k|(D + beta))$, and $e^(|k| beta)$ with small-argument Taylor branches when $|k| D < sqrt(epsilon_M)$, where $epsilon_M = "eps"(T)$ denotes the unit roundoff of the active floating-point type $T$. That rearrangement prevents floating-point overflow across arbitrary wavenumbers and precisions.

== Solver conventions and defaults

Every surface solver stores a named tuple `(y = ..., φ = ...)` of $m = K + 1$ normalized nonnegative Fourier coefficients (`fft(samples) / N`, with Julia index `1` storing mode $n = 0$ and index `j = n + 1` storing $k_n$). Calling `conformal_state(p, y, φ; space = :labels, mean_level = nothing)` accepts either conformal-label functions (`space = :labels`) or physical graphs (`space = :graph`, inverted iteratively) and optionally shifts the physical mean elevation via `mean_level`. Nonlinear products are evaluated on a padded real grid of length $M$ set by `padding = 2` (exact dealiasing for quadratic convolutions; rational terms such as $1 \/ J$ and curvature $kappa$ are checked by grid refinement). Conservative autonomous flat-bed models advance by default with the eighth-order integrating-factor pair `LawsonVerner(8)` in `WaveTimeSteppers`, whereas forced, damped, stochastic, Faraday, and variable-bed models default to the fourth-order exponential scheme `ETDRK43()`. Every constructor checks geometric clearance and the upper-third spectral tail under `regime_check = :strict` by default (warning when relative strip clearance or relative stretch falls below $1 \/ 20$ or the upper-third spectral tail exceeds $10^(-4)$, and raising `RegimeValidityError` below $1 \/ 100$ or above $10^(-2)$; relaxable to `:warn` or `:off`). The keyword `vorticity` passes the vertical background shear $Omega = partial_Y U$ (so scalar vorticity is $-Omega$), and flat-bed `ConformalEuler` accepts `project_invariants = true` to project the right-hand side orthogonally onto the tangent space of excess volume, momentum, and energy during long runs.

#notation(key: "conformal")

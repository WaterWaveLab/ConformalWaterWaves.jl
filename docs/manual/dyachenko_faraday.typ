// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Deep-water Dyachenko variables and Faraday waves <sec-dyachenko-faraday>

When does eliminating Jacobian divisions pay off on deep water, and how does vertical oscillation destabilize a flat free surface? This chapter derives the polynomial deep-water $(R, V)$ conformal system of @Zakharov2002 and @Dyachenko2015 (including the restored factor of two in the transport velocity $U$) and the parametric Faraday formulation of @Faraday1831 and @Benjamin1954a (including the restored factor of four in the Mathieu parameter $p_m$).

== Polynomial deep-water variables $(R, V)$

On infinitely deep water ($d = infinity$) with zero surface tension and zero forcing, both the conformal coordinate map $Z(w, t) = X + i Y$ and the complex velocity potential $F(w, t) = Phi + i Psi$ are holomorphic in the lower half-plane $"Im"(w) < 0$ and satisfy $Z_alpha -> 1$ and $F_alpha -> 0$ as $"Im"(w) -> -infinity$. Introducing the two analytic variables of @Zakharov2002, pp. 285 to 287,
$ R(w, t) := 1 / (Z_alpha (w, t)), quad V(w, t) := (i F_alpha (w, t)) / (Z_alpha (w, t)) = i (u - i v) = v + i u, $ <eq-rv-def>
maps the boundary traces onto nonpositive Fourier series ($k lt.eq.slant 0$) with constant leading terms $hat(R)_0 = 1$ and $hat(V)_0 = 0$.

#proposition[
  Let $(y, phi)$ be a smooth $L$-periodic deep-water conformal state in the convention @eq-fourier-conv with $x = alpha + H y$ ($H = -i "sgn"(k)$). Then the complex derivatives on $beta = 0$ expand strictly in nonpositive harmonics as
  $ Z_alpha (alpha) = 1 + sum_(n = 1)^(K) (2 k_n overline(hat(y)_n)) e^(-i k_n alpha), quad i F_alpha (alpha) = sum_(n = 1)^(K) (2 k_n overline(hat(phi)_n)) e^(-i k_n alpha). $ <eq-zf-modes>
  Consequently, the coefficients of $R = 1 \/ Z_alpha$ and $V = i F_alpha R$ obey an exact lower-triangular recursion whose $n$-th mode depends only on modes $1, dots, n$, and the exact deep-water Euler equations take the purely polynomial form
  $ R_t &= i (U R_alpha - R U_alpha), quad U = 2 P^- ("Re"(V overline(R))), \
    V_t &= i (U V_alpha - R B_alpha) + g (R - 1), quad B = P^- (|V|^2), $ <eq-dyachenko-pde>
  where $P^-$ projects onto nonpositive modes with weight $1 \/ 2$ on $k = 0$ and weight $1$ on $k < 0$.
] <prop-dyachenko>

#proof[
  _Step 1 (Fourier representation of $Z_alpha$ and $i F_alpha$)._ Writing $y(alpha) = hat(y)_0 + sum_(n gt.eq.slant 1) (hat(y)_n e^(i k_n alpha) + overline(hat(y)_n) e^(-i k_n alpha))$ and applying $H = -i "sgn"(k)$ gives $x(alpha) = alpha + sum_(n gt.eq.slant 1) (-i hat(y)_n e^(i k_n alpha) + i overline(hat(y)_n) e^(-i k_n alpha))$. Combining $Z = x + i y$ cancels every positive harmonic $e^(i k_n alpha)$ identically and leaves $Z(alpha) = alpha + i hat(y)_0 + 2 i sum_(n gt.eq.slant 1) overline(hat(y)_n) e^(-i k_n alpha)$. Differentiating with respect to $alpha$ brings down $-i k_n$, and $(2 i)(-i k_n) = +2 k_n$, establishing the first formula in @eq-zf-modes. For $F = phi + i psi$, @lem-dn-flat in deep water gives $hat(psi)_n = i hat(phi)_n$, so $F(alpha) = 2 sum_(n gt.eq.slant 1) overline(hat(phi)_n) e^(-i k_n alpha)$. Differentiating gives $F_alpha = -2 i sum_(n gt.eq.slant 1) k_n overline(hat(phi)_n) e^(-i k_n alpha)$, and multiplying by $i$ gives the second formula in @eq-zf-modes.

  _Step 2 (Exact factor of two in the transport velocity $U$)._ Write $u_"conf" := H(nu)$ for the real tangential map speed of @eq-U-def on deep water, so that the holomorphic transport function $Q(w, t) = -i Z_t \/ Z_alpha = nu - i u_"conf"$ satisfies $"Re"(Q) = nu = G \/ J = -psi_alpha \/ J$ on $beta = 0$. Comparing with @eq-rv-def, we compute
  $ V overline(R) = (i F_alpha) / (Z_alpha overline(Z_alpha)) = (i (phi_alpha + i psi_alpha)) / J = (-psi_alpha + i phi_alpha) / J, $
  so $"Re"(V overline(R)) = -psi_alpha \/ J = nu$ identically. Under the Hilbert convention $H = -i "sgn"(k)$ (which sends $e^(i k alpha) -> -i e^(i k alpha)$ for $k > 0$ and $+i e^(i k alpha)$ for $k < 0$), the operator $1 - i H$ annihilates every positive harmonic and doubles every negative harmonic: for any real periodic function $f(alpha) = hat(f)_0 + sum_(n gt.eq.slant 1) (hat(f)_n e^(i k_n alpha) + overline(hat(f)_n) e^(-i k_n alpha))$, the unique lower-half-plane holomorphic function with real part $f$ on $beta = 0$ and zero imaginary part at $beta -> -infinity$ is
  $ (1 - i H) f = hat(f)_0 + 2 sum_(n gt.eq.slant 1) overline(hat(f)_n) e^(-i k_n alpha) = 2 P^- (f), $
  carrying the factor $2$ on every negative mode (restoring the factor of two omitted in @Zakharov2002, p. 285, Eq. (2.9), and @Dyachenko2015, p. 25, Eq. (4); see @app-errata). Setting $U := Q = 2 P^- ("Re"(V overline(R))) = nu - i H nu$, we have $Z_t = i U Z_alpha$, and differentiating $R Z_alpha = 1$ gives
  $ R_t = -R^2 Z_(alpha t) = -R^2 partial_alpha (i U Z_alpha) = i (-R^2 U_alpha Z_alpha - R^2 U Z_(alpha alpha)) = i (U R_alpha - R U_alpha), $
  because $Z_(alpha alpha) = -R_alpha \/ R^2$.

  _Step 3 (Complex Bernoulli equation for $V_t$)._ In deep water, Bernoulli's law @eq-bernoulli-rot on $beta = 0$ reads $"Re"(F_t - i U F_alpha) + (1/2) |V|^2 + g "Im"(Z) = b_0$. Applying the operator $2 P^-$ (which maps a real boundary trace to its lower-analytic completion) and noting that $F_t - i U F_alpha$ and $i (Z - alpha)$ are already lower-analytic (with $2 P^- ("Im"(Z)) = -i (Z - alpha)$ up to a real constant) yields
  $ F_t - i U F_alpha + P^- (|V|^2) - i g (Z - alpha) = "const." $
  Differentiating with respect to $alpha$, multiplying by $i R = i \/ Z_alpha$, and writing $B = P^- (|V|^2)$ gives
  $ i R F_(alpha t) + U R F_(alpha alpha) + U_alpha R F_alpha + i R B_alpha + g (1 - R) = 0. $
  Combining $V_t = i (F_(alpha t) R + F_alpha R_t)$ with $R_t = i (U R_alpha - R U_alpha)$ and $V_alpha = i (F_(alpha alpha) R + F_alpha R_alpha)$ cancels every $U_alpha$ term identically and leaves $V_t = i (U V_alpha - R B_alpha) + g (R - 1)$, proving @eq-dyachenko-pde.
]

#example("dyachenko_compare")

== Parametric Faraday instability and Mathieu Floquet theory

When a flat-bottomed fluid tank oscillates vertically with displacement $z_"tank" (t)$, the accelerating frame replaces constant gravity $g_0$ with the time-dependent effective gravity $g_"eff" (t) = g_0 + z_"tank" ''(t)$. For harmonic forcing $g_"eff" (t) = g_0 + a_F cos(omega_F t + theta_F)$, linearizing @eq-flat-linear with symmetric modal damping $-gamma_m$ ($gamma_m gt.eq.slant 0$) acting equally on both $hat(y)_m$ and $hat(phi)_m$ yields, for each retained Fourier mode $k_m > 0$,
$ hat(y)_m '' + 2 gamma_m hat(y)_m ' + (omega_m^2 + gamma_m^2 + a_F k_m tanh(k_m d) cos(omega_F t + theta_F)) hat(y)_m = 0, $ <eq-faraday-ode>
where $omega_m^2 = (g_0 k_m + (sigma \/ rho) k_m^3) tanh(k_m d)$. Rescaling time to the standard Mathieu variable $tau = (omega_F t + theta_F) \/ 2$ ($d \/ d t = (omega_F \/ 2) d \/ d tau$) and setting $hat(y)_m (t) = e^(-gamma_m t) Y_m (tau)$ removes the first-derivative damping term and converts @eq-faraday-ode into the canonical Mathieu equation
$ (d^2 Y_m) / (d tau^2) + (p_m + 2 q_m cos(2 tau)) Y_m = 0, $ <eq-mathieu-canon>
with dimensionless parameters
$ p_m = (4 omega_m^2) / (omega_F^2), quad q_m = (2 a_F k_m tanh(k_m d)) / (omega_F^2). $ <eq-mathieu-pq>
@eq-mathieu-pq restores the factor of $4$ omitted after Eq. (2.15) on p. 508 of @Benjamin1954a (verified in @app-errata; negating $q_m$ or shifting $tau -> tau + pi \/ 2$, half a forcing period, switches between $+2 q_m cos(2 tau)$ and $-2 q_m cos(2 tau)$ without changing any Floquet multiplier): indeed, the primary subharmonic tongue sits at $p_m = 1$, corresponding to $omega_F = 2 omega_m$, where the damped fluid mode oscillates at half the forcing frequency with small-amplitude exponential growth rate $sigma_"sub" approx |a_F| k_m tanh(k_m d) \/ (4 omega_m) - gamma_m$ (reducing to $|a_F| omega_m \/ (4 g_0) - gamma_m$ for pure gravity waves $sigma = 0$; net amplification requires $|a_F| k_m tanh(k_m d) \/ (4 omega_m) > gamma_m$, where the Floquet multiplier satisfies $mu < -1$). The second (harmonic) tongue sits at $p_m = 4$ ($omega_F = omega_m$) with $mu > 1$ above threshold.

#drawing("dyachenko_faraday", caption: [Left: relative elevation-mode difference (accumulating to $2.8 times 10^(-10)$ over $5$ s at `rtol = 1e-12` as nonlinear steepening shifts high-mode phase) and energy conservation (near $10^(-15)$) between deep `ConformalEuler` and `DyachenkoConformalEuler` on a multi-harmonic packet ($L = 2 pi$ m, $N = 128$, $g = 1 "m" \/ "s"^2$; values below $10^(-16)$ are clipped for logarithmic plotting). Right: linear Mathieu stability tongues in the $(p_1, q_1)$ plane computed by `faraday_floquet` for $d = 1$ m, $g = 1 "m" \/ "s"^2$, $k_1 = 1 "rad" \/ "m"$ with the $sigma = 10^(-3) "s"^(-1)$ contour marked in wine.]) <fig-dyachenko_faraday>

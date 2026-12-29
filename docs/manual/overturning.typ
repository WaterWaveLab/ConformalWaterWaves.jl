// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Overturning capillary waves and exact steady benchmarks <sec-overturning>

Where does a graph representation $y = eta(x)$ break down, and how do exact steady gravity and capillary solutions test a nonlinear conformal solver up to vertical tangents and overhanging troughs? This chapter examines exact Crapper capillary waves across the vertical-tangency threshold $H_w \/ lambda = 2 \/ pi$ up to self-contact, proves the correction to the stationarity remark in @Crapper1957, presents the generic-precision Babenko–Petviashvili solvers for periodic Stokes waves (@Clamond2018b) and solitary waves (@Clamond2013; @Dutykh2013b), outlines the Peregrine breather builder (@Peregrine1983; @Shemer2013b), and derives the continuous positivity test behind `OverturningSurfaceError`.

== Crapper's exact overhanging capillary waves

For pure deep-water capillary waves ($g = 0$, $d = infinity$, $tau = sigma \/ rho > 0$), the closed-form progressive family of @Crapper1957, pp. 534 to 539, takes a compact rational form in the lower conformal half-plane $w = alpha + i beta$ ($beta lt.eq.slant 0$). Given wavenumber $k > 0$ and dimensionless amplitude parameter $A in (0, A_star)$ (where $A_star < 1$), the conformal map, wave speed, and laboratory-frame surface potential are
$ Z(w) &= w + i y_0 + (4 i) / k ( (1 + A e^(-i k w))^(-1) - 1 ), \
  y_0 &= - (8 / k) (A^2) / ((1 - A^2)^2), \
  c &= sqrt(tau k (1 - A^2) / (1 + A^2)), quad phi(alpha) = c (x(alpha) - alpha). $ <eq-crapper-exact>
Evaluating the imaginary and real parts at $beta = 0$ shows that the wave height from trough ($k alpha = 0$) to crest ($k alpha = pi$) is $H_w = 8 A \/ (k (1 - A^2))$, giving the exact steepness $H_w \/ lambda = 4 A \/ (pi (1 - A^2))$ (inverted stably without cancellation by $A = 2 pi s \/ (4 + sqrt(16 + 4 pi^2 s^2))$ for $s = H_w \/ lambda$), and the horizontal stretch is
$ x_alpha (alpha) = 1 - (4 A ((1 + A^2) cos(k alpha) + 2 A)) / ((1 + 2 A cos(k alpha) + A^2)^2). $ <eq-crapper-stretch>

#theorem[
  In the deep-water Crapper family @eq-crapper-exact with $0 < A < 1$, the horizontal stretch remains strictly positive ($x_alpha > 0$ everywhere, giving a smoothly invertible graph) if and only if $0 < A < sqrt(2) - 1$ (equivalently $H_w \/ lambda < 2 \/ pi approx 0.636620$). At equality $A = sqrt(2) - 1$, $x_alpha$ touches zero at isolated vertical tangents while $x(alpha)$ stays strictly increasing; for $A > sqrt(2) - 1$, the profile strictly overhangs ($min x_alpha < 0$) until the symmetric trough flanks make self-contact at $x(theta_star \/ k) = 0$ with $x_alpha (theta_star \/ k) = 0$. Eliminating $A$ between those two equations gives the exact stationarity condition $F'(theta_star) = 0$ for
  $ F(theta) = (2 sin theta) / theta - cos theta, $ <eq-crapper-F>
  at the unique root $theta_star approx 2.08157597781810$ rad in $(0, pi)$, where $F''(theta_star) = cos theta_star < 0$ is a strict *maximum* (correcting the printed word "minimum" on p. 538 of @Crapper1957). The corresponding self-contact parameter and steepness are $A_star approx$ #number("crapperContactA") and $H_w \/ lambda approx$ #number("crapperContactSteepness").
] <thm-crapper-contact>

#proof[
  _Step 1 (Vertical-tangency threshold)._ Setting $u = cos(k alpha) in [-1, 1]$ in @eq-crapper-stretch, the equation $x_alpha = 0$ rearranges to
  $ (1 + A^2 + 2 A u)^2 = 4 A ((1 + A^2) u + 2 A). $
  Expanding the left side gives $(1 + A^2)^2 + 4 A (1 + A^2) u + 4 A^2 u^2$. The linear term $4 A (1 + A^2) u$ cancels identically from both sides, leaving the exact identity
  $ 4 A^2 u^2 = 8 A^2 - (1 + A^2)^2. $ <eq-crapper-u2>
  For $0 < A < 1$, real roots $u in [-1, 1]$ exist if and only if $(1 + A^2)^2 lt.eq.slant 8 A^2$, equivalently $1 + A^2 lt.eq.slant 2 sqrt(2) A$, whose unique root in $(0, 1)$ is $A = sqrt(2) - 1$. At that threshold $u = 0$ ($k alpha = pi \/ 2$), $x_alpha$ touches zero tangentially, and the steepness equals $4 (sqrt(2) - 1) \/ (pi (1 - (3 - 2 sqrt(2)))) = 4 (sqrt(2) - 1) \/ (pi (2 sqrt(2) - 2)) = 2 \/ pi$.

  _Step 2 (Self-contact geometry and elimination of $A$)._ For $sqrt(2) - 1 < A < 1$, @eq-crapper-u2 produces two vertical tangents $u_(1, 2) = plus.minus sqrt(2 - ((1 + A^2) \/ (2 A))^2)$. On $(0, pi)$, the scaled coordinate $X(theta) := k x(theta \/ k) = theta - 4 A sin theta \/ (1 + 2 A cos theta + A^2)$ increases from $0$ at $theta = 0$ to a local maximum at $theta_1 < pi \/ 2$ ($cos theta_1 > 0$), then decreases through negative $X'(theta) = x_alpha (theta \/ k)$ to a local minimum at $theta_2 > pi \/ 2$ ($cos theta_2 < 0$), and finally rises toward $pi$. First self-contact occurs when that local minimum touches the symmetry line $X(theta) = 0$:
  $ theta = (4 A sin theta) / (1 + 2 A cos theta + A^2) quad "and" quad (1 + A^2) / (2 A) = sqrt(2 - cos^2 theta). $
  Dividing numerator and denominator of the first relation by $2 A$ and setting $r := (1 + A^2) \/ (2 A) > 1$ gives $r + cos theta = (2 sin theta) \/ theta$, hence $r = F(theta) := 2 sin theta \/ theta - cos theta$. Writing $C(theta) := 2 sin theta \/ theta$ and $d(theta) := r + cos theta$, we have $X(theta) = theta (1 - C(theta) \/ d(theta))$ and differentiating with respect to $theta$ at fixed $r$ (using $d'(theta) = -sin theta$) yields
  $ x_alpha (theta / k) = X'(theta) = 1 - (C(theta)) / (d(theta)) - theta (C'(theta) d(theta) + C(theta) sin theta) / (d(theta)^2). $
  At $X(theta) = 0$, we have $d(theta) = C(theta)$, so $1 - C \/ d = 0$ and the second term simplifies to $-(theta \/ d(theta)) (C'(theta) + sin theta) = -theta F'(theta) \/ (r + cos theta)$ because $F'(theta) = C'(theta) + sin theta$. Because $sin theta > 0$ on $(0, pi)$, simultaneous $X(theta) = 0$ and $X'(theta) = 0$ is equivalent to $F'(theta) = 0$ with $r = F(theta) > 1$.

  _Step 3 (Uniqueness and strict concavity at $theta_star$)._ Multiply $F'(theta) = 2 cos theta \/ theta - 2 sin theta \/ theta^2 + sin theta$ by $theta^2$ and define $g(theta) := theta^2 F'(theta) = 2 theta cos theta + (theta^2 - 2) sin theta$. Differentiating gives $g'(theta) = theta^2 cos theta$. Hence $g(0) = 0$, $g$ increases strictly on $(0, pi \/ 2)$ to $g(pi \/ 2) = pi^2 \/ 4 - 2 > 0$, and $g$ decreases strictly on $(pi \/ 2, pi)$ to $g(pi) = -2 pi < 0$. By the intermediate value theorem, $F'$ has a unique zero $theta_star$ in $(0, pi)$, and it lies strictly inside $(pi \/ 2, pi)$. Differentiating $F'$ once more gives
  $ F''(theta) = cos theta - (2 sin theta) / theta - (4 cos theta) / theta^2 + (4 sin theta) / theta^3. $
  Multiplying $F'(theta_star) = 0$ by $-2 \/ theta_star$ yields $-4 cos theta_star \/ theta_star^2 + 4 sin theta_star \/ theta_star^3 = 2 sin theta_star \/ theta_star$, which cancels the second term identically and leaves
  $ F''(theta_star) = cos theta_star < 0. $
  Evaluating at $theta_star approx 2.08157597781810$ rad gives $F''(theta_star) = cos theta_star approx -0.4888575346 < 0$, proving that $F$ attains a strict global *maximum* on $(0, pi)$ at $theta_star$ (not a minimum as printed on p. 538 of @Crapper1957). Solving $r_star = F(theta_star) = (1 + A_star^2) \/ (2 A_star)$ for $A_star in (0, 1)$ gives $A_star = r_star - sqrt(r_star^2 - 1) approx 0.454670016452011$ and $H_w \/ lambda = 4 A_star \/ (pi (1 - A_star^2)) approx 0.729764225787729$.
]

Because `PeriodicBoxDomain` requires a strictly positive gravitational acceleration (`g > 0`), pure capillary tests pass a negligible positive gravity such as `gravity = 1e-30` (so $g \/ ((sigma \/ rho) k^2) = 10^(-30)$), as shown in the example below.

#example("overturn_crapper")

#drawing("crapper_overhang", caption: [Left: exact Crapper capillary wave profiles crossing from single-valued ($A = 0.20, 0.35$) through vertical tangency ($A = sqrt(2) - 1$) into overhanging waves ($A = 0.43$) and near self-contact ($A = A_star - 10^(-6)$). Right: the curve $F(theta) = 2 sin theta \/ theta - cos theta$ showing its strict maximum at $theta_star approx 2.081576$.]) <fig-crapper_overhang>

== Continuous single-valuedness test

Because discrete grid samples $x_alpha (alpha_j) > 0$ can miss a negative dip between adjacent collocation points near $A = sqrt(2) - 1$, `surface_elevation` and `probe_values` apply a continuous bound before inverting $x(alpha) = X$. Denote the horizontal stretch by the truncated trigonometric polynomial $s(alpha) := x_alpha (alpha) = 1 + sum_(n = 1)^(K) 2 "Re"(hat(s)_n e^(i k_n alpha))$ sampled on a uniform grid of $N_s$ points with spacing $Delta = L \/ N_s$. The piecewise linear interpolant $I_Delta s$ on every subinterval $[alpha_j, alpha_(j+1)]$ satisfies the classical Peano remainder bound
$ |s(alpha) - I_Delta s(alpha)| lt.eq.slant (Delta^2 / 8) max |s''| lt.eq.slant (Delta^2 / 8) sum_(n = 1)^(K) 2 k_n^2 |hat(s)_n|. $ <eq-peano-bound>
Whenever $min_j s(alpha_j)$ exceeds that explicit remainder plus floating-point rounding margin $32 epsilon_M (|hat(s)_0| + sum 2 |hat(s)_k|)$, the curve is guaranteed strictly single-valued with $x_alpha > 0$ everywhere on $[0, L]$; otherwise the sampling grid doubles up to eight times before raising `OverturningSurfaceError` and directing the caller to `surface_nodes`.

== Generic-precision steady Stokes, solitary, and breather waves

For exact periodic gravity waves (`stokes_wave`), the library implements the Babenko–Petviashvili formulation of @Clamond2018b, pp. 500 to 504, in generic precision $T$. With shifted elevation $Upsilon(alpha) = y(alpha) - delta gt.eq.slant 0$ ($delta = min y$ at the trough $alpha = pi \/ k$, using the corrected trough argument $pi \/ k$ in place of the misprinted $k \/ pi$ in Eq. (5.5) of @Clamond2018b) and strip operator $C {e^(i k alpha)} = k coth(k D) e^(i k alpha)$ for $k != 0$ together with its finite-depth zero mode $C {1} = 1 \/ D$ (Eq. (3.24) of @Clamond2018b), the homogeneous Babenko equation is solved iteratively with Petviashvili stabilization exponent two. Postprocessing via Eq. (5.13) of @Clamond2018b yields Stokes's first (zero-circulation) phase speed $c_E$ and Stokes's second (zero-mass-flux) speed $c_S = (D \/ d) c_E$; under background current $U_0$ and propagation sign $d_"dir" in {+1, -1}$, the wave translates at laboratory velocity $U_0 + d_"dir" c_E$.

For exact finite-depth solitary waves (`solitary_wave`), the Babenko–Petviashvili equation of @Clamond2013, pp. 36 to 38, is solved on the conformal period $L_c = L \/ (1 + chevron.l eta chevron.r \/ d)$ (where $chevron.l eta chevron.r = V_"ex" \/ L$ is the physical mean surface elevation) and rescaled onto the periodic box $L$ with conformal strip depth $D = d + hat(y)_0$, infinite-line speed $c_S = F sqrt(g d)$, and zero-circulation periodic speed $c_E = c_S (d \/ D)$. At Froude number $F = 1.274236297977903$ (Table 1 of @Clamond2013, where the infinite-line crest height is $0.6819656673869157$, and $0.6819656673869145$ at the literal binary64 value of $F$), solving on $L = 60 d$ with $N = 4096$ yields crest amplitude $a \/ d =$ #number("solitaryAmpBenchmark") (discrepancy #number("solitaryAmpError") against the literal-$F$ infinite-line value), while the still-tail horizontal impulse $I = M + (c_S - c_E) V$, excess volume $M_"ex" = V_"ex"$, and potential energy $P$ satisfy the exact integral identities $I = c_S M_"ex"$ and $P = ((c_S^2 - g d) \/ 3) M_"ex"$ of @Dutykh2013b to twelve or more digits. For focusing deep- and finite-depth modulation packets, `peregrine_breather` transfers the rational breather envelope of @Peregrine1983 and @Shemer2013b onto conformal labels with exact group velocity $c_g = (omega \/ (2 k)) (1 + 2 k d \/ sinh(2 k d))$, and `random_sea` synthesizes random directional-1D sea states.

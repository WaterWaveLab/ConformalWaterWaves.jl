// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Electrohydrodynamics and conformal welding <sec-ehd>

How does a strong vertical electric field above a perfectly conducting liquid couple to exact nonlinear water waves, and how can an analytic inverse preconditioner accelerate the conformal welding solve? This chapter derives the two-region conformal welding formulation of @Yang2020, @Hunt2020, and @Gao2023a, constructs the $O(M log M)$ analytic inverse preconditioner for the linearized welding operator, proves the exact electrohydrodynamic Hamiltonian variation and critical onset threshold of @Taylor1965 and @Melcher1969, and resolves the strip-operator and mean-mode slips in @Gao2023a.

== Electrostatic Maxwell stress and conformal welding

Consider a perfectly conducting fluid occupying the lower conformal strip $S_D$ beneath an unbounded uniform dielectric of permittivity $epsilon_d > 0$ carrying an asymptotic uniform vertical electric field $(0, E_infinity)$ as $Y -> +infinity$. Because the liquid is an ideal conductor, the electrostatic potential $Phi_"el"$ is harmonic in the upper dielectric region $Omega_t^+$, vanishes along the free surface $partial Omega_t$, and behaves as $Phi_"el" tilde.op -E_infinity Y$ at infinity.

Map the upper half-plane $CC^+ = { w_u = s_u + i t_u : t_u gt.eq.slant 0 }$ conformally onto the upper dielectric region $Omega_t^+$ by an $L$-periodic holomorphic map $Z^+ (w_u, t)$ with $Z^+ (w_u + L) = Z^+ (w_u) + L$ and $Z^+ (w_u) - w_u -> i macron(y)_u$ as $t_u -> +infinity$. Because $Z^+$ is analytic in the *upper* half-plane, its real and imaginary parts along $t_u = 0$ satisfy the opposite Hilbert sign from the lower strip:
$ x_u (s_u) = s_u - H_u y_u (s_u), $ <eq-upper-hilbert>
where $H_u = -i "sgn"(k)$ acts on the upper label $s_u$. Since the lower strip map $Z(alpha, 0) = x(alpha) + i y(alpha)$ and the upper half-plane map $Z^+ (s_u) = x_u (s_u) + i y_u (s_u)$ trace the identical physical free surface, there exists a strictly increasing $L$-periodic diffeomorphism $alpha = s_u + r(s_u)$ (the *conformal welding map*) satisfying $x_u (s_u) = x(s_u + r(s_u))$ and $y_u (s_u) = y(s_u + r(s_u))$. Substituting both identities into @eq-upper-hilbert yields the scalar nonlinear welding equation for the shift $r(s_u)$:
$ W(r)(s_u) := r(s_u) + (x(s_u + r(s_u)) - (s_u + r(s_u))) + H_u [ y(s_u + r(s_u)) ] = 0. $ <eq-weld-eq>

In the upper conformal coordinate $w_u$, the exact harmonic electrostatic potential is simply $Phi_"el" (w_u) = -E_infinity t_u$. Its normal electric field magnitude on the free surface $t_u = 0$ equals $E_n = E_infinity \/ |Z^+ '(s_u)|$. Differentiating the welding relation $Z^+ (s_u) = Z(alpha(s_u), 0)$ gives $|Z^+ '(s_u)| = sqrt(J(alpha)) (d alpha \/ d s_u) = sqrt(J(alpha)) \/ Q(alpha)$, where $Q(alpha) := d s_u \/ d alpha = (1 + r'(s_u))^(-1) > 0$. The renormalized upward electrostatic Maxwell normal stress $(epsilon_d \/ 2)(E_n^2 - E_infinity^2)$ (absorbing the uniform rest-state pull $-rho chi \/ 2$ into the total pressure datum) enters Bernoulli's dynamic balance (@eq-phi-evol) as
$ phi_t = phi_alpha U + (G^2 - P^2) / (2 J) - g y + (sigma / rho) kappa + chi / 2 (Q^2 / J - 1) + b_0 (t), quad chi := (epsilon_d E_infinity^2) / rho. $ <eq-ehd-bernoulli>

== Analytic inverse preconditioner in $O(M log M)$ work

Differentiating @eq-weld-eq with respect to $r$ at fixed surface $(x, y)$ gives the singular integral Jacobian
$ W_r [v](s_u) = a(s_u) v(s_u) + H_u [b(s_u) v(s_u)], $ <eq-weld-jac>
where $a(s_u) = x_alpha (s_u + r(s_u))$ and $b(s_u) = y_alpha (s_u + r(s_u))$ satisfy $a^2 + b^2 = J(alpha(s_u)) > 0$.

#proposition[
  Define the continuum inverse-welding operator $cal(M)[f]$ on $L$-periodic real functions $f(s_u)$ by
  $ cal(M)[f](s_u) := (a(s_u) f(s_u)) / (j(s_u)) - w(s_u) H_u [ (b f) / (w j) ](s_u), $ <eq-weld-precond>
  where $j = a^2 + b^2$ and $w = 1 + r'(s_u) > 0$. At an exact normalized weld solving @eq-weld-eq, $W_r [w] = 1$ (so $w$ is not a null vector of $W_r$) and $cal(M)$ is an exact right inverse of the continuum linearized operator $W_r$ on zero-mean functions. On a padded grid of $M$ points, applying $cal(M)$ requires one forward and one inverse real FFT ($O(M log M)$ operations), serving as an effective Krylov–Newton preconditioner (while direct trigonometric evaluation of the shifted trace in $W(r)$ costs $O(M K)$ per residual).
] <prop-weld-precond>

#proof[
  _Step 1 (Analytic factorization of the linearized welding equation)._ A variation $delta r = v$ shifts the physical trace along the tangent $Z_alpha (alpha) = a + i b$ by $delta Z = (a + i b) v$. The linearized condition $W_r [v] = f$ states precisely that $(a + i b) v - f$ is the boundary trace of a function analytic in the upper half-plane (having real part $a v - f = -H_u [b v]$ and imaginary part $b v$).

  _Step 2 (Division by the nonvanishing upper derivative $Z^+ '$)._ Since $Z^+ '(s_u) = w(s_u) (a(s_u) + i b(s_u))$ is holomorphic and nowhere zero in $CC^+$ with $Z^+ '(w_u) -> 1$ as $t_u -> +infinity$, dividing the upper-analytic function $(a + i b) v - f$ by $Z^+ '$ yields another upper-analytic function $Phi_+ (s_u)$:
  $ Phi_+ (s_u) = ((a + i b) v - f) / (w (a + i b)) = v / w - (a - i b) / (w j) f. $
  Separating real and imaginary parts gives $"Re"(Phi_+) = v \/ w - a f \/ (w j)$ and $"Im"(Phi_+) = b f \/ (w j)$. Because $Phi_+$ is analytic in the upper half-plane, its real and imaginary boundary parts satisfy $"Re"(Phi_+) = -H_u ["Im"(Phi_+)] + c$ for a real constant $c = chevron.l "Re"(Phi_+) chevron.r$. Notice that differentiating the exact weld identity $x_u (s_u) + H_u y_u (s_u) = s_u$ gives $a w + H_u (b w) = W_r [w] = 1$; for zero-mean $f$, the numerator $(a + i b) v - f$ has purely imaginary mean (since $chevron.l a v - f chevron.r = 0$) and $Z^+ ' -> 1$ at infinity, fixing $c = 0$ identically. Multiplying by $w$ leaves
  $ v = (a f) / j - w H_u [ (b f) / (w j) ] = cal(M)[f], $
  which is @eq-weld-precond. Evaluating $cal(M)[f]$ requires one forward and one inverse real FFT of length $M$, costing $O(M log M)$ operations per Krylov application; on a truncated grid, discrete aliasing perturbations are typically removed rapidly by preconditioned GMRES iterations for smooth subcritical surfaces.
]

== Electrohydrodynamic Hamiltonian and critical onset field

#theorem[
  For the unforced, undamped electrohydrodynamic system @eq-ehd-bernoulli over a flat bed of depth $d$ (finite or infinite), the total energy
  $ cal(H)_"EHD" = rho L chevron.l 1/2 phi G + 1/2 g y^2 A chevron.r + sigma L chevron.l sqrt(J) - A chevron.r - (rho chi) / 2 L (macron(y)_u - chevron.l y A chevron.r), $ <eq-ehd-energy>
  where $macron(y)_u = (1 \/ L) integral_0^L y(s_u + r(s_u)) d s_u$ is the upper-conformal mean elevation, is strictly conserved ($d cal(H)_"EHD" \/ d t = 0$). Linearizing about the flat rest state gives the dispersion relation
  $ omega_k^2 = (g |k| + (sigma / rho) |k|^3 - chi k^2) tanh(|k| d). $ <eq-ehd-disp>
  Whenever surface tension is strictly positive ($sigma > 0$), the continuous instability threshold is independent of depth and equals
  $ chi_c = 2 sqrt((g sigma) / rho), quad E_c = sqrt((2 sqrt(rho g sigma)) / (epsilon_d)), $ <eq-ehd-crit>
  attained at critical wavenumber $k_c = sqrt(rho g \/ sigma)$ (whereas for $sigma = 0$ the continuum infimum vanishes as $|k| -> infinity$, leaving only a grid-dependent threshold on a finite spectrum).
] <thm-ehd>

#proof[
  _Step 1 (Variation of the electrostatic energy)._ Truncate the upper dielectric domain at a large physical height $H_"cap"$, forming $Omega_t^+ (H_"cap")$. By conformal invariance of the Dirichlet integral and $Z^+ (w_u) - w_u -> i macron(y)_u$, the field energy over $Omega_t^+ (H_"cap")$ equals $(epsilon_d \/ 2) E_infinity^2 L (H_"cap" - macron(y)_u) + o(1)$, while a uniform reference field $E_infinity$ over the same domain $Omega_t^+ (H_"cap")$ carries energy $(epsilon_d \/ 2) E_infinity^2 L (H_"cap" - chevron.l y A chevron.r)$. Taking their renormalized difference with a positive prefactor yields the translation-invariant electrostatic energy
  $ E_"el" := lim_(H_"cap" -> infinity) (epsilon_d / 2) integral_(Omega_t^+ (H_"cap")) (|nabla Phi_"el"|^2 - E_infinity^2) d X d Y = (rho chi / 2) L (chevron.l y A chevron.r - macron(y)_u) = -(rho chi / 2) L (macron(y)_u - chevron.l y A chevron.r). $
  By Hadamard's domain-variation formula for a harmonic Dirichlet problem with $Phi_"el" = 0$ on $partial Omega_t$, moving $partial Omega_t$ upward into $Omega_t^+$ along its outward fluid normal by $delta n d s = (A delta y - B delta x) d alpha = J nu d t d alpha$ reduces the Dirichlet energy by $(epsilon_d \/ 2) integral E_n^2 delta n d s$ and reduces the uniform-field reference by $(epsilon_d \/ 2) integral E_infinity^2 delta n d s$, giving
  $ d / (d t) E_"el" = - (epsilon_d / 2) integral_0^L (E_n^2 - E_infinity^2) J nu d alpha = -(rho chi / 2) L chevron.l (Q^2 / J - 1) J nu chevron.r. $
  Combining this exact rate with @eq-ke-dt, @eq-grav-dt, @eq-cap-dt, and the electric term $+(chi \/ 2) (Q^2 \/ J - 1)$ in @eq-ehd-bernoulli cancels $chevron.l (chi \/ 2) (Q^2 \/ J - 1) J nu chevron.r$ identically, proving $d cal(H)_"EHD" \/ d t = 0$.

  _Step 2 (Linear dispersion and critical field)._ Perturb the flat surface by $y(alpha) = a cos(k alpha)$ with $k > 0$ and write $C := coth(k d)$. Under $H_u = -i "sgn"(k)$, one has $H_u [cos(k s_u)] = sin(k s_u)$ and $x(alpha) = alpha + C a sin(k alpha) + O(a^2)$. Linearizing @eq-weld-eq gives $r(s_u) + C a sin(k s_u) + a sin(k s_u) = O(a^2)$, hence
  $ r(s_u) = -(1 + C) a sin(k s_u) + O(a^2), quad Q(alpha) = (1 + r')^(-1) = 1 + (1 + C) k a cos(k alpha) + O(a^2). $
  Since $J = x_alpha^2 + y_alpha^2 = 1 + 2 C k a cos(k alpha) + O(a^2)$, dividing $Q^2 = 1 + 2 (1 + C) k a cos(k alpha) + O(a^2)$ by $J$ cancels $2 C k a cos(k alpha)$ identically and leaves
  $ Q^2 / J - 1 = +2 k a cos(k alpha) + O(a^2) = +2 |k| y + O(a^2). $
  Substituting $+(chi \/ 2)(+2 |k| y) = +chi |k| y$ into @eq-ehd-bernoulli (where gravity and capillarity enter with negative restoring signs $-g y - (sigma \/ rho) k^2 y$) shifts the effective restoring stiffness from $g + (sigma \/ rho) k^2$ to $g + (sigma \/ rho) k^2 - chi |k|$, yielding @eq-ehd-disp immediately. For $sigma > 0$, because $tanh(|k| d) > 0$ for every $k != 0$ and $d > 0$, neutral stability ($omega_k^2 = 0$) occurs when $chi = g \/ |k| + (sigma \/ rho) |k|$. By the arithmetic–geometric mean inequality, $g \/ |k| + (sigma \/ rho) |k| gt.eq.slant 2 sqrt(g sigma \/ rho)$ with equality precisely at $|k| = k_c = sqrt(rho g \/ sigma)$, establishing @eq-ehd-crit.
]

#example("faraday_ehd_demo")

#drawing("ehd_welding", caption: [Left: softening of the electrohydrodynamic linear dispersion curve $Re(omega(k))$ ($d = infinity$, $g = 1 "m" \/ "s"^2$, $rho = 1 "kg" \/ "m"^3$, $sigma = 0.25 "N" \/ "m"$, $epsilon_d = 1 "F" \/ "m"$) as $chi$ approaches and crosses the critical threshold $chi_c = 1.0 "m"^2 \/ "s"^2$. Right: nonlinear Hamiltonian conservation drift and conformal welding residual over time at $chi = 0.65$ (the initial $t = 0$ welding residual is #number("weldResidual"), while subsequent time steps stop once the welding residual meets the solver tolerance $10^(-14)$; values below $10^(-16)$ are floored for logarithmic display).]) <fig-ehd_welding>

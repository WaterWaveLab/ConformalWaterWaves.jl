// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Flat-bed Euler equations, surface tension, and constant vorticity <sec-flat>

What equations govern exact nonlinear periodic water waves over a horizontal flat bed, and how do surface tension and constant background vorticity preserve an exact Hamiltonian structure? This chapter derives the strip evolution equations of @Dyachenko1996a, @Choi1999, @Li2004, @Choi2009a, and @Ribeiro2017 from the incompressible Euler equations, proves conservation of excess volume, rotational momentum, and total mechanical energy, and establishes the exact dispersion relation and conformal mean-level branch.

== Strip kinematics and the Dirichlet–Neumann operator

Let the flat impermeable seabed lie at $Y = -d$ (with $d > 0$ or $d = infinity$). In @prop-strip-map the bed elevation is constant ($hat(h)_0 = d$ and $hat(h)_n = 0$ for $n gt.eq.slant 1$), so the strip width is $D(t) = d + hat(y)_0 (t)$ and the free-surface abscissa satisfies $x = alpha + C_D y + x_0 (t)$. Denote the surface tangent derivatives and conformal Jacobian by
$ A = x_alpha = 1 + partial_alpha (C_D y), quad B = y_alpha, quad J = A^2 + B^2 > 0. $ <eq-flat-jacobian>
Allow a prescribed linear vertical shear flow $U(Y) = U_0 + Omega Y$ (constant background current $U_0$ at $Y = 0$ and constant vertical shear $Omega = partial_Y U$, corresponding to scalar vorticity $v_X - u_Y = -Omega$). Decomposing the total physical velocity into the shear flow plus a periodic irrotational perturbation $nabla Phi$, the harmonic potential $Phi(alpha, beta, t)$ obeys $Phi_(alpha alpha) + Phi_(beta beta) = 0$ inside $S_D$, $Phi(alpha, 0, t) = phi(alpha, t)$ on the free surface, and $Phi_beta (alpha, -D, t) = 0$ on the flat impermeable seabed.

#lemma[
  On the flat-bed strip $S_D$, the unique $L$-periodic harmonic potential with surface trace $phi$ and zero seabed normal flux has interior modes
  $ hat(Phi)_n (beta) = (cosh(k_n (D + beta))) / (cosh(k_n D)) hat(phi)_n quad (n gt.eq.slant 1). $ <eq-phi-strip>
  Consequently, the conformal normal flux $G = Phi_beta (alpha, 0, t)$ and harmonic conjugate stream function $psi = Psi(alpha, 0, t)$ (satisfying $Phi_alpha = Psi_beta$ and $Phi_beta = -Psi_alpha$ with $chevron.l psi chevron.r = 0$) act diagonally in Fourier space as
  $ hat(G)_n = k_n tanh(k_n D) hat(phi)_n, quad hat(psi)_n = i tanh(k_n D) hat(phi)_n quad (n gt.eq.slant 1). $ <eq-dn-flat>
] <lem-dn-flat>

#proof[
  _Step 1 (Vertical eigenfunction)._ Each mode $hat(Phi)_n (beta)$ satisfies $hat(Phi)_n '' - k_n^2 hat(Phi)_n = 0$ with $hat(Phi)_n '(-D) = 0$ and $hat(Phi)_n (0) = hat(phi)_n$. The unique solution is @eq-phi-strip.

  _Step 2 (Surface normal flux and stream function)._ Differentiating @eq-phi-strip with respect to $beta$ at $beta = 0$ yields $hat(G)_n = k_n sinh(k_n D) \/ cosh(k_n D) hat(phi)_n = k_n tanh(k_n D) hat(phi)_n$. From the Cauchy–Riemann identity $Psi_alpha = -Phi_beta = -G$, each nonzero mode satisfies $i k_n hat(psi)_n = -k_n tanh(k_n D) hat(phi)_n$; dividing by $i k_n$ gives $hat(psi)_n = i tanh(k_n D) hat(phi)_n$, proving @eq-dn-flat.
]

== Derivation of the conformal evolution system

Let $P = phi_alpha$ be the tangential potential derivative on $beta = 0$, and let $U_s = U_0 + Omega y$ be the background shear velocity evaluated on the free surface. Because the total physical velocity on the surface is $(u, v) = (U_s + (A P - B G) \/ J, (B P + A G) \/ J)$ and the outward unit normal is $(-B, A) \/ sqrt(J)$, the physical kinematic condition $x_t (-B) + y_t A = u (-B) + v A$ expands to
$ A y_t - B x_t = G - U_s B. $ <eq-kin-raw>
Dividing @eq-kin-raw by $J = A^2 + B^2$ reveals the imaginary part of the holomorphic quotient $Z_t \/ Z_alpha$ on $beta = 0$:
$ "Im"(Z_t / Z_alpha) = (A y_t - B x_t) / J = (G - U_s B) / J =: nu. $ <eq-nu-def>
On the flat seabed $beta = -D(t)$, the total vertical coordinate $Y(alpha, -D(t), t) = -d$ is constant, so differentiating along the moving strip boundary gives $0 = Y_t bar.v_(beta = -D) - dot(D) Y_beta bar.v_(beta = -D) = Y_t bar.v_(beta = -D) - dot(D) X_alpha bar.v_(beta = -D)$. Because $Z_alpha = X_alpha$ is real and positive on the flat floor, the fixed-coordinate quotient satisfies $"Im"(Z_t \/ Z_alpha) bar.v_(beta = -D) = dot(D)$ (a spatial constant whose nonzero harmonics vanish), while the boundary trace $(d Z_b \/ d t) \/ Z_alpha$ has zero imaginary part. Taking the mean of $"Im"(Z_t \/ Z_alpha)$ across the strip yields $dot(D) = chevron.l nu chevron.r$, and applying the strip conjugation operator of @prop-strip-map to the zero-mean part of $Z_t \/ Z_alpha$ determines its real part on $beta = 0$ up to a real spatial constant $c_0 (t)$:
$ "Re"(Z_t / Z_alpha) = (A x_t + B y_t) / J = C_D (nu) + c_0 (t) =: U. $ <eq-U-def>
Multiplying $Z_t \/ Z_alpha = U + i nu$ by $Z_alpha = A + i B$ separates the real and imaginary parts into
$ x_t = A U - B nu, quad y_t = B U + A nu. $ <eq-xy-evol>
To fix the horizontal gauge $c_0 (t)$ cleanly on finite depth, take the periodic mean of $x_t = A U - B nu$: setting $chevron.l x_t chevron.r = 0$ yields $c_0 = chevron.l B nu - A C_D (nu) chevron.r$ (since $chevron.l A chevron.r = 1$), whereas on deep water $chevron.l B nu - A H(nu) chevron.r = 0$ identically by the Parseval identity for the skew-adjoint Hilbert transform.

For the dynamic boundary condition, substitute $(u, v) = (U_0 + Omega Y + Phi_X, Phi_Y)$ into the two-dimensional incompressible Euler momentum equations. With the Cauchy–Riemann convention $Psi_X = -Phi_Y$ and $Psi_Y = Phi_X$ of @lem-dn-flat, the scalar vorticity is $v_X - u_Y = -Omega$, so the Lamb vector satisfies $(-Omega v, Omega u) = Omega nabla(Psi + U_0 Y + Omega Y^2 \/ 2)$, yielding the rotational Bernoulli law (@Choi2009a):
$ Phi_t + 1/2 |nabla Phi|^2 + (U_0 + Omega Y) Phi_X - Omega Psi + g Y - (sigma / rho) kappa + p_s / rho = b_0 (t), $ <eq-bernoulli-rot>
where $sigma gt.eq.slant 0$ is surface tension, $p_s$ is applied surface pressure, $b_0 (t)$ is a spatially uniform gauge function fixing $chevron.l phi chevron.r = 0$, and the signed curvature (positive at troughs, negative at crests) is
$ kappa = (A B_alpha - B A_alpha) / (J^(3 \/ 2)). $ <eq-curvature>
Expressing $Phi_t$ in conformal coordinates via $phi_t = Phi_t + x_t Phi_X + y_t Phi_Y$, inverting $P = A Phi_X + B Phi_Y$ and $G = -B Phi_X + A Phi_Y$ to obtain $Phi_X = (A P - B G) \/ J$ and $|nabla Phi|^2 = (P^2 + G^2) \/ J$, and substituting $x_t Phi_X + y_t Phi_Y = U P + nu G$ with $nu = (G - U_s B) \/ J$ cancels every cross term $U_s B G \/ J$ identically:
$ phi_t - U P &= Phi_t + (G^2 - U_s B G) / J \
  &= (G^2 - P^2) / (2 J) - (U_s A P) / J + Omega psi - g y + (sigma / rho) kappa - p_s / rho + b_0 (t). $ <eq-phi-evol>
For a uniform background current $U_0$ over a flat bed, one may equivalently shift the conformal coordinate frame at speed $U_0$ (subtracting $U_0$ from the tangential advection $U$ while dropping $U_0 B$ from $nu$ and $U_0 A P \/ J$ from @eq-phi-evol), which yields exact pure horizontal translation $partial_t -> partial_t + U_0 partial_alpha$ with zero numerical dispersion error.

== Conservation laws

#theorem[
  Let $(y, phi)$ be a smooth $L$-periodic solution of @eq-xy-evol and @eq-phi-evol with $p_s = 0$ and zero damping over a flat bed of depth $d$ (finite or infinite). Define the excess volume $V_"ex"$, rotational horizontal momentum $M_Omega$, and rotational Hamiltonian $cal(H)_Omega$ (with $U_0 = 0$) by
  $ V_"ex" &= L chevron.l y A chevron.r, \
    M_Omega &= rho L chevron.l y P + (Omega / 2) y^2 A chevron.r, \
    cal(H)_Omega &= rho L chevron.l 1/2 phi G + (Omega / 2) y^2 P + (Omega^2 / 6) y^3 A + 1/2 g y^2 A chevron.r + sigma L chevron.l sqrt(J) - A chevron.r. $ <eq-flat-invariants>
  Then $d V_"ex" \/ d t = 0$, $d M_Omega \/ d t = 0$, and $d cal(H)_Omega \/ d t = 0$. Moreover, on finite depth $d < infinity$, the total water volume $V = L d + V_"ex"$ is conserved.
] <thm-flat-conserve>

#proof[
  _Step 1 (Excess volume)._ Differentiating $V_"ex" = L chevron.l y A chevron.r$ in time and integrating the second term by parts on the periodic interval $[0, L]$ gives
  $ d / (d t) chevron.l y A chevron.r = chevron.l y_t x_alpha + y x_(alpha t) chevron.r = chevron.l y_t x_alpha - y_alpha x_t chevron.r = chevron.l A y_t - B x_t chevron.r. $
  Substituting @eq-kin-raw yields $chevron.l G - Omega y y_alpha chevron.r$. Both terms have zero periodic mean: $hat(G)_0 = 0$ by @lem-dn-flat, and $y y_alpha = partial_alpha (y^2 \/ 2)$ integrates to zero over $[0, L]$. Hence $d V_"ex" \/ d t = 0$.

  _Step 2 (Rotational momentum)._ For any temporary lower cutoff $Y = -H_0$ (with $H_0 = d$ on finite depth, or $H_0 -> infinity$ after subtracting the undisturbed background shear $U(Y) = Omega Y$), apply the divergence theorem on the periodic fluid domain $Omega_(H_0)$ to the vector fields $(Phi, 0)$ and $(0, (Omega \/ 2) Y^2)$ (whose divergences equal $Phi_X$ and $Omega Y$, respectively). Periodic lateral boundaries cancel identically, and the horizontal bottom $Y = -H_0$ contributes zero to $(Phi, 0)$ and cancels against the subtracted undisturbed shear $(Omega \/ 2) H_0^2 L$. Along the oriented free surface $(x(alpha), y(alpha))$ with outward normal element $(-y_alpha, x_alpha) d alpha$ (valid even when the wave overhangs), the remaining boundary integral equals
  $ I_x = rho integral_0^L (-phi y_alpha + (Omega / 2) y^2 x_alpha) d alpha = rho L chevron.l y P + (Omega / 2) y^2 A chevron.r = M_Omega, $
  where integrating $-phi y_alpha$ by parts over $[0, L]$ gives $y phi_alpha = y P$. Taking $H_0 -> infinity$ on deep water preserves the identity identically because $nabla Phi$ decays exponentially in depth. Because the fluid is periodic in $X$ and the flat seabed exerts zero horizontal pressure force under $p_s = 0$, Euler's horizontal momentum balance implies $d M_Omega \/ d t = 0$.

  _Step 3 (Rotational Hamiltonian)._ Differentiate each contribution to $cal(H)_Omega \/ (rho L)$ in time along @eq-xy-evol and @eq-phi-evol. First, by Reynolds's transport theorem and Green's identity for the harmonic energy $T_0 = (rho \/ 2) integral_(Omega_t) |nabla Phi|^2 d X d Y = (rho L \/ 2) chevron.l phi G chevron.r$, moving the boundary with normal speed $v_n d s = (A y_t - B x_t) d alpha = J nu d alpha$ and expressing the Eulerian variation $delta_E Phi = phi_t - x_t Phi_X - y_t Phi_Y = phi_t - U P - nu G$ produces
  $ d / (d t) chevron.l 1/2 phi G chevron.r &= chevron.l G (phi_t - U P - nu G) + 1/2 ((P^2 + G^2) / J) J nu chevron.r \
    &= chevron.l G phi_t - P G U + (P^2 - G^2) / 2 nu chevron.r. $ <eq-ke-dt>
  Second, differentiating the gravitational potential term and integrating $y^2 x_(alpha t) \/ 2$ by parts yields
  $ d / (d t) chevron.l 1/2 g y^2 A chevron.r = chevron.l g y (A y_t - B x_t) chevron.r = chevron.l g y J nu chevron.r. $ <eq-grav-dt>
  Third, differentiating the capillary arclength excess $sqrt(A^2 + B^2) - A$ and integrating by parts gives
  $ d / (d t) chevron.l sqrt(J) - A chevron.r = chevron.l (A x_(alpha t) + B y_(alpha t)) / sqrt(J) chevron.r = -chevron.l partial_alpha (A / sqrt(J)) x_t + partial_alpha (B / sqrt(J)) y_t chevron.r. $
  Expanding $partial_alpha (A \/ sqrt(J)) = B (B A_alpha - A B_alpha) \/ J^(3 \/ 2) = -B kappa$ and $partial_alpha (B \/ sqrt(J)) = A (A B_alpha - B A_alpha) \/ J^(3 \/ 2) = A kappa$ produces
  $ d / (d t) chevron.l sqrt(J) - A chevron.r = -chevron.l kappa (A y_t - B x_t) chevron.r = -chevron.l kappa J nu chevron.r. $ <eq-cap-dt>
  Fourth, differentiating the shear cross-term and cubic shear term and integrating $(Omega \/ 2) y^2 phi_(alpha t)$ and $(Omega^2 \/ 6) y^3 x_(alpha t)$ by parts gives
  $ d / (d t) chevron.l (Omega / 2) y^2 P + (Omega^2 / 6) y^3 A chevron.r = chevron.l -Omega y B phi_t + Omega y P (B U + A nu) + (Omega^2 / 2) y^2 J nu chevron.r. $ <eq-shear-dt>
  Finally, sum @eq-ke-dt, @eq-grav-dt, $(sigma \/ rho)$ times @eq-cap-dt, and @eq-shear-dt. The terms multiplying $phi_t$ combine as $chevron.l (G - Omega y B) phi_t chevron.r = chevron.l J nu phi_t chevron.r$ by @eq-nu-def. Substituting @eq-phi-evol (with $U_0 = 0$ and $p_s = 0$) into $chevron.l J nu phi_t chevron.r$ yields
  $ chevron.l J nu phi_t chevron.r = chevron.l J nu U P + ((G^2 - P^2) / 2) nu - Omega y A P nu + Omega psi J nu - g y J nu + (sigma / rho) kappa J nu + b_0 J nu chevron.r. $
  Combining every term cancels $((G^2 - P^2) \/ 2) nu$, $-g y J nu$, $(sigma \/ rho) kappa J nu$, and $-Omega y A P nu$ identically; the $P U$ coefficient vanishes because $J nu - G + Omega y B = 0$; and $chevron.l b_0 J nu chevron.r = b_0 chevron.l G - Omega y B chevron.r = 0$ by Step 1. The only remaining terms are
  $ chevron.l Omega psi (G - Omega y B) + (Omega^2 / 2) y^2 (G - Omega y B) chevron.r = chevron.l -Omega partial_alpha (psi^2 / 2) - Omega^2 partial_alpha ((y^2 psi) / 2) - Omega^3 partial_alpha (y^4 / 8) chevron.r = 0, $
  where we substituted $G = -psi_alpha$ and used periodicity over $[0, L]$. Thus $d cal(H)_Omega \/ d t = 0$.
]

== Linear dispersion with shear and surface tension

Linearizing @eq-xy-evol and @eq-phi-evol about the flat state $y = 0, phi = 0$ yields, for each mode $k > 0$,
$ hat(y)_t = -i k U_0 hat(y) + k tanh(k d) hat(phi), quad hat(phi)_t = -(g + (sigma / rho) k^2) hat(y) + (-i k U_0 + i Omega tanh(k d)) hat(phi). $ <eq-flat-linear>
Substituting $(hat(y), hat(phi)) tilde.op e^(-i omega t)$ and writing the intrinsic frequency $lambda = omega - U_0 k$ yields the exact quadratic dispersion law of @Choi2009a and @Ribeiro2017:
$ lambda^2 + Omega tanh(k d) lambda - (g k + (sigma / rho) k^3) tanh(k d) = 0. $ <eq-flat-disp>
Positive shear $Omega > 0$ (passed via `vorticity = 0.5`, corresponding to scalar vorticity $-Omega = -0.5 "s"^(-1)$) shifts the right-going branch downward and the left-going branch upward in magnitude, as confirmed in the executable example below.

#example("flat_vorticity")

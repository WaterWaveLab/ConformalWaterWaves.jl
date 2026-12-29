// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Static and moving variable bathymetry <sec-bathymetry>

How does a periodic conformal strip map handle a corrugated or time-dependent seabed $Y = -b(X, t)$ without losing horizontal accuracy or introducing spurious wave-speed drift? This chapter derives the implicit seabed correspondence of @Ruban2004, @Ruban2005, @Viotti2014, and @Wilkening2023, establishes the exact horizontal gauge shift separating the `:mean` and `:anchor` gauges, and proves the exact mechanical power identity for moving seabeds.

== Implicit seabed mapping and horizontal gauges

Let $b(X, t) > 0$ be an $L$-periodic smooth seabed depth with partial derivatives $b_X$ and $b_t$. In @prop-strip-map, the lower strip boundary $beta = -D(t)$ maps onto the seabed $(x_b (alpha, t), -h(alpha, t))$ with strip depth $D(t) = chevron.l y + h chevron.r$ and coupled conjugation relations
$ x(alpha, t) = alpha + C_D y + S_D h + x_0 (t), quad x_b (alpha, t) = alpha + S_D y + C_D h + x_0 (t). $ <eq-bed-conj>
Because the physical seabed prescribes $h$ as a function of the physical abscissa $x_b$, the mapped bed depth must satisfy the implicit fixed-point equation
$ R(h) := h(alpha) - Pi_(K_"bed") b(alpha + S_D y + C_D h + x_0, t) = 0, $ <eq-bed-implicit>
where $Pi_(K_"bed")$ projects onto the retained bed Fourier bandwidth $K_"bed"$ (defaulting to the surface bandwidth $K = floor((N - 1) \/ 2)$). Two horizontal gauges fix the common shift $x_0 (t)$ cleanly: the mean gauge (`gauge = :mean`) sets $x_0 = 0$ so that $chevron.l x - alpha chevron.r = chevron.l x_b - alpha chevron.r = 0$, whereas the anchor gauge (`gauge = :anchor`) fixes $x_b (alpha_a, t) = 0$ at the seam $alpha_a = -L \/ (2 N)$ between the last and first collocation labels by taking $x_0 = -alpha_a - (S_D y + C_D h)(alpha_a)$.

Differentiating @eq-bed-implicit with respect to $h$ yields the linear operator
$ R_h [delta h] = delta h - Pi_(K_"bed") ( b_X (x_b, t) ( C_D (delta h) + (delta D) partial_D x_b + delta x_0 ) ), $ <eq-bed-jac>
where $delta D = chevron.l delta h chevron.r$ and $partial_D x_b$ differentiates the strip symbols $S_D$ and $C_D$ with respect to $D$. In `VariableBedConformalEuler`, @eq-bed-implicit is solved to machine precision at each stage using Anderson acceleration (@Walker2011) with automatic fallback to damped Newton–GMRES (@Saad1986; @Kelley2018) using the exact matrix-free operator @eq-bed-jac.

== Moving-bed kinematics and corrected evolution equations

Along a moving seabed $Y = -b(X, t)$ with tangent derivatives $A_b = partial_alpha x_b > 0$, $B_b = -partial_alpha h$, and Jacobian $J_b = A_b^2 + B_b^2$, define the geometric seabed normal flux
$ f(alpha, t) := -b_t (x_b (alpha, t), t) A_b (alpha, t). $ <eq-bed-flux>
Under a uniform background current $U_0$, decomposing the total velocity into $(U_0, 0) + nabla Phi$ makes the physical impermeability condition $v_b + b_X u_b + b_t = 0$ translate into the periodic potential Neumann condition $f_"pot" := Phi_beta (alpha, -D, t) = f - U_0 partial_alpha h$ (matching $f$ when $U_0 = 0$). Meanwhile, differentiating the moving seabed trace $Z_b (alpha, t) = Z(alpha - i D(t), t) = x_b - i h$ gives $d Z_b \/ d t = Z_t - i dot(D) Z_alpha$, so the kinematic seabed identity $A_b (-h_t) - B_b x_(b, t) = -b_t A_b = f$ divides by $J_b$ to yield
$ "Im"((d Z_b \/ d t) / Z_alpha) = f / J_b =: m_b, quad "Im"(Z_t / Z_alpha) bar.v_(beta = -D) = dot(D) + m_b. $ <eq-bed-mb>
Solving Laplace's equation for $Phi$ in $S_D$ with $Phi(alpha, 0) = phi$ and $Phi_beta (alpha, -D) = f - U_0 partial_alpha h$ yields the exact variable- and moving-bed Dirichlet–Neumann flux on the free surface:
$ hat(G)_n = k_n tanh(k_n D) hat(phi)_n + "sech"(k_n D) (hat(f)_n - i k_n U_0 hat(h)_n). $ <eq-bed-dn>
Applying the two-boundary strip conjugation of @prop-strip-map to $Z_t \/ Z_alpha$ with upper imaginary part $nu = (G - U_0 B) \/ J$ and lower imaginary part $dot(D) + m_b$ (taking the opposite sign $-m_b$ relative to $-h$ in @eq-boundary-conj, while the spatial constant $dot(D)$ drops out of every nonzero harmonic and sets the strip-depth rate) yields the exact tangential map velocities on the surface and seabed:
$ U = C_D (nu) - S_D (m_b) + c_0 (t), quad U_b = S_D (nu) - C_D (m_b) + c_0 (t), quad dot(D) = chevron.l nu - m_b chevron.r. $ <eq-bed-U>
Taking the periodic mean of $x_t = A U - B nu$ in the `:mean` gauge fixes the exact horizontal transport constant
$ c_0 (t) = chevron.l B nu - A (C_D (nu) - S_D (m_b)) chevron.r, $ <eq-bed-c0>
which corrects the omitted mean terms in @Viotti2014 (detailed in @app-errata) and guarantees zero spurious frequency drift on flat beds. In the `:anchor` gauge, requiring $dot(x)_b (alpha_a, t) = A_b U_b - B_b m_b = 0$ at $alpha = alpha_a$ fixes $c_0 = -(S_D (nu) - C_D (m_b))(alpha_a) + (B_b m_b \/ A_b)(alpha_a)$. Substituting $nu$ and $U$ into the kinematic and dynamic boundary conditions gives the closed variable- and moving-bed evolution equations
$ y_t &= B U + A nu, \
  phi_t &= P U + (G^2 - P^2) / (2 J) - (U_0 A P) / J - g y + (sigma / rho) kappa - p_s / rho + b_0 (t). $ <eq-bed-evol>

#example("bathymetry_shoaling")

#drawing("bathymetry", caption: [Left: nonlinear wave interaction over a smooth submerged mound $b(X) = 1 - 0.28 exp(-2 sin^2 ((X - pi) \/ 2))$ ($L = 2 pi$ m, $g = 1 "m" \/ "s"^2$, initial amplitude $0.06$ m) at three instants, with the shaded seabed below. Right: moving-bed mechanical energy change $Delta cal(H)$ compared against cumulative dynamic seabed pressure work $integral_0^t integral_0^L (p_b - rho g b)(-b_t) d X d s$ for periodic uplift $b(X, t) = 1 - 0.06 sin^2 (1.2 t)(cos X + 0.25 cos 2 X)$.]) <fig-bathymetry>

== Exact moving-bed mechanical power balance

#theorem[
  Let $(y, phi)$ be a smooth $L$-periodic solution of the moving-bed conformal Euler system (@eq-bed-conj to @eq-bed-evol) with $p_s = 0$, $U_0 = 0$, and zero damping. Define the total water volume $V = L chevron.l y A + h A_b chevron.r$, the free-surface arc length $cal(L)(t) = integral_0^L sqrt(J) d alpha$, and the surface-referenced Hamiltonian
  $ cal(H) = rho L / 2 chevron.l phi G - Phi_b f + g y^2 A chevron.r + sigma L chevron.l sqrt(J) - A chevron.r, $ <eq-bed-energy>
  where $Phi_b (alpha, t) = Phi(alpha, -D, t)$ has Fourier modes $hat(Phi)_(b, n) = "sech"(k_n D) hat(phi)_n - (tanh(k_n D) \/ k_n) hat(f)_n$ (with zero mode $-D hat(f)_0$). Then the total fluid volume is strictly conserved, the displaced surface area tracks the bed motion, and the mechanical energy obeys the exact power balance
  $ (d V) / (d t) &= 0, quad (d V_"ex") / (d t) = -integral_0^L b_t (X, t) d X, \
    (d cal(H)) / (d t) &= integral_0^L (p_b (X, t) - rho g b(X, t)) (-b_t (X, t)) d X, $ <eq-moving-power>
  where $p_b$ is the total fluid pressure (hydrostatic plus dynamic) evaluated on the seabed $Y = -b(X, t)$. Equivalently, for the domain energy $E_"phys" := cal(H) - (rho g \/ 2) integral_0^L b(X, t)^2 d X$, one has $d E_"phys" \/ d t = integral_0^L p_b (X, t) (-b_t (X, t)) d X$. In particular, for any static bed ($b_t equiv 0$), both $V$ and $cal(H)$ are strictly conserved.
] <thm-moving-power>

#proof[
  _Step 1 (Conservation of total fluid volume and displaced area balance)._ In physical coordinates, the periodic fluid domain occupies $Omega_t = { (X, Y) : 0 lt.eq.slant X lt.eq.slant L, -b(X, t) lt.eq.slant Y lt.eq.slant y }$. Applying Green's theorem to $(0, Y)$ around the oriented boundary $partial Omega_t$ gives $V = integral_0^L (y A + h A_b) d alpha = L chevron.l y A + h A_b chevron.r$. Differentiating $V$ in time and integrating $y x_(alpha t)$ and $h x_(b, alpha t)$ by parts over the periodic interval $[0, L]$ yields
  $ (d V) / (d t) = L chevron.l A y_t - B x_t + A_b h_t + B_b x_(b, t) chevron.r. $
  On the free surface $A y_t - B x_t = G$. On the seabed, differentiating $h(alpha, t) = b(x_b (alpha, t), t)$ gives $h_t = b_t + b_X x_(b, t)$; multiplying by $A_b$ and using $b_X A_b = h_alpha = -B_b$ produces $A_b h_t + B_b x_(b, t) = b_t A_b = -f$. Consequently $(d V) \/ (d t) = L chevron.l G - f chevron.r = 0$, because setting $n = 0$ in @eq-bed-dn gives $hat(G)_0 = hat(f)_0$. Simultaneously, $d V_"ex" \/ d t = L chevron.l A y_t - B x_t chevron.r = L chevron.l G chevron.r = L chevron.l f chevron.r = -integral_0^L b_t (X, t) d X$.

  _Step 2 (Energy balance via Reynolds transport and Euler's momentum law)._ Define the physical domain energy relative to $Y = 0$:
  $ E_"phys" (t) := integral_(Omega_t) rho ( 1/2 |nabla Phi|^2 + g Y ) d X d Y + sigma (cal(L)(t) - L). $
  Evaluating the vertical integral of $g Y$ from $-b$ to $y$ gives $(rho g \/ 2) integral_0^L (y^2 A - h^2 A_b) d alpha$, so $E_"phys" = cal(H) - (rho g \/ 2) integral_0^L b(X, t)^2 d X$. Differentiating $E_"phys"$ by Reynolds's transport theorem, invoking the kinematic boundary condition $bold(v)_"boundary" dot bold(n) = bold(u) dot bold(n)$ on both boundaries, and substituting Euler's equation $rho (partial_t bold(u) + (bold(u) dot nabla) bold(u)) = -nabla (p + rho g Y)$ together with $nabla dot bold(u) = 0$ yields
  $ (d E_"phys") / (d t) = integral_(Omega_t) nabla dot (-p bold(u)) d X d Y + sigma (d cal(L)) / (d t) = -integral_(partial Omega_t) p (bold(u) dot bold(n)) d s + sigma (d cal(L)) / (d t). $
  On the free surface $p = -sigma kappa$ and $d cal(L) \/ d t = -integral_"surf" kappa (bold(u) dot bold(n)) d s$, so the free-surface pressure integral cancels $sigma d cal(L) \/ d t$ identically. On the seabed $Y = -b(X, t)$, the outward unit normal points downward ($bold(n)_b = (-b_X, -1) \/ sqrt(1 + b_X^2)$) and the seabed impermeability condition gives $(bold(u) dot bold(n)_b) d s = b_t d X$. Therefore
  $ (d E_"phys") / (d t) = integral_0^L p_b (X, t) (-b_t (X, t)) d X. $
  Adding the time derivative of $(rho g \/ 2) integral_0^L b(X, t)^2 d X$, which equals $rho g integral_0^L b(X, t) b_t (X, t) d X = -integral_0^L rho g b(X, t) (-b_t (X, t)) d X$, produces the third identity of @eq-moving-power.
]

#notation(key: "bathymetry")

# Can the opening angle account for the lost incident power?

[First-arrival calculation](onset.md) · [Geodesic check](onset.py) · [Earlier directional emission](../HDBLAST_AUTONOMOUS_SOURCE_20261228/kinetic.md)

**A narrowing cone can match the wave's initial pressure deficit at emission. It gives too little delay to match the decrease in the received ratio.** The mismatch in slope is about 1.039856 in AdS units. The angular eigenvalue cancels. This comparison assumes a regular round gap, massless collisionless propagation, no pre-existing radiation or early emitter returns, and classical geometric optics. It does not establish existence of a gravitating particle solution.

## Two different times

Use the [first-arrival notation](onset.md). Let $t$ be the proper age at emission and $u$ the outgoing null time at arrival. A radial ray has $u=t$. An oblique particle reaches the receiver later. On a single initial cone let $\mu_s$ be the cosine of the direction in the emitter frame. Its pressure-to-flux ratio equals $\mu_s$. Match the source moments with

$$
 d=1-\mu_s=\alpha t^2+O(t^3),\qquad
 L(t)=s(t)^3J_s(t)=L_2t^2+L_3t^3+O(t^4),\qquad L_2=e^3|f|^2>0 .
$$

Here $d$ is a cosine deficit, so the opening angle is of order $t$. Require a differentiable expansion for the arrival Jacobian below. The later integral comparison drops this condition. Directions are distributed uniformly in the tangential space. No microscopic source of such a cone is assumed.

## Clock shift and crossing rate

Let $\omega_s,\omega_R$ be the local particle energies, $\ell$ the conserved angular momentum magnitude and $\mathcal E=-p_u$ for affine momentum $p$. In the coordinates $ds^2=-aHdu^2-2a\,du\,dr+r^2d\Omega_3^2$ the outward null branch satisfies

$$
 p^r=\frac{\sqrt{\mathcal E^2-aH\ell^2/r^2}}{a},\qquad
 p^u=\frac{\ell^2}{r^2(\mathcal E+\sqrt{\mathcal E^2-aH\ell^2/r^2})}.
$$

The frame relations and angular momentum give

$$
 \mathcal E_s=\omega_s\frac{b+y\mu_s}{b+y},\quad
 \ell^2=s^2\omega_s^2(1-\mu_s^2),\quad
 \mathcal E_R=C\omega_R\frac{\sigma+k\mu_R}{\sigma+k}.
$$

Here $\mu_R$ is the positive arrival cosine. Even without a Killing vector, $d\mathcal E/d\lambda_{\rm aff}=-(\partial_u g_{ab})p^ap^b/2=O(d\,\omega_s^2)$ along sufficiently radial rays. Indeed $p^u=O(d\,\omega_s)$, $p^r$ stays positive of order $\omega_s$ and only the $uu$ and $ur$ metric coefficients vary with $u$. Bounded derivatives across a finite radial gap give $\mathcal E_R/\mathcal E_s=1+O(d)$ and $1-\mu_R=O(d)$. Consequently **the energy factor** $C\omega_R/\omega_s=1+O(d)$ contributes no first-order slope.

Integrating $du/dr=p^u/p^r$ with $a_0=1/b_0$ gives

$$
 u-t=Kd+O(td+d^2),\qquad
 K=\frac{e^2}{b_0}\left(\frac1e-\frac1{R_0}\right),\qquad
 \kappa=K\alpha .
$$

The leading term uses only initial positions and metric. Thus $u=t+\kappa t^2+O(t^3)$ and **the crossing factor** $dt/du=1-2\kappa u+O(u^2)$. The factors have different origins. For the outward intensity $j^+$, counting the same particles through each sphere gives

$$
 \frac{C^2 R^3 j^+(u)}{L(u)}
 =\frac{C\omega_R}{\omega_s}\frac{dt}{du}\frac{L(t)}{L(u)}
 =1-4\kappa u+O(u^2).
$$

One half of the slope comes from the crossing factor. The other half comes from sampling the rising emission at an earlier age. This result also holds for a fixed mixture of smooth cones with uniform expansions, replacing $\alpha$ by the mean weighted by the leading emitted power.

## Which observable distinguishes the sources?

For a returned positive power $j^-$ use the magnitude of its inward cosine. Denote flux-weighted means by brackets. The one-face moment identity is

$$
 j^+-\frac{P+j}{2}
 =\frac12\left[j^+\langle1-\mu_R\rangle+
 j^-\langle1-|\mu_{\rm ret}|\rangle\right].
$$

If the return has power $O(u^2)$ and cosine deficit $O(u^2)$, as for passive specular reflection of the narrow cone, the normalized ratio $\mathcal T$ therefore retains the slope $4\kappa$. The difference from the wave is

$$
 \Gamma=\delta-4\kappa=
 \frac1{2b_0}\left[
 \frac{3b_0^2}{2e}+\frac{15}4(R_0-e)
 +\frac{3+9b_0^2}4\left(\frac1e-\frac1{R_0}\right)
 +\frac{3m_0}4\left(\frac1{e^3}-\frac1{R_0^3}\right)\right]>0 .
$$

For $\bar\lambda=63$ the predicted particle slope is 1.23188841 and the wave slope is 2.27174411. For 35 they are 0.64741750 and 1.68727320. In each case $b_0\Gamma=134503/97200$ exactly. The difference concerns separately normalized ratios. A fit to raw pressures alone without a common clock relation or known emitted power is less constrained.

A broader return could change the slope. If matching $j$ gives $j^-/j^+=1+O(u)$, hiding the discrepancy in the normalized pressure and flux requires $\langle1-|\mu_{\rm ret}|\rangle=2\Gamma u+O(u^2)$. This costs other stresses. For positive massless streams, $E-P$ is the sum of the energy weights times $1-\mu^2$, so $E-P\ge4[j^+-(P+j)/2]$. The required difference would then be at least $(4\Gamma u+O(u^2))j^+$, while the wave has $E-P=\phi^\top\Lambda\phi/R^2=O(u^6)$.

## An integral test without a smooth angular distribution

For instantaneous specular reflection with returned energy at most the incident energy, each incident ray contributes at least $\mu_R$ times its incoming flux to $(P+j)/2$. Suppose the fresh outward distribution is arbitrary, with mean emitted deficit $\langle d\rangle=\alpha t^2+o(t^2)$ and the stated initial power. No cancellation with an incoming beam at the emitter is allowed in these prescribed moments.

Weight by $(U_*-u)_+$, where $U_*$ is a small positive end time. At $0\le t\le U_*$ split the emitted measure at $d=\sqrt{U_*}$. For smaller deficits the uniform delay estimate gives loss of weight at most $(K+o(1))d$. Clock-corrected energy and arrival cosine cost at most another $O(U_*d)$. The crossing Jacobian disappears when integrating over emitted particles. Discarding all contributions at larger deficits costs at most $U_*\le\sqrt{U_*}d$ per unit emitted energy. Additional crossings contribute nonnegatively under the same specular rule. Thus

$$
 \int_0^{U_*}(U_*-u)\,[L(u)-C^2 R^3(P+j)/2]\,du
 \le (K+o(1))\int_0^{U_*} L(t)\langle d\rangle\,dt
 =\frac{\kappa L_2}{5}U_*^5+o(U_*^5).
$$

The wave requires $\delta L_2 U_*^5/20+o(U_*^5)$, strictly above this limit. This is a bound on a weighted integral. No pointwise smoothness of the particle flux at the receiver follows.

## Independent flight-time control

Run **python3 -IB onset.py**. The control freezes the two endpoints in the initial Schwarzschild–AdS metric and uses Killing energy to integrate the exact delay and its derivative. With $B^2=e^2(1-\mu_s^2)/b_0^2$ it evaluates

$$
 u-t=b_0\int_e^{R_0}\frac{(1-h_0 B^2/r^2)^{-1/2}-1}{h_0}\,dr .
$$

For $L(t)\propto t^2$ and $\bar\lambda=63$, at $t=10^{-5}$ it obtains $(u-t)/t^2\simeq0.30797210$ and the normalized incoming loss slope 1.23187419. This checks the flight and rate factors in a prescribed geometry. It does not evolve an oblique gas with its own gravity or quantify finite-time errors in the moving system.

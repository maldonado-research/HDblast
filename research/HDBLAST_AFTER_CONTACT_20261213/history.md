# The first 20,000 conformal time units of the coupled shell

**The electric field transfers a small, strictly positive amount of work to the charged sector.** For the preparation and subtraction below, the work is between **0.164% and 0.182% of the final electric energy**. The spinors, scalar, geometry and two waves evolve together. The proof isolates a linear response term inside the nonlinear equations and bounds the error on the actual trajectory.

This work includes reversible polarization. It excludes the magnetic part of the wave energy from the denominator and excludes the separate mass work from the numerator. The ratio is sensitive to the finite subtraction convention. It cannot be interpreted as a fraction converted into real particles or heat.

## 1. Setup and result

Use the [local shell equations](../HDBLAST_INITIAL_STATE_20261213/logshell.md), the [contact data](../HDBLAST_INITIAL_STATE_20261213/contact.md), and the two orthonormal wave profiles of [the earlier study](../HDBLAST_PAIR_SOURCE_20261213/cone.md). In its conformal clock $\eta$ take $T=20000$. Use either incident history at either resolution and either contact gap convention. Take $|x_0|^2=10^{-35}$, $y_0=0$, $K\le2.5\times10^{10}$ and $K\ge10^8$ for either placement of the maxima, relaxed to $K\ge4\times10^6$ for separated maxima. These cutoffs are fixed throughout each evolution.

Write $\mathcal P$ for the spatial wave matrix at a site, with $\|\mathcal P\|\le\sqrt{13}$ and $\langle\mathcal P^\top\mathcal P\rangle=I$. Then
$$
 x'=cy,\quad (1-Z)y'=(g-c)x-\mathcal J,\quad
 c=\operatorname{diag}(c_3,c_{12}),\quad
 \widetilde{\mathcal J}=\mathcal J-Zy',\qquad
 Z=\frac{\kappa}{3}\log K,\quad \kappa=\frac{q^2}{2\pi^2},\quad q=.303 .
$$
Here $\mathcal J$ projects the local spatial current onto the two waves, and $g=B\alpha u/\lambda$. The radius ratio is $\alpha$, $u$ is scalar velocity and $m=\mu\alpha$ with $.28611<\mu<.28612$. The initial graph is specified below. We prove
$$
 \sup_{[0,T]}|y'|<6\times10^{-19},\qquad
 1.2\times10^{-15}<|y(T)|<3.3\times10^{-15},
$$
$$
 .00164<
 \frac{\int_0^T y\cdot\widetilde{\mathcal J}\,d\eta}{|y(T)|^2/2}
 <.00182.
$$
This is a finite-cutoff estimate. No uniform limit for the coupled evolution at arbitrarily large $K$ is used.

## 2. Initial graph and shell bounds

At one position write $F'=\mathcal P y$, $F(0)=0$, $h=(p+F,m)$, $v=h'$, $a=v'$, $\omega=|h|$, $r=|p|$, $w=\omega_0=\sqrt{r^2+\mu^2}$. The notation $a$ here denotes a four-vector. Let $P,N$ be the positive and negative projectors of the Dirac Hamiltonian $\Gamma(h)$. The two occupied states start on the graph over $N_0$ of
$$
 J=\frac{P_0\Gamma(v_0)N_0}{4iw^2}
   +\frac{P_0\Gamma(\widehat a_0-3\mathbf{1}_{r\ge R}(\omega'_0/w)v_0)N_0}{8w^3},
 \quad R=10^6,\quad
 \widehat a_0=(\mathcal P\operatorname{diag}(b_n(r))y'_0,\ \mathbf{1}_{r\ge R}m''_0).
$$
The estimates need only real radial multipliers $|b_n|\le2$ for the spatial correction. They cover the original choice $\mathbf{1}_{r\ge R}$ and the frequency-dependent preparation when its multipliers obey this bound. Assume the self-consistent contact in the stated initial box of the contact construction.

At contact the graph with spatial correction set to zero has vanishing electric current by momentum symmetry. The change of projector in operator norm is bounded by the change of slope as in the [contact proof](../HDBLAST_INITIAL_STATE_20261213/contact.md). The trace against any unit Clifford direction costs a factor four, and spatial projection is a contraction in normalized $L^2$. With $\delta_0=3\times10^{-26}$ this gives
$$
 |\mathcal J_0|\le\kappa\int_0^K r^2 w^{-3}dr\,|y'_0|
 \le26\kappa |y'_0|,\qquad
 |y'_0|\le\frac{\|c\||x_0|}{1-Z-26\kappa}<\delta_0.
$$
Here $\kappa<.005$, $0<Z<.04$, $\|c\|\le c_*=5.65\times10^{-9}$. With the original contact bound $|m''_0|<1.4\times10^{-15}$, this implies $\|J\|\le j/w^2$, $j=7.5\times10^{-15}$, using $w\ge R$ on the mass correction. Thus the initial excitation satisfies the earlier shell allowance.

The [checker](history.py) repeats the scalar knot enclosures from [the archived code](../HDBLAST_PAIR_SOURCE_20261213/previous/excursion.py) up to $T$. In proper time $t$, $\lambda\,dt=\alpha\,d\eta$ and $.9999<\alpha\le1$. Every box touching the resulting terminal range is included. On the full prefix
$$
 |j_{\rm in}|<1.72,\quad |u|<.0095,\quad -3\times10^{-8}<g<.11,\qquad
 500<\int_0^Tg\,d\eta=B\phi(T)<850 .
$$
In the earlier shell inequality for $\dot H$ the lower bound is larger than $-.14-j_{\rm in}^2-(j_{\rm in}-b_su)^2$ and the upper bound is $.009$. With $b_s<151$ this gives $|\dot H|<14$, $|H|<.00067$, $|m'|<4.3\times10^{-13}$ and $|m''|<2\times10^{-17}$.

Work until the first proposed equality $|y'|=d=6\times10^{-19}$ or the deadline. The following constants apply on this prefix:
$$
 |x|\le |x_0|+c_*T^2d/2<X=3.85\times10^{-18},\quad
 |v|\le V=5\times10^{-13},\quad
 |a|,|\widehat a_0|\le A=2.3\times10^{-17},\quad
 |h-h_0|\le D=TV=10^{-8},\quad \omega\ge .999w .
$$

## 3. The response terms

Let $\beta=1-r^2/(3w^2)$ and define
$$
 S(\tau)=\kappa\int_0^K \frac{r^2\beta}{w^2}\sin(2w\tau)\,dr,\qquad
 G(\tau)=\kappa\int_0^K \frac{r^2\beta}{2w^3}\cos(2w\tau)\,dr .
$$
Convolution below runs from contact to the observation time. Sections 5 and 6 prove the two uniform error bounds
$$
 |\mathcal J-S*y'|<E=9\times10^{-21},
 \qquad
 \left|\int_0^\eta\widetilde{\mathcal J}\,ds-\chi_K y(\eta)+(G*y')(\eta)\right|
 <U=2.2\times10^{-21}.
$$
Here $s$ is a dummy conformal time. With $z=K/\sqrt{K^2+\mu^2}$, direct integration gives
$$
 \chi_K=G(0)-Z=\frac\kappa3
 \left[\operatorname{asinh}(K/\mu)-z+z^3/6-\log K\right],
 \qquad .001722<\chi_K<.001724 .
$$
Although $G'=-S$, integrating the first error bound in absolute value would lose a factor of $T$. The second estimate controls the time primitive directly.

In the variable $w$ the sine weight without $\kappa$ is $x(1-x^2/3)$, $x=r/w$, increasing from zero to at most one. Integration by parts gives $|S|\le\kappa\min(K,1/\tau)$ and $\|S\|_{L^1[0,T]}\le.18$. The cosine weight is
$$
 f(w)=x(1-x^2/3)/(2w)\le1/(4\mu)<.9 .
$$
It has a single maximum since the derivative in $x$ has the sign of $1-3x^2+4x^4/3$. Thus $|G|\le\kappa\min(13,.9/\tau)$ and $\|G\|_{L^1[0,T]}\le.063$. The absolute bound 13 uses $\int r^2w^{-3}dr\le26$ over the ball.

## 4. Consequences for the coupled solution

The first response estimate gives
$$
 (1-Z)|y'|\le X(.11+c_*)+.18d+E<.96d .
$$
Hence the proposed equality cannot occur. Integrating the same equation using the convolution inequality and $\int_0^T(|g|+c_*)\,ds<851$ gives
$$
 \int_0^T|y'|\,ds\le (851X+TE)/(.96-.18)<4.5\times10^{-15}.
$$
Write $e=\int_0^\eta\widetilde{\mathcal J}\,ds-\chi_Ky$. By Section 3, $e=-G*y'+u_e$ with $|u_e|<U$ and $|e|<U+.063d=4\times10^{-20}$. Integrating the wave equation yields
$$
 (1+\chi_K)y(T)=\int_0^T(g-c)x\,ds-e(T).
$$
Its norm is below $851X+4\times10^{-20}$. For a lower bound project on the initial magnetic direction. Its component in $x$ is at least $|x_0|-c_*T^2d/2$. Thus the projection of the right side exceeds
$$
 500(|x_0|-c_*T^2d/2)-XT(6\times10^{-8}+c_*)-4\times10^{-20}.
$$
This proves the claimed bounds on $|y(T)|$ and $|e(T)|/|y(T)|<.000034$.

Integration by parts gives
$$
 \int_0^T y\cdot\widetilde{\mathcal J}\,ds
 =\chi_K |y(T)|^2/2+y(T)\cdot e(T)-\int_0^T y'\cdot u_e\,ds+\mathcal Q ,
 \qquad \mathcal Q=\int_0^T y'\cdot(G*y')\,ds .
$$
Reflect the time triangle to a square using evenness of the cosine. With $y'$ extended by zero outside the interval,
$$
 0\le\mathcal Q=\frac\kappa2\int_\mu^{\sqrt{K^2+\mu^2}} f(w)
 \left|\int_0^T y'(s)e^{2iws}\,ds\right|^2dw
 \le\frac{\kappa\pi}{16\mu}\int_0^T|y'|^2ds .
$$
The final step uses Plancherel on positive frequencies of a real vector and the change of variable $2w$. Bounding the last integral by $d\int|y'|$ gives the work interval in Section 1.

## 5. Exact spinor identities

Use [the parallel frame](../HDBLAST_INITIAL_STATE_20261213/current.md) $W'=[P',P]W$, $W_0=I$, and $C$ the evolving occupied projector. Let
$$
 L=P_0 W^\dagger C W N_0,\qquad
 B_1=-P_0W^\dagger\Gamma(v)WN_0/(2\omega),\qquad
 L_1=-B_1/(2i\omega).
$$
Write $D_{\rm diag}=W^\dagger C W-N_0-L-L^\dagger$. While its norm stays below $1/2$, projection gives $\|D_{\rm diag}\|\le2\|L\|^2$ by squaring the diagonal blocks. The commutator equation gives
$$
 L'+2i\omega L=-B_1+\mathcal R,\qquad
 \|\mathcal R\|\le2\|B_1\|\|D_{\rm diag}\|.
$$
For $\Theta_{ts}=\int_s^t\omega\,d\eta$ with conformal arguments in this section,
$$
 L(t)=L_1(t)+e^{-2i\Theta_{t0}}[L(0)-L_1(0)]
       +\int_0^t e^{-2i\Theta_{ts}}[-L_1'(s)+\mathcal R(s)]\,ds,
$$
$$
 L_1'=\frac{P_0W^\dagger\Gamma(a-3(\omega'/\omega)v)WN_0}{4i\omega^2}.
$$
The derivative follows by the Clifford commutator in [the contact calculation](../HDBLAST_INITIAL_STATE_20261213/contact.md). The initial off-diagonal block differs from $J$ by at most $j^3/w^6$. Since $\|B_1\|\le V/w$, $\|W-I\|\le D/w$, $\|L_1\|\le V/(3w^2)$ and $\|L_1'\|\le A/(3w^2)$, continuity gives
$$
 \|L\|\le l/w^2,\qquad l=4\times10^{-13},\qquad
 \|\mathcal R\|\le4Vl^2/w^5.
$$
Indeed for this trial bound, $w^2\|L\|$ is bounded above by $V/3+TA/3+A/(8\cdot .28)+j^3/.28^4+4TVl^2/.28^3<l$. Here $A$ also bounds the corrected initial vector in the graph. The diagonal norm stays strictly below $1/2$.

Test the four-component current against any real unit vector $b$ and let $D_b=N_0W^\dagger\Gamma(b)WP_0$. The off-diagonal contribution is $2\operatorname{Re}\operatorname{tr}(D_bL)$, and the diagonal part costs at most $8l^2/w^4$. The $L_1$ term in the current vanishes by
$$
 \operatorname{tr}[\Gamma(b)P\Gamma(u)N]=2 b\cdot\Pi_h u,\qquad
 \Pi_h=I-hh^\top/\omega^2 .
$$
Its time primitive uses instead
$$
 Q_b=\operatorname{Re}\left[i\operatorname{tr}(D_b L)/\omega\right],\quad
 Q_b'=2\operatorname{Re}\operatorname{tr}(D_b L)+
 \operatorname{Re}i\operatorname{tr}\big[(D_b/\omega)'L+D_b\mathcal R/\omega\big] .
$$
The $B_1$ trace is real before multiplication by $i$ and $\|(D_b/\omega)'\|\le3V/w^2$.

## 6. Error bounds for the two response terms

First keep the unperturbed directions and frequency in the convolution, replacing $W,\omega,\Theta_{ts}$ there by $I,w,w(t-s)$ and dropping the quadratic part in $L_1'$. The leading vector current integrand is then $\Pi_{h_0}a(s)\sin(2w(t-s))/w^2$. The corresponding term in $Q_b$ is the projection of $-\Pi_{h_0}a(s)\cos(2w(t-s))/(2w^3)$. The $L_1$ contribution to $Q_b$ before approximation is the projection of $\Pi_h v/(2\omega^3)$. The second graph correction contributes $\Pi_{h_0}\widehat a_0\cos(2wt)/(2w^3)$ to the leading current and $\Pi_{h_0}\widehat a_0\sin(2wt)/(4w^4)$ to its primitive. Angular averaging at fixed radius gives the spatial part $\beta I$ and zero spatial-mass cross terms in $\Pi_{h_0}$. Projecting on the waves therefore gives the two response terms of Section 3. The initial spatial velocity is zero. The small initial spatial acceleration terms are charged as errors.

**Phase control.** Replacing the phase inside the convolution requires radial cancellation. Write $\tau=t-s$, $\varphi=2(\Theta_{ts}-w\tau)$. Along each ray $|\varphi|\le2\tau D$ and $\int_0^K|\partial_r\varphi|\,dr\le4\tau D$. To verify the latter, interpolate along $h_0+\sigma(h-h_0)$, $0\le\sigma\le1$. For the interpolated norm the mixed radial and $\sigma$ derivative is bounded by $(\mu+D)D/(.999w)^2$ by projecting the radial unit vector perpendicular to the interpolated direction. Its integral in $r$ is below $2D$.

After changing the radial variable to $w$, the unperturbed current weight is $(r/w)\Pi_{h_0}$. It vanishes at the lower endpoint, has norm at most one and total variation at most $1+\pi/2$ since the unit direction rotates through at most $\pi/2$. Multiplication by $e^{-i\varphi}-1$ and integration by parts against $e^{-2iw\tau}$ cost at most $(1+1+\pi/2+2)D<6D$. For the primitive the extra $1/(2w)$ gives $(1+2+\pi/2+2)D/(2\mu)<13D$. At $\tau=0$ the phase error vanishes.

**Accounting for the remaining errors.** Write $I_3=26\kappa$ and $I_n=3\kappa/.28^{n-4}$ for $n\ge4$. These majorize $\kappa\int_0^K r^2w^{-n}\,dr$, since $\int_0^\infty r^2w^{-4}dr=\pi/(4\mu)$. The following bounds already include spatial projection. All spatial errors are uniform before projection except the leading initial electric terms which use $\|\operatorname{diag}(b_n)\|\le2$ after projection.

| Source | Current error | Primitive error |
|---|---:|---:|
| Diagonal and derivative of $D_b/\omega$ | $8l^2 I_4$ | $T(8l^2+6Vl)I_4$ |
| Initial projector normalization | $4j^3 I_6$ | $5j^3 I_7$ |
| $\mathcal R$ | $16TVl^2 I_5$ | $32TVl^2 I_6$ |
| Terminal $L_1$ coefficient | 0 | $4DV I_4$ |
| Initial graph coefficients and phase | $(1.5V^2+DA)I_4+TDA I_3$ | $(2V^2+2DA)I_5+TDA I_4$ |
| Initial electric correction | $\delta_0 I_3$ | $\delta_0 I_4$ |
| Convolution coefficients | $T(8DA+4V^2)I_3$ | $T(5DA+3V^2)I_4$ |
| Convolution phase | $6\kappa DTA$ | $13\kappa DTA$ |

For clarity, each off-diagonal trace costs at most twice the operator norm by rank. Each transported Clifford matrix changes by at most $2D/w$. A factor $\omega^{-n}$ differs from $w^{-n}$ by at most $nD/(.999w)^{n+1}$. For the convolution current the two transported matrices and $\omega^{-2}$ thus cost at most $(4/.999^2+2/.999^3)DA/w^3$, and the term with $\omega'v$ costs $3V^2/(.999w)^3$. For its primitive use half these trace weights and one further inverse frequency at the endpoint. For the terminal term $\|\Pi_h-\Pi_{h_0}\|\le D/(.999w)$, and the initial $L_1$ term at contact is exact. For the initial graph only the terminal test matrix moves, and the phase difference is at most $2TD$. These estimates give the table by integration. The [rational checker](history.py) verifies that the columns sum to less than $E$ and $U$ respectively.

The finite estimates retain the motion of the shell and the full coherent current of the local model. They do not restore magnetic forces on the spinors or particle transport between sites. The interval ends before the large pulses of the earlier kinetic histories.

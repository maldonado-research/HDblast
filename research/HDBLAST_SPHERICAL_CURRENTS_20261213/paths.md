# Can particle motion reverse the transfer on a prescribed field history?

A charge can sample a different part of the field as it moves. Its partner travels the other way. For a pair born together with opposite momenta, **the correction to their combined projected conduction current starts at second order** in a common multiplier of angular motion and magnetic force. Charge separation can be first order.

We can bound the change in long-wave work over **all cold births** on four prescribed histories. The local comparator holds particles at their birth positions and omits the magnetic force. Both calculations use the same interpolated fields and source.

| Geometry | Pulse | End time $s$ | Local $K_3$ (numerical) | Bound on absolute work change |
|---|---:|---:|---:|---:|
| Coincident maxima | 0 | 705360 | $-6.780\times10^{-7}$ | $5.2\times10^{-9}$ |
| Coincident maxima | 1 | 745008 | $-1.040\times10^{-5}$ | $3.9\times10^{-8}$ |
| Disjoint maxima | 0 | 745008 | $+2.854\times10^{-3}$ | $2.0\times10^{-4}$ |
| Disjoint maxima | 1 | 745008 | $+2.093\times10^{-3}$ | $5.2\times10^{-5}$ |

The ceilings are less than 7.1% of the corresponding [numerical local work magnitudes](local.md). Thus the direct effect of streaming and magnetic deflection is too small to change those signs if the local integration errors stay below the remaining margins. A negative sign means energy supplied to the long wave. The first row samples a transient gain before its later change of sign. No such protection follows near a zero of cumulative work.

**Scope.** Use independent linear interpolation in $s$ of the stored comoving amplitudes $x_n,y_n$ and radius ratio $\alpha$ in [paths.npz](paths.npz). Use the same fresh pair source everywhere in both calculations, zero initial kinetic momentum, and no collisions or escape. The comparison prescribes fields throughout. It excludes changes to the fields from the transported charge and current, other harmonics, longitudinal fields, and modifications of the birth process. Interpolation can itself break differential field identities. This is a bound on a kinetic correction at fixed inputs. It does not bound the error of a closed Maxwell calculation or certify the numerical local work.

## Equations along a trajectory

Write $d\eta=ds/\alpha$, $h=1/(a_0\lambda)$, $Y=\sum_n y_n V_n$ and $X=\sum_n x_n V_n$. The positive curl convention has $dx_n/d\eta=nh y_n$ in the mode equations, so the physical magnetic field in these comoving units is $-X$ by Faraday's law. For the [spherical profiles](https://github.com/maldonado-research/HDblast/blob/72dbf3ffa07ccda5e2dc5492b1dc396ff2fda21e/research/HDBLAST_TWO_WAVES_20261213/spatial.md) take the global orthonormal frame $E(z)$ on the unit three-sphere with columns

$$
e_1=(-\bar z_2,\bar z_1),\qquad e_2=i e_1,\qquad e_3=iz .
$$

In this frame $V_n=(\mathrm{Re}\,P_n,-\mathrm{Im}\,P_n,0)$ with $P_3=\sqrt2 z_1$, $P_{12}=\sqrt{11}z_k^{10}$, where $k=1$ for coincident maxima and $k=2$ for disjoint maxima. We use the same polynomial and frame formulas on the unit ball in $\mathbb R^4$ for estimates. For constant $v$, the real-linear map $z\mapsto E(z)v$ is skew and has norm $|v|$ on every unit vector. Its square is $-|v|^2 I$. Hence the curves of this fixed vector field are great circles and the connection term acting on a momentum parallel to the velocity vanishes in this frame.

For charge sign $\sigma=\pm 1$, write physical comoving kinetic momentum in scaled units as $\sigma p_\sigma$, $v=p/\omega$, $\omega^2=|p|^2+\mu^2\alpha^2$. Insert a scalar multiplier $\kappa$ on both transport terms. Primes denote derivatives in $\eta$.

$$
 z_\sigma'=\sigma\kappa h E(z_\sigma)v_\sigma,\qquad
 p_\sigma'=Y(z_\sigma)-\sigma\kappa v_\sigma\times X(z_\sigma).
$$

The force does work at rate $Y\cdot v_\sigma$. Contraction contributes $\mu^2\alpha\alpha'/\omega_\sigma$ to the energy derivative. Projecting the transported current against $V_n$ gives the conduction factor $V_n(z_\sigma)\cdot v_\sigma$. Summing over birth labels counts particles directly and includes spatial concentration without an extra Jacobian.

At $\kappa=0$ write $z_b,p_0,v_0$ for the reference solution. Because the sign-normalized initial data agree, $\kappa\mapsto-\kappa$ interchanges the two trajectories. The pair mean of the conduction factor is even, with vanishing linear variation by smooth dependence on $\kappa$ at positive mass. This holds for rotating fields too. The signed charge density tested against a smooth function is odd. Keeping the current to first order would therefore still require checking the charge density and Gauss's law.

## Bounding the full change at $\kappa=1$

Let $A_X$ bound $|X|$, $L_X,L_Y$ bound the first derivatives in $z$ and $H_Y$ bound the second derivative of $Y$. Bounds on the unit ball are

$$
\begin{aligned}
 A_X&=1.415|x_3|+3.317|x_{12}|,\\
 L_X&=1.415|x_3|+33.18|x_{12}|,\qquad
 L_Y=1.415|y_3|+33.18|y_{12}|,\\
 H_Y&=299|y_{12}|.
\end{aligned}
$$

Integrals below start at birth. Unit speed and the force law give

$$
 |z_\sigma-z_b|\le\delta=h(\eta-\eta_b),\qquad
 |p_\sigma-p_0|\le D=\int (L_Y\delta+A_X)\,d\eta .
$$

Normalize the four-vector $(p,\mu\alpha)$ to obtain $n$. Put $d=|p_\sigma-p_0|/\omega_0$. Then $|v_\sigma-v_0|\le2d$ and the error after the linear term of $n$ about $n_0$ is at most $2d^2$. To see the second estimate, write $t=\omega_\sigma/\omega_0$, $c=n\cdot n_0$. The linear term is the projection of $(p_\sigma-p_0,0)/\omega_0$ perpendicular to $n_0$. The squared remainder is

$$
 (1-c)^2+(1-t)^2(1-c^2),\qquad
 d^2=(1-t)^2+2t(1-c).
$$

If $c\ge0$, then $d^2\ge1-c^2\ge1-c$. If $c<0$, then $d^2\ge1$ and the remainder squared is at most $2d^2(1-c)\le4d^4$.

### Exact angular integral

For cold births, $p_0=V_3(z_b)\int y_3 d\eta+V_{12}(z_b)\int y_{12}d\eta$. Write $b,c$ here for the magnitudes of those two terms. At fixed $t_r=|z_k|^2$ the relative angle $\psi$ is uniform, and $t_r$ itself is uniform on $[0,1]$. Either impulse sign can be absorbed by shifting $\psi$. With $m=\mu\alpha$ the angular average is

$$
 \left\langle \omega_0^{-2}\right\rangle
 =\left\langle(m^2+b^2+c^2+2bc\cos\psi)^{-1}\right\rangle
 =\frac1{\sqrt{[m^2+(b-c)^2][m^2+(b+c)^2]}} .
$$

The last equality follows by substituting $\tan(\psi/2)$. This identity retains the small measure of near-cancellation directions. Simply applying the worst direction to every particle would weaken the estimate.

### Pair averages and the work bound

Use a bar for the arithmetic mean over the two charges. For a fixed birth time and radial coordinate, let $\|\cdot\|_2$ denote the root mean square over all initial angles **without** a production weight. Take $1/w\ge\|1/\omega_0\|_2$. Define

$$
\begin{aligned}
 U&=\min(2,2D/w),\\
 Z&=h\int(\delta+U)\,d\eta,\\
 M&=\int (L_Y Z+H_Y\delta^2/2 + L_X\delta + A_X U)\,d\eta .
\end{aligned}
$$

Here $U$ bounds $\|v_\sigma-v_0\|_2$. In the mean position equation the zeroth-order velocities cancel. Linearity of the frame and the triangle inequality give $\|\bar z-z_b\|_2\le Z$. Expanding the electric field about $z_b$ bounds the mean electric force change by $L_Y Z+H_Y\delta^2/2$ in this norm. Subtracting $v_0\times X(z_b)$ in the magnetic terms gives the last two terms of $M$. Thus $\|\bar p-p_0\|_2\le M$. The normalization estimate and Cauchy–Schwarz yield

$$
 \langle|\bar v-v_0|\rangle\le C=\min(2,M/w+2D^2/w^2).
$$

Finally $V_3$ is linear in the ambient coordinates. Expand its product with velocity into the two mean changes and a cross term. The absolute pair-averaged change of the long current, then averaged over angles, obeys

$$
 \left\langle\left|\overline{V_3(z_\sigma)\cdot v_\sigma}-V_3(z_b)\cdot v_0\right|\right\rangle
 \le J_* = 1.415\min(2,C+Z+\delta U).
$$

The source is not uniform over angles. At birth multiply the last bound by an **upper** production rate over those angles. Taking $F\ge |Y(z_b)|$ and $\mu\alpha>.285$, the rate counting both charges per unit $\eta_b$ satisfies

$$
 \frac{q^2}{2\pi^3}|Y(z_b)|^2e^{-\pi\mu^2\alpha_b^2/|Y(z_b)|}
 \le .00149 F^2e^{-.255/F}.
$$

Integrate $J_*|y_3|$ over observation time, multiply by this birth bound and integrate over $dt_r\,d\eta_b$. Birth energy and its modal allocation are identical for both calculations, leaving only conduction in the difference.

## Arithmetic checks

The [envelope checker](envelope.py) uses the following upper and lower sums.

* Bound each duration by $\Delta s\le\Delta\eta\le1.002\Delta s$. Actual field components and their absolute values are bounded by their endpoint ranges under linear interpolation. Use $h<4.72\times10^{-10}$. For births before the first stored point at or above $s=400000$, use the global rate bound and $J_*\le2(1.415)$ throughout.
* Partition $t_r$ into dyadic bins. Bound the long amplitude by integer square roots at spacing $2^{-24}$ and the short amplitude by $3.316\,t_{\min}^5$ and $3.317\,t_{\max}^5$. For either signed impulse, enclose positive and negative parts separately. Count only complete intervening time intervals for their lower sums and include both endpoint intervals in full for their upper sums. Subtract the opposite upper sum from each lower sum and take the maximum with zero to bound the absolute impulse below. The larger upper sum bounds it above.
* If $b,c$ have respective bounds $[l_3,u_3]$ and $[l_{12},u_{12}]$, bound $|b-c|$ below by $\max(0,l_3-u_{12},l_{12}-u_3)$ and $b+c$ by $l_3+l_{12}$. Use the angular formula with $m=.285$. All other time sums use nonnegative upper bounds. No paths or angles are sampled for this envelope.
* Replace $e^{-x}$ by $(1+\min(x,90)/2^{14})^{-2^{14}}$ from above. The computation assumes ordinary binary64 round-to-nearest for basic operations and square roots, with floating-point exceptions enabled. It brackets signed subtractions by guarding positive and negative sums before subtraction and guarding the result afterward. It uses relative margins $2^{-20}$ on those sums, profile products entering differences, the angular denominator, production and final sum. The short profile multipliers and physical constants have additional slack. For scale, each cumulative sum has at most 3200 terms, the final sum fewer than 225000, and the 14 repeated squares amplify a relative error in the initial reciprocal by at most about 16384. Even a conservative chain of $10^8$ factors $1\pm2^{-52}$ changes a positive product by less than $2.3\times10^{-8}$. The checker uses guarded numerical arithmetic, without a formal machine proof.

## Individual trajectories and special positions

As a separate check, [paths.py](paths.py) solves the three-dimensional Lorentz equations from $s=432000$ to $745008$ using **cubic splines** through the stored amplitudes. These tests use a smooth interpolation distinct from the linear histories in the bound. At $t_r=.9$, $\psi=\pi/2$, launch a cold pair and integrate the per-particle long work $\int y_3 V_3\cdot v\,d\eta$.

| Placement | Pulse | No motion | Half the signed difference between partners | Change of pair mean |
|---|---:|---:|---:|---:|
| Coincident | 0 | 1.24673 | .013996 | $+2.541\times10^{-7}$ |
| Coincident | 1 | .806824 | −.014151 | $-1.749\times10^{-7}$ |
| Disjoint | 0 | 96.3964 | .378528 | $-1.639\times10^{-5}$ |
| Disjoint | 1 | 66.7971 | .302418 | $-9.479\times10^{-6}$ |

The individual work differences can be much larger than the change in their mean. These figures carry no birth weights. The solver also launches at the short-wave maximum and tests a transverse pair with $|p_b|^2=|Y_b|/\pi$. It checks radius and energy, halves the maximum time step from 500 to 250, and compares the full correction with four times that at half strength of both transport terms. These are numerical spot checks only.

An exact check is available at coincident maxima. Launch cold at $(1,0)$ with nonnegative electric amplitudes throughout. Both charges follow the real great circle $(\cos\chi,\pm\sin\chi)$. The magnetic force vanishes because both profiles are parallel to the path. The angular distance after $s=400000$ and through $745008$ is at most $d=345008/(4.69\times452540941)$ if $a\ge4.69$. For births in this interval the signed momenta along the path equal the integrals of $\sqrt2 y_3\cos\chi+\sqrt{11}y_{12}\cos^{10}\chi$. Each is between $\cos^{10}(d)$ times the local momentum and the local momentum itself. Speeds obey the same ratio bound. Including the profile factor gives at most $(10+j)d^2/2$ relative reduction of a nonzero projected current, below $1.46\times10^{-7}$ for $j=1$ and $2.65\times10^{-7}$ for $j=10$. This comparison requires the stated field signs.

At disjoint maxima launch instead at $(0,1)$, a node of the long wave. Write the trajectories as $(-\sigma\sin(h\xi_\sigma),\cos(h\xi_\sigma))$. Their scalar signed momenta solve

$$
 \xi_\sigma'=v(p_\sigma),\qquad
 p_\sigma'=\sqrt{11}\,y_{12}\cos^{10}(h\xi_\sigma)-\sigma\sqrt2\,y_3\sin(h\xi_\sigma).
$$

For a fixed history, expand at $h=0$. Write $p_\sigma=p_0-\sigma h p_1+O(h^2)$ and similarly for $\xi$. The first variations satisfy $p_1'=\sqrt2\, y_3\xi_0$, $\xi_1'=v_p(p_0)p_1$, with zero initial data. Hence the mean projected long current is $\sqrt2\,h^2(\xi_0\xi_1)'+O(h^4)$. With nonnegative $y_3,y_{12}$ the leading contribution is dissipative even though the field projection at birth is zero.

Run both checks with NumPy and SciPy installed.

    python -I -B envelope.py
    python -I -B paths.py

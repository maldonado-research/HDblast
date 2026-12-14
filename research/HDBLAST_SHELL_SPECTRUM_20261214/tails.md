# How much tensor power can lie beyond the computed degrees?

A compact source contains arbitrarily high angular degrees. A finite simulation cannot simply discard them when asking about a much shorter wavelength. Here a spatial bound on the whole uncomputed source tail is combined with energy estimates for **both the value and the conformal velocity** of the resulting perturbation. No continuation of a numerically fitted spectral slope is used.

## Quantities and scope

Use a single matched source with $(p,m)=(12,6)$ or $(6,2)$, angular radius $\rho=2/235$, AdS length one and [integrated squared stress](../HDBLAST_FRONT_DETECTION_20261214/design.md#equal-integrated-squared-stress) $\mathcal B=1$. These are linear response units. All power bounds scale with $\mathcal B$ when rescaling the applied stress. The shell metric convention is $\delta g_{ij}=2a^2 H_{ij}$. Use real TT harmonics orthonormal on the unit three-sphere of volume $V_3=2\pi^2$. In a sum over $n\ge N$, include both curl signs and every degeneracy label at shifted degree $n=\ell+1$.

For $N\ge3073$, [tails.py](tails.py) provides the following ceilings.

| Column | Quantity |
|---|---|
| stress_upper | $\sum_{n\ge N}\int a^3|\Pi_n|^2\,d\tau$ over the full drive |
| H2_upper | $\sum_{n\ge N}|H_n|^2/V_3$ |
| gradient_upper | $\sum_{n\ge N}(n^2-1)|H_n|^2/V_3$ |
| velocity_upper | $\sum_{n\ge N}|H_n'|^2/V_3$ |

The prime denotes the dimensionless shell conformal clock $dt=d\tau/a$, reset at launch. The last three bounds hold at every shell clock through $L\le .12$ for which the hypotheses hold. These are absolute bounds on the sphere averages. The stress column is also a fraction of the total squared stress since the budget is one. Dividing the field tail by the total response would require a lower bound on the latter. The gradient weight is that of the tensor wave operator, including its curvature term.

Assume the [regular matched geometry](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md), zero initial tensor data, no incoming or interior tensor drive, the [linear harmonic evolution](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md#field-and-boundary-drive) and the [earlier coefficient and energy hypotheses](../HDBLAST_FRONT_DETECTION_20261214/energy.md#2-coefficients-used-in-the-energy-estimate). In particular, take $a_-=4.56\le a\le4.65=a_+$ and $|d\log a/d\tau|\le .03$ through the entire drive and observation. Require sufficient regularity for the energy identities below, including continuation across regular coefficient joins. These estimates apply to a prescribed retarded response within that interval. Predicting a present gravitational-wave density requires an additional propagation model.

## 1. Bound the stress in each degree

Let $k=3,4$ count the spatial derivatives in the two [source operators](../HDBLAST_FRONT_DETECTION_20261214/design.md). For branch $k$, set $r_k=m+k-3$, $f_r(\tau)=W(\tau)\tau_+^r/r!$. With $Y_{n,k}$ a time-independent angular coefficient, the stress is the sum of

$$
 \Pi_{n,k}=Q_s Y_{n,k} a^{-3-k} f_{r_k}.
$$

Suppress the two curl signs and their degeneracy labels on the left of the following sum. Use the [cap transform](../HDBLAST_COMPACT_PULSE_20261214/source.md#1-angular-profile-and-physical-stress) and [Parseval formula](../HDBLAST_FRONT_DETECTION_20261214/design.md#equal-integrated-squared-stress):

$$
\begin{aligned}
 \Phi_{k,n} &= \sum_{\sigma,j}|Y_{n,k;\sigma j}|^2
 =\frac{(n^2-4)n^{2k-4}(n^2-1)^2}{20\pi^2}
 \left[\frac{A_p(n\rho)}{A_p(\rho)}\right]^2,\qquad
 A_p(z)=2^pp!\frac{j_{p+1}(z)}{z^{p+1}},\\
 \Phi_k&=\sum_{n\ge3}\Phi_{k,n}=\frac{2\pi}{5}N_p^2 C_k,\qquad
 N_p^{-1}=4\pi\rho^3 A_p(\rho),\\
 C_k&=I_k-6I_{k-1}+9I_{k-2}-4I_{k-3},\qquad
 I_i=\int_0^\rho \left|\frac{d^i}{ds^i}
       [s(1-s^2/\rho^2)^p]\right|^2ds .
\end{aligned}
$$

Here $j_s$ is the spherical Bessel function. Only the $k=3$ branch changes sign with the curl sign after factoring out the same seed projection, whose squared norm summed over $j$ is equal in the two sectors. Therefore the cross term vanishes when summed over the two sectors at fixed $n$. The same cancellation holds for $H_n$ and $H_n'$ because the two signs have identical radial evolution. This is essential when adding branch bounds. It would not hold for an arbitrary polarization measurement at one position.

For real $z\ge N\rho>0$, [DLMF 10.49.17](https://dlmf.nist.gov/10.49#E17) and [10.49.18](https://dlmf.nist.gov/10.49#E18) give a decreasing upper envelope as a finite sum of nonnegative terms,

$$
 z^2 j_s(z)^2\le z^2[j_s(z)^2+y_s(z)^2]
 =\sum_{b=0}^s \binom{2b}{b}\frac{(s+b)!}{(s-b)!(2z)^{2b}}
 \le B_s(N),
$$

where $y_s$ is the spherical Bessel function of the second kind and $B_s(N)$ denotes the same sum evaluated at $z=N\rho$. Apply this to $s=p+1$ and $z=n\rho$. The normalization $A_p(\rho)$ cancels in $\Phi_{k,n}/\Phi_k$. Bounding the polynomial in $n$ by $n^{2k+2}$ and using the decreasing-power integral from $N-1$ yields, for $j=-2,0,1$,

$$
 \boxed{\displaystyle
 \sum_{n\ge N} n^j\frac{\Phi_{k,n}}{\Phi_k}\le
 D_k(N,j)=
 \frac{2(2^p p!)^2\rho^{2-2p}B_{p+1}(N)}
 {\pi C_k\,\alpha\,(N-1)^\alpha},\quad
 \alpha=2p-2k+1-j>0 .}
$$

Let $T_r=\int f_r^2\,d\tau$. The two nonnegative budget shares satisfy

$$
 \mathcal B_k=Q_s^2\Phi_k\int a^{-3-2k} f_{r_k}^2\,d\tau
 \ge Q_s^2\Phi_k a_+^{-3-2k} T_{r_k},\qquad
 \sum_k\mathcal B_k=1.
$$

The tail in the applied squared stress is at most $\sum_k\mathcal B_k D_k(N,0)\le\max_k D_k(N,0)$.

## 2. The maximum drive and its time variation

Consider a single harmonic coefficient of one branch. The Robin forcing is

$$
 S=3a^{5/2}\Pi_{n,k}
   =3Q_s Y_{n,k}a^{-k-1/2}f_{r_k}.
$$

Put $d=.012$. Up to proper time $d$ the taper is one. On $u=\tau/d-1\in[0,1]$ it is $W=(1-u)^6\sum_{i=0}^5\binom{5+i}5u^i$, then zero. Its derivative with respect to $u$ is $-2772u^5(1-u)^5$. On the open taper interval $-W_u/W$ increases from zero to infinity, as dividing the denominator polynomial by $u^5$ gives a positive decreasing function, multiplied by $1-u$ in the denominator. By contrast $r/(1+u)$ decreases. Thus $f_r$ rises and falls once. For $u_i=i/256$ a rational ceiling on its maximum is

$$
 F_r=\max_{0\le i<256}
   W(u_i)\frac{[d(1+u_{i+1})]^r}{r!}.
$$

The first panel covers the initial untapered maximum as well. At any time $|f_r|+\operatorname{Var}f_r\le2F_r$ with variation taken from launch. Over the support the variation of $a^{-k-1/2}$ is at most $(k+1/2)(.03)(.024)a_-^{-k-1/2}$. The product rule and monotonicity of the time coordinate imply

$$
 |S|\le U,\qquad |S(t)|+\operatorname{Var}_{[0,t]}S\le 2U,\qquad
 U=3 |Q_sY_{n,k}|a_-^{-k-1/2}F_{r_k}
 \left(1+\frac{k+1/2}{2}(.03)(.024)\right).
$$

## 3. A uniform displacement estimate

Use $t=(x+z)/2$ and $y=(z-x)/2$ in the [radial null coordinates](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md). The rescaled metric coefficient $v=r_{\rm bulk}^{3/2}H_n$ has trace $w=v(t,0)$. Its equation and boundary condition read

$$
 v_{tt}-v_{yy}+(n^2 J+V)v=0,\qquad
 -v_y(t,0)=cw+S,\qquad v(t,t)=0 .
$$

Here $.96<J<1.001$, $|\partial_t\log J|<.6$, $0<V<84$, $0<c<7.5$ and $\int |c'|dt<.13$. For the full energy on $0\le y\le t\le L$ use the earlier extension beyond $z=L$. The extension leaves the desired domain unchanged.

Introduce the auxiliary potential $Q=256+n^2J$, $\omega=\sqrt{256+.96 n^2}$ and $\lambda=1-7.5/\omega$. Define

$$
 E_0(t)=\tfrac12\int_0^t (|v_t|^2+|v_y|^2+Q|v|^2)dy,\qquad
 E=E_0-\tfrac12 c|w|^2 .
$$

The [angular-frequency energy estimate](../HDBLAST_FRONT_DETECTION_20261214/energy.md#3-uniform-angular-frequency-estimate) applies here with frequency $n$ directly. Indeed $n^2J+V$ includes the shift in $\ell(\ell+2)=n^2-1$. The shell work through any clock is bounded after the Robin subtraction by $2UZ$ where $Z=\sup |w|$, using integration by parts against $S$. Thus $E\ge\lambda E_0$, $|w|^2\le 2E_0/\omega$, and

$$
 \sup E\le 2 U Z
 \exp\left(\big[(.6+256/\omega)L+.13/\omega\big]/\lambda\right).
$$

For $n\ge3073$ one has $\omega>501$, $\lambda>.985$ and the exponential is below $1.16$. Consequently

$$
 Z\le5U/n,\qquad \sup E_0\le12U^2/n.
$$

## 4. Conformal velocity from the flux on a null side

A value bound alone would leave the velocity available at matching unconstrained. Fix a receiving clock $z_0\le L$ and integrate the unmodified energy identity for $E_0$ on $0\le x\le z\le z_0$, i.e. $0\le y\le\min(t,z_0-t)$. At $y=t$ the flux vanishes by the quiet data. For $t>z_0/2$ the upper edge moves with speed $-1$. The energy loss there, per $dt$, is $(|v_t-v_y|^2+Q|v|^2)/2$. With $dx=2dt$ on that side, the integrated loss satisfies

$$
\begin{aligned}
 \int_0^{z_0} (|v_x|^2+Q|v|^2/4)(x,z_0)\,dx
 &\le 2UZ+\frac{7.5+.13}{2} Z^2
   +L(.6+256/\omega)\sup E_0 \\
 &\le 12 U^2/n.
\end{aligned}
$$

In this calculation the integration region shrinks to a point at the final clock. The signed work $\int c w w'\,dt$ contributes the endpoint and coefficient-variation bound $(7.5+.13)Z^2/2$. The last term controls $\partial_t Q$ and the potential mismatch throughout the smaller region using the full interval energy. In particular $\int_0^{z_0} Q|v|^2 dx\le48U^2/n$.

The [characteristic identity](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md#field-and-boundary-drive) gives

$$
 w'(z_0)=S+cw-\frac12\int_0^{z_0} (n^2J+V)v(x,z_0)\,dx .
$$

Since $0<n^2J+V\le Q<1.002 n^2$, the absolute contribution of the integral including its factor $1/2$ is at most $\sqrt{.12(1.002)n^2(48U^2/n)}/2 < 1.21\sqrt n\,U$ for $U>0$. Undoing the radial rescaling adds the term $-\tfrac32(a'/a)w$ inside the trace derivative, with $|a'/a|\le4.65(.03)$. Together with $S+cw$ this costs at most $[1+(7.5+1.5(4.65)(.03))5/n]U\le .04\sqrt n\,U$. We have proved the two uniform bounds

$$
 |H_n|\le\frac{5U}{a_-^{3/2}n},\qquad
 |H_n'|\le\frac{5\sqrt n\,U}{4a_-^{3/2}} .
$$

## 5. Sum over the modes

Write

$$
 G_k=\frac{9 a_+^{3+2k}F_{r_k}^2}
 {V_3 a_-^{2k+4} T_{r_k}}
 \left(1+\frac{k+1/2}{2}(.03)(.024)\right)^2.
$$

Squaring the estimates, summing the degeneracies, using $(n^2-1)/n^2\le1$ and the budget shares from Section 1 gives

$$
\begin{aligned}
 V_3^{-1}\sum_{n\ge N}|H_n|^2
    &\le \max_k 25 G_k D_k(N,-2),\\
 V_3^{-1}\sum_{n\ge N}(n^2-1)|H_n|^2
    &\le \max_k 25 G_k D_k(N,0),\\
 V_3^{-1}\sum_{n\ge N}|H_n'|^2
    &\le \max_k \tfrac{25}{16} G_k D_k(N,1).
\end{aligned}
$$

The weaker decay in the velocity estimate costs one moment of the source tail. Both matched designs have the required summability. An abrupt source with a finite total stress budget need not satisfy it. The calculation uses exact rational operations on the chosen constants with $\pi>3.14159$, the [exact polynomial integrals](../HDBLAST_FRONT_DETECTION_20261214/design.py) and [upward rounding](../HDBLAST_FRONT_DETECTION_20261214/envelope.py) to five significant figures.

For the entire omitted range $n\ge3073$, the squared-stress upper bounds are $1.6254\times10^{-6}$ for $(12,6)$ and $0.01256$ for $(6,2)$. The corresponding mean squared displacements are at most $1.2732\times10^{-10}$ and $5.7845\times10^{-8}$. The velocity bounds are much looser at this cutoff. Small stress tails alone cannot certify convergence of derivatives.

For example at $N=27{,}000{,}000{,}000$, the sharper $(6,2)$ drive has at most $2.2949\times10^{-38}$ of its budget left in the tail. The corresponding mean squared field, gradient term and conformal velocity term are bounded by $1.3683\times10^{-56}$, $1.3965\times10^{-35}$ and $2.9457\times10^{-26}$ respectively. These are simultaneous upper bounds under the stated hypotheses. No incoming perturbation, new tensor stress or transfer after the given shell interval is included.

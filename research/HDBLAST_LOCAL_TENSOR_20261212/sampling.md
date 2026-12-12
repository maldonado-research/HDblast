# Summing the response of the whole patch

For the [smooth axial stress](smooth.md), one can sum the response over **all** angular orders using a regularly spaced subset. The spacing applies to $n=\ell+1$. For example, with stride 384 the first three orders are 383, 767 and 1151. The identity is exact for an infinite sum under the causal bounds below. A finite computation still has errors from its cutoff, angular quadrature, propagation and time interpolation.

Normalize the source to unit squared norm. Write $w_\ell=c_\ell^2/\|T(f)\|^2$ for the weight at order $\ell$ and $H_\ell$ for the receiver amplitude with the same time profile at every order. Dots denote receiver proper-time derivatives. For any integer $D\ge3$ satisfying $D(a+b)<\pi$,

$$
\boxed{\displaystyle
\sum_{\ell\ge2} w_\ell H_\ell\dot H_\ell
=D\sum_{k\ge1}w_{kD-1} H_{kD-1}\dot H_{kD-1}.}
$$

The identity also holds for $H_\ell^2$, $\dot H_\ell^2$ or 1 in place of the product. Here $a$ is the patch radius, and $b$ bounds angular travel **after the stress begins**, from the donor to the receiver. The previous [launch bound](../HDBLAST_TENSOR_BAND_20261212/causality.md) concerns an earlier interval with a different endpoint.

## How far can the signal move?

Use $A$ for receiver radius and $s$ for the donor's outgoing null label. In the [radial coordinates](../HDBLAST_TENSOR_ECHO_20261212/radial/), put $F=1+r^2-\mu/r^2$. Consider the metric with one auxiliary real coordinate $z$,

$$
d\sigma^2=-F\,ds^2/C^2-2\,ds\,dr/C+r^2 dz^2.
$$

The coordinate $z$ will let us study continuous values of $n$ by Fourier transformation. It has no periodic identification.

Assume $C\ge c>0$, $F\le K$ on the regular causal region, $R(s_*)\ge R_0$ at stress onset, $A\le A_1$ and $s-s_*\le T$ at reception. For any later emission, first follow the donor from onset to emission at fixed $z$. This gives a causal path with the **same** displacement in $z$ and the common starting radius $R(s_*)$.

Along every future causal segment, primes denoting any future parameter, $s'\ge0$ and

$$
\sqrt C\,r|z'|\le\sqrt{s'}\sqrt{2r'+(F/C)s'},\qquad
r'\ge -Ks'/(2c).
$$

If $s'=0$, the segment is outward radial or stationary. The coordinates $s,r,z$ are continuous at the donor, and the mirror at the receiver uses the same coordinates. The inequalities therefore apply even with repeated crossings or reflections. No path reaches the center if $r_{\min}=R_0-KT/(2c)>0$. Integrating the first inequality and using Cauchy–Schwarz gives

$$
|\Delta z|\le b_0=\frac{\sqrt{T[KT/c+2(A_1-R_0)]/c}}{r_{\min}}.
$$

This also bounds the displacement at any intermediate point of the last outgoing cut. Append a radial segment with $s,z$ fixed to reach the receiver.

Take $R_0=4.695$, $A_1=4.700$, $c=3.8$, $K=23.1$. The following bounds allow either patch radius, $a=0.001$ or $0.00146$.

| Receiver interval | Assumed maximum $T$ | Upper bound $b>b_0$ | Sufficient integer strides |
|---|---:|---:|---:|
| $[0.0136125,0.0138875]$ | 0.0075 | 0.002242 | 3 through 848 |
| Onset through the last simulation cut | 0.0112 | 0.003255 | 3 through 666 |

[The check](sampling.py) verifies the inequalities with rational arithmetic. In a regular untrapped gap with nonnegative flux and positive donor mass, $\mu$ is nonnegative and nondecreasing outward, and $C_r/C=-\mu_r/(r^2F)$. Hence $F\le 1+A^2$ and the receiver value bounds $C$ below on each gap cut. In the interior $\mu=0$ and $C=\beta_i+v$. The [sampled checks](sampling.json) include both material laws and both signs at 2048 and 4096 steps. The smallest sampled $C$ exceeds 3.846, the largest $1+A^2$ is below 23.088, and both donor samples bracketing onset exceed 4.69583. The longest duration from onset to the first sampled cut at or beyond the window is below 0.007107. The full duration is below 0.011084. **These samples do not enclose the continuum geometry between cuts.** The bounds on stride are conditional.

## The angular weights as a Fourier transform

Use $\widehat q(n)=\int q(z)e^{-inz}\,dz$. Write $f=\sin^2\chi\,v(\chi)$ as in the axial construction, $N=\|T(f)\|^2$, $x=\cos\chi$, $W(x)=(1-x^2)^{5/2}v(\arccos x)$ on $[\cos a,1]$. Define

$$
I(n)=\int_0^a W''(\cos\chi)\sin(n\chi)\,d\chi
=\int_{\cos a}^1 W(x)\frac{d^2}{dx^2}\frac{\sin(n\chi)}{\sin\chi}\,dx .
$$

The two integrations by parts have no boundary terms because $W,W'$ vanish at both ends. The function $W''(\cos\chi)$ extends oddly to a smooth test function $q$ supported in $[-a,a]$. Near zero it is $\sin\chi$ times a smooth even factor, and the bump is flat at $a$. Thus $\widehat q=-2iI$. The second integral shows $I(0)=I(\pm1)=I(\pm2)=0$ since the differentiated functions are zero, constant or linear.

For integral $n\ge3$ the second derivative is $8C_{n-3}^3(x)$. The normalization in the axial construction gives

$$
w_{n-1}=w(n)=\frac{I(n)^2}{\pi N(n^2-4)}.
$$

This extends evenly and vanishes at $0,\pm1,\pm2$, including the removable zeros at $\pm2$. In fact $w$ is the Fourier transform of a smooth function supported in $[-2a,2a]$. To see this directly set $G=-q*q/(4\pi N)$, with $*$ denoting convolution. Solve $-u''-4u=G$ from zero data to the left of $-2a$. To the right of $2a$,

$$
u(z)=-\tfrac12\int\sin(2(z-y))G(y)\,dy=0
$$

because $\widehat G(\pm2)=0$. Thus $u$ is smooth with the claimed support and $\widehat u=w$.

## A compactly supported receiver kernel

Use the [linear transmission equations](../HDBLAST_TENSOR_ECHO_20261212/equations.md) on a compact regular slab away from the center. Assume separated timelike surfaces, piecewise smooth coefficients with bounded first derivatives in regular charts, a continuous metric in shell normal coordinates, and a continuous piecewise $C^1$ donor drive $\Pi(s)$ with bounded derivative and quiet onset. The receiver is passive. For a smooth compactly supported input $\phi(z)$ drive the donor with $\Pi(s)\phi(z)$. Replace $n^2$ by $-\partial_z^2$ in the equation for the **unscaled** field $h$,

$$
D_A(r^3 D^A h)+r(h_{zz}+h)=0,\qquad
[h]=0,\quad [\partial_\nu h]=-6\Pi(s)\phi(z),\quad
\partial_\nu h\big|_w=0 .
$$

Here $D_A$ uses the two-dimensional base metric, and $\nu$ at the donor points outward on both faces. The principal cone is exactly that of $d\sigma^2$. The $+h$ term comes from $\ell(\ell+2)=n^2-1$.

The energy estimate gives both finite propagation and continuity in $\phi$.

* Use spacelike slices independent of $z$ and a future timelike multiplier tangent to both shells, equal to the unit tangent on each. Such a field exists by separation and convexity of the future timelike cone. The usual wave energy controls the squared first derivatives and $|h|^2$, adding a positive zeroth-order term to the energy. The bounded lower-order terms and coefficient derivatives contribute at most a constant times this energy. Outside the applied drive the fluxes cancel at the donor because both normal and tangential derivatives match and $r$ is continuous. At the receiver the normal flux vanishes. Energy can only leave a shrinking backward cone through its null sides. The resulting homogeneous energy inequality gives zero solution wherever the backward cone misses the drive and starts in the quiet data.
* On the full slices the only forcing term in the integrated energy estimate is, up to sign, $6\int R^3\Pi(s)\phi(z)\partial_s h_d\,ds\,dz$. Integrate by parts in $s$. The radial trace inequality bounds $\|h_d\|_{L^2_z}$ by a constant times the square root of the slice energy $E$. The upper endpoint term is bounded by $E/2+C_1\|\phi\|_2^2$ after normalizing the energy inequality. The remaining integral is bounded by $C_2\int E+C_3\|\phi\|_2^2$. Gronwall's inequality gives $\sup E\le C_4\|\phi\|_2^2$. The same estimate for $h_z$ uses $\phi'$ since the geometry is independent of $z$. These estimates can first be made for smooth data on each side and passed to limits. The shell terms are taken in proper time.
* Radial trace followed by the one-dimensional Sobolev inequality in $z$ therefore bounds $|h(s,r,0)|$ by $C_5\|\phi\|_{H^1(\mathbb R)}$ uniformly on the relevant cuts. Point evaluation is a distribution in the input variable supported in $[-b,b]$ by the causal bound. One can truncate the interior below $r_{\min}$ in the quiet region.

Evaluating this distribution on $e^{-inz}$ gives the continuous-order transfer $H(s,r;n)$, by translation invariance and uniqueness. A cutoff equal to one near the causal interval gives the same evaluation. In particular $H$ is even in $n$ and polynomially bounded for real $n$. The values at $n=0,1,2$ are auxiliary continuations without any center condition. Physical tensor harmonics begin at $n=3$.

The receiver rate has the same support property. In the radial chart set $B=F/(2C)$, $J=H_s-BH_r$ and $g=ds/d\tau$ at the receiver. For each real $n$,

$$
(r^{3/2}J)_r=\tfrac32\sqrt r\,B H_r-\frac{n^2-1}{2C\sqrt r}H,\qquad
[J]=3\Pi,\qquad \dot H_w=2gJ_w.
$$

Integrate from the quiet interior through the donor to the receiver, integrating the $H_r$ term by parts separately in each region. All values of $H$ used here lie on that same cut. The drive is a multiple of a delta at $z=0$ in the kernel, and multiplication by $n^2$ differentiates a kernel twice without enlarging its support. Thus $\dot H_w$ is also the transform of a distribution supported in $[-b,b]$. For example the trace estimate with a fixed cutoff gives real-axis bounds $O(1+|n|)$ for $H$ and $O((1+|n|)^3)$ for $\dot H_w$. The compact support gives entire extensions of exponential type at most $b$. Indeed, for any $\delta>0$ take a cutoff supported in $[-b-\delta,b+\delta]$. Differentiating the exponential under each compactly supported distribution gives analyticity, and the same bounds acquire a factor $e^{(b+\delta)|\operatorname{Im} n|}$.

## Why the stride works

The product $P(n)=w(n)H_w(n)\dot H_w(n)$ is the Fourier transform of a smooth function $p$ supported in $[-2(a+b),2(a+b)]$, by convolution with the smooth weight kernel. It decays faster than any power on the real axis. Periodize $p$ with period $2\pi/D$. At zero only the central copy contributes if $D(a+b)<\pi$. Fourier series at zero give

$$
D\sum_{k\in\mathbb Z}P(kD)=2\pi p(0)=\sum_{n\in\mathbb Z}P(n).
$$

Evenness and the zeros at $0,1,2$ give the stated formula. For even $D\ge6$ the shifted samples $n=(k+1/2)D$, $k\ge0$, also work with multiplier $D$, by applying the same argument to $P(n+D/2)$ before pairing positive and negative samples. This offers a check using disjoint orders.

The result requires the common drive and the full smooth spectrum. A sharp angular filter generally destroys compact support of the inverse transform. Rapid asymptotic decay alone gives no numerical error bar at a chosen cutoff. Agreement between strides does not control a shared tail or a shared background error.

~~~sh
OPENBLAS_NUM_THREADS=1 python -I -B sampling.py --research .. > /tmp/sampling.json
~~~

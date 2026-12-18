# A surface that takes time to change its emission

[Study](README.md) · [Sharp linear bound](decay.md) · [Angular limitation](angular.md)

## A specified mechanism

Use the [moving emitter junctions](../HDBLAST_EMITTER_LAUNCH_20261218/motion.md). The emitting layer separates a regular anti-de Sitter core from an outgoing Vaidya–AdS region. Two identical copies illuminate a perfectly absorbing outer wall. Set the AdS radius and receiver tension to one, $\kappa_5^2=6$, and the receiver potential to $1/8$. Dots denote emitter proper time. Write

$$
 v=\dot r,\quad A=\sqrt{1+r^2+v^2},\quad D=\sqrt{A^2-\mu/r^2},
 \quad \Sigma=(A-D)/(2r).
$$

Assume surface pressure $p=\Sigma$. In the untrapped region $D>|v|$, with normal toward increasing $r$ on both sides of the emitter and outgoing local flux $J$, the junctions imply

$$
 \dot\mu=-4r^3 J(D+v),\quad
 \dot\Sigma=-6\Sigma v/r-J,\quad
 \dot v=3A^2/r-r-A(8\Sigma+J/\Sigma).
$$

We introduce a **model assumption** in place of an instantaneous velocity term. Consider conserved markers on a three-sphere. Their density relative to that at $e=9/5$ is $(e/r)^3$. In channel $j$ let a marker switch on at a rate proportional to this density and off at a constant rate. Its on fraction $z_j$ obeys the two-state master equation

$$
 \dot z_j=\frac{(e/r)^3(1-z_j)-z_j}{2T_j}
         =\frac{1+(e/r)^3}{2T_j}\,[Z(r)-z_j],
 \qquad Z(r)=\frac{e^3}{e^3+r^3}.
$$

Here $T_j>0$ is the relaxation time at the reference radius. The fraction stays between zero and one. Take

$$
 g=\frac{3+2e^2}{e\sqrt{1+e^2}},\qquad
 \frac{J}{\Sigma}=g-8\Sigma+\sum_j h_j(z_j-\tfrac12),
 \qquad h=\sum_j h_j .
$$

The markers control the emissivity. We neglect any independent stress, energy splitting, number fluctuations or backreaction from maintaining the switching rates. Energy radiated comes from the layer. We prescribe both the baseline emissivity and its linear dependence on the fractions. The construction is a local kinetic example, with no identified particle species or microscopic derivation of the rates. Use it only while $J\ge0$ and $\Sigma>0$. At $r=e,v=0,z_j=1/2$ it reproduces the [earlier static discharge](../HDBLAST_STATIC_EMITTER_20261218/source.md) for every set of rates and gains.

The response has no direct velocity derivative at fixed $r,\Sigma,z_j$. At fixed $r,\mu,z_j$ and $v=0$ the derivative of the retarded power $4r^3J(D+v)^2$ is still $8r^3JD$. This kinematic term persists even when every gain vanishes. Dynamical information comes from how the internal fractions lag changes in radius.

## Linear classification

Define $q=r-e$, $y_j=z_j-1/2$, $A_e=\sqrt{1+e^2}$, $c=3/(4e)$ and $u_j=1/T_j$. At first order

$$
 \ddot q+W q+A_e\sum_j h_j y_j=0,\qquad
 \dot y_j=-u_j(y_j+c q),\qquad
 W=\frac3{e^2}+\frac1{1+e^2}.
$$

The density evolves during discharge, but the chosen feedback cancels its explicit appearance in this radial subsystem. Finite positive gains give the [relaxation oscillator](decay.md) with $L_j=A_e c h_j$, $d=W-A_e c h$. At low frequency $y_j\simeq-cq+cT_j\dot q$. This approximation illustrates how a lag damps motion while reducing the restoring coefficient. The spectral calculation retains the full response.

* For $0<h<h_c=W/(A_e c)=1.3540987389\ldots$ with positive gains, every mode of the radius and fractions has negative real part.
* For $h>h_c$, $F(0)=d<0$ while $F(s)$ is eventually positive on the positive real axis. A growing mode exists for every choice of the times. The critical value gives a zero mode and requires nonlinear analysis.
* Turning all gains off restores the [radial center](../HDBLAST_EMITTER_LAUNCH_20261218/motion.md). For a **single negative gain**, the cubic $s^3+u s^2+Ws+u d$ has $d>W$. The Routh array has two sign changes and all coefficients are positive. There is a growing conjugate pair.

Neither faster switching nor larger gain guarantees faster damping. The optimization in [decay.md](decay.md) holds the total gain fixed.

## Nonlinear test for positive gains

Let

$$
 C(r,v)=\frac{A-gr/2}{r^3},\quad S(r)=-\frac1{2r^2},\quad
 R(z)=e[(1-z)/z]^{1/3},
$$

so $R$ inverts $Z$. The radial equation gives $\dot C=-v\sum_j h_j(z_j-1/2)/r^3$. A Lyapunov function is

$$
 V=C+\sum_j h_j\left[(z_j-\tfrac12)S(r)-
                 \int_{1/2}^{z_j}S(R(t))\,dt\right].
$$

Since $S'=1/r^3$, the velocity terms cancel exactly. For positive gains

$$
 \dot V=\sum_j h_j\dot z_j[S(r)-S(R(z_j))]\le0 .
$$

Indeed $S$ increases while $Z$ decreases. Equality requires all $z_j=Z(r)$. At fixed $r,v$ these fractions also minimize $V$ since $R$ decreases. The minimum over speed occurs at zero. Write $U(r)=V(r,0,Z(r),\ldots,Z(r))$ and set

$$
 f(r)=\frac{3+2r^2}{r\sqrt{1+r^2}},\qquad
 U'(r)=\frac{g+h[Z(r)-1/2]-f(r)}{r^3}.
$$

Here $-f'(e)=W/A_e$ and $Z'(e)=-c$, so $U''(e)=d/(A_e e^3)$. For $d>0$ small closed sublevels confine the motion. A trajectory staying in $\dot V=0$ must have constant fractions and radius, hence is the local equilibrium. The invariance principle gives local asymptotic stability of this subsystem. At $d=0$ the numerator of $U'$ has vanishing first derivative and negative second derivative $h_c\,3/(4e^2)-f''(e)=-(3+8e^2+8e^4)/(e^3 A_e^5)<0$. Thus $U$ decreases immediately to the right. Initial data there at the minimizing fractions and zero speed have $V<V(e,0,1/2,\ldots)$. They cannot remain in a small compact neighborhood since its only invariant zero-dissipation set is the equilibrium. This gives nonlinear instability at the threshold.

## An explicit bound for the benchmark

For **every finite positive mixture with total gain 1**, start at $r=e$, $|v_0|\le0.01$, $z_j=1/2$ and $\mu=8$. The angular junction fixes the initial $\Sigma$. Compare states at fixed exterior mass. The source proper energies can differ.

In $1.78\le r\le1.82$, $-f'=(3+4r^2)/(r^2(1+r^2)^{3/2})$ decreases and exceeds 0.5477. Also $-Z'=3Z(1-Z)/r\le 0.75/1.78$. Thus the numerator of $U'$ has derivative exceeding 0.126. Each radial face costs at least

$$
 U(r)-U(e)\ge\frac{0.126(0.02)^2}{2(1.82)^3}>4.18\times10^{-6}.
$$

At $|v|=0.0103$ the kinetic increment $v^2/[r^3(A+\sqrt{1+r^2})]$ exceeds $4.23\times10^{-6}$. The initial excess is below $4.17\times10^{-6}$. Hence neither face is reached. The fraction equations then trap every $z_j$ in $(0.491,0.509)$.

While $J\ge0$, $r^6\Sigma$ is nonincreasing. With $\Sigma_0<0.203$ this implies $0<\Sigma<0.203(1.8/1.78)^6<0.218$. The lower bound follows at every finite time from the bounded logarithmic derivative. In turn $J/\Sigma>0.797$ and $D=A-2r\Sigma>1.24>|v|$. A first failure of positivity or of the exterior branch is excluded. [Rational checks](bounds.py) verify the numerical margins.

This is a bound for continued operation of the postulated local law. At very late times the source density tends to zero, making the assumption of negligible stress in the conserved markers especially restrictive. The analysis covers the radial source and its internal response. See [angular perturbations](angular.md) for a reason to question the stability of a real thin layer.

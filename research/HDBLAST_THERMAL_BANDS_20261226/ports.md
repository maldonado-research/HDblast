# Can the surface feed a finite angular band?

[Study](README.md) · [Rational checks](ports.py) · [Stationary junction](../HDBLAST_JOINT_EMISSION_20261219/junction.md) · [Thermal ports](../HDBLAST_JOINT_EMISSION_20261219/cone.md)

**The following prescribed band passes local energy, pressure and entropy tests for the first 0.80 units of emitter time.** It uses a modified pressure history and an ideal source with an internal energy store. The same prescription cannot run indefinitely. Even with every frequency admitted, its angular band runs short of thermal power at emitter age about 1.43906 for the wider band or 1.85734 for the narrower band.

## Inputs and local balance

Work per proper area of one stationary emitter, in unit AdS radius with gravitational coupling six. Let $s$ be proper time since launch. Define
$$
 e=9/5,\quad A=\sqrt{1+e^2},\quad g=3A/e-e/A,\quad
 b=A-2e\Sigma,\quad J=\Sigma(g-8\Sigma),\quad \Sigma'=-J.
$$
The initial density $(A-\sqrt{A^2-8/e^2})/(2e)$ sets the initial mass parameter to 8. Keep the emitted power $J$ at every age. Use a stiff thermal component $U$ and a store $V$ of negligible entropy, so $\Sigma=U+V$, $p_e=\Sigma-2V$, $dU=T\,dS$ at fixed area and $TS=2U$. Take $\Sigma_{\rm ref}=0.10278215$ exactly. This is a calibration near the earlier radial return, with no assumed signal arrival in the new metric. Write $T/T_{\rm ref}=\sqrt{U/\Sigma_{\rm ref}}$.

The hemisphere in four spatial dimensions has normalized angular **energy flux** measure $dq$, $q=\sin^3\theta$, where $\theta$ is measured from the outward normal. Grant it unfiltered power $K(U/\Sigma_{\rm ref})^{5/2}$ per unit area, $800\le K\le4000$. With the [free thermal scalar normalization](../HDBLAST_JOINT_EMISSION_20261219/cone.md), $K=8\zeta(5)\epsilon X^2/(3\pi^2)$ at the reference temperature. The choices $K=800$ and $K=4000$ cost $\epsilon X^2\simeq2{,}855$ and $14{,}277$ respectively, with $X=R_{\rm AdS}T_{\rm ref}$ and $\epsilon=N G_5 T_{\rm ref}^3$.

**The wider band at $K=800$ respects the earlier 4484 hemisphere ceiling even at launch.** Its full power at every age covered here is bounded by
$$
 800\left(\frac{\Sigma(0)}{\Sigma_{\rm ref}}\right)^{5/2}<4350
$$
since $U\le\Sigma\le\Sigma(0)$. At $K=4000$ the full power initially exceeds 4484. For $s\ge0.52$ it is below 4000 since $\Sigma(0.52)<\Sigma_{\rm ref}$. The earlier [force obstruction](../HDBLAST_OBLIQUE_TRANSPORT_20261226/width.md) tested a different pressure history on the steering ramps.

Transmit uniformly in $q$ on $[q_0,q_0+f]$, with
$$
 a=\delta h(s),\quad q_0=[a(2-a)]^{3/2},\qquad
 f=\frac{1.01 J}{K(\Sigma/\Sigma_{\rm ref})^{5/2}} .
$$
Here $0\le\delta\le0.005$ and $h$ is the [temporary steering schedule](../HDBLAST_OBLIQUE_TRANSPORT_20261226/solution.md). The prescribed $a$ is the **inner edge** deficit. The mean deficit is
$$
 d=\int_0^1 D(q_0+fy)\,dy,\qquad D(q)=1-\sqrt{1-q^{2/3}} .
$$
Consequently $T_{nn}=J(1-d)$. This is strictly smaller than the value for the zero-width cone at the inner edge. The stationary junction demands $T_{nn}=J-6bV/e$, fixing
$$
 V=\frac{eJd}{6b},\qquad
 \frac{V'}J=\frac e{6b}\left[d'-d\left(g-16\Sigma+\frac{2eJ}{b}\right)\right],\qquad
 p_e'=-J-2V'.
$$

## A spectral choice that accounts for cooling

The width was set using $\Sigma$. The actual thermal energy is only $U=\Sigma-V$. At each angle within the band admit the following fraction of the available spectral power,
$$
 \eta=\frac{J}{f K(U/\Sigma_{\rm ref})^{5/2}}
     =\frac{1}{1.01(1-V/\Sigma)^{5/2}} .
$$
Whenever $\eta<1$, pass all modes below a common frequency cutoff and block the rest. The cutoff $x_c$ in units of the material temperature solves
$$
 \int_0^{x_c} \frac{x^4\,dx}{e^x-1}=24\zeta(5)\eta .
$$
A unique positive solution exists by strict increase and the thermal integral. This preserves the desired angular energy distribution. At equality use all frequencies. The [local entropy allowance](../HDBLAST_JOINT_EMISSION_20261219/modes.md) for these fully passed modes coincides with their escaping entropy. Its temperature-weighted ratio to power is at least $5/4$ since the mode entropy per energy decreases with frequency and the full spectrum gives $5/4$. The thermal component needs $-TS'/J=1+V'/J<1.043$ by the bounds below. The idealized entropy budget therefore has slack.

This assumes independent thermal inputs, external vacuum, reabsorption of blocked modes, negligible switching costs, and local thermodynamic control of the store. A spectral choice supplying a permitted entropy current does not construct a microscopic mechanism for extracting work, maintaining equilibrium or stabilizing the source. Angular mode discreteness on a finite sphere and rapid changes of the filter require separate checks.

## Uniform bounds and eventual failure

On $0\le s\le0.80$, $b>1.33$, $0<J<0.205$, and
$$
 f'/f=3g/2-4\Sigma>0,\qquad f<0.00065,\quad q_0<0.001,\quad D(q_0+f)<0.0071.
$$
The largest width occurs at $K=800$. The ratio $(g-8\Sigma)/b$ is bounded by $g/A$ since its derivative in $\Sigma$ has the sign of $2eg-8A<0$. It follows that $0<V/\Sigma<0.0027$, so the pressure obeys the dominant energy condition and $\eta<1$. On this interval $D$ is increasing and concave. For each $y$, varying the inner edge contributes at most $|a'|$ to the absolute deficit rate by $D'(q_0+fy)\le D'(q_0)$ when $q_0>0$. At $q_0=0$ the same result follows by continuity. For the width derivative, use $D'(q)=1/(3q^{1/3}\sqrt{1-q^{2/3}})$ and integrate $y^{2/3}$ to get
$$
 |d'|\le |a'|+\frac{(f'/f)f^{2/3}}{5\sqrt{1-(q_0+f)^{2/3}}}<0.171 .
$$
The fastest ramp obeys $|a'|\le 0.005(3\sqrt3/4)\pi/0.124<0.165$. The width term is below $0.006$. Before $s=0.52$ the inner edge is fixed, and from $s=0.52$ onward $b>1.68$. Thus $|V'/J|<0.043$ and $|p_e'|<0.223$ **after** turn-on.

For $s\ge0.697$, $q_0=0$, so the mean deficit increases strictly as $f$ grows. The factor $(g-8\Sigma)/b$ also increases. Hence $V/\Sigma=e(g-8\Sigma)d/(6b)$ and $\eta$ increase. For each row below, $1.01^2(1-V/\Sigma)^5\ge1$ changes from true to false between the two indicated ages.

| Reference power $K$ | Last age with $\eta\le1$, open interval | Store $V(0^+)$ | Initial pressure jump, open interval |
|---:|---:|---:|---:|
| 800 | (1.43905864, 1.43905866) | ≈0.000016049 | (0.08563643, 0.08563644) |
| 4000 | (1.85734372, 1.85734374) | ≈0.000005488 | (0.08565755, 0.08565756) |

The same pressure-rate and entropy margins apply up to each listed cutoff using $a'=0$ and $f^{2/3}<0.036$ after $s=0.80$. Running longer at unchanged power would require changing the band, available modes or material law. Eventually even the whole hemisphere would fail since its capacity is at most proportional to $\Sigma^{5/2}$ while $J$ falls only linearly with $\Sigma$ at low density.

## The initial condition matters

If a stationary layer in a vacuum annulus with identical total density preceded launch, $T_{nn}=0$ would require $V(0^-)=eJ(0)/(6b(0))\simeq0.04283427$. Under that continuation the pressure jumps upward by $2(V(0^-)-V(0^+))$ as indicated in the table. The sharp launch is an assumed boundary preparation. It cannot satisfy a finite pressure-rate limit across the switch. A finite prehistory must account for this energy redistribution and its entropy.

Run **python3 -IB ports.py**. The script bounds $\Sigma=g/[8+(g/\Sigma(0)-8)\exp(gs)]$ by rational arithmetic. For the late threshold and initial values it integrates the first 14 terms of $1-\sqrt{1-t}=\sum c_k t^k$ with $t=(fy)^{2/3}$. Each term averages to $3 c_k f^{2k/3}/(2k+3)$. All coefficients are between zero and one, so the omitted contribution is below $(f^{2/3})^{15}/(1-f^{2/3})$. These checks concern source moments and do not bound numerical propagation error.

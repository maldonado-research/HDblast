# One turn under simultaneous entropy and pressure bounds

[Study](README.md) · [Exact margins](comparison.py) · [Earlier pressure comparison](../HDBLAST_SOURCE_PRESSURE_20261219/reduction.md) · [Thermal model](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md)

**Result.** Fix the common saturated history through first return. Use the benchmark window $t_1=3.671418026706$, $t_2=t_1+1$ in wall proper age. Bound the magnitude of the source pressure rate by a finite $P\ge f_*$ in source proper time. Let $J$ denote emitted energy per source area and source time. Impose the additional bound
$$
 p_e'\ge-[2c(\rho)-1]J,\qquad
 \rho=J/B,\qquad B=K f_*\,(\Sigma-V)/\Sigma_*,\qquad K\ge2 .
$$
Here $V=(\Sigma-p_e)/2$, stars denote first return at the source and primes mean source proper time derivatives. For the thermal model this is the constraint obtained from $V'\le Tj_S-J$ and $Tj_S\le c(\rho)J$. The theorem uses the resulting inequalities as the entire control law, including absolute continuity and the junction bounds below. A material with additional restrictions need not attain this optimum.

For $0<\rho<1$ assume $c$ is continuously differentiable, $c\ge1$, $dc/d\rho\le0$, $c+\rho\,dc/d\rho\ge1$, and $c=O(1+|\log\rho|)$ as $\rho\downarrow0$. Constant allowances are included. Either $c$ is identically one or $c>1$ throughout, since $\rho(c-1)$ is nondecreasing and $c$ nonincreasing. In the first case $V'\le0$ forces $V=0$ and full power. In the second case **every maximizing history through closing** has the following form.

1. Lower pressure at $p_e'=-\min\{P,[2c(\rho)-1]J\}$.
2. At one turn start raising pressure at $p_e'=P$.
3. On reaching $p_e=\Sigma$, stay at full power.

The turn is received strictly before opening, and full power is regained strictly inside the window. The source never goes completely dark. This identifies a family of schedules to search, without assuming or proving uniqueness of its maximizing turn.

## Equations and scope

Use $e=1.8$, $A=\sqrt{1+e^2}$, $C_0=2A-1/A$ and $b=A-2e\Sigma$, where $e$ is the fixed emitter radius. Write
$$
 g=(A-b)(4b-C_0)/e,\quad f=g/(2e)=\Sigma(3A/e-e/A-8\Sigma),\quad
 w=g/(6b).
$$
The pressure interval and power are parametrized by $0\le\alpha\le1$,
$$
 p_e=\Sigma-(1-\alpha)w,\qquad \Sigma'=-J=-\alpha f .
$$
The wall tension remains $9/8$. In this note $B$ names a power scale. With $y=\log a$ for wall radius $a$, $z=1/a$, $H=\dot y$, $x=9/8+\mathscr R+H$ for deposited density $\mathscr R$, write $k=z/x$. Dots refer to wall proper age $t$ along arriving rays. From [the spherical evolution](../HDBLAST_LATE_RECEPTION_20261219/radial.md),
$$
 \mu=e^2(A^2-b^2),\quad L=2e^2b^2g,\quad
 \xi=\int_\mu^8\frac{dm}{L(m)},\qquad b_\xi=bg,\qquad
 \dot\xi=\alpha k,\quad \dot u=bk ,
$$
$$
 H=\frac{x^2-1-z^2+\mu z^4}{2x},\qquad
 \dot x=2[(9/8)^2-1]-2(x-9/8)^2-z^2.
$$
The objective is $I_d=\int_{t_1}^{t_2}\alpha E_d\,dt$, $E_d=L z^{5-d}/(2x^2)$, $0\le d\le4$. In particular $d=0$ gives the integrated incident flux per area. By $\dot u>0$, a turn labeled by reception age can be programmed at the emitter in advance. The program requires no extra signal.

Use the [late bounds](../HDBLAST_SOURCE_PRESSURE_20261219/reduction.md) and [first-return estimates](../HDBLAST_SOURCE_PRESSURE_20261219/entropy.md). If $s$ receives the return label, $2<s<2.34$ and from then on
$$
 1.689<b<1.865,\quad g<0.643,\quad
 k<0.134\exp[-0.497(t-s)]/1.622,\quad L_\mu>0.25.
$$
Thus $K_p=\int_s^{t_1}k\,dt<0.094$, $K_w=\int_{t_1}^{t_2}k\,dt<0.035$ on each history. Through preparation $\mu>4.48-12K_p$, $b^2<3.206$, $0.074<\Sigma<0.103$ and $0.048<w<0.064$. See [comparison.py](comparison.py) for rational checks.

## No shutoff and at most one change of the active descent bound

Put $\theta=(1-\alpha)w/(2\Sigma)=(1-\alpha)(4b-C_0)/(6b)<0.35$. Then
$$
 \rho=\frac{\alpha(3A/e-e/A-8\Sigma)\Sigma_*}{Kf_*(1-\theta)} .
$$
At fixed state of depletion $0<\alpha\,\partial_\alpha\log\rho\le1$ for $\alpha>0$. Hence $\rho$ is maximal at $\alpha=1$ and stays below $2.56(0.103)/(2\cdot0.177)<1$. For fixed finite $K$ the ratio $\rho/\alpha$ also has a strictly positive lower bound.

The pressure constraint alone gives $F_-\le\dot\alpha\le F_+$ with
$$
 F_\pm=k(\pm Pb/w+D),\quad
 D=\frac{\alpha}{e}\left[(1-\alpha)AC_0+(4\alpha-1)b^2\right].
$$
The additional constraint gives $\dot\alpha\ge-G$ with
$$
 G=\frac{k\alpha}{e}\left[6b^2(c(\rho)-1)+(1-\alpha)(4b^2-AC_0)\right].
$$
Consequently $d(-\log\alpha)/dt\le M k(1-\log\alpha)$ for some finite $M$ while $\alpha>0$. Gronwall's inequality from $\alpha(s)=1$ excludes reaching zero. All trial arcs stay in a regular region. The fastest descent has $\dot\alpha=\max(F_-,-G)\le0$. It leaves $\alpha=1$ strictly after $s$ even at $P=f_*$ because $f$ is strictly decreasing as mass falls.

On that descent, $J=\alpha f$ strictly decreases and $B$ decreases because $(\Sigma-V)'=(-J+p_e')/2<0$. For $R=(2c(J/B)-1)J$ its derivative in $J$ at fixed $B$ is $2(c+\rho\,dc/d\rho)-1\ge1$, and its derivative in $B$ at fixed $J$ is nonnegative. Thus $R$ strictly decreases. A pressure-limited arc can precede an entropy-limited arc, with either part possibly absent.

## Choose a trial by the end of the rise

Start with any admissible history. The argument in [the pressure comparison](../HDBLAST_SOURCE_PRESSURE_20261219/reduction.md) replaces its continuation from opening with the fastest rise $F_+$ followed by full power. Both portions satisfy the added inequality. This replacement increases or preserves $I_d$, strictly if the fraction changes on an interval, by the positive terminal mass term in that comparison. Call the resulting history B. Let $T$ be the first age on $[t_1,t_2]$ where B reaches full power, or $t_2$ if it stays below full power.

Consider trials A with the specified fastest descent and turn at $r\in[s,t_1]$, then fastest rise and clipping. Earlier turns give pointwise larger or equal fractions. Between turns the earlier fraction increases or is full while the later fraction declines. After both turns the usual cooperative comparison in $(-y,-x,\xi,\alpha)$ on the rising arcs applies because $F_+$ is unchanged. The continuous dependence on turn age follows from local Lipschitz continuity of the descent law, positivity of $\alpha$ and transverse contact at full power on a rise. At $r=s$ the trial stays at full power. By moving the turn later we can therefore select one of two cases.

* A matches B's fraction at $T$ and does not reach full power on its rising arc before $T$. For a target of one, take the last turn still giving one at $T$. An earlier contact would persist under a small delay by transversality.
* The latest turn $r=t_1$ still overshoots, either reaching full power earlier or exceeding B's terminal fraction at $T$.

We now show that this choice leaves A less depleted, with sufficient margin to dominate the influence of the clocks and radii.

## The deficit estimate on descent

Use $m=\xi_{\rm B}-\xi_{\rm A}$, $\delta=\alpha_{\rm B}-\alpha_{\rm A}$ and running maxima $M_\pm(t)=\max_{s\le v\le t}(\pm m(v))_+$. Neither sign is presumed. Set $R_y=y_{\rm A}-y_{\rm B}$ and $R_x=x_{\rm A}-x_{\rm B}$. The [geometry estimate](../HDBLAST_SOURCE_PRESSURE_20261219/reduction.md) is independent of the descent law. With $\varepsilon=0.00105$ it gives
$$
 (\pm R_y)_++(\pm R_x)_+\le\varepsilon M_\pm,\qquad
 -\varepsilon M_-\le\log(k_{\rm B}/k_{\rm A})\le\varepsilon M_+,
 \qquad -0.002k_{\rm B}M_-\le k_{\rm B}-k_{\rm A}\le0.002k_{\rm B}M_+ .
$$

**Pressure-limited part.** On any initial portion of A's descending ramp at rate $-P$ ending with fraction $\eta$, the pressure drop is at most $0.029+0.064(1-\eta)$. Since $b_\xi/b=g<0.643$ and $M_+\le0.094$, the positive difference $b_{\rm B}k_{\rm B}-b_{\rm A}k_{\rm A}$ is bounded above by $0.69 M_+ b_{\rm A}k_{\rm A}$. Integrate the pressure-rate inequality for B and equality for A. At fixed $\alpha$, $-1/(2e)\le\partial_b p_e<0$, and $\partial_\alpha p_e=w>0.048$ in preparation. Thus
$$
 \delta\ge -\frac{0.69[0.029+0.064(1-\eta)]}{0.048}M_+-10M_- .
$$
The last term covers $b_{\rm B}<b_{\rm A}$. Take $\eta=1$ if this arc is absent.

**Entropy-limited part.** At fixed $\alpha>0$,
$$
 0<\partial_\xi\log\rho=g\left(1+\frac{C_0}{(4b-C_0)(1-\theta)}\right)<3g .
$$
Using $-(c-1)\le\rho\,dc/d\rho\le0$ shows that the logarithmic derivative in $\xi$ of $b^2(c-1)$ lies between $-g$ and $2g$. For $4b^2-AC_0$ it equals $2g\cdot4b^2/(4b^2-AC_0)$. Thus at fixed $k,\alpha$,
$$
 -0.643\le\partial_\xi\log G\le3.734 .
$$
At fixed $k,\xi$, the derivative of $\alpha(c-1)$ in $\alpha$ is nonnegative by the bound on $\alpha\partial_\alpha\log\rho$. Hence $\partial_\alpha(-G)\le k(4b^2-AC_0)/e<2.97k$ through preparation. The inequalities avoid any constant growing with the magnitude of $c$.

On intervals where $\delta<0$, first change the fraction at B's state and then compare the rates at A's fraction. Since B obeys $\dot\alpha_{\rm B}\ge-G_{\rm B}$ and A follows $\dot\alpha_{\rm A}=-G_{\rm A}$, this yields
$$
 \dot\delta\ge2.97 k_{\rm B}\delta-(4.5 M_++0.78 M_-)G_{\rm A} .
$$
Indeed, at A's fraction the logarithm of the ratio of B's rate magnitude to A's is at most $3.734\,m_++0.643\,m_-+\varepsilon M_+$. It is also at most $(3.734+\varepsilon)0.094$ since only one of $m_\pm$ can be nonzero. For positive log ratio apply the convex secant of the exponential up to that endpoint. A nonpositive log ratio already favors the estimate. The integral of $G_{\rm A}$ cannot exceed the fraction $\eta$ at entry to this arc. Apply the differential inequality to the negative part of $\delta$ with the pressure estimate at entry. This gives
$$
 \begin{aligned}
 (-\delta)_+
 &\le e^{2.97(0.094)}
 \left[
 \left(\frac{0.69[0.029+0.064(1-\eta)]}{0.048}+4.5\eta\right)M_+
 +10.78M_-\right]\\
 &\le 6.6M_++15M_- .
 \end{aligned}
$$
Only the endpoints of the affine coefficient in $\eta$ need to be checked. The bound holds on the entire descent.

## Through the rise and the exposure

For the matched trial the [earlier matched-rise estimate](../HDBLAST_SOURCE_PRESSURE_20261219/reduction.md) gives $\delta\ge-5.70 M_+$ from the turn through $T$. Its proof uses only the bound on $\partial_\xi\log F_+$, the fraction at $T$, the upper rate bound on B, and the geometry estimate. All are unchanged. After $T$ the window is over or both are at full power.

For the latest trial that overshoots, the descent bound holds to $t_1$. From opening to $T$, B rises at $F_+$ and A rises at most at $F_+$ even when clipped. When $\delta<0$,
$$
 \dot\delta\ge9.4 k_{\rm B}\delta-N k_{\rm B} M_-
$$
for a finite constant $N$ at fixed $P$. Indeed at B's state $\partial_\alpha F_+\le k_{\rm B}(7b^2-AC_0)/e<9.4 k_{\rm B}$. At fixed fraction $F_+/k$ is increasing in $\xi$ with bounded derivative on the late state range. The remaining clock difference obeys the signed bound above. Integration therefore gives, with $v(t)=\int_{t_1}^t k_{\rm B}dt$ in the exposure,
$$
 (-\delta)_+\le6.6\,e^{9.4v(t)}M_+(t)+N_1 M_-(t)
$$
for another finite constant. This also bounds the matched case. Before opening the same expression applies with $v=0$, increasing $N_1$ if needed.

Since $\dot m=k_{\rm B}\delta+\alpha_{\rm A}(k_{\rm B}-k_{\rm A})$, integrate from an age realizing $M_+(t)$, using $s$ if it is zero. For finite $N_2$,
$$
 m(t)\ge\left[1-6.6\left(0.094+\frac{\exp(9.4\cdot0.035)-1}{9.4}\right)\right]M_+(t)
 -N_2\int_s^t k_{\rm B}M_-\,dt .
$$
The bracket exceeds $0.10$. Taking the running maximum of the negative part and applying Gronwall's inequality forces $M_-=0$. Thus $m\ge0.10M_+$ throughout and $R_y,R_x\ge0$. In particular
$$
 \log(E_{d,{\rm A}}/E_{d,{\rm B}})\ge0.25m-5\varepsilon M_+\ge0.019M_+ .
$$

While both fractions rise inside the window, $k_{\rm B}\ge k_{\rm A}$ and $\xi_{\rm B}\ge\xi_{\rm A}$ give $\dot\delta\ge a(t)\delta$ for a nonnegative bounded $a$ by monotonicity of $F_+$. A positive $\delta$ could never reach a nonpositive value by the end of that shared rising period. But the trial was selected to have $\delta\le0$ there, either at match, at A's earlier full contact or at closing. Consequently $\alpha_{\rm A}\ge\alpha_{\rm B}$ throughout the exposure. This and the strict cap estimate prove the comparison.

## Equality and location

Continuity in $r$ gives an optimum. Since B emits strictly throughout the exposure, equality requires $M_+=0$ throughout that window. The running maximum includes the prehistory. Therefore both depletion coordinates agree from $s$ through closing, then the geometries agree and $\dot\xi=\alpha k$ forces equality of the fractions. Together with strictness of the first replacement this proves the claim about every maximizer.

The [interior argument](../HDBLAST_SOURCE_PRESSURE_20261219/interior.md) also applies. It needs a strictly falling trial fraction after $s$, bounded velocities between nearby turns, the same fastest rise and transverse clipping at full power. The change between descent laws is continuous and locally Lipschitz. For the ordered trials $m$ is nondecreasing in the earlier-minus-later convention, and the original ordered cap bounds remain valid. Thus the same turn displacement excludes both turn endpoints and any contact outside the open exposure. The argument permits a turn precisely at the change of active descent bound. It does not imply uniqueness of the maximizing turn.

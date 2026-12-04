# How far can a late signal travel if it leaves the shell?

Consider a point source on the expanding shell. Allow its light to leave the shell, take any causal route through the surrounding static spacetime and return. Starting at the archived radius of 120, **at least 166,346 such source points** are necessary to convert half the comoving shell. The integer agrees with the earlier shell-local limit at this radius. Earlier launch changes the result substantially. [Initial states](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.json) · [Shell-local limit](../../HDBLAST_PLATEAU_ENERGY_RELEASE_20261204/survival/) · [Numerical witnesses](results.json)

## Assumptions and clock comparison

Set the five-dimensional anti-de Sitter curvature length and light speed to one. Use one static Schwarzschild–AdS exterior with metric $-F\,dT^2+F^{-1}dr^2+r^2d\Omega_3^2$, where $F=1+r^2-\mu/r^2$, and constant $\mu\ge0$. The calculation allows the whole static exterior, including both sides of the shell radius, wherever the Schwarzschild time chart is regular. A future ray crossing a black-hole event horizon cannot emerge into the same exterior. Restricting the bulk to a subset of this geometry can only reduce the available routes. The measured HDblast emitter simulation evolved a finite time-dependent collar. Freezing its mass and choosing this globally static exterior are explicit additional assumptions.

Until the first crossing of converted fraction $q$, assume the mean density $e$ on the shell is bounded below by $w=(1-q)V_0$ with $V_0=0.111$. This is the unspent vacuum budget if converted regions contribute nonnegative energy. The closed Friedmann equation gives $H^2=e(2+e)-a^{-2}+\mu/a^4$. Assume an initially expanding shell, $s=w(2+w)$ and $a_0\sqrt{s}>1$. The lower bound guarantees continuing expansion up to that crossing on a regular branch. Shell proper time $t$ and exterior time $T$ obey $F\,dT/dt=\sqrt{F+(da/dt)^2}=a(1+e)$, hence

$$
\frac{dT}{da}=\frac{1+e}{F(a)\sqrt{e(2+e)-a^{-2}+\mu/a^4}} .
$$

This decreases as a function of $e$ outside the horizon, as seen by writing the square root as $\sqrt{(1+e)^2-F/a^2}$. Set $\delta=\mu/[a_0^2(1+a_0^2)]<1$. At every $a\ge a_0$ the metric coefficient satisfies $F(a)\ge(1-\delta)(1+a^2)$. Dropping the nonnegative mass term in the density-floor square root now gives $\Delta T\le T_*/(1-\delta)$. Here $T_*$ is the corresponding clock for a pure-AdS comparison trajectory of constant density $w$, between the same two radii.

## Spatial reach in the bulk

The null optical metric measures the shortest coordinate travel time. Its radial and angular squared line elements are $dr^2/F^2$ and $r^2d\Omega_3^2/F$. Both are bounded below by the pure-AdS expressions because $F\le1+r^2$. With $\rho=\arctan r$, the latter form a unit round hemisphere, $d\rho^2+\sin^2\rho\,d\Omega_3^2$. For endpoints $(\rho_0,\rho)$ separated by comoving shell angle $\chi\in[0,\pi]$, its distance $d$ satisfies

$$
\sin^2(d/2)=\sin^2[(\rho-\rho_0)/2]
+\sin\rho_0\sin\rho\,\sin^2(\chi/2).
$$

The length of any causal bulk path must respect $d\le\Delta T$. This argument allows arbitrarily curved paths, including ones initially directed inward. For a final inverse radius $u=1/a$, define $\theta(u)=\arcsin(u/\sqrt{s})$ and $t_*(u)=\arctan[(1+w)u/\sqrt{s-u^2}]$. The comparison shell's null angle is $\Theta=\theta(1/a_0)-\theta(u)$ and $T_*=t_*(1/a_0)-t_*(u)$. These follow by integrating $d\theta/du=1/\sqrt{s-u^2}$ and $dt_*/du=(1+w)/[(1+u^2)\sqrt{s-u^2}]$. Substitution in the hemisphere identity gives $d(\Theta)=T_*$. For example $\cos t_*=\sqrt{s-u^2}/\sqrt{s(1+u^2)}$, $\sin t_*=(1+w)u/\sqrt{s(1+u^2)}$. Expanding $\cos(T_*)$ reproduces $\cos\rho_0\cos\rho+\sin\rho_0\sin\rho\,\cos\Theta$.

To obtain a uniform bound $B$ up to first crossing, put $\Theta_\infty=\theta(1/a_0)$ and $T_\infty=t_*(1/a_0)$. Use $\sin\rho\ge\sin\rho_0$, $T_*\le T_\infty$ and $\cos T_*-\cos[T_* /(1-\delta)]\le T_*^2[(1-\delta)^{-2}-1]/2$. All registered clock bounds are below $\pi$. Subtracting the comparison-shell identity from the causal bound yields

$$
\sin^2(\chi/2)\le\sin^2(B/2)
=\sin^2(\Theta_\infty/2)
+\frac{[(1-\delta)^{-2}-1]T_\infty^2}{4\sin^2\rho_0}.
$$

The cap fraction is $C(B)=(B-\sin B\cos B)/\pi$. Any finite set of source points on the shell therefore needs $M\ge\lceil q/C(B)\rceil$ to cover $q$. Sources igniting later at fixed shell angles are enclosed by the null cones of earlier events at the same angles. Overlap can only increase the number needed. The travel and coverage limits apply throughout the approach to first crossing, so the argument also covers cumulative heating where activated regions persist. A single bulk disturbance could act as an extended source on the shell.

## Sensitivity to launch radius

The intermediate witness $q=0.3923$ must be crossed on the way to half coverage. The table gives upward-rounded angular ceilings and lower limits on the number of widely placed shell source points at the four measured preparations and resolutions. Each line freezes the separately measured mass at its own checkpoint.

| Starting radius | Maximum angular travel before 39.23% conversion | Required source points |
|---|---:|---:|
| About 3 | 63.840° | At least 2 |
| About 6 | 26.518° | At least 20 |
| About 120 | 1.278655° | At least 166,346 |

At radius 120, allowing for the nonzero mass enlarges this conservative angular ceiling over the pure-AdS comparison by less than $6.59\times10^{-11}$ radians. For large $a_0$ at fixed $s,\mu$, the angular budget scales as $1/(a_0\sqrt{s})$ and the cap fraction as $2/(3\pi a_0^3s^{3/2})$. This explains the strong dependence on start radius. The results use the fraction and onset from the parent study, without optimizing over first crossings. [Code and quadrature controls](check.py) · [Individual checkpoints](results.json)

An additional sufficient one-site exclusion uses $q=0.275$. For a hypothetical launch at $a_0=2.65$ with $\mu=0.64$, the maximal cap fraction is 0.271366 (rounded up). Because every term in the bound decreases as $a_0$ increases and increases or stays constant as $\mu$ increases, a single shell point is insufficient at any $a_0\ge2.65$ and $0\le\mu\le0.64$ under the same vacuum-floor and geometry assumptions. This is a sufficient cutoff, rather than a fitted time of actual ignition. An earlier source and a different exterior need their own calculation. This result supplies no limit on how much energy an allowed signal deposits or on the conversion dynamics after arrival.

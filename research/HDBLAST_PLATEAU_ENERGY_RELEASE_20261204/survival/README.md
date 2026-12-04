# How much of the shell can a local release reach?

The parent simulations followed a shell through radius 120 with almost all its energy in a constant scalar potential. Suppose some physical process can unlock that energy locally, and the released region can grow along the shell. A single front has a limited travel distance while most of the potential still drives rapid expansion. Across the four archived endpoints, at least **166,346 pointlike activation sites** are necessary to reach half the comoving volume, even at light speed.

## A bound for any placement and activation times

Use a unit three-sphere with physical radius $a(t)$ and a single Friedmann equation for its volume-averaged energy density. Set the speed of light to one. Assume release begins at or after $a_0$, unconverted regions retain $V_0=0.111$, all additional energy densities and the bulk mass term are nonnegative, and fronts move along the shell at speed at most $v$. For any first crossing of converted fraction $q$, the mean vacuum density up to that crossing is at least $(1-q)V_0$. With $s_q=(1-q)V_0[2+(1-q)V_0]$, the parent constraint implies

$$
H^2\ge s_q-a^{-2},\qquad
\chi\le v\int_{a_0}^{\infty}\frac{da}{a^2\sqrt{s_q-a^{-2}}}
=v\arcsin\!\left(\frac{1}{a_0\sqrt{s_q}}\right).
$$

For the fractions used here $a_0\sqrt{s_q}>1$. An initially expanding solution therefore cannot turn before first reaching $q$ while its effective equations remain valid. Extending the integral to infinite radius gives every front extra travel distance. The volume fraction inside one angular ball of radius $\chi\le\pi$ is $C(\chi)=[\chi-\sin(2\chi)/2]/\pi$. A union of $M$ such balls covers at most $M C(\chi)$. Consequently $M\ge\lceil q/C(\chi)\rceil$. The bound holds for any placement. Later starts and overlapping fronts only reduce their coverage.

To cover half the shell, a continuously growing converted region must first cover 39.23%. Using this intermediate fraction tightens the bound because more vacuum energy then remains. The maximum travel by that crossing is only 1.279° at light speed. Across all four endpoints the fixed witness $q=0.3923$ requires **at least 166,346 sites at light speed**, **at least 1,330,664 at half light speed**, and **at least 10,645,109 at quarter light speed**. The rounded integers were checked against independent quadratures for angular travel and cap volume. They are lower limits. A successful arrangement or physical mechanism remains to be demonstrated. [Calculation](seeds.py) · [All four endpoints](results.json)

For one initially extended ball, the reachable angular radius can grow from $\alpha$ to at most $\alpha+\chi$. Half of a three-sphere fills a hemispherical cap. Using the $q=0.5$ bound therefore requires an initial ball of radius at least 88.58°, covering at least **48.42% of the comoving volume**, for light-speed expansion from that ball alone. Multiple independent activations can have a common cause in the bulk. Earlier activation, a spatially extended incident disturbance, propagation through the bulk or large differences in the local expansion would require their own geometry. In this calculation newly produced radiation can first reach half the total energy only after at least half the plateau has been released, since expansion dilutes previously produced radiation and unconverted volume still carries its initial potential.

## A continuously nucleating population

In a second calculation, allow new nucleations everywhere at a constant Poisson attempt rate $\nu$ per unit physical three-volume per unit shell proper time. Set $x=H_0(t-t_0)$, $N=\ln(a/a_0)$, $h=H/H_0$, and $\eta=\nu v^3/H_0^4$. Light speed is one, and there are no initial bubbles. On a common smooth background, a bubble starting at $y$ can reach angular distance $\Delta\chi=\int_y^x v/(aH_0)\,dx'$. No run reached the antipode. For the sphere, its comoving volume is $A(\chi)=2\pi[\chi-\sin\chi\cos\chi]$. The probability of surviving in the initial phase equals the probability of zero successful past-cone attempts,

$$
P(x)=e^{-I(x)},\qquad I(x)=\frac{\eta}{v^3}\int_0^x [a(y)H_0]^3 A(\Delta\chi)\,dy .
$$

A homogeneous treatment takes $V=V_0P$ and deposits all released energy directly in massless excitations. In units of $V_0$, the new radiation obeys $r'=I'e^{-I}-4hr$. The feedback tracks use the [closed-shell energy and matter laws](../dynamics/README.md), frozen endpoint bulk mass and the volume-averaged densities. The expected surviving physical volume relative to its initial value is $\exp(3N-I)$. It starts shrinking when $I'>3h$. Neither that event nor radiation majority determines whether the converted region is connected on an individual shell. These are ensemble mean-field histories over twenty initial expansion times. No random realization or thermal collision process is assumed.

For numerical evaluation let $g=v/(aH_0)$ and $b=[a(y)/a(x)]^3$. Define $c_0=\int b\,dy$, $c_1=g^{-1}\int b\sin\Delta\chi\cos\Delta\chi\,dy$, and $c_2=g^{-2}\int b\sin^2\Delta\chi\,dy$, integrating from zero to $x$. Their causal initial values are zero. Differentiation gives $c'_0=1-3hc_0$, $c'_1=c_0-2g^2c_2-2hc_1$, $c'_2=2c_1-hc_2$, and $I'=4\pi\eta c_2$. Direct past-volume integration checks the recurrence at three times in every run. The fixed flat de Sitter control has the exact hazard $I'=(4\pi\eta/3)(1-e^{-x})^3$. Its surviving physical volume eventually shrinks only for $\eta>9/(4\pi)$. [Implementation and controls](check.py) · [Background on thermal transitions](../literature.md)

| Expansion law for $\eta=0.05$, $v=1$ | First shrinkage of surviving physical volume | First newly produced radiation majority | New radiation share at $x=20$ |
|---|---:|---:|---:|
| Fixed flat de Sitter | Never¹ | None by 20 | 5.236% |
| Prescribed closed expansion with the full original potential | None by 20 | None by 20 | 5.233% |
| Closed expansion responding to the released energy | 7.887 | 8.094 | Over 99.99% |

¹ Here $\eta=0.05$ is below the analytic threshold, so the surviving physical volume always grows on the fixed flat reference. Times are multiples of $H_0^{-1}$ after the radius-120 start. Table values use the eightfold positive half-angle preparation. Halving the integration step reproduced the crossing times within $2\times10^{-8}$ initial expansion times. The mean-field calculation also checks energy conservation and that the free spectator scalar stays in the force-free interval. The contrast with fixed expansion depends on sharing one expansion history even when local phase fractions differ strongly. A spacetime-resolved model of the fronts and gravity would test this assumption.

![The calculated surviving volume grows on a prescribed expanding background, and eventually shrinks when expansion responds to energy release. The new radiation share then passes half.](../plots/bubble-release.png)

## Why the same expansion can describe different thermal histories

Split the new radiation into isotropic particles and a bath, both with pressure one third of energy density. Let particles emitted at time $y$ transfer a fraction $1-\exp[-(\lambda/H_0)(x-y)]$ of their energy to the bath by time $x$, for a constant relaxation rate $\lambda$. Integrating this fraction against the positive comoving production weight $I'e^{-I+4N}$ gives the bath share. With the feedback parameters in the table, $\lambda/H_0=0,0.01,1$ give **0%, 10.81% and 99.9984%** of the new radiation assigned to the bath at $x=20$. Each has exactly the same homogeneous density, pressure and expansion history. A physical temperature would require an interaction, a particle distribution and a thermalization calculation. [Methods and physical literature](../literature.md)

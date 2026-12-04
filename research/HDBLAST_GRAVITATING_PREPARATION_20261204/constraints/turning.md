# A wall that reaches rest must start contracting in this model

Can the donor oscillators give the wall a second, outward start after it reaches radius two at rest? Within the relocated-donor model the radius has negative acceleration throughout every regular solution starting with nonnegative bulk mass. Both one-copy solutions that reach the matched rest state must proceed into contraction. The argument applies during charging, coasting and passive emission. It assumes the study's three oscillator modes, tuned positive tension, symmetric outgoing radiation and zero returning flux. [Charging dynamics](../core/moving.py) · [Radiation equations](../port/check.py) · [Matched trajectories](../inverse/results.json)

Write $F\ge0$ for the radiation power summed over both faces per physical wall volume. It is zero during preparation. The wall equations imply

$$
\frac{\ddot a}{a}=\dot H+H^2
=-e^2-\frac{\mu}{a^4}-(1+e)(e+3p)-F .
$$

Here $e,p$ exclude the constant tension. The outgoing beams contribute $-F$ to $\dot H$ via their positive normal pressure. Their net flux gives $\dot\mu=2a^4(1+e-H)F$. At $\mu=0$, the junction constraint gives $(1+e)^2-H^2=1+a^{-2}>0$, so $\dot\mu\ge0$ at this boundary and throughout a neighborhood of it. Nonnegative initial mass is preserved on every regular continuation of these equations.

## Sign of the oscillator pressure contribution

In the charging code's dimensionless coordinates, let $Q=x^2+16u^2+r^2y^2$, $r=\omega_{\rm slow}/\Omega_1$, and $k=\eta r$ with $0\le\eta<1$. The potential in per-copy energy units is $V=Q-2ky f(x)$. With kinetic energy $K$, the code uses $e=(\kappa U_0/a^3)(K+V)$ and $3p=(\kappa U_0/a^3)(\boldsymbol{x}\cdot\nabla V/2-K)$. The kinetic terms cancel exactly in $e+3p$. For $f=\sqrt{x^2+\epsilon^2}-\epsilon$ we have $|f|\le|x|$ and $|f'|\le1$. The odd control $f=x$ obeys both inequalities too. Consequently

$$
\begin{aligned}
\frac{a^3(e+3p)}{\kappa U_0}
 &= 2Q-ky[3f(x)+x f'(x)] \\
 &\ge 2\left[(|x|-\eta r|y|)^2+16u^2+(1-\eta^2)r^2y^2\right]\ge0 .
\end{aligned}
$$

The bound $|f|\le |x|$ gives $V\ge0$ by the same completed square, hence $e\ge0$. On disconnecting at $x=0$, the cross energy and its pressure contribution vanish. The free and radiating modes have $k=0$ and $a^3(e+3p)=2\kappa U_0Q$. The passive port only removes energy from the two fast modes. These signs establish $\ddot a<0$ at every finite admissible radius since $e=\mu=0$ together would require $H^2=-a^{-2}$. At a rest point the shell therefore has a strict local maximum, and its subsequent radial velocity keeps decreasing.

## A numerical check at the matched rest state

| One-copy preparation | $e$ | $e+3p$ | $\ddot a/a$ | Pressure required for $\ddot a>0$ |
| --- | ---: | ---: | ---: | ---: |
| Center | $8.22387\times10^{-5}$ | $4.17703\times10^{-6}$ | $-0.24983970$ | $p<-0.08329907$ |
| Positive offset | $8.14398\times10^{-5}$ | $4.13637\times10^{-6}$ | $-0.24984126$ | $p<-0.08329941$ |

Substitution of the archived density, pressure, outgoing flux and mass in the acceleration identity recovers the independently recorded $\dot H+H^2$ within $6\times10^{-14}$ for these two endpoints. All 240 stored initial, latch, post-latch and current-zero snapshots of the 60 gravitating charging histories also satisfy $e+3p>0$ and $\ddot a/a<0$. [Charging data](../core/results.json) · [Inverse rest data](../inverse/results.json)

Different matter could supply stronger negative pressure. At a rest point with $p\ge-e$ the largest permitted acceleration satisfies $\ddot a/a\le2e(2+e)-a^{-2}-F$. At $a=2$ even the most favorable case $p=-e, F=0$ needs $e>\sqrt{1+1/8}-1=0.06066017$ for outward acceleration, about 738 or 745 times the retained densities above. This comparison changes the density and adjusts the mass according to the same rest constraint. At the actual densities even $p=-e$ gives inward acceleration.

## Time available for regular contraction

Let $a_*,\mu_*>0$ denote the radius and mass at rest. During contraction $1+e-H>0$, hence $\mu\ge\mu_*$ for a passive outgoing port. The acceleration identity gives $\ddot a\le-\mu_*/a^3$. Multiply by the negative radial velocity and integrate from rest to obtain

$$
\dot a^2\ge\mu_*(a^{-2}-a_*^{-2}),\qquad
\tau(a)-\tau_*\le\frac{a_*}{\sqrt{\mu_*}}\sqrt{a_*^2-a^2}.
$$

For a regular continuation reaching $a=1$ the bound is 1.73263 wall proper-time units, rounded upward for both one-copy cases. A positive-radius solution satisfying all the assumptions can remain regular for at most $a_*^2/\sqrt{\mu_*}$, approximately 2.00066 in the center case and 2.00065 in the offset case. A boundary of the model's validity could intervene sooner. Establishing the nature of the eventual spacetime requires evolution beyond the finite runs.

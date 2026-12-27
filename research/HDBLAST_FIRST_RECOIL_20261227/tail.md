# Can arbitrarily fine angular structure supply the missing recoil?

[Study](README.md) · [Surface identity](force.md) · [Rational bounds](tail.py) · [Energy check](independent.py)

**Allow all angular harmonics, at any frequencies and phases.** Under a separate passive energy budget for each degree, the original thermal supply still falls short. The argument uses a bulk energy estimate to control the angular gradient on the source. It applies to a regular time-dependent spherical geometry, including a solution sourced by these fields. It makes no small-field approximation.

## Energy in the gap

Use the coordinates, matter and units of the [surface test](force.md). Work in $e\le r\le R$ with $N,b>0$, scalar data initially zero, no other source, and a fixed section $R$ beyond the wave front throughout the test. This only needs a short regular gap. Take solutions with finite stress integrals, the integrated wave energy law below and well-defined surface traces. Independent scalar multiplets can share the same gravitational field. Spherical geometry keeps different angular degrees separate in the free field equation.

For one degree, use $X=\psi_t/N$, $Z=b\psi_r$, $\lambda=n^2-1$ and write
$$
 \rho=\tfrac12(|X|^2+|Z|^2+\lambda|\psi|^2/r^2),\qquad
 W_n=\int_e^R(r/e)^3\rho\,dr/b .
$$
These include all copies at the given degree. The radial wave equation and its energy law are
$$
 \partial_t(X/b)=r^{-3}\partial_r(r^3NZ)-N\lambda\psi/(br^2),
$$
$$
 \partial_t(\rho/b)=r^{-3}\partial_r(r^3N\,\operatorname{Re}\langle X,Z\rangle)
 +N_r\operatorname{Re}\langle X,Z\rangle+
 \frac{b_t}{b^2}(|X|^2+|Z|^2-\rho).
$$
Multiply the first equation by $X$ and use $Z_t=b(NX)_r+(b_t/b)Z$. At the lower endpoint the divergence contributes $J_n=-\operatorname{Re}\langle X,Z\rangle_e$ with the stated sign. Thus for $k(t)=\sup_{[e,R]}(|bN_r|+|b_t/b|)$,
$$
 W_n'\le J_n+kW_n .
$$

**Backreaction check.** For the total stress, write $m=r^2(1+r^2-b^2)$. The Einstein constraints give $m_r=4r^3\rho_{\rm tot}$ and $m_t=4r^3 bN\operatorname{Re}\sum_n\langle X,Z\rangle$, so $m_t(e)=-4e^3 b_e J$ and $m_t(R)=0$. Summing the energy equations after multiplying by $b$ cancels all volume terms in the mass balance. Indeed $N_r/N-b_r/b=2r(\rho_{\rm tot}+P_{\rm tot})/b^2$ and $b_t=-2rN\operatorname{Re}\sum_n\langle X,Z\rangle$. This cancellation need not occur degree by degree. The proof retains the metric terms in $W_n$.

## What is assumed about the source?

Suppose the net energy supplied to each degree satisfies, for every prefix,
$$
 \int_0^t J_n\,ds\le t\,\mathcal P_n .
$$
An initially empty passive filter with no work input or transfer between degrees obeys this when its incident power per degree is bounded by $\mathcal P_n$. The incident power pays for the net outgoing field, stored energy and unused outputs. The condition allows a signed instantaneous flux, delay, thermal correlations and time variation within the budget. For random fields apply it in the same mean as the stress calculation. Merely assuming total passivity would be insufficient. Active angular conversion or previously stored energy would require a new bound.

Integrate the differential inequality first. Gronwall's inequality with nondecreasing majorant $t\mathcal P_n$ gives $W_n(t)\le A_T t\mathcal P_n$, $A_T=\exp(\int_0^T k\,dt)$. We use $\int_0^T k\,dt\le4$ so $A_T<55$. This holds sufficiently near zero for regular coefficients with locally integrable $k$. Its validity out to a particular finite time is an explicit condition on the metric.

An angular gradient at the surface costs energy in the bulk. Dropping the kinetic energy and applying the arithmetic-geometric mean to the other two terms gives
$$
 W_n\ge\int_e^R (r/e)^3 \frac{\sqrt\lambda}{r}|\psi|\,|\psi_r|\,dr
 \ge \frac{\mu_n}{2}|\psi(t,e)|^2 .
$$
The last step uses $\psi(t,R)=0$ and $(r/e)^2\ge1$. This estimate does not require a positive time-averaged propagation speed.

## Separating the high harmonics

For any integer $M$ with $2\mu_M T/\pi<1$ take $0\le c\le\sqrt{1-(2\mu_M T/\pi)^2}$. The low modes give $I_{\le M}-cE_{\le M}\ge0$ by [completing the square](force.md), regardless of the sign of their net energy. On the rest discard both nonnegative squares and use the trace estimate. For total $E>0$ this yields
$$
 \boxed{1-\frac{I}{E}\le1-c+\frac{A_T T^2}{2E}
 \sum_{n>M}\mu_n\mathcal P_n .}
$$
Thus the result also applies to many nonthermal baths. For example if $\sum_n\mu_n^2\mathcal P_n<\infty$, take $M=\lfloor a/T\rfloor$ with any sufficiently small fixed $a>0$. The weighted tail is $o(T)$ by comparison with the second moment tail divided by $\mu_{M+1}$. When $E\ge6T^3$ the last term tends to zero. Letting $a$ decrease to zero then gives $\limsup_{T\downarrow0}(1-I/E)\le0$. A strictly positive limiting deficit is impossible, even without regularity of the angular derivative of $v$ at onset.

## Explicit thermal limit

Use the [previous incident measure](../HDBLAST_THERMAL_ROUTING_20261227/beam.md) including $n^2$ copies at index $n$. Give the source the full hot supply at $\Theta=1410000$ with $D=e\Theta=2538000$, $C=800(\Theta/10^6)^5<4500$, $I_4=24\zeta(5)>24.88$,
$$
 \mathcal P_n=\frac{3 C n^2}{I_4 D^3}
 \int_{\sqrt{n^2-1}/D}^{\infty}\frac{x}{\exp x-1}\,dx .
$$
This overestimates any temperature given by $10^6\sqrt{U/0.10278215}$ with $0\le U\le\Sigma_i$. The prefactor grows as $\Theta^2$ and the lower limit falls. This is an assumption on accessible incident ports. Output need not be Planck distributed.

Set $T_*=4\times10^{-10}$, $0<T\le T_*$, $M=\lfloor0.074/T\rfloor$, $c=0.99965745$. For $y=(n-1)/D$ the integral is bounded by $(y+1)/(\exp y-1)$ by integrating $x\exp(-x)/(1-\exp(-y))$. Use $\mu_n\le n/e$ to get
$$
 \mu_n\mathcal P_n\le\frac{3C\Theta}{I_4D}\frac{(y+1)^4}{\exp y-1}.
$$
The summand decreases here. Bound the right-endpoint sum by the integral from $(M-1)/D\ge Y=72T_*/T$. It follows that
$$
 \sum_{n>M}\mu_n\mathcal P_n\le
 \frac{3C\Theta}{I_4}\frac{z^4+4z^3+12z^2+24z+24}{\exp Y-1},\qquad z=Y+1.
$$
Even after division by $T$ the right side is largest at $T_*$ because each term is proportional to $Y^j/(\exp Y-1)$ for $1\le j\le5$ after expansion. At $T_*$ the weighted supply is below $1.236\times10^{-15}$. Matching energy and impulse there would require above $8.33\times10^{-15}$ under the same metric bound.

**Conclusion.** If energy matches, $E\ge6T^3$ and $1-I/E<0.000357$ throughout these opening durations. The prescribed deficit exceeds 0.000438. The excess impulse exceeds $0.000081 E$. This is a sufficient exclusion interval. Optimizing the split or solving the coupled initial-boundary problem may extend it. Nothing here tests the total energy of an entire long pulse, and a very small early mismatch might have no measurable effect at the receiver.

Run **python3 -IB tail.py** for the numerical inequalities and **python3 -IB independent.py** for the differential identities, finite-element check and target quadrature.

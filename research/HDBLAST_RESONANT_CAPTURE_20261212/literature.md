# What would make the wall absorb a pulse?

The simulation gives the wall a scalar field and a particular coupling to a signed wave. There are three separate questions. Can a localized degree of freedom exist? Can an incident wave load it? Where does energy go when it leaves that field?

## A possible localized field

[Chattopadhyay and Sengupta, arXiv:2609.37346](https://arxiv.org/abs/2609.37346) study a smooth five-dimensional kink with gravity. Their candidate is a leaky resonance of the coupled scalar and metric perturbations. In the weak-gravity regime its frequency approaches the flat-kink shape frequency $\sqrt{3}\,k$. At finite gravitational coupling a resonance peak alone does not establish a normalizable massive field on the wall.

Their §8.1, Eqs. (118)–(126), illustrates a coupling of the resonance $Q$ to the trace of the matter stress tensor. Its strength depends on the overlap of the profiles in the extra dimension. The ideal radiation fluid here has $-\rho+3P=0$, so the linear trace interaction vanishes for this source in that approximation. The branching fraction $\Gamma_{\rm br}/(\Gamma_{\rm br}+\Gamma_{\rm bulk})$ describes the fate of energy **already in** the resonance. It gives neither the loading efficiency nor a measured decay rate. A rate inferred from leakage into the bulk cannot simply be counted as heat on the wall. The present calculation prescribes a surface scalar with its own potential. It has no computed kink profile, overlap or leakage width.

## How could energy enter?

* [Diakonos, Saridakis and Tetradis, hep-th/0409025](https://arxiv.org/abs/hep-th/0409025), Eqs. (2), (4)–(8), send a bulk packet into a reflecting boundary. A quadratic interaction shifts the squared frequencies of field modes on the brane by $g\varphi^2$. They evolve excited modes and their feedback. That mechanism is insensitive to reversal of the entire incident field's sign. Here the drive is linear in the signed amplitude $j$. A record of the power $F=j^2$ alone leaves a physical input unspecified.
* [Wenner et al., arXiv:1311.1180](https://arxiv.org/abs/1311.1180) tested capture in a microwave resonator with an exponentially rising input. The incoming and emitted amplitudes interfere. High efficiency depends on their temporal match. [Kiilerich and Mølmer, arXiv:1902.09833](https://arxiv.org/abs/1902.09833), Eq. (3), construct a virtual absorbing cavity for a normalized mode $v(t)$ with coupling proportional to $v^*(t)/\sqrt{\int_0^t |v|^2dt'}$. The singular behavior at the start of an ideal capture has a counterpart in the mechanical calculation below. Their coupling is an imposed function of time. Here a real scalar's displacement sets the coupling.

## Where could the energy go?

[Himemoto and Tanaka, gr-qc/0212114](https://arxiv.org/abs/gr-qc/0212114), Eqs. (3)–(5), model transfer from a bulk inflaton with a local dissipative term at a brane. Their late-time four-dimensional description assumes small mass, expansion and dissipation rates in units of inverse AdS length. This is precedent for posing an effective transfer problem. It does not determine the damping or the final state in this shell geometry.

The [local wave model](mechanics.md) shows exactly what is needed in one example to direct missed power into a second channel. A second channel can carry coherent waves. Treating that power as an isotropic radiation fluid on an expanding wall is a further hypothesis. Establishing it would require a stress tensor for the receiving modes, an account of any return flux and a calculation of their interactions and equilibration time.

## Why the coupling has a fractional power

Let $T$ be elapsed proper time at the receiver from the pulse front and $u=d\phi/dT$. Use the fully aligned channel with $\phi(0)=u(0)=0$, $V(0)=V'(0)=0$, bounded $3H+\gamma$, and a smooth nonnegative potential near zero. The equation is

$$
\dot u+(3H+\gamma+b^2)u+V'=2bj.
$$

Both launch states have $j=J T+O(T^2)$, $J>0$. In the [source calculation](live/check.py) the two velocity components start at zero. If $s$ is donor time, $q(s)$ the signed signal used by the code and $g_0=(ds/dT)_0$, then $J=\sqrt{E_0/a_0^3}\,g_0^2 q'(0)$ with $a_0$ evaluated at first light. Differentiating the source matrix exponential gives $J\approx36\,495$ for the centered state and $55\,330$ for the offset state.

1. For any continuous finite $b$ near the origin, $u=b(0)JT^2+o(T^2)$, so $(j-bu)^2/j^2\to1$. Even if the total missed fraction is small, a receiver starting from rest with finite coupling misses essentially all the leading edge.
2. Ideal matching would impose $bu=j$. Then $e=u^2/2+V$ obeys $\dot e=j^2-(3H+\gamma)u^2$. Since $u^2\le 2e$, integration gives $e=O(T^3)$, $\phi=O(T^{5/2})$, $V=O(T^5)$ and integrated drag $O(T^4)$. Thus $e\sim J^2T^3/3$. On the positive branch

$$
u\sim J\sqrt{2/3}\,T^{3/2},\qquad
\phi\sim (2/5)J\sqrt{2/3}\,T^{5/2},\qquad
b\sim\sqrt{3/(2T)}.
$$

Eliminating time yields $b\sim C X^{-1/5}$, $X=10^6\phi$, with $C=\sqrt{3/2}\,[10^6(2/5)J\sqrt{2/3}]^{1/5}$. The centered and offset states require different coefficients, about 126.85 and 137.86. Even this ideal asymptotic law cannot match both fronts with one coefficient. The power motivates the trial shape only. The gain 95, finite core 0.1 and taper scale 69 are design choices for the finite pulse. No microscopic calculation fixes them.

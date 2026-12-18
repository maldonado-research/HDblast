# A channel with one escaping wave and a separating pair

Working argument · 15 December 2026 · Numerical units of the [independent chains](https://github.com/maldonado-research/HDblast/tree/66dabfb76d10bc47eec93773aa8f7c30f12d77cc/research/HDBLAST_INDEPENDENT_20261215)

Give both donors the mobile relative coordinate in [the Hamiltonian](mobile_bounds.md). The full Hamiltonian has simultaneous access to both slabs and allows any number of returns. This note concerns the existence of an outgoing state. It leaves open its overlap with a particular incident particle.

## Isolated residual slab

Take the outgoing wave on A. At distant sites on that chain the reflection operator equals $-1$. A pair on B far from its relative endpoint erases the coupling to B. With the B environment in its ground state, the remaining localized Hamiltonian is

$$
K_J=T+H_{\rm int}-\chi_A X,\qquad
H_{\rm int}=0\oplus(J(2-S-S^\dagger)-\delta),\quad
X=|D\rangle\langle1|+|1\rangle\langle D|.
$$

Here $\delta=1/8$, $T=-\partial_x^2/20$, and $|D\rangle$ denotes the unconverted donor. The essential threshold is $-\delta$. Indeed the bounded slab interaction has finite rank in the internal variable and is compact after the free resolvent by local spatial compactness. Write $\beta(J)=\inf\sigma(K_J)$. It is nondecreasing in $J$.

For each benchmark $J$ below, the active internal matrix $H_{\rm int}-X$ has eigenvalue $-C$ with donor amplitude 1 and pair amplitudes $C(JC)^{n-1}$ for $n\ge1$, all before normalization. The recurrence gives

$$
C(C-\delta)=(1-JC)^2,\qquad JC<1,\quad C>\delta.
$$

Use this vector even outside A. Its normalized expectation of $H_{\rm int}$ is nonpositive because the normalized pair kinetic expectation $2J(1-JC)$ is at most $2J<\delta$. Thus the scalar comparison has a well of depth $C$ inside and zero outside.

Choose $q=0.31$, $L=9.7$ and $b=C-q^2/20$. The spatial trial profile is $\cos(qx)$ with $x$ measured from the slab center, extended continuously by exponentials with decay rate $\sqrt{20b}$. In the form of $20(K_J+b)$ the two exteriors cost at most $2\sqrt{20b}\cos^2(qL/2)$, while the interior contributes $-2q\tan(qL/2)\cos^2(qL/2)$. Since $0<\pi/2-qL/2<0.068$, the inequalities $\sin u\le u$ and $\cos u\ge1-u^2/2$ give $q\tan(qL/2)>4.5>\sqrt{20b}$. The Rayleigh quotient proves $\beta(J)<-b$.

[Exact rational checks](opening.py) using $3.1415<\pi<3.1416$ give the following strict upper bounds on the channel edge $E_*(J)=49/8+\beta(J)-\delta$. Each row extends to all smaller nonnegative $J$ by form order.

| Maximum hopping | Upper bound on the edge |
|---:|---:|
| 0.0584 | 4.999 |
| 0.05945 | 5 |
| 0.0605 | 5.001 |

## The full Hamiltonian

For $J>0$ the channel consists of a bound spatial mode of $K_J$, a traveling wave on A's environment chain, a freely separating B pair, and B's environment ground state. Its continuous band covers $E_*(J)$ through $E_*(J)+4+4J$. The elementary bound $\beta\ge-1-\delta$ keeps the upper edge above the incident window. The interior supports true outgoing packets for every gap. To see this, start with products of the bound mode and smooth packets in the two moving half-lines, spectrally supported away from their band endpoints. Use the constant bulk Dirichlet chain for A, including the edge site, as the comparison dynamics. The two Hamiltonians differ on this injected subspace only by terms at A's chain endpoint and B's pair endpoint. Their norms are bounded by a constant times the sum of the two endpoint amplitudes. Each endpoint amplitude decays faster than every inverse time power by integration by parts in the sine transform. Cook's integral therefore converges. The outgoing map is isometric by norm conservation. The estimate is independent of the position of the B slab. For $J=0$ one can place B at a fixed converted site $n\ge2$ but this does not represent a propagating spectator.

Consequently for $0<J\le0.0584$ the whole narrow energy window has such an available exit, and for $J=0.0605$ a positive-length part near its upper end does. Energy availability alone supplies no lower bound on the probability for the original incoming state, which starts with both donors unconverted. The [two-slab inequality](sharp.md) separately treats the possibility of an earlier threshold. The same construction applies after exchanging the labels.

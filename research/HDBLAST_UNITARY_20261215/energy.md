# Where the energy goes during a conversion

[Study guide](README.md) · [Compare the two histories](https://maldonado-research.github.io/HDblast/unitary/) · [Full table](release.csv)

Start with a single bare parent. It can turn into a pair, which can turn back into the parent. For a constant interaction the two daughters may appear to gain free energy. At that instant the interaction itself carries the opposite amount. Switching it off changes the energy of the system. For a pulse that ends smoothly at zero, we can check the cost by integrating the work of the switch.

## The model

Time and energy are in reciprocal units with $\hbar=1$. Use the reference field mass as energy unit. Take $E=1/2$, $Q=E\sqrt{0.9996}$ and $\delta=E-Q\simeq0.00010001$. These give parent mass 0.01. For a massless pair of total momentum $Q$, let $s$ be its total energy and $d=s-Q$. Use the same duration as the [expanding benchmark](../HDBLAST_FEEDBACK_20261215/spin.md),

$$
 U=2(e^{0.001/2}-1)/(20\gamma)=98.0637295757\ldots,\qquad\gamma=5.1\times10^{-7}.
$$

Freeze the energies during the numerical calculation. Here $g$ denotes a new coupling strength unrelated to $\gamma$. We use a single parent and a single pair sector with no initial pairs, other particles, or subsequent scattering. For a prescribed cutoff $\Lambda$ and $0\le d\le\Lambda$ set

$$
 x=d-\delta,\qquad v(d)=\sqrt{\frac{2Q+d}{2\pi(E+Q)}}\,
 \cos^2\!\big[\pi\max(0,d/\Lambda-1/2)\big],\qquad w(d)=2\pi v(d)^2 .
$$

The weight vanishes above the cutoff. The factor $2Q+d$ comes from integrating the $r+p_z$ spin channel over relative outgoing angles at fixed total energy in the [two-body calculation](../HDBLAST_FEEDBACK_20261215/window.md). Only the angular combination excited by this vertex is retained at each $d$. The high-energy taper is an assumption. The cutoff is part of the Hamiltonian, and we hold the bare parent energy fixed when varying it.

In a frame rotating at $E$, the parent amplitude $p$ and continuum amplitude $c$ evolve by

$$
 i\dot p=g h\int v c\,dd,\qquad
 i\partial_t c=x c+g h v p,\qquad (p,c)(0)=(1,0).
$$

For real $g,h$ these equations generate unitary evolution on $\mathbb C\oplus L^2([0,\Lambda])$. The amplitude for returning to the parent is coherent. It describes a different process from a Boltzmann inverse rate in an ensemble. No approximation in powers of $g$ is needed for these equations within the truncated model.

## Accounting for all energy terms

Write $P=\int|c|^2dd=1-|p|^2$. For $P>0$, $\bar s$ is the mean pair energy conditional on projecting onto the pair sector. Let $J=2g\operatorname{Re}(p^*\int v c\,dd)$. Then

$$
 \Delta=\int x |c|^2dd=P(\bar s-E),\qquad I=hJ,\qquad
 W=\int_0^t \dot h(u)J(u)du,\qquad \boxed{\Delta+I=W}.
$$

Indeed the initial interaction expectation vanishes, and the Hamiltonian expectation changes only through its explicit time dependence. The free shift $\Delta$ includes the loss of parent energy. The reported interaction and work per pair are expectation values divided by $P$.

| Choice at $\Lambda=2$, $g=0.015$ | $P$ at $U$ | $\Delta/P$ | $I/P$ | $W/P$ |
|---|---:|---:|---:|---:|
| $h=1$, still coupled | 0.01126435 | +0.04307857 | −0.04307857 | 0 |
| $h=\sin^2(\pi t/U)$, released | 0.00424720 | +0.03017827 | 0 | +0.03017827 |

* **Constant.** The work column starts at preparation of the bare state with the coupling already on. An instantaneous switch-off at the endpoint costs $-I$ at unchanged state. Waiting can leave a substantial [bound-state contribution](bound.md). Changing the cutoff from 1 to 4 at this strength raises $\Delta/P$ from 0.03466 to 0.05583. This sensitivity prevents extrapolation to an unregulated system.
* **Pulse.** The interaction is off at both ends. For the displayed example the switch supplies about 0.000128 per initial parent, or about 6.04% of $E$ per conversion. A [continuum estimate](driven.md) proves a cost above 6% throughout $0<g\le0.015$ for this cutoff and pulse. The [short-release bound](threshold.md) addresses other shapes, including complex amplitudes.
* **Comparison.** The two histories have different integrated squared couplings, $g^2 U$ and $3g^2 U/8$. Compare their probabilities using that distinction. In the [two-level example](reservoir.md), the gap changes $x$ and a much narrower band changes $v$. Its work balance includes the energy store.

## Numerical checks

[Gauss–Legendre quadrature and DOP853](evolution.py) split the band at the onset of the taper, using 112 and 176 nodes per panel. The work equation is evolved explicitly. The replay checks normalization and energy on 257 sampled times and uses a sparse exponential action for the constant Hamiltonian. [Independent integration](independent.py) uses Fejér's second rule with 132, 168 and 224 points per panel, and symmetric eighth-order composition with 256, 512 and 1024 time steps. Each substep is unitary, alternating free phases with a two-state rotation about the coupled continuum direction. Its pulse area and work increment are integrated exactly on that subflow.

The [table](release.csv) includes both strengths and three cutoffs. Its free, interaction and work columns are divided by $P$. The last columns are $P/P_1$ and $\Delta_1/P_1$, with subscript 1 obtained by replacing $p$ by 1 in the pair amplitude. Agreement in number at the percent level does not license dropping the interaction term in the energy. [Replay](replay.py) compares both calculations, the table and the interactive page. Numerical refinement is evidence of convergence. The continuum arguments have separate checks.

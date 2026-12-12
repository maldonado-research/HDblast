# Designing a carrier for a changing particle mass

A donor's power is its energy output per unit time. That power could be carried by many low-energy quanta or fewer high-energy ones. The [previous source calculation](https://github.com/maldonado-research/HDblast/tree/29faaf7cade90ff7bd5d6cd343fa7d428b43586c/research/HDBLAST_PULSE_STORAGE_20261212/field) fixes the power. Here we solve for one energy per quantum that would give the desired particles. This is an inverse problem. The answer specifies what a proposed source would have to do.

## Local energy and momentum

Take two equal, opposing incident quanta with energy $k\epsilon$ each in their respective donor frames. Both have energy $gk\epsilon$ at the receiving shell, with $g=ds/d\tau$ for donor and receiver proper times. A local vertex confines two equal-mass daughters to the shell, with opposite tangential momenta and an isotropic distribution over many events. Assume no other product or recoil. Define

$$
X=M_0/\epsilon,\quad m=M/M_0=e^{-5500\phi},\quad
q=ap_{\rm phys}/(4.7 M_0),\quad
\mathcal E=\sqrt{m^2+(4.7q/a)^2},\quad k_{\rm req}=X\mathcal E/g.
$$

Here $a$ is the shell radius and $\mathcal E$ is the local energy of one daughter in units of its initial mass scale $M_0$. The displayed mass law applies through the crest. All illumination ends on this branch. The subsequent evolution uses the smooth saturation in the previous study. The source is allowed any multiplier between 1 and 4. The oscillator frequency ratio motivates this test range. An arbitrary mapping between oscillator power and quanta is an additional assumption.

We integrate the geometry together with this rule. While $1\le k_{\rm req}\le4$, supply the required energy and convert a fraction $\eta$ of the instantaneous power into pairs. The ideal design uses $\eta=1$. Otherwise set $\eta=0$. In all cases the remaining power enters a radiation fluid. This assumes a separate deposition channel for that radiation. The source would have to anticipate the result at reception. The [preset schedule calculation](../detune/README.md) tests whether a source programmed in advance can reproduce a design without adjusting to events on the shell.

## Evolution and checks

The donor loses proper energy $E$ at rate $P$. Use radius $R$, proper radial speed $v$, $\beta_i^2=1+R^2+v^2$, $\mu=4E(\beta_i-E/R^2)$, and $g=(\beta_i+v-2E/R^2)/[a(1+e+H)]$. The two beams supply $F=2Pg^2/a^3$ per unit proper volume and receiver time. Define $b=(4.7q/a)^2/\mathcal E^2$ and $c=-\partial_\phi\log M$. With $B$ the particle energy density, the particle pressure is $bB/3$ and the scalar force from the particles is $G=c(1-b)B$. Dots below denote receiver time. The [earlier potential](https://github.com/maldonado-research/HDblast/blob/29faaf7cade90ff7bd5d6cd343fa7d428b43586c/research/HDBLAST_PULSE_STORAGE_20261212/field/README.md), $\gamma=1$ and $\lambda=0.5$ are unchanged.

$$
\dot B=\eta F-[(3+b)H+\lambda]B-Gu,\quad
\dot\phi=u,\quad \dot u=G-V'-(3H+\gamma)u,\quad
\dot r=(1-\eta)F+\lambda B+\gamma u^2-4Hr .
$$

For $e=B+V+u^2/2+r$ and $p=bB/3-V+u^2/2+r/3$ this gives $\dot e+3H(e+p)=F$. The different kinds of energy enter the same acceleration equation

$$
\dot H=a^{-2}-2\mu/a^4-3(1+e)(e+p)-F,\qquad \dot a=aH .
$$

A second ledger evolves $J=M_0$ times the number of surviving daughters per unit solid angle. Each quantum gives one daughter when converted. Both sides are already included in $F$.

$$
\dot J=\eta a^3F/\mathcal E-\lambda J,\qquad a^3B=J\mathcal E .
$$

The [program](check.py) monitors this equality along with the bulk mass ledger, Friedmann constraint and ordering of the two surfaces. It stops and restarts at each edge of the allowed band. Segment modes −1, 0 and 1 denote a required carrier below, inside and above the band. Prompt fractions use the local energy weight $2Pg\,ds$ for both beams. After the pulse each successful trial continues to receiver time 25 measured from the last ray. For the contracting coast, the [previous source ordering check](https://github.com/maldonado-research/HDblast/blob/29faaf7cade90ff7bd5d6cd343fa7d428b43586c/research/HDBLAST_PULSE_STORAGE_20261212/field/README.md) applies using $e\le e_T(a_T/a)^6$.

## Outcomes

At $X=4.18,\ q=0.005$ the fraction diverted outside the band is 0.001372% for center and 0.001533% for offset. The minimum radii are 4.600946 and 4.600960. At $q=0.010$ both still turn. At $q=0.015$ both fields reverse below the crest on the first attempt despite similarly high energy conversion.

At $X=4.20,\ q=0.005$ the center design also exceeds the upper edge of the band while substantial power arrives. Total diversion rises to 2.009585% and the first ascent fails. The offset case still turns. This pair of ratios was selected to probe a change seen in the fixed-history windows. The numerical comparisons are local sensitivity tests. A failed first ascent alone leaves later attempts undecided.

[All twelve records](results.json) · [Separate integration using null time and a number variable](../independent/README.md) · [Finite conversion rates](../rate/README.md)

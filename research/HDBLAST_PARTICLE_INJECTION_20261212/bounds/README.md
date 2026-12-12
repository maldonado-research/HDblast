# How much deposited energy could directly make low-momentum pairs?

On the two archived cold trajectories, one fixed incoming energy or even a choice of two fixed energies can satisfy the direct pair-production condition for **less than 0.34%** of the deposited energy. Allowing the incident energy to vary freely within the entire fourfold band on every ray raises the best kinematic share above **99.998%**. The endpoint mismatch alone is therefore a poor guide to the affected energy for a continuously adjustable spectrum. [Earlier endpoint test](https://github.com/maldonado-research/HDblast/issues/157#issuecomment-7641442118) · [Numerical results](results.json)

## What is being counted?

Hold the source, geometry, scalar and received energy history fixed at the [cold reference calculation](https://github.com/maldonado-research/HDblast/tree/1eeec4b64650c0df70ab56d940984ebefe04b0a5/research/HDBLAST_PULSE_STORAGE_20261212/field). This asks which rays are compatible with a different microscopic interpretation. Changing the way energy enters matter could change the trajectory itself. The source power history provides no measurement or prediction of the incoming particle spectrum. The spectral options here are hypotheses.

In units with light speed one, suppose two equal opposing quanta of source energy $k\epsilon$ produce precisely two identical daughters locally, conserving energy and momentum with zero net recoil. Each arrives with energy $g k\epsilon$ and yields one daughter of mass $M_0 m$, with $m=\exp(-\kappa\phi)$ during the pulse. Define $X=M_0/\epsilon$, $a_0=4.7$, and limit the comoving momentum $q=a p/(a_0 M_0)$ to $Q=0.010$. Pair threshold and the upper limit on momentum give the **closed** allowed interval

$$
kL(s)\le X\le kU(s),\qquad
L=\frac{g}{\sqrt{m^2+(Qa_0/a)^2}},\qquad U=\frac{g}{m}.
$$

For one carrier set $k=1$ by the definition of $\epsilon$. For two lines take the union of the intervals for $k=1$ and $k=4$. For the continuous band their union over $1\le k\le4$ is $[L,4U]$. In the latter two cases the test assigns **all** the power on a ray to whichever energy would work best. This is an optimistic kinematic allowance. A mixed beam, a fixed spectral shape, a small interaction probability or momentum restrictions from the underlying boundary theory can lower the yield.

On each outgoing ray let $s$ be emitter proper time and $\tau$ receiver proper time. The received-to-emitted energy ratio is $g=ds/d\tau$. The power $P$ of each donor supplies total incoming density rate $F=2Pg^2/a^3$ at the receiver. The share reported here is the integral over the allowed parts of the pulse divided by the integral over the full pulse, using

$$
dW=a^3 F\,d\tau=2Pg\,ds .
$$

This counts **locally deposited energy per comoving solid angle**. The factor of two counts the two sides. No particle count, compression work or additional weighting by detector time enters the fraction.

## Maximization over one fixed mass ratio

The entries bracket the largest compatible percentage of $W$ over all $X>0$ separately for each preparation. Rounding is outward. The 262,144-cell method below allows arbitrary disconnected time intervals.

| Incident-energy choice | Center, percent | Offset, percent |
| --- | ---: | ---: |
| One fixed carrier | 0.3122–0.3161 | 0.3316–0.3351 |
| Either of two lines, chosen separately on each ray | 0.3122–0.3161 | 0.3316–0.3351 |
| Any energy in the fourfold band on each ray | 99.998644–99.998645 | 99.998554–99.998555 |

The continuous-band result is sensitive to the fixed ratio near its upper threshold. For **the same $X=4.2$** in both preparations, the center allows about 98.0011% in two windows. The first covers $s=0$ to $0.00156848$ and accounts for 95.3079%. The second extends from $0.00168539$ to $0.00406768$ and contributes 2.6932%. The offset allows 99.9985% in one window. At $X=4.19$, both allow more than 99.99848%. The discrete two-line prescription at $X=4.2$ allows about 0.02508% for center and 0.00000650% for offset. These examples integrate the piecewise-linear log thresholds and cumulative energy. Each connected interval is listed in the record.

## Computing conservative envelopes

Rebuild the cold trajectory in source proper time using the archived material law and oscillator amplitudes. Integrate $W$ as a state variable. For each source-time cell, expand both endpoints of the log allowed interval to cover **any** allowed part of the cell, and separately shrink the interval to retain only ratios that work **throughout** the cell. For example, with left and right log limits $l=\log L$ and $u=\log U$ sampled at both ends, the outer interval for a single line is $[\min l-\delta,\max u+\delta]$, the inner is $[\max l+\delta,\min u-\delta]$. Omit empty intervals. For a band add $\log 4$ to the right limit. For two lines include also a copy shifted by $\log 4$ and check that the outer intervals of one cell are disjoint. Place the cell's whole energy at its interval start and remove it after the end in a sorted sweep over $\log X$. Starts precede ends at ties. The two largest cumulative weights bound the optimum from below and above, without a grid in $X$.

The cell padding uses width $h$ in donor time,

$$
\delta=10^9 h^2/8+4h+2\times10^{-10}.
$$

The first term bounds linear interpolation error from rapidly changing quantities. The second covers slowly varying factors. The last is a numerical allowance. The following estimates explain the first two terms.

* For source energy $E$, $\log g=\log E+S$, with $S=\log(B_s/E)-\log B_w$, $B_s=\beta_g+v$ and $B_w=a(1+e+H)$. The signed junctions give $(\log(B_s/E))'=2E/R^3-(R+\mu/R^3)/B_s$ on donor time. On receiver time, $d\log B_w/d\tau=H-3(e+p)+(a^{-2}-2\mu/a^4)/(1+e+H)$. With $4.5<a,R<5$, $0<\mu<23$, $0.8<g<2.2$, $|H|<0.05$, $0\le e<0.02$, $0\le e+p\le2e$ and $E<1$, these give $|S'|<3$. Also $|(\log a)'|<0.063$. The interpolation error from $S$ and from freezing the radius in $l$ is bounded by $4h$.
* The damped oscillator vector has norm at most one, its generator norm is at most $6100+C/2$, and the squared coupling norm $C<18100$. Half of the initial rest energy is retained. From $E'=-P$ this gives $|E'/E|\le C$ and $|(\log E)''|\le2C(6100+C/2)+C^2<8.8\times10^8$.
* The field has $|\dot\phi|<0.2$, $|\ddot\phi|<127$ from the force equation and $|g'|\le2.2(C+3)$. Hence $|\phi''|\le(127+0.2|g'|)/g^2$. With radius held fixed, the mass-dependent log terms have second derivative bounded by $\kappa|\phi''|+(\kappa\phi')^2/2<7.2\times10^7$. Combining the rapid terms gives the stated $10^9$ bound. Dots denote receiver-time derivatives and primes donor-time derivatives. [Clock and junction definitions](https://github.com/maldonado-research/HDblast/blob/1eeec4b64650c0df70ab56d940984ebefe04b0a5/research/HDBLAST_DEEP_EMITTER_TRANSPORT_20261210/finite/README.md)

The cell inequalities assume the displayed smooth-trajectory ranges. The executable checks them on the numerical grids, compares the deposited energy, mass and receiver clock with the archived endpoints, and recomputes the two trajectories at different tolerances. The maximum change in log thresholds and normalized cumulative deposition at shared nodes was below $5\times10^{-13}$. Brackets at 65,536, 131,072 and 262,144 cells and the fixed-ratio window checks are provided. These are conditional numerical bounds. The integration and floating-point arithmetic have no formal interval proof. [Reproduction code](check.py)

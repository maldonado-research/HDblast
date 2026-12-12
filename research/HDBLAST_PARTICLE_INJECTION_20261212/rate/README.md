# How much of the incident energy must become pairs?

At the tested mass ratio $M_0/\varepsilon=4.18$, the central pulse can reach the energy barrier when about **99.19%** of the incident energy goes into pairs at $q=0.005$. The corresponding successful trial at $q=0.010$ needs about **99.68%**. Here $q$ is the comoving momentum parameter in the wall calculation. At larger $q$, a smaller share of the particle energy couples to the field during the climb. These fractions measure energy assigned to pairs at formation in the receiving frame. The fraction subsequently stored as field potential energy is a different quantity. [Coupled equations](../live/)

## Two conditional conversion laws

Let $y=M(\phi)/M_0$, $p=4.7q/a$, $v=p/\sqrt{y^2+p^2}$ and $g$ be the frequency ratio between the receiving and emitting observers. We select the carrier multiplier $k=4.18\sqrt{y^2+p^2}/g$ at each permitted instant. When $k$ lies outside $[1,4]$, the incident energy goes directly to radiation. Otherwise we test conversion probability $\eta$ with one of the following laws, using the instantaneous birth speed $v$.

1. For constant availability of target partners, the remaining fraction $n$ solves $dn/dx=-Dv n$ across an idealized unit interaction interval with $n(0)=1$. The converted fraction is $\eta=1-\exp(-Dv)$.
2. For two equal populations that both diminish during a local encounter, take $dn/dx=-Dv n^2$. This gives $\eta=Dv/(1+Dv)$. This comparison assumes well-mixed populations in a common interaction region over that unit interval.

A factor of $v$ occurs in the two-body final-state phase space in three wall dimensions. For equal product masses and equal incident energies $E$ in their center-of-momentum frame, the radial phase-space integral is proportional to $\int P^2 dP\,\delta(2E-2E_P)/E_P^2$, which gives $P/(2E)=v/2$ at the root. We use that speed factor as a simple threshold dependence. The interaction matrix element, exposure, available partner density and any other energy dependence require microscopic input. The dimensionless coefficient $D$ sets a constant normalization for each toy law. The calculation assumes the carrier can be selected and supplies the unconverted energy to the radiation fluid. [Source and particle assumptions](../literature.md)

## Local brackets from the coupled equations

Each row gives two tested values of $D$. In the first the field reverses below the barrier on its first ascent. In the second it clears the barrier, and the shell turns outward and is expanding at time 25 after pulse end. We selected the brackets after a numerical search. They do not establish a global threshold or a general monotonicity theorem.

| Conversion law | Source preparation | $q$ | Failed $D$ | Successful $D$ | Pair energy fraction, failed | Pair energy fraction, successful |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Exponential | Center | 0.005 | 949 | 950 | 99.1811% | 99.1853% |
| Exponential | Offset | 0.005 | 947 | 948 | 99.1817% | 99.1859% |
| Exponential | Center | 0.010 | 568 | 569 | 99.6810% | 99.6842% |
| Exponential | Offset | 0.010 | 568 | 569 | 99.6849% | 99.6881% |
| Both depleted | Center | 0.005 | 23,900 | 23,950 | 99.1806% | 99.1823% |
| Both depleted | Offset | 0.005 | 23,850 | 23,950 | 99.1808% | 99.1842% |
| Both depleted | Center | 0.010 | 31,050 | 31,150 | 99.6822% | 99.6832% |
| Both depleted | Offset | 0.010 | 31,250 | 31,350 | 99.6849% | 99.6859% |

The effective exposure is $Dv$, which changes as the field and shell evolve. For the central successful exponential trials the initial $Dv$ values are about 4.75 and 5.69. The corresponding two-population trials start at about 120 and 311. Different depletion assumptions can require very different exposures to achieve similar energy conversion. The timing of the lost energy also matters, so the integrated percentages alone cannot classify arbitrary histories.

## Numerical checks

The full donor, field, pair, radiation and shell evolution uses the band-crossing events in the live solver. The energy measure on each ray is $dW=2P(s)g(s)\,ds$ for donor-frame power $P$ and donor proper time $s$. Each depth test repeats that solution at finer resolution, checks the first-ascent classification, and separately integrates $(1-\eta)dW$ over the eligible window. The sum of this loss and the out-of-band contribution reproduces the prompt energy ledger to within $2\times10^{-14}$ of total received energy. The output also records the equivalent constant exposure giving the same weighted survival within the band. This is a rate requirement for specified conversion laws and launch data. The model leaves the physical rate, the carrier population and particle thermalization open.

Run `python -I -B check.py --research ../.. --output /tmp/hdblast-rate.json` in this directory. [Code](check.py) · [Numerical records](results.json)

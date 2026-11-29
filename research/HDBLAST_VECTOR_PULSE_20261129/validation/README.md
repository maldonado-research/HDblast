# Do the collision rates and outgoing angles have the intended distribution?

This benchmark tests the collision code used in the pulse evolution at vector width 0.035. It checks whether particles meet at the prescribed rate, whether their outgoing directions follow the spin-averaged law, and whether the two identical-particle counting factors enter once each. The test concerns the numerical implementation of the specified local model. The range of validity of the scattering amplitude is a separate physical question.

## Independent angular and rate calculation

With daughter mass one, mediator mass 8,300, coupling squared $g^2=12\pi w$ and $w=0.035$, the differential cross section is $g^4\overline{|\mathcal A|^2}/(32\pi s)$ per unit cosine of the outgoing scattering angle. For identical final particles the full-sphere integral carries a factor of one half. The reference contracts explicit four-dimensional Dirac gamma matrices using the spin sums $\not p+1$ and $\not p-1$. It includes the interference of annihilation and exchange for opposite charges and the antisymmetrized exchanges for equal charges. A quadrature mapped toward both ends of the angular interval integrates these rates. The isolated resonance cross section also agrees with its closed form. [Trace calculation](reference.py) · [Numerical integrals](REFERENCE.json)

We checked 11 pair energies from slightly above threshold to 117 mediator masses. Each differential comparison used 63 directions, three charge or interaction choices and three values of the wall-frame energy product, $E_1 E_2/(s/4)=1,1.7,10^4$. The largest relative discrepancy between the production kernel and the trace calculation was $2.23\times10^{-15}$. Doubling the quadrature order from 12 to 24 nodes in each angular interval changed the integrated cross sections by at most $2.72\times10^{-10}$ relative.

A further 8,650,752 draws exercised the actual proposal and rejection routine. For each energy and channel, the expected frequencies in four angular bins were obtained from the trace integrals, including rejected draws in the sampling denominator. Across 132 bin comparisons, the largest discrepancy was 3.74 individual binomial standard errors. The integrated acceptance differed from expectation by at most 2.42 standard errors. The tested differential and pair probabilities stayed within their respective envelopes. [Monte Carlo check](verify.py) · [Production adapter](sampler.cpp) · [All counts and uncertainties](SAMPLER.json)

## First-collision clock

For four tracks, let each charge have $N=2$ tracks and choose total represented weight one. At scale factor $a$ with density factor $D$, the initial rate is $D/(N a^3)$ times the sum of $v_{\rm M}\sigma$ over all unlike pairs and all *unordered* pairs of each equal charge. The unordered incoming pair sum is independent of the identical final-state factor in the differential cross section. Before the first encounter the tracks stay in their initial state. For channel rates $r_j$, the first-event survival probability after an active time $T$ is $\exp(-T\sum_j r_j)$. The probability of a first event in channel $j$ is the complement multiplied by $r_j/\sum_k r_k$.

The actual production scheduler passed ten four-track tests, each with 16,384 independent boxes. Seven cases tested separated opposite beams at the resonance, a pure resonance control, beams with either like-sign population active, mixed beams, delayed creation at a larger radius, and a common-velocity null. Three more cases tested the optional sensitivity run which suppresses unlike-charge events in a specified narrow energy interval. With the omission active, all 16,384 separated-beam boxes inside that interval had zero collisions. Outside the interval the separated beams scattered as predicted. In mixed beams inside the interval, 4,595 boxes first scattered in the positive channel and 4,590 in the negative channel, with zero first collisions between opposite charges. Across all ten cases, the largest first-channel or survival discrepancy was 2.56 binomial standard errors. The largest midpoint timing discrepancy was 2.41 standard errors. No events occurred in the common-velocity control. The largest relative pair-energy error was $8.56\times10^{-16}$. [First-event benchmark](clock.py) · [Production step adapter](clock.cpp) · [All ten cases](CLOCK.json)

## Reproduce

Run the following from this directory with Python 3.12, NumPy 2.3.5 and a C++17 compiler. Set the header path to the directory containing the pulse simulation's angular and collision headers.

~~~sh
headers=../live
OPENBLAS_NUM_THREADS=1 python -I -B reference.py --output /tmp/hd-reference.json
OPENBLAS_NUM_THREADS=1 python -I -B verify.py --header-dir "$headers" --output /tmp/hd-sampler.json
OPENBLAS_NUM_THREADS=1 python -I -B clock.py --header-dir "$headers" --output /tmp/hd-clock.json
~~~

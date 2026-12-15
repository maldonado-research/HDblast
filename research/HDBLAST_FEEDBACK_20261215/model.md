# What changes when the products of one emission affect the next?

[Overview](README.md) · [Interactive data](https://maldonado-research.github.io/HDblast/feedback/) · [Full evolution](optical.md) · [Response laws](response.md) · [Comparison code](replay.py)

## Model and two controls

Initially the visible sector is empty. An external source injects two massless daughters, called a lepton and a Higgs scalar. Expansion redshifts their physical momenta. At first collision both participants leave the waiting population permanently. Their comoving energy $B$ and count $D$ accumulate. Let $V$ be the total comoving energy supplied after subtracting matched inverse reactions. The ratio $B/V$ answers how much of the available energy has reached a first collision.

Use $t=\log a$ and $k=a|\mathbf p_{\rm phys}|/m$, where $m$ is the oscillating field mass. Energy is in units of $\rho_0/a^4$ and number density in units of $\rho_0/(a^3m)$, with $\rho_0/m^4=20\beta/\pi^2$. Take $H/m=20g\,a^{-3/2}$ and the prescribed pair rate $4Ct/a$ per e-fold. The sum of the daughter comoving momenta in magnitude is $a/2$. For definitions and constants see [the equations](optical.md). The [angular distribution](../HDBLAST_KINETICS_20261215/pauli.md) favors harder leptons and softer scalars. Each waiting particle encounters the population through a species-independent $16\pi/s_{\rm inv}$ cross section. The resulting rate is proportional to its inverse momentum times the population's first inverse moment.

In place of the [previous single evaluation](../HDBLAST_KINETICS_20261215/statistics.md), continuously update the factor
$$
 G=(1-\ell)(1+h)-\frac{1-P}{P}\ell h .
$$
Here $P$ is the prescribed occupation of the parent states and $\ell,h$ are the partner occupations in the waiting population. The second term reverses only the specified matched transitions. This form assumes factorization, equal populations within each species and a fermionic parent. It is an effective test. It omits parent depletion, flavor coherence and independent inverse channels.

1. **Fixed bare rate.** Apply the multiplier directly. More pairs can mean more energy. The external supply covers any increase.
2. **Fixed net energy.** Divide the entire multiplier by its average over emission angles at each time. Now $V=Ct^2$ exactly. This driven comparison isolates redistribution of the source at constant total pair and energy injection. It requires a positive net rate.

Compare three emission rules. The immediate rule uses $G$ directly. The occupation test replaces $h$ everywhere in $G$ by $\chi_*h$. The transition test multiplies both directions by $\chi_*$ and applies the same weight to the classical control. Here $\chi_*=\min(1,kU/\pi)$ uses the scalar momentum and the available duration in conformal time $U=2(e^{t/2}-1)/(20g)$. See [the assumptions behind this choice](response.md). The occupation test can violate detailed balance. The bare transition test preserves cancellation of equal matched rates. Neither changes daughter momenta or permits new final states.

## Numerical results

Estimates at $t=0.001$, $P=0.01$, relative to the corresponding classical source with all occupation factors set to one. The raw control in the first row also applies to the fixed net energy runs of the immediate and occupation rules. The transition controls have their own denominators.

| Rule | Supply | $D/D_0$ | $B/B_0$ | $B/V$ in percent |
|---|---|---:|---:|---:|
| Classical | Bare | 1 | 1 | 0.026745 |
| Immediate | Bare | 98.12 | 10.50 | 0.22979 |
| Immediate | Net | 61.34 | 7.341 | 0.19634 |
| Occupation | Bare | 1.00161 | 1.00082 | 0.026766 |
| Occupation | Net | 1.00157 | 1.00079 | 0.026766 |
| Transition | Bare | 1.000043 | 1.000024 | 0.009274 |
| Transition | Net | 1.000039 | 1.000019 | 0.011000 |

The unweighted classical control gives $D\simeq3.039\times10^{-12}$ and $B\simeq1.774\times10^{-13}$. Immediate bare feedback gives $D\simeq2.982\times10^{-10}$ and $B\simeq1.862\times10^{-12}$. The bare ratio of integrated reverse to forward events is about 0.000259. In this example the matched reverse process barely offsets growth. This is a test at a prescribed $P$. A different parent spectrum or additional inverse reactions could change it.

Large relative changes coexist with a small absolute processed fraction. In the bare transition example $B\simeq5.441\times10^{-14}$ and even its classical control is much smaller than the unweighted one. The [chart](https://maldonado-research.github.io/HDblast/feedback/) shows only the immediate and occupation rules so that a single classical denominator applies.

At $t=0.002$ the independent physical-momentum calculation gives $B/V$ about 0.931% (immediate bare, $P=0.01$) and 0.731% (immediate fixed net energy). This later check is outside the proof interval. In exploratory extensions to $t=0.01$ the low-momentum peak was sensitive to the grid. We quote no result there. The [earlier classical calculation](../HDBLAST_KINETICS_20261215/spectrum.md) at 0.01 remains a separate model.

## Reproduction and diagnostics

[Run the verification](README.md#reproduce-the-study) from this directory.

* [Comoving calculation](pairs.cpp). The grid resolves the moving endpoints. Linear basis functions assign each event to both daughters and conserve its count and energy. Three-point Gauss quadrature integrates the polynomial on intersections of the two daughter grids, split at the response kink. The discrete number in each bin divided by the integrated basis capacity gives the nodal occupation. Integrate with fourth-order Runge–Kutta. The code checks count, energy and forward-minus-reverse balance to relative tolerance $10^{-10}$ at every output and tests the nodal populations.
* [Physical calculation](physical.py). Evolve the number per unit physical momentum on a mirrored finite-volume grid. Include the flux from redshift, with lower-order transport in selected regions near the edges. Backward differentiation through order four with Newton iteration treats stiff evolution. A banded linear solve plus low-rank corrections handles the global inverse moment and, where applicable, the normalization. Refine the base grid from 192 through 384 to 768 while halving the step from $4\times10^{-6}$ to $10^{-6}$. Count and energy balance tolerances are $10^{-10}$ and $1.5\times10^{-5}$ respectively.
* [Cross-check](replay.py). Compare $Z,B,N,V,D$ at 0.00048, 0.0008, 0.001 and 0.002 for the immediate law with $P=1,0.01$ bare and $P=0.01$ fixed net. The maximum relative difference across the 60 comparisons was below 0.05% in the reference run. The comoving calculation uses mesh parameter 16 and 800 steps per 0.001. Its grid depends on the final endpoint. The chart uses endpoint 0.001 and the cross-check uses 0.002. All three rules also have separate step and mesh comparisons at 0.001. These are consistency tests. They supply no rigorous discretization error bounds.

To inspect individual steps, build with `g++ -std=c++17 -O3 pairs.cpp -o pairs` and run `./pairs 16 800 0.01 0 0.001 0`. Arguments give mesh parameter, steps per 0.001 (positive multiple of 100), $P$ (zero selects the classical control), fixed net flag, endpoint (0.001 or 0.002) and rule (0 immediate, 1 occupation, 2 transition). Each comma-separated line gives mesh parameter, completed steps, $P$, net flag, $t,Z,B,N,V,D$, forward and reverse integrals and peak scalar and lepton nodal occupations. The [chart CSV](feedback.csv) stores $t$ under the name n followed by the four pairs of ratios labeled in its header.

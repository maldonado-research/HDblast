# Can stored light follow a moving beam?

**Ricardo Maldonado · HDblast · 27 December 2026**

[Illustrated report](tracking.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#tracking) · [Reproduction and sources](checks.md) · [Earlier model](../HDBLAST_RADIATION_STORAGE_20261226/README.md)

**The model can cut the mean directional error to less than one fifth of its earlier value at the same total emitted power.** This is a guarantee for the four cases below. Some error is unavoidable as long as every packet keeps its direction in a passive exponential store. At launch, trying to supply the original power exactly creates a second problem. Even the corrected input has a divergent second frequency moment under a squared-amplitude interpretation. A short causal average fixes that envelope problem and preserves the improvement with a matched delay.

This study tests the source of a hypothetical burst in five-dimensional anti-de Sitter gravity. All times are proper times at the stationary emitter in units of the anti-de Sitter radius with light speed one. The results constrain how the source could prepare the radiation. They give no observational evidence for the proposed origin of the Big Bang.

## Three bounds, one measure

At every age, ask for the largest difference between the actual and desired fractions of power inside any set of directions. This is the total variation distance. Weight it by output power and average over ages 0.52 through 0.80. Units below are parts per million (ppm). The histories are the [wider steering pair](../HDBLAST_CAUSAL_STEERING_20261226/phase.md), with steering relaxation 0.005, delay spacing 0.06 and amplitude 0.004. Two frequency classes have residence times $\tau$ and $2\tau$. Neither duration is the steering relaxation time.

| History | Shorter lifetime | Original error exceeds | Corrected error at most | Any eligible feed misses by at least |
|---|---:|---:|---:|---:|
| A | 0.00010 | 486 | 29.22 | 5.23 |
| B | 0.00010 | 486 | 53.32 | 10.24 |
| A | 0.00016 | 778 | 89.42 | 18.26 |
| B | 0.00016 | 778 | 154.04 | 33.35 |

* The [original feed](baseline.md) assigns the desired angular shape on entry. A single angular cut detects the old light released after the target leaves the cut.
* The [corrected feed](upper/upper.md) anticipates the effect of the known residence law using the present target and its derivative. A bound on the amount of negative input that must be replaced gives an upper bound on the error.
* The [unavoidable error](lower/lower.md) follows by testing successive, nested angular regions without counting the same discrepancy twice. Even allowing the two branches to split the angular pattern differently leaves a positive gap. This last column uses the original sharp target and prescribed total power. The optimal attainable error is unknown.

For example, B at 0.00016 has a best possible error between 33.35 and 154.04 ppm within this class. The upper bound is for a specific construction. In an independent [angular-bin calculation](numerical/bins.md), the original and corrected mean errors in that case are approximately 2,602 and 153 ppm. The factor-of-five guarantee uses only the inequalities. Neither these simulations nor the inequalities constrain the received flux in a particular interval.

## How to supply the corrected beam

Write the target power density per unit area and per $dq$ as $F=J\rho_s$, with $q=\sin^3\theta$ and $\int\rho_s\,dq=1$. In full-power normalization for a branch of lifetime $T$, the exact inverse input would be $g_T=F+T\partial_s F$ at fixed angle. Replace it by
$$
 h_T=\frac{J+TJ'}{\int[g_T]_+\,dq}[g_T]_+,\qquad TY_T'+Y_T=h_T,\qquad Y_T(0)=0 .
$$
At zero current use the continuous initial limit. The actual input and output in each branch are half the displayed quantities. The denominator removes the extra power introduced by clipping negative values. Each class then emits exactly $J/2$. The change minimizes the instantaneous absolute adjustment at fixed input total. It need not minimize the accumulated error.

1. **Power and entropy.** [Each class needs less than 44.1%](capacity/capacity.md) of full thermal power per angle. Alternating fixed frequency intervals supply more than 47.45% each. The entropy check assumes an ideal selector and local return of unused power.
2. **Pressure.** Stored radiation contributes one third of its surface energy density as pressure. With reserve 0.000005, the [shorter lifetime cutoff](pressure/pressure.md) lies between 0.000162313989 and 0.000162313991 before smoothing. A separate [numerical integration](numerical/launch.md) locates the limiting age near 0.099998373. The previous, different feed had an estimated cutoff near 0.000162208.
3. **Time dependence.** An empty store and quadratic power onset require more than an amplitude with square-integrable derivative can supply. A [causal average](smooth/smooth.md) of width up to 0.00001 allows finite second moment for the square-root envelope. It changes the output power history. Using the same average for the reference beam keeps the first two error columns valid. Using the target direction at the mean lag instead changes each by less than 1 ppm, still leaving a factor greater than five. The pressure and port checks cover this smoothed construction through 0.00016.

## Physical test still needed

The histories prescribe a thermal source and a material law, perfect routing after injection, and controllable frequency selection. The envelope calculation supplies no microscopic scattering matrix. A wave model has to predict angular mixing, frequency conversion, noise, return flux and drive work together. Test those contributions against the reserve before using a corrected beam in the exterior evolution. Earlier wall-flux contrasts were computed for the original input. They cannot be assigned to this new beam. The production and equilibration of visible particles remain separate questions.

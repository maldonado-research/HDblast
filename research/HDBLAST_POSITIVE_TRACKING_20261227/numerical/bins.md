# Measuring the residual in fixed angular bins

[Source comparison](../README.md) · [Program](bins.py) · [Means](means.csv) · [Time series](history.csv)

This is a numerical cross-check for the unsmoothed source. It reuses the previous [pointwise source and root calculations](../../HDBLAST_RADIATION_STORAGE_20261226/obstruction/obstruction.py) but does not use the integer time-cell enclosures or the new integral error bounds in the evolution. The bounds are compared with the results afterward.

| Beam | Shorter lifetime | Original mean error, ppm | Corrected mean error, ppm |
|---|---:|---:|---:|
| A | 0.00010 | 1,457.84 | 28.98 |
| B | 0.00010 | 1,625.98 | 52.91 |
| A | 0.00016 | 2,332.43 | 88.62 |
| B | 0.00016 | 2,601.51 | 152.66 |

At every fixed bin edge $q$, let $u$ be the target cumulative angular fraction, the inverse of $G$ at $y=(q-\ell)/f$. Use the constant extension outside the support. The derivative at fixed angle is $u'=-(r+py)/G'$, with $r=\ell'/f$ and $p=f'/f$. For one branch normalized to full power, set $C=1+TJ'/J$ and $M=Cu+Tu'$. The signed input up to the edge is $JM$. If $D$ is total negative input divided by $J$, the corrected cumulative input divided by $J$ is

* $C(M+D)/(C+D)$ when clipping at the lower edge, except for zero inside the clipped part,
* $CM/(C+D)$ when clipping at the upper edge, except for $C$ inside the clipped part.

For the original feed it is $Cu$. Subtract $M$ and multiply by $J$ to get the forcing for the cumulative error in the equation $TE'+E=\text{forcing}$. For each time step the code integrates the exponential exactly against the linear interpolant of the forcing. It initializes error at zero at 0.50. The corrected value is then exact, while the original initialization contributes at most $0.205\exp(-0.02/0.00032)$ in unnormalized distance by the start of measurement. Combine the two branch errors before differencing in angle and summing half the absolute bin errors. Integrate over age with trapezoids and divide by integrated power.

Run **python3 -IB numerical/bins.py** with NumPy from the study directory. The code compares every saved row. The optional flag **--write** regenerates both tables. The three resolutions have 12,000, 24,000 and 48,000 steps per unit emitter time, 512, 1,024 and 2,048 bins over $[0,0.0015]$, and 32,768, 65,536 and 131,072 interpolation intervals for the shape. The finest time series is saved every 0.001. The last two columns in history.csv correspond to the shorter lifetime 0.00016, and the two preceding them to 0.00010. Each pair lists original and corrected instantaneous errors in ppm.

The largest change in a corrected mean between the two finer runs was below 0.04 ppm. Exact binning can hide angular differences inside one bin. Neither binning nor mesh refinement certifies an error bound for the full calculation. All four estimates lie within the separately derived analytical ranges.

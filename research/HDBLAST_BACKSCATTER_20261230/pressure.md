# How much radial light can reach this shell?

[Study](README.md) · [Checks](pressure.py) · [Reduced histories](targets.csv) · [Full quadratures](pressure.csv)

**Even a receiver free to redirect particles at arbitrary angles can have too little room in its measured energy density for the required arrival.** The limit uses a single event or a pair of clock intervals. It assumes a specified part of the incoming power travels radially through the gap. It makes no assumption of radial reflection.

## The mandatory arrival

Let $u$ denote emitter proper age extended along outgoing radial light rays. The receiver clock is $\tau$, with $C=d\tau/du>0$. Use the bulk side of one face, per unit solid angle. Write $L=s^3J_s$ for net emitted power. Let $E,P,j$ denote local bulk energy density, normal pressure and signed flux toward increasing radius at the receiver, excluding surface and cosmological terms. Write $\widehat z=C^2R^3 z$ for each of these moments.

Consider a spherical alternative in which **all** outward power from the emitter travels as separately conserved radial massless particles all the way to the receiver. Its gross outward power is at least $[L]_+$. The [radial conservation argument](../HDBLAST_STREAMS_20261230/integral.md) gives stress $L_+(u)\,du^2/r^3$ for that component in the dynamical gap. Thus the receiver must contain a radial arrival of scaled strength at least $[L]_+$. Extra particles, even ones revisiting the receiver, can cross either way with arbitrary speeds. They must have nonnegative distributions. If only part of the launch is guaranteed radial, use a separately justified lower bound in place of $[L]_+$.

## Maximum radial contribution from three local measurements

For a particle with signed normal velocity $v\in[-1,1]$, its contributions per unit energy density to flux and normal pressure are $v,v^2$. Sum over all particles. The resulting matrix of moments is positive semidefinite. Subtracting the required radial beam of strength $L>0$ must leave it positive semidefinite as well,

$$
 \begin{pmatrix}\widehat E-L&\widehat j-L\\ \widehat j-L&\widehat P-L\end{pmatrix}\succeq0.
$$

For $E+P-2j>0$ the determinant gives

$$
 L\le C^2 R^3 M,\qquad M=\frac{EP-j^2}{E+P-2j}.
$$

The denominator integrates $(1-v)^2$ against the density. In the degenerate particle case it vanishes only for vacuum or pure outward radial motion, so use $M=E$ there. A negative determinant before subtraction or $P>E$ would already violate the particle assumptions.

This is **sharp for the three moments**. The sampled nonzero targets have $E\ge P>|j|$. Assign density $M$ to a beam at $v=1$ and the remaining $E-M$ to speed $v=(j-M)/(E-M)$. The latter is inward, with magnitude at most one, and the determinant equality gives the desired pressure. Any required strength below the cap can be part of the same radial beam. This construction says nothing about achieving that distribution by transport or about matching the tangential stresses.

## What pressure and flux alone require

Suppose $g=L-\widehat j>0$ and $b=\widehat P-L>0$. The scaled magnitude of all power sent back into the gap is $G\ge g$. Its pressure contribution is at most $b$, so its crossing-energy weighted mean inward normal speed is at most $b/g$. If $b<g$, Cauchy–Schwarz requires

$$
 \widehat E-\widehat P\ge \frac{g^2}{b}-b .
$$

Indeed this follows directly from the residual determinant. Equality is possible at the moment level with one returning cone of speed $b/g$ and no extra arrivals. When $b\ge g$ use the weaker bound zero. If $b=0$ and $g>0$ the determinant already fails.

For a distinct, more specific test, require **all** departures into the gap at that time to be radial massless or to have a diffuse, direction-independent massless intensity in the receiver frame. With four spatial dimensions the crossing energy of the diffuse component is distributed as $3v\sqrt{1-v^2}\,dv$ in speed magnitude. Its mean is $\lambda=3\pi/16\simeq0.58905$. No such mixture can have mean below $\lambda$, so

$$
 L\le C^2R^3 M_\lambda,\qquad M_\lambda=\frac{P+\lambda j}{1+\lambda}.
$$

This condition holds even if $L\le\widehat j$, since the return pressure is nonnegative and $G\ge L-\widehat j$. It concerns the aggregate distribution at each departure time. Specular returns of oblique arrivals need not be radial and can violate the assumed angular law. The [earlier supplement](https://doi.org/10.5281/zenodo.25780700) treats a different short-time test.

## Finite intervals without a clock-rate measurement

With corresponding endpoints marked by radial light, integrate the square roots of the inequalities. For either bound $B=M$ or $M_\lambda$ one obtains

$$
 \frac{\int_{\tau_1}^{\tau_2}\sqrt{R^3 B}\,d\tau}
      {\int_{u_1}^{u_2}\sqrt{[L]_+}\,du}\ge1 .
$$

Here the denominator must be positive. A negative $B$ already fails its respective test under the stated assumptions. The pointwise inequalities use $C$ and a pairing throughout. Each integral only uses its own local measurements and endpoint pairing.

The [nine related scalar histories](pressure.csv) give the following ranges, rounded outward. Each interval uses emitter age in AdS units.

| Interval | Arbitrary returns with energy density measured | Radial or diffuse departures with only pressure and flux |
|---|---:|---:|
| 0 to 0.516 | 0.97959–0.98125 | 1.07740–1.07849 |
| 0.050 to 0.070 | 0.97193–0.97198 | 0.98927–0.99032 |
| 0.480 to 0.500 | 0.94430–0.95456 | 1.05376–1.05922 |

The full interval fails the three-moment test in every run. It passes the angular-law inequality despite failing that same test on the early interval. An integrated ratio above one cannot establish compatibility. If each true integral differs from its measured value by at most a fraction $\epsilon$ of that measured value, a ratio $r<1$ still fails whenever $\epsilon<(1-r)/(1+r)$. Thus a 0.9% allowance on each full-interval integral retains the three-moment exclusion in all nine examples. This error model assumes correctly marked endpoints.

## Event examples and errors

At $u=0.066$ the following examples use 1,280 radial cells. The last two columns are relative error thresholds.

| Drive | Speed ceiling | Wave $\widehat E-\widehat P$ | Particle minimum | Three moments | Angular law |
|---|---:|---:|---:|---:|---:|
| Disabled | 0.3721 | 0.05815 | 0.39471 | 2.503% | 1.420% |
| Centered | 0.3637 | 0.05809 | 0.40118 | 2.504% | 1.455% |
| Offset | 0.3143 | 0.05777 | 0.44640 | 2.511% | 1.646% |

In all nine runs the three-moment test excludes a match at 0.050, 0.066, 0.080 and 0.490. At 0.490 the allowed radial arrival falls short by 9.26%–11.38% of $L$, and the exclusion survives 4.8% independent errors. At 0.100 neither test excludes a local fit. The times and subintervals are illustrative selections made after inspecting the simulations. They have no statistical significance attached.

For the event tolerances allow independent errors up to $\epsilon$ times the magnitude of **each** measured input $L,\widehat P,\widehat j$ and, when used, $\widehat E$. The most favorable changes lower $L$ and raise $\widehat E,\widehat P,\widehat j$ as long as the shifted flux stays below the shifted $L$. The script finds the first determinant equality by bisection and checks this flux ordering at each positive threshold. It also tests the angular-law inequality with the same favorable changes. The corresponding threshold when the latter fails is

$$
 \epsilon_\lambda=\frac{\lambda g-b}{(1+\lambda)L+\widehat P+\lambda|\widehat j|}.
$$

Use strict inequalities below unrounded thresholds. These are conditional bounds for calibrated inputs. They do not independently estimate clock uncertainties, field errors, discretization effects or experimental precision.

## Data and reproduction

In the [wave solver](../HDBLAST_SUPPLY_20261230/bulk.py), the columns inc2 and ret2 are squared scalar characteristics. They obey $j=(\mathrm{inc2}-\mathrm{ret2})/4$ and $E+P=(\mathrm{inc2}+\mathrm{ret2})/2$. Use normalstress for $P$. The pressure column in the raw data is a surface quantity. The net source column here uses $s^3J_s$, which includes the signed contributions from both characteristics.

Run **python3 -IB pressure.py**. The [reduced file](targets.csv) contains 517 rows per history spaced by 0.001 in emitter time, including all selected events. The script checks the moments, event constraints and trapezoids in the two clocks. The [summary](pressure.csv) uses all 86,697 time samples across three drives and three grids. The largest ratio change under time subsampling is below 0.000012 for the six new comparisons. This controls one quadrature choice only. The radial column repeats the earlier [two-stream ratio](../HDBLAST_STREAMS_20261230/integral.md).

To regenerate both tables, follow [Rebuilding the wave inputs](../HDBLAST_STREAMS_20261230/checks.md) through the three calls to capture.py. Pass the resulting directory of nine raw CSV files and a separate output directory to **python3 -IB pressure.py RAW_DIRECTORY OUTPUT_DIRECTORY**. The optional calculation also checks the moment identities at every nonzero sample.

The results test matching of specified simulated histories. They do not exclude nonradial launch, loss or conversion of the radial component, nonparticle stresses or a model fitted to fewer quantities. No continuum error enclosure or cosmological detection is claimed.

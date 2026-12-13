# What changes when the same charges see both waves?

At fixed mean square electric field in two equal cells, concentrating the field in one cell can raise the instantaneous pair source sharply. The sign of the work on each wave requires separate information about the moving charges.

## A sharp source comparison

Write $h=y_3$, $k=\zeta y_{12}$, where $\zeta$ is the short wave's projection onto the responding charges. The cells see $y_\pm=h\pm k$. Their mean square is $R^2=h^2+k^2$. For $\zeta<1$ this fixes only the projected mean square. The total electric energy can differ.

For a dilute first passage use the [Cloud 8](https://doi.org/10.5281/zenodo.25137494) scaled pair count per unit $s$. For either field sign the rate is $cF(y)$ with

$$
c=\frac{q^2}{4\pi^3\alpha},\quad
d=\pi\mu^2\alpha^2,\quad F(y)=y^2 e^{-d/|y|},\quad F(0)=0 .
$$

Compare the local sum of fields with the shortcut of summing their separate rates. Define

$$
S=\tfrac12[F(h+k)+F(h-k)],\qquad I=F(h)+F(k).
$$

For $d>0$ and $R>0$ the sharp bounds are

$$
2F(R/\sqrt2)\ \le I\le F(R)\le S\le \tfrac12F(\sqrt2 R),
\qquad 1\le\frac{S}{I}\le \exp\!\left(\frac{d}{\sqrt2 R}\right).
$$

Indeed $g(t)=F(\sqrt t)$ has $g(0)=0$ and, with $r=d/\sqrt t$,

$$
g''(t)=e^{-r}\frac{r(1+r)}{4t}>0\qquad(t>0).
$$

Convexity gives $2g(T/2)\le g(t)+g(T-t)\le g(T)$ for $0\le t\le T$. Use $T=R^2$ for the two projections and $T=2R^2$ for the two cells. Equal projection magnitudes minimize $I$ and maximize $S$ simultaneously. One cell cancels exactly. Reversing the short wave interchanges the cells. With only one projection present the ratio is one. With both absent the rate vanishes.

More generally, for normalized volume weights, $\langle y^2\rangle=R^2$ and $|y|\le Y$ with $Y>0$, convexity and the chord from $0$ to $Y^2$ give

$$
F(R)\le \langle F(y)\rangle\le R^2 e^{-d/Y}.
$$

The upper limit is attained by putting a fraction $R^2/Y^2$ at magnitude $Y$ and the rest at zero, if the geometry allows it.

### Equal projection magnitudes

Take $\alpha=1$, $q=.303$, $\mu=.28611890789888017$. The three rate columns count each pair once. They compare frozen fields, so the largest ratio below still describes a very small absolute source.

| Projected RMS $R$ | Separate sum $cI$ | Uniform $cF(R)$ | Shared $cS$ | Shared / separate |
|---:|---:|---:|---:|---:|
| .0100 | 1.185e−23 | 5.012e−19 | 9.364e−16 | 7.905e7 |
| .0319 | 8.420e−12 | 2.375e−10 | 2.518e−9 | 299.1 |
| .0500 | 1.283e−9 | 1.080e−8 | 4.872e−8 | 37.98 |
| .1000 | 1.949e−7 | 5.655e−7 | 1.201e−6 | 6.163 |

These ratios do not bound integrated production, a recrossing with occupied states, or a coherent quantum current. The [Cloud 9 reversal](https://doi.org/10.5281/zenodo.25138060) illustrates why the prior momenta matter.

## One wave can gain energy even when both cells absorb it

Let $j_\pm$ denote the old particles' conduction currents. The projected currents $J_3=(j_++j_-)/2$ and $J_{12}=\zeta(j_+-j_-)/2$ obey

$$
\frac{y_3J_3+y_{12}J_{12}}{\alpha}=\frac{y_+j_++y_-j_-}{2\alpha}.
$$

With both $y_+>0$ and $y_-<0$, choose $j_+>0$ and $j_-<-j_+$. Both cells then absorb energy, yet $J_3<0$. If $y_3>0$ the long wave gains energy through conduction. The same sign test applies to the sum of conduction and birth currents. A statement about cumulative work requires integration.

For an example with the other wave gaining energy, take $\zeta=1$ and $(y_3,y_{12})=R(4,3)/5$. Both local fields are positive. Prepare neutral pairs with equal absolute longitudinal momenta, the same transverse distribution and seven times the number density in the minus cell. Reversing both charges' longitudinal momenta in a cell flips its conduction current while preserving its energy, pressures, particle count and neutrality. For $j>0$, work rates below are in units of $Rj/\alpha$ with positive sign for energy transferred from a wave to particles.

| $j_+/j$ | $j_-/j$ | From 3 | From 12 | Total |
|---:|---:|---:|---:|---:|
| 1 | 7 | 16/5 | −9/5 | 7/5 |
| 1 | −7 | −12/5 | 12/5 | 0 |
| −1 | −7 | −16/5 | 9/5 | −7/5 |

The second row allows equal and opposite modal work with zero total conduction work. These are instantaneous examples with prescribed populations. Reachability from a given launch requires evolution. Pair creation, scalar work and contraction are separate terms.

Run `python -I -B overlap.py` to reproduce both tables. [The script](overlap.py) checks the first at 60 decimal digits of working precision and the second with exact fractions.

## Can one instantaneous current law replace both populations?

Suppose the two cells have the **same** odd function $G_s$ of their local electric field. It can depend arbitrarily on time and on common quantities such as the radius. Let $j_\pm$ now include both birth and conduction. At any instant with $y_3=0$ the fields are opposite. Oddness forces

$$
J_3=\tfrac12[G_s(y_+)+G_s(-y_+)]=0 .
$$

A nonzero projected current at this crossing rules out that description, even for a nonlinear, nonmonotone response. This tests the long wave at its zero while the local fields can remain large.

If $G_s$ is also nondecreasing, both modes can only lose energy to it. Indeed $2J_3=G_s(y_+)-G_s(-y_-)$ is nonnegative for $y_+-(-y_-)=2y_3\ge0$ and nonpositive otherwise. Similarly $2J_{12}=\zeta[G_s(y_+)-G_s(y_-)]$ gives $y_{12}J_{12}\ge0$. Each time integral of $y_n J_n/\alpha$ must be nonnegative. This argument applies to the kinetic midpoint sum as well. A negative cumulative work in either mode excludes that whole class of common laws on the computed path.

At a crossing with $y_3=0$, or at a sign violation $y_3J_3<0$ for the monotone class, write $e_\pm=j_\pm-G_s(y_\pm)$ for the local current errors. The predicted average $\widehat J_3$ vanishes or lies on the other side of zero. Thus

$$
\max(|e_+|,|e_-|)\ge\frac{|e_++e_-|}{2}=|J_3-\widehat J_3|\ge |J_3|.
$$

This lower bound is exact at an isolated crossing with $y_{12}\zeta\ne0$ for the odd class. Set the predicted plus current to $(j_+-j_-)/2$ and the other to its negative.

The tests leave room for independent local state variables, different responses in the cells, or spatial transport. A sign violation alone cannot identify which mechanism produces it.

## Related calculations

* The [black-hole angular response test](https://github.com/maldonado-research/black-holes-hrf/blob/503c25f849cb7a837d96a281ba1780f99b6be7e2/research/boundary/PROOF.md) illustrates how another angular component can evade a test based on two reflected powers. Here the peak field matters even at fixed mean square.
* The [autonomous two-mode transfer study](https://github.com/maldonado-research/Unified-Theory-of-Everything/blob/cc46c81000db55e21b652f124db2659a605b6de1/checkpoint_2026_12_12/autonomous/00_READ_FIRST.md) varies the mixture of two donor modes with a separate material response and initial radiation. Here both harmonics belong to the receiver. Its transfer fraction cannot be imported.
* The [fixed-state source comparison](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/research/rounds/2026-10-02-source-adapter-preflight/README.md) motivates evaluating rates on the same fields before comparing evolved paths. The [Yang–Mills refinement study](https://github.com/maldonado-research/Millennium-Prize-Problems/blob/ef7de905cfd5d50114601c6a39d0af5fc0f6029a/docs/VACUUM_DRESSED_REFINEMENT.md) provides a separate example of a current missed by coarse observables. These are methodological comparisons.

## Public records

On 13 December 2026, before this release, the Zenodo [creator search](https://zenodo.org/api/records?q=metadata.creators.person_or_org.name%3A%22Maldonado%2C%20Ricardo%22&all_versions=true&size=25&sort=mostrecent) returned 158 distinct versions over seven pages. The [ORCID search](https://zenodo.org/api/records?q=metadata.creators.person_or_org.identifiers.identifier%3A%220009-0009-3937-6527%22&all_versions=true&size=25&sort=mostrecent) returned 148 over six pages, all in the creator set. The ten others shared a record series with an identified version. Both searches yielded the same nine latest records. Cloud 9 was the only addition since the preceding inventory. This comparison covers public metadata and selected calculations.

## Research context checked on 13 December 2026

These are targeted comparisons to public preprints. The geometries, initial states and charge models differ. None establishes the incident signal used here.

* [Cuissa and Figueroa, 1812.03132](https://arxiv.org/abs/1812.03132), on a lattice formulation of axion preheating, emphasize exact discrete gauge invariance and shift symmetry. Retaining more spherical modes will require checking gauge constraints in addition to energy conservation.
* [Iarygina, Sfakianakis and Brandenburg, 2506.20538v2](https://arxiv.org/abs/2506.20538v2) find that Schwinger currents quench amplified gauge fields in their lattice study after axion inflation. This motivates testing charged and uncharged modes with a common energy supply. Their conductivity and cosmological setting differ from our model.
* [Sobol et al., 2603.02570](https://arxiv.org/abs/2603.02570) report stable and unstable regimes and burst-like oscillations in a homogeneous axion analysis. Four or five crests here are insufficient to identify a limit cycle. The shell, pulse and particle state are changing during the measurement.
* [Domcke et al., 2608.02498v2](https://arxiv.org/abs/2608.02498v2) analyze spectral feedback including axion gradients and loop effects. Here the scalar is homogeneous and the energy source is prescribed. Their inflationary constraints cannot be transferred directly.
* [Abdukerim, 2611.02899v2](https://arxiv.org/abs/2611.02899v2) studies superposed electric pulses of different widths in a 1+1 dimensional Wigner calculation. Width changes which earlier particles the later pulse can accelerate. The comparison motivates a transport test in which particles can leave regions of high field.

A useful next calculation would use the smooth vector harmonics in [the spatial test](spatial.md) with local vector momenta and angular transport. Measure the work of every retained mode and the energy left in discarded projections. Test both signs of long-wave work before adopting a local conductivity. An [antipodal symmetry test](spatial.md#which-current-tests-survive-on-the-sphere) extends the diagnostic to selected spherical profiles. Testing the actual particle dynamics still requires vector currents on the sphere.

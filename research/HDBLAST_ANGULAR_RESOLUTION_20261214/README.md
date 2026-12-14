# Can a simulation create a false early signal?

**HDblast · Ricardo Maldonado · 14 December 2026**

Yes. Cutting off the angular expansion of a localized source spreads its influence over the entire model universe. The effect can put the largest signal at the far receiver well before a local source could have reached it. This makes the numerical treatment of a wave just as important as the geometry of its path.

[Two-page summary](brief.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/angular-resolution/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25175926) · [Earlier two-receiver proposal](../HDBLAST_FIRST_SIGNAL_20261214/)

## What changed

The [earlier geometry](https://doi.org/10.5281/zenodo.25165890) permits a faster path through the five-dimensional bulk than along a round shell. The [first-signal study](../HDBLAST_FIRST_SIGNAL_20261214/signal.md) gives a leading tensor response for a particular added stress. Here we propagate a pulse of finite duration on evolving shell backgrounds and ask how well an angular expansion could recover the proposed arrival. We also compute the initial drift of the ideal polarization ratio analytically. The two calculations have different domains of validity.

### 1. An apparent signal before any local wave can arrive

Use the two incident histories on their 16,384 grids and the two partial reflection amplitudes $R=\pm0.300$. These are four **reduced** backgrounds without the additional electromagnetic modes or charged matter. Both signs reflect 9% of the internal power. At shell clock 3.4 start the same small tensor probe in each case. Its temporal envelopes shut off by proper time 0.08 after launch. The receivers are at $1/47$ and $5/47$ radians. The [wave solver](waves.md) includes the time-dependent interior and the moving boundary. The source is prescribed externally. A purely spherical background supplies no linear tensor drive.

The table gives the largest sampled amplitude during the **first half** of the shell light travel time divided by its largest sampled amplitude through the full shell light time. Amplitude is $\sqrt{H_+^2+H_\times^2}$. The denominator is specific to each trace. The numbers compare when a trace is large, not the absolute sensitivity of two detectors.

| Receiver | Angular degrees | Weighting | Early peak as a fraction of the peak through shell light time |
| --- | ---: | --- | ---: |
| Near | 2–1,024 | Abrupt | 32.60–32.70% |
| Near | 2–1,024 | Gradual | 5.790–5.794% |
| Far | 2–1,024 | Abrupt | 100% in all four cases |
| Far | 2–1,024 | Gradual | 0.02377–0.02381% |

The intervals summarize four simulations rounded outwards. They carry no statistical confidence level. The actual geometric advantage of the bulk ray is tiny compared with half the travel time. The large early response here comes from projecting a point source onto a finite set of angular patterns. The equivalent receiver filter uses data from the whole sphere. Neither operation is local.

**Why this happens.** The [angular calculation](angular.md) reduces the two tensor components to derivatives of two rotationally symmetric scalar waves. For any nonzero finite selection of degrees with common real algebraic weights for both curl signs, the projected source has an immediate response at both of these particular receiver angles. The proof uses the nonvanishing highest Fourier coefficient and the transcendence of the exponential at nonzero algebraic angles. This is a statement about nonzero support. The size can be very small.

### 2. What direct spatial resolution would cost

Suppose the near polarization is at least half of its peak along a great circle and its magnitude at three specified points beyond the front is at most 1% of that peak. For this contrast the most favorable of the five families needs a maximum degree of **at least 2,751,444,876**. The least favorable needs at least 15,552,148,434. Those numbers follow from the [angular gain bounds and a polynomial inequality](resolution.md). They apply to direct reconstruction of this narrow angular feature. Timing a known pulse or fitting a small number of parameters from measurements can have different requirements.

### 3. A timing correction for the ideal local test

At either receiver let $r=H_+/H_\times$ and compare $D=10^6(1-r_{\rm far}/r_{\rm near})$. Match the two samples by the proper emission lag $u$ associated with each arrival. The unfiltered point-source result assumes the smooth, isolated, transverse first ray and differentiated retarded expansion specified in [the derivation](correction.md).

The first unknown common correction to the scalar propagator cancels. If $K$ is the initial derivative of $\log r$ with respect to $u$, then for the specified windows

$$
 1.14<K_{\rm near}-K_{\rm far}<1.21
$$

in inverse model time units. Thus the paired deficit initially **increases**. Nearby numerical ray calculations give the following examples.

| Incident input | $R$ | $D(0)$ in ppm | Initial slope in ppm per time unit |
| --- | ---: | ---: | ---: |
| 0 | −0.300 | 0.311279 | 1,169,951 |
| 0 | +0.300 | 0.561651 | 1,170,321 |
| 1 | −0.300 | 0.273665 | 1,170,040 |
| 1 | +0.300 | 0.492643 | 1,170,378 |

A possible estimator is $2D(u)-D(2u)$. It cancels the linear term but can triple the worst-case measurement error. These derivatives give **no guaranteed accuracy at a specified nonzero lag**. The numerical values come from differentiating the first-ray map. Fitting the front to the truncated waves above would mix in the early tails of the filter.

## How to reproduce the checks

Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler named g++. From this directory inside the repository or the Zenodo study ZIP, run

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -I -B replay.py
node ../HDBLAST_FIRST_SIGNAL_20261214/replay.cjs
~~~

The second command requires Node.js 20 or later. The Python replay compiles in a temporary directory, checks the source input and compares the four tables. The sibling input directories must stay in place. The [workflow](../../.github/workflows/angular-resolution.yml) specifies the build. To regenerate the public brief separately, run Python on [brief.py](brief.py) with ReportLab and the DejaVu fonts on Linux.

* [scan.csv](scan.csv) contains 96 comparisons over four backgrounds, two receivers, six maximum angular degrees and two weight choices. The abrupt cutoff uses weight 1. The gradual cutoff uses $[1-((\ell+1)/(N+2))^2]^4$ through degree $N$. Both vanish above the cutoff. The column half_peak is defined above. The column half_over_end compares the amplitudes exactly halfway and at the end, and plus_over_cross_end is the component ratio at that end. The latter can be unstable when the cross component is small.
* [profiles.csv](profiles.csv) contains 129 equally spaced samples per plotted trace, with both components divided by the same trace peak. The example uses input 0 with $R=-0.300$. The full numerical comparison uses 128 near and 640 far **intervals** on a common time grid. The plotted far profiles retain every fifth common sample.
* [resolution.csv](resolution.csv) gives ten integer lower bounds and upper bounds on the fraction of squared tensor norm in the early angular region. [slopes.csv](slopes.csv) gives the onset derivatives and the fixed-angle conformal leads for the four backgrounds and a static control.
* For 640, 1,280 and 2,560 steps to the far shell light time, the maximum norm of the difference between consecutive grids on common samples shrank by factors from 3.945 to 4.019. The final difference divided by the finest trace peak was below 0.0041 throughout. The columns refinement and change store these diagnostics. They are not rigorous error bars on small signals. Separate checks compare the spatial kernel with scalar polynomial derivatives, the wave solver with a flat massive half-line solution, and the ray derivatives with nearby shots.

## Interpretation and next test

The [spin-two addition kernel](https://arxiv.org/abs/gr-qc/9411023), [harmonics on the three-sphere](https://arxiv.org/abs/1709.08020) and [characteristic brane evolution](https://arxiv.org/abs/hep-th/0602194) provide the mathematical setting. A [2026 dark-siren analysis](https://arxiv.org/abs/2606.14549) studies distance damping in gravitational-wave catalogs. That observable is different from the present near-front ratio. No catalog measurement is used as evidence for these calculations. The [oscillator-reservoir comparison](https://doi.org/10.5281/zenodo.25165992) motivates testing spatial propagation separately from a homogeneous echo.

The most useful follow-up is to solve the two scalar equations for a compact spatial source directly in angle, with an explicit bound on spurious response outside the causal domain. On the unit sphere the scalar radial angular Laplacian acting on $F$ becomes $(\partial_\chi^2+1)(\sin\chi\,F)/\sin\chi$. This provides a way to avoid a global harmonic cutoff. A finite source, finite receiver aperture, timing jitter and near-tangent reflection still require quantitative control.

These are conditional mathematics and numerical experiments in an existing contracting geometry. They establish neither a physical detector signal nor a mechanism for the hot Big Bang. AI-assisted research with internal verification, without independent peer review.

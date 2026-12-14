# Does an earlier wave gain ground?

Ricardo Maldonado · HDblast · 14 December 2026

[Three-page summary](brief.pdf) · [Interactive pulse comparison](https://maldonado-research.github.io/HDblast/compact-pulse/) · [Zenodo](https://doi.org/10.5281/zenodo.25177468) · [Previous study](../HDBLAST_ANGULAR_RESOLUTION_20261214/)

**In the five-dimensional model, yes.** Launch two pulses from the same center at different times. Measure the position of each outward front twice, using the same two observation times. Subtract the angle covered by the later pulse from the angle covered by the earlier pulse. On a homogeneous shell where both fronts have the same freely available speed at each time, the answer is zero, even if the speed varies. In the proposed bulk geometry the answer is strictly positive. The earlier pulse has access to a different path through the surrounding space.

For the selected clocks the [four-position test](fronts.md) predicts **1.890299 to 17.717651 nanoradians** across all 56 archived combinations. The comparison cancels each initial source radius and any angular offset common to both pulses at either observation. The test requires spatially resolved first arrivals. A peak or detector threshold can move differently. Other mechanisms can also produce a positive difference.

**A stronger test predicts an overtake.** A speed that varies with position can imitate the original difference. [Shift the second launch forward](order.md) by 0.03000000214 radian and make the first observation earlier. The later front then leads by at least 0.547109 nanoradian at clock 0.036. At 0.096 the earlier front leads by at least 0.543229 nanoradian. A shared local speed law on a single path with unique forward motion preserves order, even when speed depends on time and position. We selected the offset on the archived cases. [All 56 bounds](order.csv) are conditional on that geometry and equal source radii.

A [separate test](enclosure.md) uses just one launch and two stationary receivers. With a 5% uncertainty in the source radius, their predicted difference in arrival times still separates the ten specified combinations of incident history and boundary family. The smallest gap is $2.35412\times10^{-10}$ in dimensionless conformal time. The four-position test addresses a broader class of shell speeds. Its intervals can overlap across the ten cases.

## What does a wave do?

The geometry sets the earliest possible arrival. A spherically symmetric background by itself has no linear tensor signal. We add a weak, prescribed transverse traceless stress on a round patch and ask whether the field can reach that edge. For an isolated, transverse first ray with the stated smoothness, the [localized source](source.md) produces a leading signal proportional to **lag raised to the power 16.5**. Here lag is the proper emission time on the retarded ray relative to onset. Halving a sufficiently small lag suppresses the leading term by a factor of about 92,682. Even a mathematically nonzero front can be extremely hard to locate.

The [direct simulation](direct.md) evolves neighboring angles without a global angular cutoff. It removes the immediate widespread response of a finite harmonic expansion. Its numerical domain of influence is slightly wider than the physical one. In four calculations at 2,000 steps the largest far response sampled strictly before the geometric lower bound is below $3.1\times10^{-28}$ of the direct peak. That number describes a numerical artifact. It supplies no evidence of early physical propagation.

| Check | Near receiver | Far receiver |
|---|---:|---:|
| Direct change from 1,000 to 2,000 steps | < 0.050% | < 0.097% |
| Direct versus periodic at 2,000 steps | < 0.223% | < 2.03% |
| Gap after second-order extrapolation | < 0.0012% | < 0.111% |

Each comparison uses the peak direct norm on its comparison grid. The simulation resolves the main waveform. Its finest shell step is about $5.32\times10^{-5}$, over 1,500 times even the largest nominal far lead in the timing table. Neither the leading power nor the small geometric advance has been measured with this solver. The [stability proof](stability.md) is conditional on regularity and a strict Courant margin.

## Mathematical checks

* [Maximum reach](cones.md) has an exact variational formula in two null coordinates. A one-dimensional shell calculation estimates it with geometric error at most $0.0032 b^2 L^7$ for flight time $L$ and $0<A\le b\le0.034$ under the stated metric bounds. [A static example](static.md) gives the nonzero seventh-order coefficient and a ninth-order correction for constant parameters.
* [front_bounds.csv](front_bounds.csv) and [enclosure.csv](enclosure.csv) follow by rational arithmetic from the [archived intervals](../HDBLAST_ECHO_GEOMETRY_20261213/windows.csv). Integer endpoints are in units of $10^{-15}$ of the indicated quantity. These are conditional enclosures on the specified histories, including their stated background bounds. The 56 combinations contain related inputs and numerical refinements. They are not independent observations or a survey of the full parameter space.
* [fronts.csv](fronts.csv) compares four rays, a double integral of the mixed endpoint derivative and the shell approximation. [geometry.csv](geometry.csv) gives the edge lead from ray shooting, the fifth- and seventh-order estimates of reach minus elapsed time at the shot landing clock, tangential launch fraction, and the initial polarization drift. [static.csv](static.csv) checks the static expansion at two working precisions.
* [geometry.py](geometry.py) fits cubic splines to 1,025 samples, integrates the optical coefficient, inverts the cumulative weights by Newton iteration, and compares Gauss rules of orders 24 and 48. The shooting comparison allows a separate absolute tolerance of $3\times10^{-15}$ in double precision. The shortest flights need higher precision to test the analytic error scale. The drift check uses differences between nearby rays at fixed angle and fixed landing clock separately. Its last two columns give $10^6(1-b_f/b_n)$ and its initial derivative for the ratio of the two polarization ratios at matched source lags. Here subscripts denote far and near receivers.
* [waves.csv](waves.csv), [convergence.csv](convergence.csv) and [traces.csv](traces.csv) give the numerical checks and both polarization histories for one case. [direct.md](direct.md) defines each normalization.

## Experiment and reproduction

Use the reflected, ingoing [Vaidya–AdS model](../HDBLAST_ECHO_GEOMETRY_20261213/gr.md) with quiet incoming tensor data. The two prescribed incident histories each use two input grids and two solver refinements in the interval calculation. The five families are fixed, negative partial reflection, matched, positive partial reflection and free. The wave runs take the finer input grid of each history and $R=\pm0.3$. These runs use the reduced channel evolution and mass constraint of the [previous solver](../HDBLAST_ANGULAR_RESOLUTION_20261214/waves.md).

At $s=3.4$ reset the shell clock to zero. Drive strength is set to one in the linear response per unit amplitude. Set $p=12$, angular radius $0.4/47$ and receiver angles $1/47,5/47$. Both temporal powers $\tau_+^m/m!$ for $m=6,7$ use the same cutoff. Put $v=\min(1,\max(0,2\tau/.024-1))$ in proper model time and use

$$
 W(\tau)=(1-v)^6(1+6v+21v^2+56v^3+126v^4+252v^5).
$$

The cutoff is one through $.012$ and zero from $.024$. The pulse width, angular support and comparison grid differ from the earlier point-source study. Compare the two solvers **within this experiment**.

Use Linux, Python 3.12, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0 and g++ with C++17 support. Keep the neighboring study directories in place. In this directory run

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

The replay builds temporary shared libraries, runs the controls and recomputes all nine tables. Assertions must remain enabled. Use the optional `--write` flag only to replace the tables. See the [workflow](../../.github/workflows/compact-pulse.yml) for pinned packages. [brief.py](brief.py) additionally uses ReportLab and DejaVu fonts.

## Relation to earlier work

[Caldwell and Langlois](https://arxiv.org/abs/gr-qc/0103070) studied gravitational shortcuts in five dimensions. [Lin and collaborators](https://arxiv.org/abs/2312.17549) considered multimessenger delays. [Visser](https://arxiv.org/abs/hep-th/9303020) connects geodesic focusing to propagation amplitudes. [Stefanov and Yang](https://arxiv.org/abs/1607.08690) analyze the information in Lorentzian boundary data. Our four-position comparison uses the mixed derivative of the reach in this particular geometry.

[Seahra](https://arxiv.org/abs/hep-th/0602194) develops characteristic evolution with a moving brane. [Winicour](https://arxiv.org/abs/0810.1903) reviews characteristic methods. A [2026 preprint on Neumann waves near glancing](https://arxiv.org/abs/2609.40114) addresses a difficulty relevant to extrapolating a transverse expansion toward tangency. Its setting differs from this moving shell. A [2026 GWTC-4 dark-siren study](https://arxiv.org/abs/2606.14549) tests amplitude damping, and [interferometer forecasts](https://arxiv.org/abs/2611.31279) examine compact extra dimensions. Neither provides a detection of this front or a conversion of these model clocks to seconds.

The [related reservoir study](https://doi.org/10.5281/zenodo.25165992) and [earlier echo degeneracy](../HDBLAST_ECHO_GEOMETRY_20261213/) motivate asking what spatial propagation adds beyond a homogeneous response. The strongest next test would bound the bias between a measured threshold and the geometric edge for a finite receiver. A viable early-universe interpretation would also need a physical source of tensor stress, a background history connecting the event to the hot phase, and predictions tested against cosmological data.

AI-assisted theoretical study with internal checks. The underlying hypothesis is speculative. These calculations establish neither a higher-dimensional cause of the Big Bang nor an observational detection. No independent peer review or claim of literature priority.

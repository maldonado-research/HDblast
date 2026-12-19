# Reproducing the late reception calculation

[Overview](README.md) · [Metric](evolution.md) · [Curvature](curvature.md) · [Data](cases.csv) · [Events](events.csv)

Use Python 3.12 with assertions enabled. Keep the sibling studies together as in the repository or the cumulative Zenodo archive. The angular calculations use the [first return](../HDBLAST_FIRST_ECHO_20261219/), [receiver](../HDBLAST_RECEIVER_TIDES_20261219/) and [launch](../HDBLAST_UNEVEN_LAUNCH_20261219/) implementations. The radial, bounds, exposure, concavity and default front calculations use only the standard library. The remaining runs use NumPy (tested with 2.3.5) and the two independent spherical checks use SciPy (1.17.0). In this folder run

~~~sh
set -e
export OPENBLAS_NUM_THREADS=1
sha256sum --quiet -c SHA256SUMS
for job in radial bounds front receive curvature compare flux independent exposure exposure_check concavity
do
  python3 -I -B "$job.py"
done
python3 -I -B front.py --compare
~~~

To rebuild the illustrated brief use [these dependencies](brief/requirements.txt) and XeLaTeX, then run the following in the same folder. The byte comparison is specific to a matching TeX and font environment.

~~~sh
python3 -I -B brief/build.py
python3 -I -B brief/verify.py
cmp brief/reception.pdf reception.pdf
~~~

## Reading the results

* [receive.py](receive.py) prints physical and physical-minus-compensated coefficients, with common background values repeated in both columns. Its quick default ends at label 0.65. For the longer survey use **--n 49 --end .75**. The radial mapping becomes harder to resolve as the late radius grows. The gas option for this calculation is restricted to degree two.
* [compare.py](compare.py) checks both saved tables. Add **--write** to replace them with a new calculation. The 90 rows in [cases.csv](cases.csv) comprise ten labels for each of six perfect-fluid and three gas examples. The drive relaxation rate is given in source proper time. The gas relaxation rate is in receiver proper time. The drive rate and the wall law are inputs.
* The columns u, tau and r are the emission label, receiver age since first light and background receiver radius. Q0 is the two-face background flux and R the stored background density. The full and change columns hold harmonic coefficients per unit initial drive. Source, sample, beam and redshift sum to fraction. Flux equals Q0 times fraction. The remaining columns are the density, electric Weyl tide, spatial scalar curvature and momentum perturbations for the matched observers. See [flux decomposition](flux.md) and [curvature definitions](curvature.md).
* [events.csv](events.csv) records maxima of changes in flux and density on the computed late interval, including comparisons with both endpoints, and a bracketed sign change of the tidal difference. Derivatives of the fitted profiles locate the peaks. The time label is monotone in receiver age. The stored decimal digits assist reproduction. Physical accuracy is much lower.

## Independent checks and their reach

The metric code uses the affine shear and the earlier metric solver at the emitter. [curvature.py](curvature.py) uses null curvature transport, a different source evolution and nine Legendre panels. Both implement the same physical assumptions. Changing the metric grid from 43 to 49 points shifted the three event labels by less than $2.5\times10^{-8}$ across the nine cases. Changing the curvature grid from 17 to 23 points per panel tests its own convergence. At the finer resolutions the two methods agreed within $5\times10^{-10}$ in those event labels. The maximum sampled absolute disagreement across the ten full comparison fields was below $9\times10^{-12}$. For difference flux and tidal coefficient the respective discrepancies were below $6\times10^{-24}$ and $2.2\times10^{-18}$. These are empirical comparisons on the tested grids, without a rigorous truncation error enclosure.

At each late tide crossing the two pure null contributions are negative in both methods and the mixed projection is positive in the curvature calculation. The difference flux and deposited density remain positive there. This conclusion depends on the choice of power compensation. The integrated clock correction puts the flux contrast on the same age slices. [flux.py](flux.py) independently reconstructs it and checks energy balance. For the small difference the maximum energy residual divided by the peak absolute flux difference was about $1.29\times10^{-6}$ at 49 points and $1.46\times10^{-7}$ at 53 points. The polynomial sign tests concern the interpolants. They do not prove a sign theorem for the continuum solution.

[front.py](front.py) runs 72 rational checks of the radial identities. Its optional comparison tests eleven leading terms at short elapsed times, where absolute tolerances on the unscaled small signal would be misleading. [radial.py](radial.py) checks pressure work and step refinement. [bounds.py](bounds.py) checks rational margins in the comparison argument and estimates the limiting ratio. [independent.py](independent.py) reconstructs the first return, integrates in proper time and checks the limiting ratios by a separate quadrature. The analytic comparison requires the inequalities and common early history in [radial.md](radial.md) and [bounds.md](bounds.md).

The [finite exposure test](exposure.md) adds an interval search with step refinement, checks the pressure work on each window, and locates the best opening fraction independently with complex-step derivatives. Run [concavity.py](concavity.py) for the rational estimates in the [proof](concavity.md). The timing and angular tables require no pressure control. The exposure example uses the adjustable spherical family only.

## Literature and scope

* [Koyama and Soda, Bulk Gravitational Field and Cosmological Perturbations on the Brane](https://arxiv.org/abs/hep-th/0108003) discuss the role of bulk data in brane perturbations. Here a finite emitting layer and two junctions fix the boundary problem.
* [Langlois and Sorbo, Bulk gravitons from a cosmological brane](https://arxiv.org/abs/hep-th/0306281) follow emitted gravitons and their subsequent encounters with the brane. In this experiment the wall absorbs the matter and a gravitational perturbation returns. There is no reflected stream of particles.
* [Liu, Zhou and Tan, Causality of brane universe via the general bulk-based formalisms with the non-zero Schwarzschild mass](https://arxiv.org/abs/2503.17968) compare causal horizons with bulk mass. Here the mass changes during emission and the relevant comparison is at equal proper age.
* [Schulze-Koops, Perlick and Schwarz, Sachs equations for light bundles in a cold plasma](https://arxiv.org/abs/1705.04810) give a reason to revisit the optical law if a dispersive plasma occupies the gap. [Harko et al., Reheating the Universe in Braneworld Cosmological Models with bulk-brane energy transfer](https://arxiv.org/abs/0805.1792) consider a phenomenological reheating scenario. A time-resolved influx alone does not establish thermalization.
* The companion studies on [compression from gravitational waves](https://doi.org/10.5281/zenodo.25401842) and [alternative responses](https://doi.org/10.5281/zenodo.22400638) motivate matching clocks and specifying competing histories. No measured signal or parameter value transfers from those studies.

These references offer comparisons and limitations. None verifies this launch, the particular return signal, the spherical optimization or a higher-dimensional origin of the Big Bang. This is an AI-assisted theoretical study with numerical checks.

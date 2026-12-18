# First light and radial stability of a radiating shell

Ricardo Maldonado · HDblast · 18 December 2026 · [Interactive comparison](https://maldonado-research.github.io/HDblast/arrival/#launch) · [Earlier source study](../HDBLAST_STATIC_EMITTER_20261218/README.md)

**A record of emission at rest cannot determine whether a disturbance will grow.** In a five-dimensional spherical model, three emission laws agree throughout the same stationary discharge. Set the layer in motion and a small radial disturbance can decay, persist or grow. A separate calculation quantifies what changes when the source and receiver begin on a common time slice.

## Results in model units

* **[Flight time](launch.md).** An emitting surface at radius 1.8 switches on as a perfectly absorbing wall begins at radius 2 in the static gap time coordinate. The leading signal reaches the wall at radius **2.46675**. At radius 6 the wall has **24.52% less total radiation** than if the first ray were already arriving at 2. The visible amount falls by **38.33%** under the stated mixing and inverse reactions. Both comparisons use the best schedule for total radiation.
* **[A limit for every allowed fixed radius](radii.md).** Let the source radius vary between the minimum permitted by its surface stresses and the initial wall radius. For every emitting member of this class, using its greatest allowed power from launch maximizes the total. The optimum increases with source radius. Even as the initial gap tends to zero, the supremum reaches only **71.46%** of the [unrestricted timing limit](../HDBLAST_SHELL_TIMING_20261218/timing.md). No pair of distinct static surfaces attains that limiting value.
* **[Radial motion](motion.md).** A balance law identifies which velocity dependence controls damping. For the tested source family we bound the excursion over the relevant signal interval, even for the growing mode. The same material law is not guaranteed to apply beyond that interval.

The benchmark uses two identical interiors with regular anti-de Sitter cores, outgoing Vaidya–AdS regions, initial mass parameter 8 per side and a receiver with tuned tension and fixed potential 1/8. The comparison holds the initial exterior mass fixed. Source proper energy can vary. Relaxing the assumptions on symmetry, wall response, static support or launch time can change the result. The static ceiling does not apply to unrestricted moving sources.

## Tests that could change the interpretation

A trajectory exceeding the ceiling while satisfying the exact static assumptions would challenge the calculation. A model with the same rest luminosity but a measured response to a small velocity perturbation could distinguish the three material laws. The next physical question is whether microscopic emission, delayed feedback or returned radiation selects a sign for that response. No independent measurement of this layer is available. The two-label test assumes rates, leaves momentum relaxation open and supplies no evidence for an equilibrium plasma or the origin of the Big Bang.

## Sources and comparison

[Lobo and Crawford](https://arxiv.org/abs/gr-qc/0507063) include momentum flux in a linearized treatment of spherical shell stability. [Mann, Nagle and Terno](https://arxiv.org/abs/1801.01981) analyze pressure and timelike-to-null transitions for collapsing layers. [Booth et al.](https://arxiv.org/abs/1809.10412) include the contribution of outgoing flux to shell acceleration. A [2026 preprint by Le](https://arxiv.org/abs/2606.22531) studies radiative recoil and the response of shells under different material assumptions. These papers concern different geometries and do not validate the benchmark or supply its emission law.

## Reproduce

From this directory with the neighboring static study present, run Python 3.12 or later with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B bounds.py
python3 -I -B limit.py
python3 -I -B coupled.py
~~~

For an optional independent high-precision check install mpmath 1.3.0 and run **python3 -I -B reference.py**. The [timing archive](https://doi.org/10.5281/zenodo.25398462) predates this GitHub supplement and the fixed-emitter study. AI-assisted theoretical work with internal checks. No claim of external review or priority. [License](LICENSE)

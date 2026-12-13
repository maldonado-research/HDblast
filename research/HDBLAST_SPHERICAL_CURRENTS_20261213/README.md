# How do spherical currents change energy transfer on a contracting shell?

Ricardo Maldonado · 13 December 2026 · [Zenodo edition](https://doi.org/10.5281/zenodo.25141685)

[Three-page illustrated summary](brief.pdf) · [Main results](results.md) · [Model and units](model.md) · [Research context](context.md)

A scalar feeds two waves on a contracting three-sphere. The waves create charged pairs whose current can also feed energy back. The short wave drained the scalar in an earlier control where charges could not sense it. **If the full electric field produces pairs at the assumed rate, the scalar keeps climbing through both earlier stopping times.** An [analytic bound](motion.md) allows particle motion and both curl signs and gradients through 1200. The combined density of waves and particles stays below $1.85\times10^{-15}$ in shell units through $t=.002$. This is a conditional bound for the specified receiving shell.

In the simulations, about 62% of the squared current at the first peak lies outside the two waves. In matched restarts, letting seven field components respond reverses the direction of long-wave energy transfer at $s=525600$ relative to two components, for both signals and both geometries. A physical sign remains undetermined. This study neither derives the incident signals nor establishes heating or the origin of the Big Bang.

## Evidence and scope

| Question | Calculation |
|---|---|
| Can the scalar stop before the deadline? | [Impulse proof](excursion.md) and [transport with both helicities and gradients](band.md), followed by [the wider spectrum](motion.md) |
| What fields did the two-wave calculation omit? | [Harmonic decomposition](closure.md) and [prescribed-current test](restart.md) |
| What if these fields respond? | [Field-space comparison](release.md) with [44 restarts](release.json) on fixed background histories |
| Why can the long wave gain energy? | [First variation](response.md), [nonlinear sign restriction](imbalance.md) and [54 coupled runs](results.json) |
| How far could particles move? | [Direct transport correction](paths.md) and [independent local check](local.md) on [sampled fields](paths.npz) |
| Could a change of direction affect the source law? | [Dirac comparison](rotation.md) at selected momenta |

The [initial plan](plan.md) is a local record. The two early clocks, larger field spaces and follow-up tests are exploratory. Earlier inputs and four limiting cases are from the [two-wavelength study](https://doi.org/10.5281/zenodo.25140746).

## Reproduce

Use Linux, Python 3.12, g++ with C++17, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0. Matplotlib is optional to redraw the PDF. Run in this directory, or in the root of the standalone ZIP.

    python -I -B verify.py bounds
    python -I -B verify.py

The first command checks the manifests, prepares the inputs and runs the arithmetic, basis, response-bound and stored comparison tests. The second also recomputes the simulations. The complete suite is CPU intensive. To run a subset pass one or more names from TASKS in [verify.py](verify.py). There are 22 groups. Allow each concurrent worker its own extraction directory if inputs have yet to be prepared. The checks compare floating-point values with tolerances, and the analytical inequalities have separate arithmetic checks. The PDF can be regenerated with python brief.py after numerical verification.

For an optional provenance check supply the complete earlier ZIP to [prepare.py](prepare.py). The new archive already contains the required four inputs and the endpoint reference.

    python -I -B prepare.py /path/to/HDBLAST_TWO_WAVES_20261213.zip

[Coupled survey driver](survey.py) · [Restart driver](release.py) · [Cross-checks](compare.py) · [File hashes](SHA256SUMS) · [Licensing](LICENSE)

Text, figures and data are CC BY 4.0. Source code is MIT licensed.

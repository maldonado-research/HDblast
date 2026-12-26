# Can a change of direction brighten a pulse?

**Ricardo Maldonado · HDblast · 26 December 2026**

[Illustrated brief](oblique.pdf) · [Interactive arrival curves](https://maldonado-research.github.io/HDblast/arrival/#oblique) · [Reproduce the calculations](checks.md) · [Prior edition](https://doi.org/10.5281/zenodo.25432694)

**Yes, in this model.** A brief change of direction by about **4.28°** makes the mean energy flux in a late exposure **5.68% higher** with exactly the same emitted power at every source age. Through the end of the exposure the expanding receiver has actually taken in **0.0544% less** energy. It keeps slightly more because it does less expansion work. A brighter interval alone cannot tell us whether the source held energy back.

This tests a proposed energy-transfer mechanism in a five-dimensional model of an expanding universe. The target is an earlier calculation chosen for comparison. There is no measured signal in the fit.

## How to tell the histories apart

The source emits from a fixed radius. It sends particles a little off the outward normal, then returns to radial emission. Delayed rays and their straighter successors reach the receiver closer together. The receiver samples a wider stretch of emission time during the exposure. The calculation includes the gravity of the radiation, the pressure needed to hold the source in place, and the changing motion of the absorbing wall.

| History giving the same 5.6824% increase | Change in radiation density at closing |
|---|---:|
| [Earlier radial power schedule](../HDBLAST_JOINT_EMISSION_20261219/aperture.md) with pressure rate limit 2 | −12.45% |
| [Temporary tilt](steer.md) at unchanged power | +0.0276% |
| [Constant tilt](polar.md) at unchanged power | −1.72% |
| Constant tilt at unchanged normal stress law | +2.67% |

The time window is fixed relative to a common radial marker. If each receiver starts its clock at its own first light, the two constant tilts instead give mean changes of **−11.58%** and **−5.97%**, respectively. The temporary tilt preserves first light and its positive gain. These are model comparisons with chosen inputs. Timing, incident flux and stored radiation would need to be independently accessible to distinguish these mechanisms.

## What the checks establish

* [Exact reduction](solution.md). The particle distribution has one radial cosine at each event, with all sideways orientations populated equally. The [field equations](geometry.md) and an [independent calculation in polar coordinates](polar.md) include tangential stress. [Linear response](variation.md) separates the clock shift from the physical change of the pulse.
* [Computer-assisted bounds](bounds.md). A continuous family crosses the target ratio 1.0568242627433. The entire matched bracket predicts **2.888% to 2.890% less** mean flux in the preceding unit exposure and **0.0236% to 0.0317% more** radiation density at closing. The brackets cover numerical error under the stated assumptions. They carry no information about observational uncertainty.
* [Thermal limitation](width.md). Under the earlier ceiling on hemispheric thermal power, even a broadened beam cannot supply the specified current and normal force together during two finite parts of this schedule. Where a mean direction can be matched, a finite spread still changes the stress tensor. A variational argument gives the angular band minimizing that change.

The earlier [thermal exclusion](../HDBLAST_JOINT_EMISSION_20261219/junction.md) concerns specified energy, storage and duration targets. The steered trial requires much less storage and a singular angular distribution. It does not satisfy those earlier targets or demonstrate a passive thermal realization.

**Next test.** Emit a finite angular band with a pressure history that satisfies the material constraints. Evolve its directions together in one spacetime, compare consecutive exposures and the energy retained, and check for overlapping streams. If a physically allowed beam reaches the wall, a separate kinetic calculation must still show whether it makes and equilibrates visible particles faster than expansion dilutes them.

This AI-assisted theoretical study establishes no plasma formation, cosmological detection or higher-dimensional origin of the Big Bang.

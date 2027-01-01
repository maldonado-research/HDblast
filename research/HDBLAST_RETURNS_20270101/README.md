# Can the shell keep its heat?

Ricardo Maldonado · HDblast · 1 January 2027 UTC · AI-assisted theoretical and numerical study

[Five-page report](report.pdf) · [Interactive comparison](https://maldonado-research.github.io/HDblast/coupling/#returns) · [Previous edition](https://doi.org/10.5281/zenodo.25860776) · [Prior work and recent literature](sources.md)

HDblast asks whether a higher-dimensional pulse could have triggered a hot phase on a lower-dimensional shell. If the same connection lets thermal radiation escape, can the shell stay hot? The [previous calculation](../HDBLAST_RESERVOIR_20270101/feedback.md) let escaping radiation gravitate while neglecting its return. Here we allow radiation to revisit the shell, deposit heat and exert pressure repeatedly.

**The response time of the hot bath changes the answer.** We compare the energy in radiation at the first expansion rate $H=.01$ with its value at opening, correcting for dilution by expansion. We chose 99% as a test of the receiver design. It is not an observational constraint.

| Model and parameter | Comoving radiation energy remaining |
|---|---:|
| Directional receiver, immediate hot response | Less than 98.79% |
| Same receiver, hot response time .00343 | More than 99.38% |
| One grey channel, fully open | Between 0.162% and 0.980% |

The [directional calculation](channels.md) separates two whole ranges, in units of the bulk light travel time $L/c$. Every hot response time from 0 through .00075 misses the target. Every response time from .00225 onward clears it within the assumed local scattering law. Even allowing a 5% change in the differential emission rate at each local state gives less than 98.97% in the short range and more than 99.03% in the long range. The intervening values remain unresolved. The assumed tolerance is a sensitivity test.

For a [grey channel](retention.md), transmission is the same at every frequency and angle. The target holds for every transmission from zero through .000657 and fails from .000660 through one. The [table](retention.csv) gives outward bounds at the cut. At full transmission the bulk term supplies more than 98.94% of the gravitational expansion constraint. A large expansion rate can coexist with little radiation on the shell.

## Why the direction matters

The [geometry](focusing.md) confines returning rays to directions close to tangency. At most 1.350% of the grey power is eligible. The [directional receiver](opacity.md) can preferentially emit into those directions. The share of emitted radiation recovered as heat is different from the share arriving at the shell.

On a **prescribed** planar history, the immediate receiver gets about 14.82% of its emitted comoving energy back as incident radiation on first visits. It absorbs 8.75% of the emitted energy on those visits and about 10.34% through 128 visits. The delayed receiver absorbs about 1.33% through 128 visits. Despite recovering a smaller share it loses less energy overall because it emits much less. These are numerical weak-emission estimates. The bounds above allow gravity and temperature to change and use no visit cutoff.

## Scope and next test

The shell is already expanding at opening. The calculation assumes a regular symmetric five-dimensional geometry, nonnegative bulk mass, free massless rays, instantaneous specular contacts, local equilibrium and no independent incoming population. The directional model uses a stationary reciprocal interface at each encounter. A long memory time or many closely spaced grazing visits could invalidate that approximation.

The bounds apply to solutions satisfying these conditions. The study does not construct a global solution, derive the initial pulse, or establish that a higher-dimensional event occurred. Returning gravitons have been studied before. The [source notes](sources.md) distinguish the present scalar calculation from those studies.

**Next test.** Use the same causal receiver through the incident pulse and the hot era. Track reflected coherent energy, stored energy and heat with one energy balance. Check whether the same parameters can still give 60 e-folds of accelerated expansion and retain 99% of the later comoving radiation. The late-time result alone cannot select a viable origin model.

## Derivations and reproduction

| Question | Derivation | Check |
|---|---|---|
| Which opening states are included? | [Input boxes](retention.md) | [opening.py](opening.py) |
| Which rays can return in time? | [Gravity and focusing](focusing.md) | [focusing.py](focusing.py) |
| Can repeated impulses overturn the thermal bound? | [Energy and pressure](retention.md) | [retention.py](retention.py) |
| What changes when the receiver selects directions? | [Lag ranges and sensitivity](channels.md) | [channels.py](channels.py) |
| How hard does a mirror push? | [Planar ray calculation](optics.md) | [optics.py](optics.py) |
| What determines emission and absorption? | [Two linear channels](opacity.md) | [opacity.py](opacity.py) |
| How much heat do later visits add? | [Up to 128 encounters](visits.md) | [visits.py](visits.py) |

Keep the three sibling studies HDBLAST_STATE_TEST_20270101, HDBLAST_COUPLING_20270101 and HDBLAST_RESERVOIR_20270101 beside this directory. The numerical checks use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. From this directory on Linux run

```sh
set -e
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for check in opening focusing retention channels optics opacity visits
do
    python3 -IB "$check.py"
done
```

The focusing, retention and channel inequalities use only the standard library. They check rational numerical comparisons conditional on the written derivations. The other checks compare numerical solutions and quadratures. The [report generator](report.py) additionally uses Matplotlib 3.10.8. See [LICENSE](LICENSE) for reuse.

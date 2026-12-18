# How fast can a radiating shell settle?

Ricardo Maldonado · HDblast · 18 December 2026 · [Interactive calculation](https://maldonado-research.github.io/HDblast/arrival/#response) · [Previous study](../HDBLAST_EMITTER_LAUNCH_20261218/README.md)

The [earlier moving-shell calculation](../HDBLAST_EMITTER_LAUNCH_20261218/motion.md) found that a light curve at rest leaves radial stability undetermined. Here we let patches of the emitter change between two levels of emissivity. Their switching rates depend on the density of surface markers. The response takes time. A very fast adjustment produces little lag, and a very slow adjustment leaves a long-lived internal mode.

**For this model the fastest possible decay of the slowest radial mode occurs at an intermediate response time.** At the benchmark gain, a single response time of 0.752174 gives a decay rate of 0.389147 in inverse emitter time units. No finite positive mixture with the same total gain beats it. The mechanism is illustrative. It has no measured rate or identified particle species.

## Three results

1. [Nonlinear radial stability](layer.md). For positive gains totaling one, the example with initial speed at most 0.01 in magnitude stays within 0.02 of radius 1.8 for every finite choice of relaxation times. The result assumes continued operation of the stated law. Gains above 1.354099 instead give a growing radial mode, even though the history at rest is unchanged.
2. [Exact decay bound](decay.md). For a class of oscillators with exponential memory we optimize over **all finite positive mixtures** at fixed instantaneous and relaxed stiffness. The result has three regimes. In the last one no finite mixture reaches the supremum. The proof covers complex and all-real spectra, including a triple root.
3. [Angular limitation](angular.md). Even zero luminosity requires positive net surface pressure to hold this positive-mass emitter at fixed radius. A short-wavelength test then predicts growing ripples **if** other perturbations enter at lower derivative order. Full gravitational matching for these perturbations remains open. A radial stability proof cannot answer that question.

## What reaches the expanding wall?

Use the [common initial time](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) in the vacuum gap. The two symmetric emitters start at 1.8 with mass parameter 8 on each side. The initially empty receiver starts at 2, receives its first light at 2.46674813 and absorbs every subsequent ray through radius 6. The calculation includes the motion of the sources, the outgoing mass loss, normal force, pressure work and the receiver's expansion. No radiation returns in this model.

For the comparison below fix the initial outward speed to 0.01, the switching fraction to 1/2 and the gain to one. $Y=a^4 R$ measures radiation adjusted for expansion. The visible part uses the [same illustrative two-state mixing and inverse reaction rates](../HDBLAST_EMITTER_LAUNCH_20261218/launch.md) for every row. This conversion at the receiver is distinct from switching at the emitter.

| Response time | Asymptotic decay rate | Elapsed emitter time | Total $Y$ | Visible $Y$ |
|---:|---:|---:|---:|---:|
| 0.1 | 0.043138 | 0.442016 | 0.953760672 | 0.269699063 |
| 0.752174 | **0.389147** | 0.441983 | 0.953892515 | 0.269734817 |
| 1 | 0.322014 | 0.441981 | 0.953904332 | **0.269737345** |

Each row stops at the emitter event whose outgoing ray reaches the receiver at radius 6. The fastest radial damping gives slightly **less** visible radiation than response time 1. A larger sampled yield disproves joint optimality here. These three rows do not locate the optical optimum. The calculation spans only about 0.17 of the best asymptotic e-fold time. The leading mode's amplitude, the instantaneous velocity and the visible amount are different quantities.

At the fastest decay point the two emitters lose local energy per unit solid angle of 1.02866809 to radiation and 0.01315285 to mechanical work. At the receiver, local heat 0.26158618 minus radiation work 0.10260409 gives $Y/6$. The frames differ. The [mass identity](../HDBLAST_STATIC_EMITTER_20261218/source.md) accounts for the redshift and expansion. Neither the switching fractions nor population transfer demonstrate momentum relaxation or plasma formation.

## Independent checks

From this directory with Python 3.12 or later and assertions enabled, run

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B bounds.py
python3 -I -B evolve.py
~~~

The [rational checks](bounds.py) bracket square roots by integer arithmetic. The [coupled calculation](evolve.py) uses fourth-order Runge–Kutta in inverse receiver radius. It checks 24 combinations of speed, response time and gain, including unstable and zero-gain controls, plus the optimal rate. In the 24-case grid the largest state change from 512 to 1,024 steps was below $6.6\times10^{-13}$.

For two additional checks with mpmath 1.3.0 run

~~~sh
python3 -I -B check_clock.py
python3 -I -B spectra.py
~~~

The [proper-time solver](check_clock.py) evolves the surface density, reconstructs the mass and locates the final ray independently using modified midpoint extrapolation. The maximum discrepancy across nine terminal quantities and the three rows was below $2.5\times10^{-14}$. The [matrix calculation](spectra.py) checks 108 spectra, including split rates and the ill-conditioned triple root. These numerical comparisons check implementations. The proofs and their hypotheses appear separately above.

## Context and scope

[Lázaro](https://arxiv.org/abs/1805.08022) studies critical damping in systems with exponential memory. [Ghosh et al.](https://arxiv.org/abs/2608.07311) treat finite reaction times in stellar oscillations. [Keeble et al.](https://arxiv.org/abs/2603.23622) examine radial modes of viscous stars. These are useful comparisons with different constitutive laws. The [angular note](angular.md) explains why recent shell-instability results make nonspherical perturbations the next priority.

The [earlier Zenodo archive](https://doi.org/10.5281/zenodo.25398462) covers the shell timing study. This later GitHub supplement is AI-assisted theoretical work with internal checks. No claim of external review or mathematical priority. No observational evidence for a higher-dimensional origin of the Big Bang is inferred. [License](LICENSE)

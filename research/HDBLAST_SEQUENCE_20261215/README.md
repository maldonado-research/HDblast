# Can repeated bursts heat the universe?

Ricardo Maldonado · HDblast · 15 December 2026

[Two-page summary](brief.pdf) · [Interactive chart](https://maldonado-research.github.io/HDblast/sequence/) · [Zenodo edition](https://doi.org/10.5281/zenodo.25221041) · [Previous study](../HDBLAST_CROSSING_20261215/README.md)

**The model can dilute hidden radiation long before it heats visible matter.** The difference is especially clear when the particles created in the bursts never decay. No visible light is produced, yet by the 21st crossing there has been enough expansion to meet the trial target **if** all the remaining energy could be converted into visible light.

In HDblast a hypothetical pulse from a higher dimension sets a field in motion. We study the later history in a homogeneous four-dimensional approximation. A hidden fluid already exists when acceleration ends. As the field oscillates it repeatedly passes through zero, where particles coupled to it become light. The field can create particles there and do work on them as they gain mass. Either process can also run in reverse. The calculation starts from the [previous 40 strong-drag histories](../HDBLAST_CROSSING_20261215/crossings.csv).

## Three questions with different answers

| Question | Result within the stated model |
|---|---|
| When does expansion first suffice? | In 120 simulations, the first zero meeting the hypothetical target occurs at crossings 18–21. The visible share after 64 bursts is still below 13 parts per million of nonhidden energy. |
| Can later oscillations undo the dilution? | A [monotone quantity](retention.md) and [bounds on early production](proof.md) put the hypothetical excess below 0.09926 from zero 37 onward. The later argument permits reversals of particle production. |
| Can the field give up its energy eventually? | Yes in the [averaged late model](bridge.md), even with initially occupied states and adverse phases. The resulting gas would still need to transfer nearly all its energy to visible matter. |

The hypothetical excess $\Delta_{\rm flash}$ compares the old hidden radiation with all nonhidden energy at a specified time, assuming immediate conversion of that energy and ideal visible entropy dilution. It uses equivalent neutrino units. **0.10 is an illustrative target.** The counts and ranges describe sensitivity to assumptions. There is no cosmological likelihood or observational detection here.

## What is established mathematically?

Write $a$ for the scale factor, $S$ for the normalized scalar displacement, $U$ for its velocity, $y$ for the Hubble rate divided by the field mass and $F$ for the restoring force from the gas. The [derivation](retention.md) gives

$$
 \mathcal J=a^4[y^2+2ySU+(y^2+U^2)S^2-S^4/2],
 \qquad
 \mathcal J'=2a^4yS^2(1+S^2-2U^2+SF).
$$

In the quadratic model with the specified kinetic stress, $\mathcal J$ cannot fall for $0<y\le1/\sqrt2$. At every zero it equals the total energy density multiplied by $a^4$. The hidden part of that quantity stays constant. This explains how the hypothetical excess can be controlled even when particle numbers go down. The argument also bounds excursions between zeros and extends to a class of potentials close to quadratic.

The separate [early proof](proof.md) limits each added population with two momentum integrals. Under the earlier 1% static force test on the upper half of the descent, at most 160 constant-coupling Dirac species and the Gaussian crossing rule, gas and visible light together stay below **662 parts per million** through 64 bursts. Weaker assumptions about the two integrals suffice for the dilution result. This is a conditional bound on a wider class of histories than the chart simulates.

## How the physics assumptions were tested

* **Energy and expansion.** The [repeated calculation](cycles.md) keeps earlier occupations, charges the field for each net increase, follows the backreaction and transfers decay energy to radiation. A [second implementation](independent.md) checks selected histories in proper time. Both use a phase average.
* **Quantum interference.** We propagated [Dirac spinors](dirac.md) on two prescribed expanding backgrounds. Particle counts fell in 21 and 25 out of 63 intervals despite zero decay. Removing phase information eliminated those decreases. One momentum exceeded the Gaussian estimate of the occupation change. We therefore tested the momentum integrals directly, including a [bound on the high-momentum tail](uv.md). The probes lack backreaction. They cannot prove the full kinetic model.
* **Late decay.** In the [empty-band comparison](late.md), a constant decay width demands 1.94–1.95 times the energy that fits into the available fermion states when the Hubble rate equals that width. The comparison assumes stable, free daughters emitted below half the field mass. A calculation that counts states made available by expansion satisfies this limit. It gives equality of field and radiation densities near $H/\Gamma_0=0.389$.
* **Already occupied states.** The [matching argument](bridge.md) allows energy to flow back to the field. Under the assumed change to a pressureless oscillation average and a single resonance per momentum mode, a finite inherited population cannot prevent asymptotic loss of field energy. Across three matching times a visible fraction of 98.90% of the final nonhidden radiation suffices for the trial target, even without a lower limit on the field share at matching. This is a sufficient condition. The assumed change of equations and the thermalization process still need a microscopic derivation.

These tests use related but distinct physical approximations. They do not constitute a single quantum evolution from the higher-dimensional pulse through the formation of a hot plasma. A decisive next calculation would evolve a specified daughter interaction through the changing resonance, including inverse reactions, thermal masses and quantum stress. It should measure the final visible share and the impact on the field force together.

## Relation to earlier research

* [Greene and Kofman](https://arxiv.org/abs/hep-ph/0003018) develop fermionic preheating and the repeated crossing picture. [Rendall](https://arxiv.org/abs/gr-qc/0611088) and [Leon, Kozak and Michea](https://arxiv.org/abs/2604.11987) analyze oscillatory scalar cosmologies and late-time control. Our calculation uses a finite-time inequality specialized to the kinetic trace in HDblast. We make no priority claim.
* [Bhusal et al.](https://arxiv.org/abs/2512.16203) and [Chávez et al.](https://arxiv.org/abs/2612.12005) investigate blocking and other channels in quartic scenarios. Their field potentials and particle content differ. We do not transfer their numerical thresholds to this model.
* [Bernal and Fong](https://arxiv.org/abs/2609.17681) describe expansion opening new states for right-handed neutrinos in a model with incoherent scalar quasiparticles and decaying daughters. [Cho et al.](https://arxiv.org/abs/2407.08229) compare quantum and kinetic treatments of blocking in dark matter decay. The stable-daughter resonance here has different assumptions.
* The earlier [HDblast shell study and verification](https://github.com/maldonado-research/HDblast/tree/main/research/HDBLAST_CHECKPOINT_20260927/preheating) motivate separate checks of the mass scale, particle energy and feedback. The [AntiMatter transport study](https://github.com/maldonado-research/AntiMatter/tree/main/research/rounds/2026-10-01_transport_gate) also distinguishes a signed transfer history from a final inventory. No decay numbers or empirical constraints are imported from either project.

## Reproduce the results

Keep the repository structure. From this directory on Linux, use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and g++ with C++17 support.

~~~sh
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B replay.py
~~~

[replay.py](replay.py) checks 3,474 rows in nine tables and compares all 840 sources for the chart. The inputs are [crossings.csv](../HDBLAST_CROSSING_20261215/crossings.csv) and [cap.csv](../HDBLAST_CROSSING_20261215/cap.csv). The [workflow](../../.github/workflows/sequence.yml) pins dependencies. The optional [summary builder](brief.py) uses ReportLab and DejaVu fonts.

| Table | Rows | Meaning |
|---|---:|---|
| [Cycles](cycles.csv) | 840 | Seven checkpoints for each simulated history |
| [First eligible zeros](eligible.csv) | 120 | First zero meeting the hypothetical target |
| [Early bounds](proof.csv) | 1,200 | Three force tests and ten passage counts |
| [Retention](retention.csv) | 80 | Later limits from two starting zeros |
| [Dirac probes](dirac.csv) | 128 | Two free backgrounds through 64 turns |
| [High momentum](uv.csv) | 128 | Tail estimates for those probes |
| [Late control](late.csv) | 360 | Three rates and three onset choices |
| [Matching](bridge.csv) | 600 | Bounds with inherited populations |
| [Occupied examples](occupied.csv) | 18 | Synthetic tests with signed transfers |

These are repeated settings and derived quantities on related histories. AI-assisted theoretical research with internal numerical checks. External peer review and evidence for a higher-dimensional origin of the Big Bang remain outstanding. See the [license](LICENSE).

# When does the pulse supply the particles’ energy?

In HDblast, a wave from the surrounding five-dimensional space can store energy in an electric and magnetic field on the shell that represents our universe. By the time the first charged particles appeared in one simulated history, most of the incoming axial wave had already passed. Could the small part still arriving account for the particles' later motion? We tested this by changing the initial axial field and the later axial wave independently. The particles and the local fields responded to each change. [Original pulse and energy flow](../HDBLAST_AXIAL_CURRENT_20261121/fields/) · [Preceding kinetic simulation](../HDBLAST_DRESSED_VECTOR_20261129/)

**The particles drew most of their energy from the field already on the shell.** In the finest calculation, removing the later axial wave left 99.965% of the final particle kinetic energy. Removing the initial axial field while keeping the later wave cut the kinetic energy by a factor of 1,060. Energy conservation gives an independent requirement for the earlier source. To reproduce the original particle energy in this benchmark, it must leave at least **499.67 model energy units** in the axial field at the start of particle formation, given the other available supplies. [Matched runs](results.json) · [Energy budgets and required storage](energy_ceiling.json)

## Four versions of the same pulse

The calculation begins at the last recorded instant before the charged population appears, shell time 6.251625, and ends at 7.05. “Stored” means the electric and magnetic components along the original beam axis at the start. “Arriving” means the inward wave component along that axis throughout the interval. In all four runs, the two transverse components, shell radius, particle births and proposed collision pairs are the same. The local current, subsequent fields, accepted collisions and reflected energy evolve separately. Removing initial fields defines alternative initial conditions on a prescribed expanding shell. A complete history realizing each set of initial conditions would require a separate source and gravity calculation.

| Initial axial field | Later axial wave | Final particle kinetic energy | Largest pressure / gas energy density |
|---|---|---:|---:|
| Present | Present | 500.170157 | 78.70% |
| Present | Removed | 499.994227 | 78.99% |
| Removed | Present | 0.472023 | 97.24% |
| Removed | Removed | 0.472023 | 97.24% |

These are final comoving energies with particle rest energy subtracted, in the dimensionless units of this representative species. The residual population in the last two rows still has a strong preferred direction. The weaker transverse field accounts for most of its motion. In the third row the transverse electric field along the first axis supplied 0.471905 units of work, while the axial field supplied about 0.00000042. In the first row the axial field supplied 499.775 units of work. The endpoint energy change from switching off the late input also reflects changes in collisions, currents and outgoing waves. [Per-axis energies, work and pressures](results.json)

We ran five matched sets of four using the coupled K-matrix correction to the opposite-charge spin-one collision channel. Three sets used 8,192 tracks, 2,048 time steps, the same birth tags and different collision seeds. Two sets shared 16,384 tracks and a fourth seed, at 2,048 and 4,096 steps. Removing just the later axial input changed the final kinetic energy by 0.027–0.077% across the five sets. The ratios obtained by removing just the stored axial field ranged from 1,059.1 to 1,059.8. These ranges describe the runs performed. The runner checks each untreated case against the archived control and independently reconstructs the final energy and pressure from individual tracks. [Simulation driver](run.py) · [Published collision law](../HDBLAST_DRESSED_VECTOR_20261129/live/)

## How much must the earlier source deliver?

The energy budget gives an upper bound that allows for any subsequent elastic redistribution of the same energy. For a particle with comoving momentum of magnitude $q$ and mass normalized to one, write its comoving kinetic energy as $k(a,q)=\sqrt{a^2+q^2}-a$. At fixed momentum, $-1\leq\partial k/\partial a\leq0$. Expansion consumes or preserves comoving kinetic energy. A decrease in radius can add at most the magnitude of that decrease per unit particle weight. Summing births and radius changes, then adding the field and matter energy balances, gives

$$
K_{\rm gas}(T)\le K_{\rm births}+C_a+U_{\rm fields}(t_0)+E_{\rm incoming}.
$$

Here $C_a$ sums the downward changes in radius experienced by particles while present, weighted by their rest masses. Field work cancels between the field and particle budgets. The final field energy and the energy carried away are both nonnegative. The discrete check follows the two changes of radius in each numerical step, including the first partial step for each newly born pair. It reconstructs initial field energies and incident fluxes from the solver inputs. The argument assumes the only energy sources are the ones listed and that collisions conserve energy. [Derivation implemented on the solver grid](energy_ceiling.py) · [Energy ledger in the parent solver](../HDBLAST_AXIAL_CURRENT_20261121/live/solver.cpp)

On the finest grid, with the axial store removed, the principal remaining contributions are 0.490710 units in the initial transverse field, 0.008156 units in later incoming waves across all three directions, and 0.000741 units of kinetic energy at birth. The small allowance for the radius update brings the total ceiling to **0.499608**. The particles actually reached 0.472023. Even perfect transfer of every available unit would fall short of the original 500.170157 by more than a factor of 1,000. The original calculation starts with 613.387531 units in the axial field. Holding the other inputs fixed, any source that aims to reach the same target must provide at least 81.46% of that initial axial energy. Scaling its electric and magnetic components together requires at least **90.26% of their original amplitude**. Losses can raise the requirement. [Energy ceiling for each run](energy_ceiling.json)

The continuous radial history provides a separate check. Its radius increases throughout the interval. Integrating the kinetic energy at birth and all incoming waves on the native radial time grid gives an available total of **0.499636** without the initial axial field. Most of the difference from the discrete ceiling comes from sampling a weak, delayed transverse pulse. A further calculation holds the current fixed to isolate the direct electromagnetic response. Over the whole interval, the later axial wave can change the normalized axial field amplitude by at most **0.03242%** of its initial value in that fixed-current comparison. The live calculations allow the current to change. [Continuous energy ceiling](continuum.json) · [Fixed-current derivation and numerical check](field_bound/)

## Physical interpretation and sources

The 499.67-unit requirement applies to energy stored on the shell. An earlier pulse could supply energy directly or trigger a transfer from another field already present there. For example, in a separate transverse-mode calculation a changing shell coefficient supplied most of the stored field energy before the particles appeared. Determining how much the proposed blast itself emitted requires tracking the source, the intervening space and any energy released by the shell. [Earlier field-storage calculation](../HDBLAST_PREBIRTH_TRANSFER_20261121/)

In this benchmark, the field prepared before particle formation affects the later particle energy far more than the small axial wave still arriving. A source test can specify a disturbance and its energy at emission, evolve the shell and surrounding space together, and check the resulting stored energy at the onset of particle formation against the required value. The present calculation prescribes the shell radius, the birth history and the incoming waveform. Whether the remaining directed particle motion can become a hot, nearly isotropic gas, or whether such a history occurred in our universe, remains open.

Calculations of electron–positron production in strong fields also distinguish the applied pulse from the electric field sustained by the particles afterward. Jiang and colleagues study that distinction in a quantum-kinetic model. Gralla and Mizuno examine how boundary conditions influence the evolution of an electric field in a one-dimensional quantum system. The HDblast shell, its charged-particle birth prescription and the assumed source are specific to this study. [Jiang et al., Physical Review D 108, 076015](https://doi.org/10.1103/PhysRevD.108.076015) · [Gralla and Mizuno, paper and version history](https://arxiv.org/abs/2511.23464)

The source-on/source-off comparison in Maldonado's DMDE research suggested a practical check here. Verify each altered input at the point where the solver consumes it, then test that the control reproduces its predecessor. Here we also check that every treatment receives identical birth tags and proposed encounters. [DMDE source comparison](https://github.com/maldonado-research/dmde-research/blob/34c6347fab1018f9e4bd707c5270270bbabe5ba6/provider/docs/DMDE_v0920_CAUSAL_CLOSURE_CONTRACT.md)

## Reproduce the calculation

With Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler, run the following from this directory in a checkout containing the predecessor studies or the standalone research archive. Choose a new output directory.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B run.py --verify --jobs 2 --output-dir /tmp/hdblast-pulse-memory
~~~

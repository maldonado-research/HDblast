# Can a weaker vector interaction spread the shell’s particle beam into a hot gas?

A higher-dimensional pulse could give particles on an expanding shell a strong push along a single direction. A hot gas in equilibrium pushes equally in all directions in its rest frame. In the earlier HDblast calculation, adding new ways for particles to scatter improved the initial rate at which one frozen particle distribution lost its preferred direction. Here the particles are born, accelerate, scatter and change the fields that drive them. The benchmark follows the specified birth and wave histories through shell time 7.05, by which point the reference fluid has experienced 97.86% of its cumulative absolute electrical work. [Earlier snapshot](../HDBLAST_VECTOR_WIDTH_20261121/) · [Source of the pulse and particle births](../HDBLAST_AXIAL_CURRENT_20261121/)

**The added scattering reduced the final directional pressure imbalance by 27.36% at the same coupling. The gas still retained a strong beam.** In the finest run, 32,768 simulated particles underwent 63,962 collisions. Along their three principal directions the pressures were 10.71%, 10.95% and 78.34% of the gas energy density. An isotropic gas of highly relativistic particles gives approximately 33.33% along each direction. [Pressure histories and energy checks](live/PULSE.json)

![Evolution of pressure in the simulated gas and the narrow range of energies where the spin-one probability check fails](narrow-vector-pulse.png)

## What changed during the pulse?

Both calculations use $M/m=8300$, $w=0.035$ and $g^2=12\pi w$. The control allows a positive and a negative particle to form a short-lived neutral vector and scatter. The extended interaction also lets opposite charges exchange this vector and lets identical charges scatter through its exchange. During each calculation all three components of the electromagnetic field respond to the evolving particle current. The table shows the representative species in the local rest frame of the shell. [Interactions and sampling](live/) · [Independent collision tests](validation/)

| At shell time 7.05 | Resonance alone | With exchange |
|---|---:|---:|
| Mean collisions per particle | 2.13 | 3.90 |
| Largest principal pressure / energy density | 0.9530 | 0.7834 |
| Directional imbalance $Q=(P_{zz}-{\rm tr}P/3)/\rho$ | 0.6190 | 0.4496 |
| Distance to a thermal gas fitted to energy and momentum, using 20 cells | 0.4808 | 0.3631 |

The two particle samples at lower resolutions and the half-step comparison on the finest population give final $Q$ between 0.4484 and 0.4528 with exchange. They give 0.6188 to 0.6191 for the resonance alone. The earlier broad isolated resonance gave $Q=0.4304$ on its own evolved history. Narrowing the resonance and adding exchange improves the weak-coupling control, while both mechanisms leave substantial directional pressure. [Run definitions and field budgets](live/README.md) · [Earlier broad-resonance distribution](../HDBLAST_VECTOR_WIDTH_20261121/)

We also tracked which processes produced the imbalance. In the finest exchange run the electric field added 336.37 units of directional stress and collisions took away 111.55. Birth, expansion and magnetic rotation together contributed about −0.0021. Collisions thus removed **33.16%** of the net directional stress supplied by the other processes over this interval. The resonance alone removed **8.17%** on its own trajectory. This is a ledger of comoving stress, which differs from heat, energy, or a probability. Rerunning both trajectories with the ledger turned on reproduced their particle momenta and collision records exactly. [Stress budget by physical process](live/PRESSURE_BUDGET.json)

## Could several beams together look thermal?

Three equally populated species with beams along perpendicular axes can hide directionality in their combined average pressure. We copied the final representative population onto the three prescribed axes and counted particles and energy in cones around them. For any single moving classical thermal gas, a set of those cones must differ from the simulated gas by at least **9.02 percentage points in particle count** or **19.80 points when weighted by energy** on the finest exchange run. Within the most energetic tenth, the angular count gap was at least **40.28 points**. That tenth held 37.54% of the species’ energy and supplied 51.43% of its final signed $Q$. The cone test permits arbitrary temperature, bulk speed and axis rolls. These bounds describe the sampled particle directions. Another species mixture or initial distribution requires its own calculation. [Angular measurements](analysis/ANGULAR.json) · [Cone bound and derivation](../HDBLAST_AXIAL_CURRENT_20261121/triad/)

## Where does the quantum approximation fail?

The earlier zero-angular-momentum check passed for every possible pair in one late snapshot. Opposite charges can also scatter in a spin-one channel. Testing all four incoming spin combinations together gives a largest real amplitude of **0.513905**, above the allowed **0.5**, just below the resonance. A separate calculation using one explicitly constructed spin state gives 0.51390524 for its real amplitude at the peak. At the peak, the complex amplitude must change by at least 1.94% of its magnitude to reach the probability disk. For pair energies up to 71.8311 times the mediator rest energy, an analytic bound covers the real-part check in all angular momenta for identical charges and in all opposite-charge angular momenta except one. The highest actual event energy in the finest exchange run is 59.4034 in those units. These are checks on the proposed elastic amplitude. [Spin matrices and uniform bound](spin/) · [Independent spin-state derivation](theory/)

In the finest exchange run, **2,155 of 63,962** encounters were opposite-charge events in the failing band, $0.978517<\sqrt{s}/M<0.986503$ in natural units. They supplied 0.96% of the signed cumulative shear impulse from collisions, or 1.21% when each impulse is counted by absolute magnitude. A new run that suppressed *all* opposite-charge collisions within that band gave final $Q=0.4492$. Across five paired collision seeds at the coarsest resolution, the mean change from suppressing the band was −0.00083 with standard error 0.00240. This measures sensitivity to a deliberate removal of collisions. A physical correction can also affect other angles and energies. [Event sums](analysis/ANGULAR.json) · [Paired sensitivity runs](live/SENSITIVITY.json)

Two explicit corrections conserve probability in the affected four-state spin-one sector, including at resonance. At the energy of the largest real-part failure, they reduce the opposite-charge angular transport cross section by **0.033%** and **1.394%** relative to the original interaction. One increases it by **1.462%** on the upper shoulder. Two methods reproduced all 44 changes in total or angular transport cross section across eleven selected energies. These results concern individual pair energies. The pulse used the original interaction and the separately identified removal control. Evolving the particles with a corrected scattering law is a test that remains open. [Two elastic corrections](repair/) · [Independent angular-momentum calculation](repair/ORTHOGONAL.json)

## Physical scope

The shell radius, particle formation history and incident waves are prescribed. The particles, their collisions and the local fields evolve together, within a spatially homogeneous classical kinetic model of one representative species. The extra scattering spreads some of the momentum supplied by this specific pulse. Demonstrating a hot early universe would require, among other things, a physically consistent interaction through the evolution, a self-consistent source and an observable distinguishing this mechanism from other origins. [Literature and related research](SOURCES.md)

## Reproduce

The numerical replay uses Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler. From this directory in a checkout containing the predecessor studies or in the stand-alone research archive, run the following command. Choose a new or empty output directory. The runner authenticates its predecessor inputs, regenerates the numerical records and compares them with the published references. Matplotlib is optional for redrawing the figure.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B study.py --verify --jobs 2 --output-dir /tmp/hdblast-vector-pulse-results
python -I -B figure.py --output narrow-vector-pulse.png
~~~

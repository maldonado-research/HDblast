# Where did the shell get its energy before the particles formed?

The last HDblast study identified an energy requirement. To account for the motion of the newly formed charged particles in one simulated history, the shell needed at least 499.67 units of energy stored in its axial electromagnetic field when the particles began to appear. Here we follow the energy from the initial incoming wave to that first particle formation. We then change the strength of the source in the extra dimension and let the bulk, the shell, its matter fields and its radius evolve again. [Previous energy requirement](../HDBLAST_PULSE_MEMORY_20261201/) · [Research archive](https://doi.org/10.5281/zenodo.24740500)

**The early wave seeded a local energy transfer.** In the benchmark, the incoming wave first supplied energy to a scalar field on the shell. As the shell expanded, the scalar field spent much of the interval at negative pressure. Its total energy in the growing volume increased. A later change in its coupling transferred most of that energy into an electric field just before charged particles appeared. The calculation tracks both sides of that transfer. An earlier study had already measured the net transfer into the axial field. The present study traces the work on the scalar, tests which waveforms could prepare the field in time, and measures what changes when the outer source itself is varied. [Earlier flux and scalar-work table, mode 2](../HDBLAST_PREBIRTH_TRANSFER_20261121/geometry/) · [Axial energy ledger and controls](origin/) · [Live source comparisons](launch/)

![Total energy in the scalar and electromagnetic fields on the expanding shell, with a close-up of the scalar losing energy as the electric field grows. The dashed line shows cumulative work on all tracked shell matter due to its pressure.](prebirth-energy.png)

## Energy measured on the shell

Consider the same patch of the shell as it expands. Its proper volume per unit solid angle is $V=a^3$. A field with local density $\rho$ contributes $V\rho$ to the energy of this patch. The following figures use this convention. Initial energies of the scalar, axial field and neutral oscillator are zero. The shell and the gravitational background are already present. [Proper-volume calculation](wall_budget.py) · [Stages and checks](wall_budget.json)

| Energy in the patch, in model units | After the scalar reaches its first potential plateau | Immediately before the first charged particles appear |
|---|---:|---:|
| Scalar field | 0.9263 | 11.5312 |
| Axial electromagnetic field | 0.0009 | 59.5424 |
| Gross inward energy crossing the shell since launch | 0.9761 | 0.9762 |
| Gross outward energy crossing the shell since launch | 0.0475 | 1.1853 |
| Net pressure work on all tracked matter since launch | −0.0014 | 71.2849 |

The scalar gained 72.0485 units from pressure work over the full interval and transferred a net 60.5151 units to the axial field. Its final energy is 11.5312 after a small transfer to a neutral oscillator. For all tracked matter together, the total at particle formation is $71.2849 + 0.9762 - 1.1853 \simeq 71.0757$. Thus the wave delivered energy early even though the time-integrated flux at the shell was outward by particle formation. Pressure work in an expanding volume measures energy exchange through the local conservation equation. Inferring the blast's emitted energy requires measuring the wave at the outer source in its own frame.

The shell matter obeys $d(V\rho)=dE_{\rm in}-dE_{\rm out}-p\,dV$. For the driver scalar, $p_\phi=\dot\phi^2-\rho_\phi$. The contribution $-p_\phi\,dV$ is positive during expansion at negative pressure. Integrating directly from the sampled scalar velocity, energy density and radius gives +72.2826 from those portions of the trajectory. All other pressure and expansion signs together contribute −0.2341. Reconstructing scalar pressure work independently differs from the native cumulative integral by less than $10^{-7}$ model units over the interval. The field coupling is modeled as $-K(\phi)F^2/4$. A change in $K$ supplies electromagnetic power $\dot K(B^2-X^2)/2$ per unit proper volume, with the opposite term in the scalar budget. The same exchange follows from scalar-dependent Maxwell theory. Inflationary quantum pair-production calculations provide an independent check on the sign. Their particle-production assumptions differ from the shell model. [Numerical ledger](wall_budget.json) · [Sobol et al., Physical Review D 98, 063534](https://doi.org/10.1103/PhysRevD.98.063534)

Marino and Mengoni also evolve a coupled scalar and electromagnetic field in an inflationary model. Their treatment of the charged current is restricted to inflation. Here the energy budget extends only to the first modeled charged births. Maldonado’s AntiMatter study supplied a methodological comparison by asking how much of the energy transferred over time can actually be present in a field at a later instant. That distinction motivates recording transfers in both directions here. [Marino and Mengoni, 2026 preprint](https://arxiv.org/abs/2610.36228) · [AntiMatter energy-budget study](https://doi.org/10.5281/zenodo.22400470)

The earlier kinetic study used $a^4\rho$ for the electromagnetic energy. To compare at a single time, multiply the proper-volume energy by the radius at that time. The native benchmark's $59.5424$ units at radius $10.3017$ are the same field as its $613.3875$ units in the earlier convention. Integrated transfers during expansion must be weighted at the time they occur. A ratio between these storage figures and the proper energy emitted at the outer boundary would mix different conventions and observers. [Axial transfers in the earlier convention](origin/results.json)

## How sensitive is the result to the original wave?

The following comparison changes the amplitude of the same prescribed outer waveform by 0.1%. Both runs start from the same initial state and use the same scalar potential, coupling and particle-formation law. We record the last step with no charged particles immediately before the first positive step in each run. The table uses the finest radial mesh tested. [Source implementation, event brackets and mesh comparisons](launch/)

| At each run's own first charged births | Original amplitude | Amplitude raised by 0.1% |
|---|---:|---:|
| Shell time | 6.250 | 9.963 |
| Shell radius | 10.292 | 32.589 |
| Axial energy in the growing patch, $a^3\rho$ | 59.73 | 376.91 |
| Local axial energy density, $\rho$ | 0.05478 | 0.01089 |
| Axial energy in the earlier kinetic convention, $a^4\rho$ | 614.76 | 12,283.16 |

**The larger pulse produced a later, larger shell with about one fifth of the original local field energy density at particle formation.** Its total field energy in the growing patch was 6.31 times larger. The outcome depends on when particles begin forming and how much volume the field then fills. At the original fixed comparison time of 6.251625, the stronger-source run had only 11.24 units of $a^4\rho$ and had yet to form charged particles. Comparing at that common time answers a different question from comparing at each onset. Neither quantity alone gives the particles' eventual temperature.

The sampled outcomes also depend nonmonotonically on amplitude. With an increase of 0.05%, the scalar fell short of the two-body threshold before the calculation reached its prescribed radius limit of 120. With a 0.1% increase it crossed the threshold. The three spatial resolutions agree on the large delay and the decrease in local density for the 0.1% case. Their onset times for that case range from 9.72 to 9.96. A source that follows a different waveform or a scalar with a different potential could give different outcomes. The samples do not establish the width or uniqueness of a viable range. [All tested outcomes and stopping conditions](launch/results.json)

## How early must the wave arrive?

A complementary calculation holds the recorded radius and field coefficient fixed. It asks an idealized question. If any signed waveform could be delivered at the shell, with the *entire* original gross inward energy budget of 1.95224 units in the $a^4\rho$ convention, how late could it begin arriving and still store the required 499.67 units at time 6.25163? Linear optimization over waveforms gives a latest start near **5.162**. A separate analytic inequality rules out every start from **5.303** onward on the interpolated history. These are bounds on the signal arriving at the shell. The surrounding space may return earlier reflected waves to the shell, and changing a real source can also change the shell history, as the live runs demonstrate. [Equations, attainable ideal waveform and independent timing bound](reach/)

The form in which the field stores energy also matters. Immediately before the coupling drops, the shell has 11.1409 units of axial energy in the $a^4\rho$ convention. Given that amount and the subsequent recorded radius, coupling and incoming wave, at least 3.39% needs to be in the electric component to reach 499.67 units by first birth. The actual fraction is 4.18%. Holding the coupling fixed from that instant leaves only 11.14 units at first birth in the fixed-history test. A separate fully coupled run that keeps the final coupling high also forms particles with about 11.14 units of storage. The benchmark depends on its substantial drop in $K$, from 3400.04 to 2.54. [Field-composition bound](origin/) · [Live comparison](launch/)

## What this establishes

These results give a proposed source three quantitative tests in this model. Its wave must arrive early enough to participate in the energy transfer, the prepared field must have a suitable electric component, and the shell must still reach particle formation at adequate density. The calculation assumes a pre-existing shell, a prescribed outer waveform, a particular scalar potential and field coupling, and a particular law for producing particles. The full particle collision simulation from the preceding study has only been evaluated on its original background. Evolving that distribution on the changed background and deriving an independently testable astronomical signal remain open. [Previous particle simulations](../HDBLAST_DRESSED_VECTOR_20261129/)

## Reproduce

From this directory in the repository or in the standalone research archive, use Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and a C++17 compiler. Choose a new or empty output directory. The replay verifies the predecessor inputs, rebuilds the prebirth history and the launch comparisons, and checks the numerical records against their stored values. The optional figure uses Matplotlib.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B study.py --verify --jobs 2 --output-dir /tmp/hdblast-energy-origin
python -I -B origin/extract.py --output /tmp/hdblast-prebirth.npz
python -I -B figure.py /tmp/hdblast-prebirth.npz --output /tmp/hdblast-prebirth-energy.png
~~~

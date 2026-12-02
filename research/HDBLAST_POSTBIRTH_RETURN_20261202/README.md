# Can radiation that returns through the extra dimension energize the shell?

The previous study found that increasing the amplitude of a source wave by 0.1% produced faster particles on a larger, more dilute shell. Here we let the particles change the electric field they radiate, propagate that change through the surrounding five-dimensional region, and feed the returning wave back into the particles. **Radiation comes back, but the local particle kinetic energy density on the stronger-launch shell still reaches only 13.23% of the original launch’s endpoint value.** This comparison covers two source strengths, three radial resolutions and the same elapsed shell time after charged particles first form. [Previous fixed-inflow study](../HDBLAST_POSTBIRTH_LAUNCH_20261202/) · [Zenodo edition](https://doi.org/10.5281/zenodo.24758091)

![On both finest-grid geometries a smooth wave approaches the small upper limit on returning field amplitude. In the original launch, accounting for both a change in shell matter and a change in the surrounding bulk mass leaves a 2.12% discrepancy in the prescribed squared expansion rate.](radiation-and-gravity.png)

## Where the returning wave comes from

The **incoming pulse** in HDblast is a prescribed wave emitted at an outer surface in the model's extra dimension. It interacts with fields on a pre-existing expanding shell that represents our three-dimensional space. Charged particles formed on that shell can radiate back into the surrounding space. Some of their radiation scatters back from the curved geometry before it leaves the simulation. The outer surface transmits an outgoing perturbation and keeps the original external source fixed. A reflecting exterior or a different source could supply another incoming signal.

The earlier return calculation tested a different elastic interaction on the original launch. This study compares the two launch strengths using the corrected K-matrix interaction, derives a tighter limit on return for each geometry, and measures how closely replacing the charged fluid with particles preserves the scalar gravitational constraint. We retain the original times of the two small transverse emissions. The shell radius, the neutral fields and the particle formation schedule come from the corresponding fluid solution. [Earlier curved-region return calculation](../HDBLAST_AXIAL_CURRENT_20261121/return/) · [Corrected scattering model](../HDBLAST_DRESSED_VECTOR_20261129/)

## How much comes back?

On the finest stronger-launch geometry the returning electric characteristic for each of the three modeled field modes can reach at most **0.083153%** of the peak change in its wall electric field. A smooth test pulse reached **0.08154%**. On the original geometry the corresponding figures were **0.085152%** and **0.08018%**. These ratios measure wave **amplitude** over the finite interval. They do not convert directly to particle energy, because incident and returning wave amplitudes can add or cancel. The simulations agree with an independently propagated test signal and a closed-form test in a static region. [Propagation and characteristic bounds](bulk/) · [Static test](validation/)

| Finest particle runs with return | Original launch | 0.1% stronger launch |
|---|---:|---:|
| Simulated age since each first formation | 0.798375 | 0.798375 |
| Final local kinetic energy density | 0.01901751 | 0.00251556 |
| Relative density change from holding the incoming wave fixed | −0.00260% | −0.0000140% |
| Largest principal pressure divided by gas rest-frame energy density | 78.70% | 99.87% |

Each of 12 paired cases used the same births and candidate collision sequence with and without the returning wave. We closed the loop between particle current and returning field in each case. The largest absolute relative change in endpoint kinetic energy density was below **0.011%**. The small changes in the original run took both signs across seeds. For all 12 cases interference reduced the total incoming fluence over the interval. The returning perturbation itself has positive wave energy. [Paired runs, interference, controls and refinements](particles/)

## What would it take to overcome dilution?

Even with return, **0.003353** is a conservative upper limit on the stronger launch’s particle kinetic energy density at any time in this interval on its finest prescribed history. The original particles reach **0.019018** at the endpoint. That gap survives all three radial resolutions and arbitrary energy-conserving elastic redistributions respecting the specified charge and particle production. The bound combines energy conservation, the finite current the particles can carry, propagation through the extra dimension and the energy leaving the shell. Including bulk return raises the finest upper limit by about **0.19%**. [Energy bound with returning radiation](budget/)

A different exterior could send an additional wave. To reach the earlier original-launch endpoint density on the finest stronger-launch history, that extra drive would need at least **51,672** units of integrated incoming wave energy in the comoving normalization at the shell. This equals **4.20 times** the electromagnetic energy stored there at first particle formation. The bound allows favorable timing, interference, and the local region's response to the new drive. It is a necessary condition. Wave energy counted at the shell can cross it more than once, and relating it to energy emitted at a distant source requires a propagation model. [Inverse energy calculation](threshold/)

## Can the shell keep expanding on the original trajectory?

The returned wave and the effect of matter on gravity are separate physical questions. A small returned amplitude still allows a changed particle distribution to enter Einstein's equations through its energy and pressure. We kept the radius fixed and calculated both sides of the scalar Friedmann constraint. We matched the initial radius and expansion rate, replaced the charged-fluid energy by the measured gas and fields, and evolved the associated bulk mass using both its normal pressure and its signed inward flux.

For the **original launch** on the finest grid, the changed shell matter adds **8.84%** of the prescribed endpoint $H^2$ to the right-hand side. The bulk mass term offsets **6.71%**. The remaining **+2.12%** is a mismatch with the assumed squared expansion rate. A second calculation using the measured particle pressure reproduces the mismatch. On the stronger launch the residual is much smaller and its sign depends on how the initial mass is matched. These checks identify a term that a fully coupled solution must account for. The calculation does not predict a measured change in the radius of the universe. [Mass and pressure equations, controls and results](gravity/)

The distinction between local dissipation and delayed waves also appears in work on cosmological branes. Earlier graviton calculations show how normal pressure and flux both contribute to a brane's gravitational mass term. A 2026 study of self-gravitating electromagnetic waves gives analytic solutions on a different brane geometry that could test a future coupled solver. Their equations and boundary prescriptions give useful comparisons without fixing the numerical return rate here. Maldonado's earlier DMDE study also uses matched clocks and source controls to isolate the effect of a changed amplitude. [Remazeilles](https://doi.org/10.1103/PhysRevD.79.043523) · [Langlois and Sorbo](https://doi.org/10.1103/PhysRevD.68.084006) · [Danielsson, Panizo and Van Hemelryck](https://arxiv.org/abs/2606.16547) · [DMDE](https://doi.org/10.5281/zenodo.22399940)

## Reproduction and scope

The six geometries use the original or 0.1% stronger launch on the native, doubled or quadrupled radial grid. Each of the 12 matched kinetic pairs follows 8,192 or 16,384 representative tracks on 2,048 or 4,096 particle time steps. The checks cover changes in radial resolution, sample, time step and collision seed. The radial timing, bounds and results use one finite interval and a specified transmitting boundary. The next coupled calculation needs to evolve the shell radius and near-shell mass together with the measured particle and electromagnetic stresses. Connecting this source mechanism to an observation of the universe remains open.

From this directory with a C++17 compiler, Python, NumPy 2.3.5, SciPy 1.17.0 and mpmath 1.3.0, choose an empty output location and run

```sh
python -I -B study.py --verify --jobs 2 --output-dir /tmp/hdblast-postbirth-return-replay
```

This checks the inherited inputs and regenerates six numerical records. The figure can be regenerated from those records with Matplotlib. [Replay](study.py) · [Inherited input hashes](parent-inputs.sha256) · [Figure](figure.py)

# What reaches a moving shell when the source stays on its own clock?

HDblast models our three-dimensional space as an expanding shell in a five-dimensional region. The previous study let the shell respond to its particles and supplied the wave measured in an earlier calculation. Here we calculate the wave’s trip from the emitter while the shell, the surrounding geometry and the particle currents respond to one another. **The stronger launch still ends with 13.28% of the original launch’s particle kinetic energy per unit volume. The radiation arriving after particles form has a different origin in the two launches.** [Previous responsive-shell study](../HDBLAST_RESPONSIVE_EXPANSION_20261202/) · [Zenodo edition](https://doi.org/10.5281/zenodo.24761858)

![In the original launch the incoming field during the late pulse follows the signal from the outer source. In the stronger launch, the incoming field over most of the interval follows radiation previously emitted by the shell. The panels use different time and amplitude scales.](moving-source.png)

## Two launches, two arrival histories

The emitter stays **0.002 model length units from the shell**, measured along the radial direction in the shell’s local coordinates. Its areal radius and the rate of its clock evolve. For each launch we keep the registered source amplitude and pulse shape as functions of that clock. We restore the electromagnetic fields already present throughout the radial region when particles start to form. All comparisons end 0.798375 units of shell time after each launch’s own first formation. [Boundary conditions and radial solver](bulk/)

- **Original launch.** A short transverse pulse from the emitter was still ahead at first formation. Its direct signal reached the shell between ages **0.01713 and 0.02314**. Tracing light rays independently gives **99.84%** for the ratio of received to emitted energy in the direct pulse. This compares the energy crossing the two surfaces. The fraction the particles absorb is a separate quantity. [Ray propagation and clock checks](frame/)
- **0.1% stronger launch.** Particles formed later, after the emitter had finished sending all its pulses. Yet the shell still received radiation. When we replayed just the radiation leaving the shell since formation, scattering in the surrounding region returned a signal whose **time-integrated squared amplitude was 98.99% of that of the full incoming signal**. On the same measure the initial fields alone gave 0.50%, with the remaining 0.50% coming from interference between the fields. The outer source supplied zero new energy during this interval. Energy stored before first formation remains important. [Independent wave decomposition](origin/)

## What changed when the outer geometry responded?

We tested 14 combinations of launch strength, radial resolution, time steps, particle sampling and collision seed. Each received three treatments. We used the previously measured inflow, propagated the wave on the earlier geometry, and propagated it on the responsive geometry. The sources and collision rules were matched between treatments. The finest runs gave the following values.

| Quantity | Original launch | 0.1% stronger launch |
|---|---:|---:|
| Local incoming wave intensity integrated over time | $7.04707\times10^{-7}$ | $2.27917\times10^{-9}$ |
| Final particle kinetic energy per local volume | 0.01894467 | 0.00251561 |
| Change in final kinetic density from using the earlier prescribed inflow | −0.00202% | −0.0000132% |
| Final shell radius | 12.75204 | 39.94932 |

On the finest original run, changing the *radial geometry alone*, while propagating the wave in both cases, changed the incident fluence by +0.000074%. This tiny paired difference is smaller than the absolute error of the independent wave reconstruction. The stronger shell still held about 4.08 times as much total particle kinetic energy, spread over 30.75 times the volume. [Matched simulations and numerical uncertainties](coupled/)

The striking change was in the gravitational energy accounting. We calculated the change in the five-dimensional mass parameter at the emitting surface from the shape and motion of the geometry. We calculated the same change independently from radiation flux and pressure work over time. On the old geometry with the new original-launch particle radiation, the two methods gave **244.67** and **168.31**. The maximum discrepancy was **45.36%** of the cumulative absolute mass transfer. With responsive geometry they gave **168.32857** and **168.32856**, and the maximum discrepancy fell below **one part in ten million** of that transfer on both launches. The denominator here is the mass transferred during the modeled interval. [Mass balance and independent kinematic tests](frame/)

## What if the stronger shell receives an extra pulse at the right time?

We also gave the stronger shell an additional transverse pulse after formation, holding its initial fields, matter inventory and expansion fixed. We calibrated the pulse to the same emitted proper energy as the original launch’s late transverse pulse. We tried an early emission, when particles were first forming, and a late one, near peak particle kinetic density. In the finest positive-polarity runs, the incoming wave intensity integrated over time rose **10.68-fold** with the early pulse and **6.73-fold** with the late pulse, relative to the faint source-off signal. The final particle kinetic energy per unit volume increased by only **0.0000118%** and **0.00000198%**, respectively. The experiment included 12 added-pulse runs covering time resolution, particle sampling and reversed polarity. The original shell’s final density was still about 7.5 times higher. This experiment asks whether a fresh pulse can make up the gap after the starting state has been set. Changing the source before formation could also alter that starting state. [Pulse calibration, controls and measurements](timing/)

## A limit that includes radiation on both sides of the shell

Radiation that returns to the shell has already left it once. Adding the energies of the shell and both adjoining radial regions cancels that exchange exactly. With the stronger emitter already off, the energy available to the charged gas can then be bounded from the fields stored at formation, the finite neutral inventory, and the maximum work the evolving radial geometry can do. On the finest stronger trajectory, the gas’s local kinetic energy density stays **below 0.012092** throughout the interval, even if its incoming radiation is unknown. The original launch reached **0.018945**. Even if the source could send radiation with any timing, permitting that density anywhere on the recorded stronger geometry would require at least **274,000 times** the emitted energy of the original small late pulse. Changing the geometry requires reevaluating this limit. A complementary bound that uses the calculated incoming wave gives the tighter **0.008055** and applies across noncontracting shell histories with the same initial state and incident energy budget. [Combined energy inequality](origin/) · [Incident-wave bound and assumptions](coupled/)

These results concern three electromagnetic components on a homogeneous shell and the angularly averaged radial gravity they source. The local emitter was prescribed, the initial neutral population was supplied by the earlier model, and the particles’ kinetic energy has yet to be connected to an equilibrium temperature. How the shell’s stored fields transfer energy to enough particle species to achieve thermal equilibrium remains open. Extending the radial region beyond the emitter used here would also test how sensitive the results are to the chosen source distance. An observational test still requires a physical scale and an independent cosmological prediction. [Source specification and related work](literature.md)

## Reproduce

From this directory in the repository or extracted archive, use Python 3.12 with a C++17 compiler (tested with GNU g++ 14.2). Use a new or empty output directory. The first two commands verify all 41 inherited inputs, rerun the launches and compare the five numerical records. The optional last two commands plot the stored wave measurements.

```sh
python -m pip install numpy==2.3.5 scipy==1.17.0 mpmath==1.3.0
python -I -B study.py --verify --jobs 2 --output-dir /tmp/hdblast-moving-source
python -m pip install matplotlib==3.10.8
python -B figure.py
```

[Reproduction script](study.py) · [Pinned scientific inputs](parent-inputs.sha256) · [Figure source](figure.py)

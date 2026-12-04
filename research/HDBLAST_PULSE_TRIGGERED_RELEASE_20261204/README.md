# Can a pulse unlock the energy stored in the HDblast shell?

A finite source can trigger a radiation-dominated interval in an explicit extension of the radius-120 shell model. Its oscillator emits a wave, the wave moves a new scalar field across a barrier, and energy from the descending potential enters a massless fluid. The old HDblast emitter's remaining energy falls short of this trigger. Applying the new interaction back at the original launch also changes the history of the new field. Those two results limit what the late calculation establishes about a higher-dimensional origin of the hot Big Bang. [Previous causal and energy bounds](../HDBLAST_BULK_CAUSAL_REACH_20261204/) · [Version archive](https://doi.org/10.5281/zenodo.24840988)

## What happened in the late-source experiment?

We used the two expanding preparations from the earlier emitter study, each at two radial resolutions. Their stored potential energy density is 0.111 in model units. The new field starts at rest in a shallow, metastable minimum holding precisely that energy. A symmetric pair of nearby emitters starts with finite energy and evolves in response to the electromagnetic field. This source occupies the angular sphere from the outset. [Parent endpoints](../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json) · [Energy and field definitions](transition/)

| Test | Result |
|---|---|
| Give each new emitter 0.0006 energy per unit solid angle | Both preparations cross the barrier on both resolutions. On the finest center preparation, newly produced radiation becomes half the wall energy at radius **289.17**, then stays in the majority through more than one e-fold of expansion. One e-fold multiplies the radius by about 2.72. [Source, energy ledger and controls](emitter/) |
| Halve the initial source energy, preserving its frequency and the scalar coupling | The center preparation stays trapped through the run. The positive half-angle preparation still crosses on both grids. Its different inherited electromagnetic field enters the force on the scalar. [Matched trials](emitter/results.json) |
| Give signals finite travel time to the shell and back | At the parent collar depth the crossing time changes from 0.547 to 0.550, and the first radiation-majority time from 1.827 to 1.835. The effective waveguide tracks the field energy in flight. [Finite-flight test](emitter/delay.md) |
| Apply a prescribed wave as a control | Both an axion-type coupling to $\boldsymbol E\cdot\boldsymbol B$ and a field-dependent electromagnetic kinetic term can trigger release with the chosen parameters. Reversing the incoming pulse while keeping the inherited fields fixed changes the pseudoscalar outcome. With no coupling the field remains at rest. With no dissipation it can cross without making the new radiation fluid. [Comparison and local amplitude tests](transition/) |
| Continue with the energy actually remaining in the **original** emitter | In a single-pass reference with no replenishment, even giving the scalar all the inherited electromagnetic sheet energy as well leaves the pseudoscalar barrier at least **9.29 times too costly** across the four starts. A source capable of producing the successful prescribed pulse must draw on a new or previously unspent reservoir. [Original source budget](source/) · [Shape-independent energy bounds](gate/) |

![The field reaches the barrier for the full center source; the half-energy center source turns back. In the full run radiation becomes the majority and stays there for over one e-fold.](plots/triggered-release.png)

## Could the new field have stayed dormant until radius 120?

We first replayed the actual incoming wave and shell geometry from the original launch at radius 2 while evolving the new field and the local electromagnetic sheet. We then added the new field to the original C++ simulation and allowed the finite five-dimensional collar, emitted and reflected waves, original scalar and shell geometry to respond together. **Both benchmark fields crossed their barriers at radii still very close to 2** on both grids. The four preparation/operator combinations first crossed between 0.00216 and 0.00236 model time units after the original launch. The disabled controls stayed dormant. These early times use the launch clock; the late calculation starts its clock anew at radius 120. [Fully coupled early test](native/) · [Replay on recorded geometry and regeneration of the wave histories](early/)

The early completion uses the original potential plus $U(q)-U(0)$, so introducing the field at rest leaves the initial energy unchanged. This potential stays nonnegative through the first crossings in the tested histories. The native test stops there. If extrapolated farther while the old field still lies below its plateau, the same additive formula can reach negative potential. The early test therefore establishes the timing problem, and the late runs establish what a prepared reservoir can do. A physical history connecting them still needs to be supplied.

There is a more general obstruction to a permanently resting field. Two earlier recorded electric and magnetic field configurations produce linearly independent combinations of the gauge-kinetic and axionic forces. Smooth couplings depending only on the new field cannot cancel both forces at its false minimum unless both coupling derivatives vanish there. With the potential slope also zero, a field exactly at rest then stays there under any later classical pulse, by uniqueness of the homogeneous equations. A nonzero seed or another degree of freedom that changes the coupling can alter this conclusion. [Derivation and four-history check](precursor/)

## How much confidence should we place in the radiation result?

The intervention introduces a barrier, a coupling, a freshly energized source, and a radiation-transfer coefficient. They are hypotheses to test. The old scalar's residual motion and neutral dust are retained, the Friedmann constraint and bulk mass exchange remain live, and the new field debits its energy as radiation is produced. The close oscillator is described by a radial boundary model; the gravitating process that prepares this angularly extended source has yet to be derived. The radiation has pressure equal to one third of its energy density. Establishing a temperature requires a particle spectrum and collision rates.

A second numerical formulation used the logarithm of radius as its clock and a separately derived gravity equation. It reproduced the crossings and the finite-source energy accounts. A small change in the starting field produces a small change in the time of first radiation majority in the homogeneous test. Some long-wavelength test modes nevertheless show transient growth by roughly **300,000** during the descent. Whether that growth fragments the shell requires coupled spatial evolution. A quantum calculation of the false-well action also depends on a physical normalization that the parent model has yet to determine. The strength of the assumed pseudoscalar interaction needs an independent physical calibration. [Independent dynamics](independent/) · [Perturbations, vacuum lifetime and coupling strength](perturbations/) · [Primary literature and related projects](literature.md)

The next physical question is which additional field or cosmological condition could prepare a long-lived metastable state, keep it available through the original launch, and allow a later pulse to release it. A candidate must account for the source energy and survive the early-time test as well as the late one. An observational prediction distinguishing HDblast from standard cosmology remains open.

## Reproduce the study

From this directory, with a C++17 compiler and the Python and numerical library versions specified in the workflow, run the command below with a new or empty output directory. The runner authenticates the two inherited endpoint records, three C++ headers and a numerical lookup table. The native calculation compiles the parent solver with the new interaction and reruns the original launch. The early-wave fixture has its own digest and regeneration recipe. It is derived from the previously published five-dimensional simulation. The archived outputs include the numerical records, derivations and figure.

~~~sh
python -I -B study.py --verify --output-dir /tmp/hdblast-pulse-trigger
~~~

[Master runner](study.py) · [Input digests](parent-inputs.sha256) · [GitHub Actions workflow](../../.github/workflows/pulse-triggered-release.yml)

# Independent clock and gravitational energy check

We recalculated the two pulse-driven mechanisms with phase-reversed and zero-drive controls on the finest center state. The independent calculation uses logarithmic radius $N=\ln(a/a_0)$ as its clock and LSODA for the numerical evolution. Its evolving matter variables are $q/F$, $e^{3N}\dot q$, $e^{4N}R$, $e^{2N}B$ and $e^{2N}kX$, with $d\tau/dN=1/H$. The primary trajectory uses shell proper time, the physical fields and DOP853. [Primary model](../transition/model.py) · [Independent equations](logclock.py)

The Friedmann constraint can be evolved through the combination $G=H^2+a^{-2}+B^2$. With total non-tension energy and pressure $e,p$, $u=\mu/a^4$, and $Z=2I-X$ for incoming amplitude $I$, its exact derivative is

$$
\frac{dG}{dN}=-4u-6(1+e)(e+p)-2[1-(aH)^{-2}]B^2
-2[X-B/(aH)]^2-2Z^2.
$$

This follows by eliminating the energy flux $J=XZ$ between the shell continuity and mass equations and using Faraday's law. We evolve $G-V_0(2+V_0)$ to protect the initially small departure from a vacuum-driven background. We reconstruct $H^2$ from $G$, independently integrate the signed bulk mass in comoving units as a check, and evaluate the Friedmann mass density using $(e-V_0)(2+e+V_0)$. The potential is evaluated in two algebraically equivalent forms to resolve both $U$ near the true vacuum and $U-V_0$ near the false vacuum. [Signed-square identity in the preceding study](../../HDBLAST_BULK_CAUSAL_REACH_20261204/flux/README.md)

| Case on the eightfold center endpoint | Saddle at proper time | New radiation first reaches half of shell energy | E-folds in radiation majority measured through proper time 12 |
|---|---:|---:|---:|
| Pseudoscalar coupling, incident pulse | 0.47063 | 1.82742 | 1.12276 |
| Gauge kinetic coupling, incident pulse | 0.49314 | 1.88653 | 1.12730 |
| Pseudoscalar coupling, reversed incident pulse | No crossing | No crossing | 0 |
| Gauge kinetic coupling, reversed incident pulse | 0.49261 | 1.88289 | 1.12746 |
| Either coupling, zero incident pulse | No crossing | No crossing | 0 |

The solvers independently locate the first saddle passage and radiation-majority events and compare the field, radiation fraction, mass and expansion along 401 samples of each trajectory. The damping coefficient supplies the assumed transfer into isotropic relativistic excitations. The numerical agreement tests that transfer model and its energy bookkeeping. Establishing thermal equilibrium and deriving the coupling from an underlying physical theory remain open. [Numerical checks](check.py) · [Machine-readable results](results.json)

Reversing the pulse while preserving its fluence distinguishes these two example couplings on the same inherited magnetic and electric background. The gauge-kinetic force depends on $X^2-B^2$, while the pseudoscalar force depends on $BX$. Simultaneous reversal of the incident signal and all electromagnetic field amplitudes would preserve both forces.

## Where the finite source’s energy goes before activation

For the adjacent, freely evolving current sheet with initial energy 0.0006 per mirror copy, the second solver evolves oscillator coordinates $e^{N/2}x_s$ and $e^{-N/2}u_s$ together with the wall. The two-copy initial energy is 0.0012 per unit solid angle. At the first saddle passage, $\tau=0.54654$, the balance is as follows. [Finite-source construction](../emitter/) · [Independent audit](emitter.py)

| Quantity through first saddle passage | Two-copy energy per unit solid angle |
|---|---:|
| Source energy still stored | 0.000158826 |
| Outgoing energy escaping the far side of the source | 0.000862574 |
| Net energy added to the shell by the waves | 0.000126253 |
| Work done by expansion on the source | −0.000052347 |

Remaining source energy plus escaped and deposited energy equals initial source energy plus the signed expansion work. This audit measures what the finite source supplied by the crossing. Later release and conversion of potential energy occur within the wall. The finite-source calculation treats propagation between the adjacent source and receiver in the zero-flight-time limit.

# Can a gravitating source put the HDblast shell at rest and start a new expansion?

**One source can bring an expanding shell to the intended radius at rest. From there the shell contracts.** In this model the matter that stores and releases the energy gravitates. Its equations give a negative radial acceleration throughout charging and emission for every regular trajectory with nonnegative initial bulk mass. This excludes a bounce powered by this particular source. The question of whether another higher-dimensional mechanism could produce a hot expanding universe remains open. [Acceleration proof](constraints/turning.md) · [Numerical solutions](inverse/results.json)

The preceding HDblast study charged a slow oscillator from two fast ones while holding their geometry fixed, and then used the prepared state with separate emitting tubes. Here all three oscillators live on the same homogeneous closed shell. The fast modes begin with specified energy. The slow mode begins empty. We include their density and pressure in the shell's gravitational equations from the first instant. After charging, only the two fast modes radiate through a smoothly opened, absorbing channel into two reflected bulk regions. The radiation carries positive energy away, changes the bulk gravitational mass and slows the shell. [Previous version](https://doi.org/10.5281/zenodo.24844189) · [Source and radiation law](port/README.md)

![At radius two the maximum stored energy on a resting shell lies below one donor population. For the matched one-copy launch the expansion rate drops rapidly during emission, reaches zero at eight donor periods, and turns negative by twelve.](rest-and-recoil.png)

## What changes when the stored energy gravitates

- **Starting at rest costs more than the original geometry allows.** At radius $a=2$ a resting shell can carry at most 0.944272 units of material energy per unit solid angle if the bulk mass is nonnegative. One full source population carries 0.978115 and two carry 1.956230. The result follows directly from the junction condition. It applies to placing the source on the shell. A source at another radius requires its own gravitational matching. [Rest bound and two-shell comparison](constraints/README.md) · [Literature and conventions](literature.md)
- **Charging still works on the moving shell.** The primary coupling transferred 0.00064736–0.00066024 energy per copy into the initially empty slow mode before emission. All twenty cases exceeded the earlier comparison value of 0.0006. Both the weaker and the signed-linear couplings missed it in every corresponding case. This threshold came from the previous model and serves as an energy comparison here. [Prepared states](core/README.md) · [Independent Hamiltonian check](independent/README.md)
- **Emission can bring a particular shell to rest.** With one source population and the center preparation, the model starts at radius 1.995739 with expansion rate $H=+0.132559$ and bulk mass parameter $\mu=0.117413$. After eight fast periods of emission it reaches radius 2 and $H=0$ to numerical accuracy. It retains 0.00065791 in the slow mode and ends with $\mu=3.997368$. Changing the initial distribution of the two fast modes gives a second positive-mass solution. The two local solutions found for two source populations require negative initial mass and fall outside the chosen nonnegative-mass branch. Global uniqueness is open. [Shooting calculation](inverse/README.md) · [Independent emission check](port_audit/README.md)

## What if the source stays at its original location?

The earlier source sat just inside the shell, at radius 1.996005. Give it its own thin spherical surface, with vacuum between that surface and the receiver, ordinary inner and outer orientations, equal AdS lengths and nonnegative interior mass. The signed gravitational matching equation then limits each individual source to **0.473093** gravitating energy per unit solid angle at its original radius. Its registered oscillator energy was **0.978115**. Equality at the cap requires the source to be momentarily at rest with zero inner mass. Radial motion lowers the cap further.

This comparison assumes a conversion from the simulation’s oscillator units to the surface energy that gravitates. If that conversion is one for one, the original location and surrounding geometry fail the initial matching equation. At the original gap mass of 4, the largest possible source radius outside the vacuum horizon is then **1.277130**. On the static slice at the receiver’s rest instant the required proper separation from radius 2 is at least **0.578826**, compared with the original **0.002**. Alternatively, keeping the original radius permits a conversion factor of at most **0.483678**. A physical source would need to derive that conversion and satisfy a second junction condition for its pressure and motion. The angular constraint alone does not launch a pulse. [Source-shell bound and assumptions](constraints/emitter.md)

## Why the turnaround matters

Holding that one-copy center launch fixed gives the following sequence. Time is measured in fast-mode periods since the radiation channel began opening. All numbers use the dimensionless units of the shell model.

| Periods | Shell radius | Expansion rate $H$ | Motion |
| ---: | ---: | ---: | --- |
| 4 | 1.99993094 | +0.00415396 | Expanding |
| 8 | 2.00000000 | 0 to numerical accuracy | Maximum radius |
| 12 | 1.99993094 | −0.00415401 | Contracting |

The sign follows from the same junction and pressure equations that determine the trajectory. With tension-subtracted density $e$, pressure $p$ and total outgoing power density $F$, they give

$$
\frac{\ddot a}{a}=-e^2-\frac{\mu}{a^4}-(1+e)(e+3p)-F.
$$

The tested oscillator potentials give $e\ge0$ and $e+3p\ge0$, including while the nonlinear coupling is active. The outgoing load has $F\ge0$ and preserves nonnegative mass. The rest constraint excludes simultaneous $e=\mu=0$ at any finite admissible radius. Thus $\ddot a<0$ wherever this model is regular. A shell already expanding can keep expanding for a time while slowing down. A shell that has reached rest must begin contracting. For the center solution $\ddot a/a=-0.249840$ at rest. Even allowing different matter with pressure as negative as $p=-e$ and turning off radiation, outward acceleration at rest at radius two would need density above 0.06066 under the same gravitational law. The actual retained density is 0.00008224. The derivation also bounds the duration of regular contraction under continued one-way emission. [Proof and pressure bound](constraints/turning.md)

The oscillators, the charging switch, their material law and the one-way radial load are modeling choices. The bulk mass parameter describes geometry. Localized high-frequency energy and radiation moving into the bulk do not establish thermal particle production on the shell. A next test would place a gravitating emitter at an allowed distinct radius, solve its motion, and propagate the pulse to the receiving shell. The greater separation changes the travel time and the frequency measured by the receiver. An observational significance in sigma requires a specified prediction, data and a statistical comparison with competing explanations. This study uses simulated trajectories. [Five-dimensional thin-shell and emission literature](literature.md)

## Reproduce the calculation

Use Python with NumPy and SciPy. From this directory run `python -I -B verify.py --output-dir reproduced` with an empty output directory. It verifies four pinned parent inputs, rebuilds the six result files, compares the solutions and checks their events, energy accounting and gravity constraints. The [CI workflow](../../.github/workflows/gravitating-preparation.yml) specifies the exact Python image and numerical wheels. The optional plot uses Matplotlib and can be regenerated with `python -I -B figure.py`. It reruns the outgoing solution from the recorded center launch at the displayed times. [Inputs and hashes](inputs.sha256) · [Verifier](verify.py) · [Zenodo edition](https://doi.org/10.5281/zenodo.24845501)

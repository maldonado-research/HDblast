# When can a pulse source switch itself off?

**A wave returning from the shell can reverse the part of the source that is trying to end the pulse.** In one numerical experiment, two ways of storing the returning energy give the same response with the switch held still. Before any internal echo, letting the switch move leaves one source coupled and shuts off the other. In the second case the shell's field still falls short on its first climb. Closing the source and starting expansion are separate tests.

[Two-page introduction](brief.pdf) · [Earlier calculation](../HDBLAST_COHERENT_RETURN_20261212/) · [Predictions made before testing the new switch on four mixtures](https://github.com/maldonado-research/HDblast/commit/100c415216ca2188673d7ec97f9f6eff7ef80a46) · [Zenodo edition](https://doi.org/10.5281/zenodo.25113503)

## Letting the source pay for ending the pulse

The simulation starts with a contracting shell, representing a possible universe, between two identical sources in five dimensions. Each source contains two excited oscillators. The waves they send out can push a field on the shell up a potential barrier. If it climbs high enough, its negative pressure can help reverse the contraction. Some of the wave returns to the sources. Both streams affect gravity in the gap.

The [previous test](https://github.com/maldonado-research/HDblast/pull/229) prescribed how the interaction faded with time. Now the coupling depends on the position $Z$ of a moving part inside each source. It starts with unit speed and kinetic energy $K_0$, drawn from the donor's reserve. The returning wave can give energy to this part or take energy from it. The launch, location and shape of the switch are still inputs. [The local derivation](mechanics.md) shows why the earlier taper cannot be reproduced exactly by the restricted class of interactions tested here.

We used a method from [Maldonado's wave-capture study](https://doi.org/10.5281/zenodo.25113144). Keep a wave inside the material as a dynamical variable and derive the forces before simplifying the equations. We changed the material assumptions to suit the source. The [resistive load](mechanics.md) accepts energy without pushing directly on $Z$. The [internal wave channel](line.md) stores energy in a wave with displacement $Y$. Its coupling $\kappa(Z)$ changes as the switch moves.

With no incoming internal echo, both loads give the same endpoint response at fixed position. During motion the internal channel adds $\kappa_Z Y w$ to the switch force, where $w$ is the endpoint velocity. It also changes the outgoing wave. This difference can appear even before the first internal echo.

![The ideal absorber leaves the switch open. With a wave channel a second reversal lets it close.](switch.png)

The [figure](figure.py) uses 4,096 steps, lower mixture $f=-1.134765625$, dual interaction $\eta=+1$ and $K_0=0.002$. Switch travel runs from zero to one during the transition. The freely moving part can coast beyond either end. The dotted line marks the end time chosen in the earlier experiment.

| Result on the finer independent ray grid | Resistive load | Wave channel |
| --- | ---: | ---: |
| Reversals of the switch | 1 | 2 |
| Final exit from the transition | Open at 0.01130720 | Closed at 0.01157158 |
| Final switch speed | −0.31312 | +0.62596 |
| Energy in load at comparison | 0.002512 | 0.004801 |
| First attempt by the shell field | Still driven, no test after cutoff | Fell back |

Times here use the source clock through $1.75Z_f$, with $Z_f=0.008312716918287203$. Energies are per source per unit solid angle in dimensionless model units. The internal channel contributes about +0.00079917 to the work on the switch. The other term contributes −0.00201552 on this trajectory, leaving about 0.00078366 in motion. Dropping one force and holding the trajectory fixed would violate the coupled equations. See the separate [resistive](rays/) and [wave](line_rays/) calculations.

## Eight outcomes recorded in advance

We knew the results of an earlier switching rule and used exploratory runs to choose the new test. [The protocol](protocol.md) fixed four nearby starting mixtures, both interactions, one budget and a deadline before evaluating those mixtures with this switch. The predictions apply to the resistive load only. The two interactions differ in how a returning wave drives the source. The receiver law stays fixed.

At $K_0=0.001$ and a comparison time of $1.25Z_f$, every negative-sign switch closed and its shell turned. Every positive-sign switch reversed and passed back through the open edge. The table gives [8,192-step results](8192.json).

| Initial mixture $f$ | $\eta=-1$ closure | Shell turn after closure | $\eta=+1$ open exit |
| ---: | ---: | ---: | ---: |
| −1.10 | 0.009215 | 3.57827 | 0.008353 |
| −1.12 | 0.009289 | 3.56472 | 0.008336 |
| −1.15 | 0.009420 | 3.54127 | 0.008312 |
| −1.17 | 0.009523 | 3.52270 | 0.008298 |

The exit times refer to the donor clock. Time to turn starts when the last direct ray reaches the shell and uses the shell's clock. The outcomes agreed at all three resolutions. These are related tests within one model. There is no observational significance level.

## Which results survive changing the source?

* **Larger budget.** At $K_0=0.01$ both loads closed in all eight reference settings. For each load the two design mixtures ($f=0,1$) turned with both signs. The lower edge turned only with the negative sign. At the upper edge ($f=1.8154296875$) both fields fell back. In these tests the maximum absolute cumulative work divided by $K_0$ stays below 0.50. If this ratio stays below $33/49$, the energy equation keeps the speed above $4/7$ throughout, enough for closure by the cut. [A second bound](literature.md) uses integrated dissipation and coupling to test for missed reversals.
* **Small budget.** At the lower edge the negative resistive switch closed at 0.001 and exited open at 0.0003. At 0.003 the positive resistive switch briefly moved backward and recovered. It was still in transit at $1.25Z_f$ and closed by $1.75Z_f$. The field then fell back. A temporary reversal alone cannot settle the outcome.
* **Conditions for expansion.** [Rational inequalities](cost.md) suffice to decide the first attempt throughout small neighborhoods of 13 resistive states after closure. Ten lead to a turn and three to a failed first climb. The seven turning states with the wave load also pass the sufficient conditions. The preceding pulse simulation supplies the initial states numerically. No rigorous global error bound places the exact pulse in these neighborhoods.
* **A finite reflecting channel.** For those seven turns, [a length of 0.57](finite.md) at unit internal speed suffices to keep reflections from changing the first turn. The donor reaches a marginally trapped sphere before the internal echo could return. This uses the assumed pressureless source, regular exterior and radial null energy condition. The sufficient length need not be minimal.

## How to check the calculation

Use Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. Work in this directory with the [pinned inputs](inputs.sha256) in their original research folders. The full run builds all eleven numerical files in a new directory and runs the additional [16-interval test](segments.py). Drawing the figure separately uses Matplotlib 3.10.8.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I -B verify.py --saved
python -I -B verify.py --output-dir /tmp/switch-replay
python -I -B figure.py --output /tmp/switch-plot.png
~~~

* [switch.py](switch.py) advances outgoing cuts, evolves both moving surfaces, and integrates along the returning rays. The [2,048](2048.json), [4,096](4096.json) and [8,192](8192.json) tables each have 24 records including two imposed-motion controls and an extended run. The solver now labels the peak signed amplitude as **peak_signed** and supports a separate wave variant. The original resistive law and predictions are unchanged. [load.py](load.py) runs 14 wave comparisons per resolution ([2,048](line-2048.json), [4,096](line-4096.json), [8,192](line-8192.json)).
* The **tail** is evaluated at a common comparison cut. The **after** events include the interval from arrival of the last direct ray to this cut. The H25 diagnostic is evaluated 25 time units after the cut. Open and unresolved switches have no post-pulse test. The separate short-channel experiment also has no post-pulse test because the source can keep emitting echoes. We stop a failed climb at its first reversal. A later attempt remains possible.
* From 4,096 to 8,192 steps the largest changes across the two loads were below 0.00000014 in either exit time, 0.000002 in gross incoming or returning energy, and 0.000018 in turn time. On the finest grid the maximum donor energy error was below $4.6\times10^{-9}$ and the receiver junction residual in mass units was below $2.2\times10^{-6}$. These are numerical diagnostics.
* Separate double-null calculations for the [resistive load](rays/results.json) and [internal channel](line_rays/results.json) check eight resistive and five wave histories at two resolutions. All thirteen agree with the outgoing solver on switch status and reversal count. On the finer grids the switch event times agree within $1.1\times10^{-7}$ model units. The implementations share the physical assumptions, launch preparation and some quadrature code. This is an internal cross-check.
* [cost.py](cost.py) checks the post-pulse inequalities and records [receiver results](cost.json). [finite.py](finite.py) verifies the [timing comparisons](finite.json). [verify.py](verify.py) checks the distributed data or rebuilds them for comparison. The counts above include overlapping settings and repeated resolutions.

## Physical limits and next test

We assume prepared oscillators, a moving switch, spherical symmetry, sign transport on the rays, a chosen potential, and phenomenological conversion into a radiation fluid. The two interactions are possible local models. Neither follows from the squared gravitational flux alone. No thermal spectrum, origin of the sources, creation of spacetime or astronomical signal has been established.

The [short-channel test](short.md) brings an internal echo back while the switch is moving. At length 0.0015 a fixed reflecting end gives two reversals and closure. A free reflecting end gives five reversals and an open exit. Even after the oscillators disconnect, the source transmits a delayed copy of its input. Neither history permits a zero-input calculation at the shell. [All six records](echoes.json) use the outgoing solver. Testing this effect with dispersion, losses and an independently evolved internal field remains open.

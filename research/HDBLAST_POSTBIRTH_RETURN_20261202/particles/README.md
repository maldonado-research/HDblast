# Do returning waves change the particle energies?

On the finest grid, closing the electromagnetic feedback through the extra dimension changes the stronger launch's final local kinetic energy density from 0.00251556183 to 0.00251556148. The original launch changes from 0.01901800 to 0.01901751. The stronger launch reaches **13.23%** of the original local density with this feedback included. For the stronger launch, the largest directional pressure is still 99.87% of the ensemble's energy density in its energy rest frame. [Numerical results and 129 matched-age samples per case](results.json)

| Finest paired run | Fixed incoming history | With returning wave |
|---|---:|---:|
| Original local kinetic energy density | 0.01901800 | 0.01901751 |
| Stronger local kinetic energy density | 0.00251556183 | 0.00251556148 |
| Original largest principal pressure / energy | 78.39% | 78.70% |
| Stronger largest principal pressure / energy | 99.87% | 99.87% |
| Original accepted two-particle collisions | 31,855 | 31,986 |
| Stronger accepted two-particle collisions | 757 | 757 |

The calculation follows equal elapsed shell proper times of 0.798375 after the respective first formation markers. Each finest simulation uses 16,384 weighted particle tracks and 4,096 time steps. The source oscillator, production law, wall geometry and field coefficient come from the corresponding reconstructed fluid solution. A larger launch amplitude also changes the history of that fluid solution. The additional Maxwell wave is propagated through its curved radial collar, with zero incoming perturbation at the emitting tube. The baseline fluid solution already includes its own incident radiation. [Particle model, units and source histories](../../HDBLAST_POSTBIRTH_LAUNCH_20261202/) · [Characteristic response of the collar](../bulk/)

## How the current and wave are coupled

The positive and negative particle tracks produce the three-component electric current in the local wall solver. The wall solver evolves the electric and magnetic fields. At every particle time step it records the physical electric field, including its response to the new current. Subtract the reference wall field from the same fluid history, including the two transverse modes at their specified amplitudes. This difference supplies the inner boundary for the three linear Maxwell perturbations. The radial solver starts with zero perturbation at first formation and sends back an incoming characteristic in physical field units for each mode. Add it to the original inflow and rerun the wall and particle calculation. Each replay uses the same birth samples, pair-proposal clock and random draws. All 12 zero-return controls recover the published particle energies, accepted collision counts and proposal digests. [Particle calculation](run.py) · [Previous native-clock controls](../../HDBLAST_POSTBIRTH_LAUNCH_20261202/particles/) · [Earlier radial formulation](../../HDBLAST_AXIAL_CURRENT_20261121/return/)

A coupled solution passes when propagating its measured wall field gives back the incident waveform used to drive it, with maximum absolute discrepancy below $2\times10^{-14}$ model field units. The 12 cases each needed three or four wall replays after the open control. We check the separate matter, wall-field and radial ledgers, the collision table domain and the independently computed kinetic energy from the final momenta. The two finest converged wall waveforms are also sent through an additional radial grid with twice as many elements. Increasing the collar from 24 to 48 elements changes the incoming characteristic on those fixed measured drives by at most $9.42\times10^{-14}$ and $2.98\times10^{-16}$, respectively. The largest relative energy-balance residuals are $1.16\times10^{-14}$ in the particle and wall ledgers and $1.19\times10^{-11}$ in the collar ledger. [Convergence residuals and radial checks](results.json)

## Why returning radiation need not increase the gross incoming energy

For the original incident amplitude $I_0$ and returned correction $\delta I$, the incident comoving energy in this wall solver is the sum over model axes of $2\int a^4(I_0+\delta I)^2\,dt$. Interference contributes $4\int a^4 I_0\delta I\,dt$ in addition to the original waveform energy and $2\int a^4(\delta I)^2\,dt$. The discrete comparison uses the same midpoint radius, incident characteristic and time steps as the wall solver. The three pieces reproduce its ledger entry per axis.

In the finest stronger run the standalone returning correction contributes $+5.010\times10^{-7}$ energy units. Its overlap with the original incoming wave contributes $-2.082\times10^{-6}$. The combined gross incident energy is 0.0477% lower. In every coupled run the negative interference term is larger in magnitude than the returning correction’s own energy. A changed radiation field also alters outgoing energy and local particle work. The gross incoming ledger alone does not determine the particle response.

## Resolution and collision realization

The native, doubled and quadrupled source grids each have an 8,192-track, 2,048-step pair. At fixed doubled source resolution we run three collision seeds with identical particle births. At quadrupled source resolution both launches also have the finer 16,384-track pair. The absolute change of endpoint kinetic density relative to the paired open control stays below 0.011% in all 12 cases. On the doubled grid the original launch's three paired percentage changes are +0.00406%, −0.00636% and −0.00225%. Its tiny response changes sign with the sampled collision sequence. The corresponding stronger-launch changes are −0.0000201%, −0.0000219% and −0.0000202%. These finite comparisons establish the size of the effect in the tested histories. Wave feedback can alter which of the common collision proposals are accepted.

The shell radius, particle production clock and radial geometry remain prescribed by the parent fluid solutions. The simulation closes the local particle-current and returned-wave loop at those supplied histories. It covers three chosen field modes, a finite interval and a specified outer boundary. The energy in local particle motion includes collective acceleration. The pressure measurements provide additional information about how strongly this motion favors a direction.

## Replay

The study's main replay reconstructs the six particle histories and six radial geometries, then calls this solver. With those directories available, the particle step can be run separately.

```sh
python -I -B particles/run.py --histories /tmp/hdblast-histories --geometry /tmp/hdblast-geometries --output /tmp/hdblast-return-particles.json --jobs 2 --diagnostic-dir /tmp/hdblast-return-traces
```

The optional trace output contains the actual proper time, radius, field and incident wave, local particle kinetic and rest densities, and one third the spatial particle pressure trace on every time step. Fixed and returned realizations share the same birth clock.

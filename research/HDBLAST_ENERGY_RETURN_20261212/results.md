# The first return in numbers

Start with the two 16,384-step magnetic launches from [Cloud 8](https://doi.org/10.5281/zenodo.25137494). At the first zero after the positive peak, the old populations carry $D_0=.00243592$ and $.00246848$ in scaled comoving units. We follow both until the next electric zero. This is a small volume of matter on the receiving shell, not the energy of a whole universe.

## Where the starting energy goes

All percentages below divide by the same initial particle energy $D_0$ in that run. The scalar and wave columns divide up the net return. The particle column includes new pairs. The correction from contracting mass in the comoving energy balance is below $3\times10^{-12}$ of $D_0$ at the final readings.

| Pulse | Reading | Elapsed particle time | Net returned | To scalar | Wave change | Still in particles |
|---|---|---:|---:|---:|---:|---:|
| 0 | Half returned | 52,002 | 50.00% | 42.08% | 7.92% | 50.00% |
| 0 | Most negative field | 61,510 | 81.42% | 64.56% | 16.85% | 18.58% |
| 0 | Maximum net return | 64,150 | **84.66%** | 70.46% | 14.20% | 15.34% |
| 0 | Next electric zero | 71,307 | **77.92%** | 77.92% | ≈0% | 22.08% |
| 1 | Half returned | 56,302 | 50.00% | 42.38% | 7.62% | 50.00% |
| 1 | Most negative field | 66,076 | 81.70% | 65.11% | 16.59% | 18.30% |
| 1 | Maximum net return | 68,730 | **84.91%** | 70.94% | 13.96% | 15.09% |
| 1 | Next electric zero | 75,890 | **78.30%** | 78.30% | ≈0% | 21.70% |

The strongest reversed fields reach $-.02865519E_0$ and $-.02861777E_0$. The electric field is still negative when the total current passes through zero. This changes the sign of electric work. The particles then regain about 6.7 percentage points before the next field zero. At that zero the magnetic contribution has changed by less than $10^{-9}D_0$. Figures in the table are rounded separately.

The minimum sampled ratio $(P_L-P_T)/D$ is above .99994 on both primary runs. The [continuous calculation](return_bound.md) gives a weaker bound that holds between samples too. These particles have markedly unequal pressures even while the total current is zero. Oppositely moving populations can cancel in the current while their positive longitudinal pressures add.

## Creating more pairs affects the timing and return

| Post-zero source | Maximum, pulse 0 | Maximum, pulse 1 | At next zero, pulse 0 | At next zero, pulse 1 |
|---|---:|---:|---:|---:|
| Dephased, prior occupation included | .8465760 | .8490594 | .7792117 | .7829912 |
| Dilute | .8465727 | .8490562 | .7792087 | .7829883 |
| No new births | .8834299 | .8850356 | .8055509 | .8087385 |

The small change between the first two rows concerns a correction to a phase average. An individual quantum probability is much less stable. The [spinor comparison](recross.md) finds interference across two passages can almost erase or double a single mode's phase average. The full coherent current is unknown.

In the last row an [independent calculation](legacy.md) using an analytic transverse integral agrees in maximum and final return fractions to within $6\times10^{-9}$. Across the four readings in each run, methods differ by up to .185 in particle time and less than $2\times10^{-6}$ in returned fraction. Both approaches neglect collisions and further creation in this comparison. The maximum nearly reaches the [weighted median limit](pressure.md).

## Sensitivity and reproduction

The [18 runs](results.json) consist of nine variants per pulse. The three above use step 12, six transverse nodes and a birth weight cutoff of $10^{-38}$. The other six change just the return step to 24 or 6, double the transverse nodes, lower the cutoff to $10^{-60}$, repeat both passages with step 6, or use 8,192 launch steps and regenerate both passages. For all six variants in both histories the maximum and final returned fractions move by less than $3\times10^{-7}$ and their event times by less than .25 after resetting the clock. The full-step maximum absolute work and pressure residuals are below $3\times10^{-16}$ and the junction residual below $1.2\times10^{-15}$. [compare.py](compare.py) checks the comparisons. No numerical tolerance measures the physical effect of omitted wavelengths or collisions.

The run keys in [evolve.py](evolve.py) specify overrides to the defaults. Each run has start, half, trough, current_zero, old_zero and end records, followed by samples every 500 particle times. The old_zero reading is where the original particles alone give zero conduction current. The total current is J plus Jbirth. The returned, scalar, stored and residual fields are fractions of $D_0$. Creation and acceleration start from zero at the reversal. Acceleration is signed conduction work, often negative. The checks field records full-step diagnostics including the bracketing step at the end. The trace arrays in [traces.py](traces.py) use absolute particle time measured from contact for tracking phases.

The next question is whether other physical effects intervene before the return. [Binary collisions](transport.md), [collective instabilities](filament.md), [the charged short-wave calculation](short.md) and [the extra undamped harmonic](spectrum.md) address distinct possibilities. None supplies a collision term for the runs in this table.

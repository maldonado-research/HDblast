# Continuing the live collar through the second neutral drive

The neutral oscillator's averaged action fixes its energy when the shell scalar returns to the drive. Its position and velocity require another input. We branch the complete fourfold-mesh state at the upper edge into the four phases $0,\pi/2,\pi,3\pi/2$. On the eightfold mesh we repeat the antipodal pair $0,\pi$. All branches start from their own grid's same full state, with the bulk emitter, returning radiation, shell and geometry still evolving. A physical ensemble would require an independently justified phase distribution. [Averaged return calculation](../live/) · [Independent local Hamiltonian and bounds](../phase/)

## Matching inside the compact support

The code locates the descending crossing of $\phi=0.03+6\times10^{-14}$ by solving for a fractional RK4 step from the valid side. The residual uses the integrated scalar displacement measured from the start of that step. With $M=7.6\times10^{12}$, let $R=\sqrt{2MJ/a^3}$. Each branch sets $M\chi=R\cos\theta$ and $\dot\chi=R\sin\theta$ at that same edge. The moving potential minimum is zero there, so the restored neutral field has exactly the incoming neutral energy for every phase. Pressure takes the instantaneous value associated with the chosen phase.

Throughout the drive, the full parent right-hand side evolves the neutral field together with the shell and the propagating collar. The local coordinate $x=(\phi-0.03)/(6\times10^{-14})$ evolves by $\dot x=\dot\phi/(6\times10^{-14})$. The code locates $x=0$ by a fractional step and records the outgoing action there. It accumulates microscopic elapsed time on a local clock. Beyond the compact support the restored oscillator evolves freely to its first zero-pressure crossing. The code matches the action and energy of that resolved state to the averaged description at continuous pressure. It then follows the full collar to the common descending scalar value $\phi=0.012$.

| Radial mesh | Entry phase | $J_{\rm exit}/J_{\rm entry}$ | Scalar velocity at $\phi=0.012$ |
|---|---:|---:|---:|
| 4× | $0$ | 0.648741898 | −0.270961931 |
| 4× | $\pi/2$ | 1.435100925 | −0.267778698 |
| 4× | $\pi$ | 1.518777915 | −0.267437648 |
| 4× | $3\pi/2$ | 0.722047427 | −0.270666831 |
| 8× | $0$ | 0.647939967 | −0.270622209 |
| 8× | $\pi$ | 1.520133417 | −0.267089284 |

At the finer microscopic step the crossing takes about $2.31$–$2.34\times10^{-13}$ in wall proper time, resolved by 562–570 time steps. Every branch was run twice, at $M\Delta t=0.00625$ and $0.003125$ with event-aligned endpoints. The largest relative change in the exit action ratio was below $1.4\times10^{-11}$. The time-step and mesh comparisons test different errors. The endpoint pressures, microscopic times, scalar and neutral kinetic states, matching energy and positive-lapse diagnostics are available in each row. [Integrator](recross.hpp) · [Numerical records](results.json)

## Registered stopping conditions after the comparison

Each branch continues from its own $\phi=0.012$ state. It stops at the first sampled boundary among a marginal sphere, an orientation, chart, energy or averaged-matter validity failure, another approach to the neutral drive from below, a shell radius at or below one, a first charged daughter, or one further unit of shell proper time. Both the valid left state and the right state are recorded. The scalar and shell-radius extrema and the radial node with the smallest gradient norm help identify why a run stopped. These conditions and the sampled phases were fixed before inspecting this later evolution.

All twelve phase and microscopic-step runs first encounter the chosen radius limit. Across the six distinct mesh and phase choices the shell and scalar continue decreasing for another 0.46299 to 0.46449 units of wall proper time after $\phi=0.012$. The accepted-step checks find zero bounces, scalar reversals, or charged daughter rest. The minimum norm remains above 1.0758 and the minimum lapse above 0.9981. The 8× branches hit $a\le1$ at shell times 5.0509454 and 5.0522547 for entry phases $0$ and $\pi$, with respective scalar values $-0.3313005$ and $-0.3303387$. Each endpoint has a regular collar geometry within the numerical checks. The floor is one chosen bulk curvature length. The calculation leaves the evolution at smaller radii open.

Across the complete branches the largest absolute residuals for the Friedmann constraint, neutral energy, total shell matter energy and source energy were $8.56\times10^{-12}$, $1.01\times10^{-11}$, $9.56\times10^{-12}$ and $2.75\times10^{-11}$. The `terminal` records bracket the first accepted radius crossing on each branch. The `terminal_geom` pair saves the minimizing radial node, both derivatives of its radius, and its squared gradient. The last accepted radius can lie slightly below one because the termination is bracketed.

## Reproduction

From this directory, the following command runs the two grids. The code shares each expensive pre-return trajectory between its branches. The independent phase calculation uses the live pre-entry states and a separate Hamiltonian integrator.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B run.py --jobs 2 \
  --output /tmp/hd-recross.json
```

`--only quad_mesh` selects the four-phase calculation. Each mesh record contains its pre-entry `edge` and branch records. `exit` is the descending edge of the microscopic drive, `resolved_match` and `averaged_match` are the matching states, and `downstream` is the shared scalar comparison at $0.012$. The parent degrees of freedom have their historical classical-field and gravity interpretation throughout. None of these chosen phases specifies the actual phase of a primordial event. [Launcher](run.py)

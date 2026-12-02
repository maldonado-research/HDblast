# Expansion during particle production

How much does the shell expand while its charged particles draw energy from the local field? The simulation starts immediately before the first sampled production interval in each parent history. It advances the original and 0.1% stronger launches through the same 0.7983749477 units of shell proper time. Each launch supplies its own initial conditions and its own incident field as a function of that clock.

## Equations and physical inputs

Use the inherited dimensionless units and closed-shell curvature normalization. Let $a$ be the shell radius, $H=\dot a/a$, $e$ its total proper energy density, $p$ its mean of three spatial pressures, $N$ the bulk normal pressure and $F$ the flux in the parent sign convention. The evolved bulk mass parameter is $\mu$. The homogeneous gravity equations are

$$
\dot a=aH,\qquad
\dot H=(1+e)(1-2e-3p)-1-\mu/a^4-2N-H^2,\qquad
\dot\mu=-4a^4\,[HN+(1+e)F].
$$

The junction condition supplies the initial $\mu$ when $a$ and $H$ are held fixed. Its residual at later times gives a test of the evolution,

$$
C=H^2+1/a^2-e(2+e)-\mu/a^4.
$$

The local Maxwell characteristic splits as $E=I+O$ in a shell orthonormal frame. The archived physical incoming wave $I(t)$ is imposed at the wall. The outgoing wave $O$, all three local electric and magnetic components, and the electric current respond to the simulated charges. With the inherited normalization $N=|I|^2+|O|^2-|B|^2/2$ and $F=|I|^2-|O|^2$. The field contributes $K(|E|^2+|B|^2)/2$ to the wall density and one third of that to the averaged pressure, with $K=2.54$. Recomputing the exterior wave's travel time or reflection at a displaced wall requires a bulk evolution.

The neutral scalar and averaged parent oscillator evolve on the calculated shell. Their densities and the decay probability are specified in the [neutral source study](../matter/README.md). For neutral comoving abundance $Y$, define the cumulative rest transferred to daughters as $D(t)=Y(0)-Y(t)$. The first Sobol coordinate samples thresholds in $D$, one per equal interval. Each crossing births a charge-balanced pair with opposite physical momenta of magnitude $\sqrt{R^2-1}$ at the actual interpolated birth radius. The local scalar velocity, $H$ and axial electric field determine the angular availability. A second equal block of thresholds is available if the live source crosses the original final $D$. The track weight remains fixed.

For a representative daughter with comoving momentum $u$ and rest weight $w$, the gas sums are $e_g=\sum w\sqrt{a^2+|u|^2}/a^4$ and $p_g=\sum w|u|^2/(3a^4\sqrt{a^2+|u|^2})$. Subtract the total sampled rest density $\sum w/a^3$ from $e_g$ to obtain the reported kinetic density. Only the pressure trace enters this homogeneous evolution. The endpoint record also contains the full spatial pressure matrix and mean momentum density. Those enter the [separate anisotropy calculation](../anisotropy/README.md).

## Controls

| Control | Geometry | Pair formation |
|---|---|---|
| `archive` | Prescribed parent $a,H$ | Original parent times, radii and recoil momenta |
| `fixed` | Prescribed parent $a,H$ | Live neutral depletion, recoil and angles |
| `live` | Same initial $a,H$ as the parent, then solve for $a,H,\mu$ | Live neutral depletion, recoil and angles |
| `common_mass` | Same initial $a,\mu$ as the parent, then solve for $a,H,\mu$ | Live neutral depletion, recoil and angles |

The initial transverse fields carry a small additional energy relative to the axial parent. Keeping both $a$ and $H$ initially equal requires shifting the mass parameter. Keeping the parent's $a$ and $\mu$ instead shifts $H$ at birth. Even in the prescribed runs the calculation integrates $\dot\mu$ so the changing constraint residual can be measured.

The radius uses the second-order acceleration predictor. Predicted $H,\mu$ supply endpoint forces for the trapezoidal correction. The neutral fields use a four-stage Runge–Kutta step with the midpoint geometry and linearly extrapolated local axial driver. The particle-Maxwell substep, collision clock and K-matrix probabilities are inherited from the archived solver. Measured continuous birth energy $-\int aR\,dY$ uses the same four stage weights, while the particle ledger adds $a_b R_b$ times each sampled pair's rest weight when the pair forms. Sampling produces bounded differences between these records at finite pair count.

## Endpoints on the finest parent mesh

Each line uses 8,192 prospective pairs over the original production interval, the same Sobol scramble and collision seed 70163. Individual births and collision times respond to the history. Numbers below use the dimensionless units of the parent.

| Launch | Steps | Control | Radius | Expansion rate | Gas kinetic density | Maximum $\lvert C\rvert/H^2$ |
|---|---:|---|---:|---:|---:|---:|
| Original | 4,096 | fixed | 12.741678 | 0.20971036 | 0.01901880 | 0.02122 |
| Original | 4,096 | live | 12.752109 | 0.21152380 | 0.01895476 | 4.68e-8 |
| Original | 4,096 | common_mass | 12.752983 | 0.21158047 | 0.01894849 | 4.68e-8 |
| Original | 8,192 | fixed | 12.741678 | 0.20971036 | 0.01901033 | 0.02112 |
| Original | 8,192 | live | 12.752044 | 0.21151405 | 0.01894505 | 1.42e-8 |
| Stronger | 4,096 | fixed | 39.949391 | 0.19281711 | 0.002515562 | 3.33e-5 |
| Stronger | 4,096 | live | 39.949324 | 0.19281483 | 0.002515577 | 3.03e-8 |
| Stronger | 4,096 | common_mass | 39.949898 | 0.19282795 | 0.002515417 | 3.03e-8 |
| Stronger | 8,192 | fixed | 39.949391 | 0.19281711 | 0.002515580 | 3.32e-5 |
| Stronger | 8,192 | live | 39.949325 | 0.19281484 | 0.002515608 | 7.67e-9 |

With matched birth $a,H$, the original launch has a 0.08135% larger radius and 0.86009% greater expansion rate than its prescribed comparator at 8,192 steps. The stronger launch changes both numbers by less than 0.0012%, and the sign of its radius response reverses in the equal-initial-mass comparison. The stronger launch's final live kinetic density is 13.2784% of the original launch's. These comparisons span a short interval of the specified homogeneous model. Experimental significance would require observations and a statistical comparison.

## Reproduction and checks

From the study directory, with the six generated parent trajectories in the specified directory, run

```sh
python live/run.py --histories /path/to/histories --traces /tmp/responsive-traces --output /tmp/responsive-live.json --jobs 2
```

The full default matrix comprises 38 runs over six histories. The archive mode tests inherited kinetic densities, proposal schedule hashes and charge-channel event counts against the published rows. Across the live-source runs, the maximum discrepancy between sampled rest and continuous depletion stays below one pair, and the maximum instantaneous discrepancy between their comoving birth energies stays below 0.027% of the final continuous birth energy. The largest normalized local particle-field energy ledger residual across all runs is below $2.0\times10^{-14}$. The signed Friedmann residual checks the larger gravity system separately. The code also checks finite values, source domain, scattering energy ceilings, collision conservation and endpoint pressure reconstructed from the saved tracks. Full trajectories written with `--traces` drive the independent [time-integrated pressure check](../validation/README.md).

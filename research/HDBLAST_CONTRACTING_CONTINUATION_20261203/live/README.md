# Continuing through the old radius cutoff

The preceding study ended the contracting trajectories at the first accepted state with cosmological shell radius $a<1.6$. The C++ solver implemented this radius as a stopping rule. The shell was still contracting and the scalar was rising when the three finer grids reached it. This study keeps the previously calibrated two-mode source, both bulk copies, the parent matter equations and the radial mesh rules. It tracks crossings of successive radii down to one bulk curvature length, with earlier stops for first charged production, return to the neutral drive under averaged matter, or loss of a monitored geometry or validity condition. The upper-radius, turnaround and finite-time limits also apply. The prior nominal two-mode run expanded to its upper radius limit. Only the contracting two-mode grids reached the old lower cutoff. [Earlier live experiment](../../HDBLAST_POLARIZATION_EMITTER_20261203/live/)

## Turning and returning

The scalar crosses the preparation point $\phi=0.36$, turns while the shell continues contracting, and heads back toward the localized drive that originally excited the neutral oscillator. Both directions of the $0.36$ crossing are bracketed. No active trajectory reaches the mass ramp beginning at $0.5285$ before its return. The daughter rest variable stays at zero throughout these intervals. The table gives the pre-return interface from the last valid side of each run. [Recorded states and constraints](results.json)

| Spatial grid | Turning scalar | Shell time at turn | Shell time at return | Shell radius at return | Scalar velocity at return |
|---|---:|---:|---:|---:|---:|
| 2× | 0.3616475223 | 2.828914 | 4.593677 | 1.379717 | −0.237152 |
| 4× | 0.3616494145 | 2.821139 | 4.518612 | 1.340391 | −0.258629 |
| 4×, half Courant step | 0.3616494145 | 2.821139 | 4.518612 | 1.340391 | −0.258629 |
| 8× | 0.3616494362 | 2.821069 | 4.518943 | 1.340920 | −0.258334 |

The neutral drive has width $6\times10^{-14}$ in $\phi$ and amplitude $2\times10^{-15}$. Its upper edge is $0.03000000000006$. Incoming neutral mass is $7.6\times10^{12}$ in the model units. On the first passage the narrow drive is explicitly resolved. Later, the solver carries the neutral action $J=a^3\rho_\chi/m_\chi$ with averaged pressure until the scalar returns to the drive. This stored action determines an energy, while the oscillator's position and velocity at re-entry depend on its phase.

`events.drive_return.left` is the valid averaged state preceding a downward crossing. Its `right` partner is the first trial state below the upper edge, stored to locate the failure of the averaged description. At 8× resolution the trial step spans $1.67\times10^{-6}$ in shell time. The upper-edge field and its microscopic drive cannot be traversed using that step. `return_from_valid_side` uses $\delta t=(\phi_{\rm edge}-\phi_L)/\dot\phi_L$ and the left endpoint's equations to extrapolate the background to the edge. The outgoing phase-resolved test separately aligns its starting event using the bulk and shell integrator. `turn_estimate` linearly interpolates the zero of $\dot\phi$ in its signed bracket and integrates this local velocity to estimate the peak. Its difference from the largest accepted scalar is below $6.1\times10^{-11}$ across these runs. Mesh variation is larger.

## Geometry and numerical checks

Beyond $a=1.6001$ the code inspects every accepted radial state. It checks the positive lapse and areal radius, positive mass branch, inward radial orientation and the positive norm $F=(\nabla r)^2=r_x^2-u^2$ across the collar. The first $F\le 0$ bracket marks the end of this untrapped calculation. Lapse, radius and $F$ have distinct meanings. The model also tests Friedmann and source-ledger residuals, daughter-state admissibility, return to the narrow drive and the WKB ratios $|H|/m$, $|\dot m|/m^2$, and $\Gamma/m$ while the matter envelope is active. The numerical smallness threshold is 0.01 for the latter ratios. The shell curvature records use its induced closed FLRW metric, $R_4=6(\ddot a/a+H^2+a^{-2})$ and $K_4=12[(\ddot a/a)^2+(H^2+a^{-2})^2]$.

For all active runs the minimum radial norm exceeds 2.28, the minimum lapse exceeds 0.9978 and $|H|/m<2.6\times10^{-14}$ over the averaged interval. The 8× reconstructed versus evolved tube mass has a maximum difference of $7.69\times10^{-7}$, decreasing from $5.39\times10^{-6}$ at 4× and $1.16\times10^{-4}$ at 2×. The first impediment is the missing phase at drive return. The independent empty control instead hits a marginal sphere at the outermost tube near $r=1.24962$ with positive lapse and negative radial velocity. The associated mass and null-expansion checks are provided separately. [Validity audit](../validity/)

For each mesh, the first state below $a=1.6$ reproduces the earlier run's shell time, radius, velocity, scalar, action, daughter rest, tube fluxes and both source coordinates. Two further shared-time checks reproduce the scalar and its speed at the two published times of the earlier potential-step crossing. [Previous ramp record](../../HDBLAST_POLARIZATION_EMITTER_20261203/barrier/results.json)

## Reproduction

From this directory in the study tree, the following command rebuilds the inherited C++17 solver and produces the reduced JSON and optional NPZ traces. The enclosing study replay also verifies upstream file hashes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I -B run.py --jobs 2 \
  --traces /tmp/hd-continuation-traces --output /tmp/hd-continuation.json
```

Use `--only double_mesh_two_mode nominal_empty` for the smaller pair. Source traces retain the preceding study's columns and include shell stress-energy, mass, acceleration, scalar-force terms, neutral action and mass, four-dimensional curvature, extrema of lapse and radial geometry and the location, radial velocity and gradient of the node attaining the minimum norm. The trace uses wall proper time `t` and tube proper time `sigma`. Each event has its own accepted left and right states in the JSON, independent of trace thinning. The original forward handover, on its first admissible nonnegative-pressure step, also retains the resolved neutral coordinate and velocity. [Solver and guards](run.py) · [Shell-state definitions](events.hpp)

# Live current and elastic scattering after the first births

Each parent history supplies its own radius, cumulative daughter rest weight `D`, angular acceptance, recoil and electromagnetic initial and incoming data. We start at the parent sample immediately preceding the first positive increment in `D`. We evolve for 0.7983749476939881 units of shell proper time on every history. The original native run ends at the archived time 7.05. The parent mesh resolves the first birth only within one radial integration step.

The three-component Maxwell update uses the current computed from the actual charged tracks. The two daughters start with opposite recoil momenta, with magnitude fixed by that history's mass ratio. Births and expansion continue to follow the supplied fluid-parent trajectory. The simulation evolves a homogeneous particle population and prescribed incoming characteristics. An outgoing wave travels out of this local calculation. Elastic scattering uses the inherited coupled K-matrix prescription. The collisionless control sets the collision rate to zero while keeping live currents, birth tags and external inputs for its own history. This comparison changes the charge current and, consequently, the field evolution.

## What the numbers measure

The representative particles carry equal weights. For endpoint total weight `D`, radius `a` and mean shell-frame Lorentz factor `g`, the energy measures are

| JSON key | Expression | Meaning in normalized model units |
|---|---|---|
| `kinetic_gas` | $aD(g-1)$ | Comoving kinetic energy in the inherited conformal ledger |
| `proper_kinetic_per_unit_angular_volume` | $D(g-1)$ | Proper kinetic energy per unit angular volume |
| `kinetic_density` | $D(g-1)/a^3$ | Proper kinetic energy per unit proper volume |
| `rest_density` | $D/a^3$ | Proper daughter rest-energy density |

On a unit three-sphere, the angular volume integrates to $2\pi^2$. Its common factor cancels in the launch ratios. `Q` gives the axial pressure minus one third of the pressure trace, all divided by total gas energy density. `pressures` lists the three pressure eigenvalues divided by the same density. Axis and principal direction can differ. The finest collisional runs include 129 common-age samples. Intermediate `empirical_D` uses the actual tracks born by that time. At birth the pressure ratio is undefined.

For each charge sign, let $\bar p$ denote its mean dimensionless momentum vector in the shell frame. Convexity of $\sqrt{1+|p|^2}$ gives a lower bound on the sign's mean energy. At the fixed sign's momentum and count, coincident momenta attain the bound. We multiply $\sqrt{1+|\bar p|^2}-1$ by the sign's rest density to calculate `minimum_drift_kinetic_density`. The remaining kinetic energy is `spread_kinetic_density`. It includes velocity dispersion along the beam as well as transverse momenta. A temperature would require further evidence about the distribution. Each `species` entry also includes its dimensionless per-track mean $T^{\mu\nu}=\langle p^\mu p^\nu/\gamma\rangle$, with $p^\mu=(\gamma,\mathbf p)$. For the dimensionful sign moment, multiply by that sign's model rest-density factor $D/(2a^3)$.

## Results at matched shell age

At fixed 16,384 daughter tracks and 4,096 particle steps, each parent radial refinement gives the following endpoint comparison. Ratios are stronger launch $A=1.001$ divided by baseline $A=1$. The parent mesh, birth time, radius and trajectories all enter these values.

| Parent mesh | Mean energy per track ratio | Proper kinetic per angular volume ratio | Proper kinetic density ratio | Minimum drift fraction, baseline | Minimum drift fraction, stronger |
|---|---:|---:|---:|---:|---:|
| Native | 4.5890 | 4.5098 | 0.18903 | 0.15766 | 0.99582 |
| Twice as fine | 4.2004 | 4.1283 | 0.13792 | 0.16514 | 0.99741 |
| Four times as fine | 4.1480 | 4.0768 | 0.13227 | 0.16289 | 0.99767 |

On the finest parent mesh, 91.14% of baseline tracks and 8.80% of stronger-launch tracks experience at least one accepted collision. Filtered proposals fall from 13,379,269 to 422,922. Of those, 0.2381% and 0.1790%, respectively, become accepted events. Proposals in the inherited clock depend on the entire birth and expansion history. The run records offer a way to distinguish the reduction in candidate pairs from the change in their acceptance probabilities. The sign-resolved kinetic density in excess of the minimum drift falls from 0.0159201 to 0.00000586759. The radial refinements preserve the direction of the effect while moving its size.

With collisions disabled, the largest pressure eigenvalue divided by the energy density is above 0.9999999 for both finest-mesh launches. The baseline still retains considerable sign-resolved spread energy because a distribution of axial momenta can be broad within each sign.

## Reproduction

From the study directory with the six generated NPZ histories in an external directory, run

```sh
python particles/run.py --histories /path/to/histories --output /tmp/particles-results.json --jobs 2
```

The code checks charge balance, angular acceptance sampler output through finite birth records and the birth momentum norm, time coverage, the constitutive plateau and charge normalization, final energy and pressure reconstructed from tracks, local conservation during scattering, probability bounds and total field–particle ledger closure. The underlying solver aborts if any possible pre-collision pair or any accepted scattering state can exceed the K-matrix energy table. The largest recorded ceiling in the collisional runs is 83.88 or less, against a table endpoint of 256 in units of the mediator mass. The largest ledger residual relative to the calculation's energy scale is below $2\times10^{-14}$. Energy accounting refers to the live homogeneous electromagnetic and kinetic subsystem on its imposed background.

The five collisional native $A=1$ runs reproduce the archived birth hashes, candidate clocks, accepted counts and endpoint energy and stress diagnostic. Each native and double parent repeats the 8,192-track run for three collision seeds, increases the track count to 16,384, and refines the particle time step at fixed fine birth tags and seed. The quad parent runs the coarser and finest particle settings. All six have one 16,384-track collisionless control. Reusing random seeds across launches matches the sample construction. Distinct birth histories and collision rates produce different event schedules. These are numerical sensitivity checks on specified trajectories.

A same-sign collisionless control on the stronger double-mesh history has an especially ill-conditioned wall-frame stress tensor. Its energy rest frame moves with Lorentz factor about 147. As a numerical cross-check, `positive_raw_track_preboost_check` boosts each positive particle to an intermediate frame before accumulating the moment tensor. It uses the positive light-cone mass-shell identity to recover the smaller light-cone component, and retains the original wall-frame measure. Intermediate Lorentz factors of 16 and 64 give rest energy divided by wall energy of $2.30814766\times10^{-5}$ and rest principal pressure fractions of $(2.94741143\times10^{-6}, 3.82102732\times10^{-6}, 0.999859781)$. A separate high-precision eigensolve of the compensated wall-frame moments reproduces each of these four numbers within $1.1\times10^{-7}$ relative on this sample.

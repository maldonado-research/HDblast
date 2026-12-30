# From the incoming scalar to the released oscillators

[Study](README.md) · [Clock action](reservoir.md) · [Charge](charge.md) · [Time bound](speed.md) · [Bulk currents](current.md) · [Positive steps](positive.md)

The [preceding study](../HDBLAST_ACTIVE_20261230/launch.md) used an ideal switch with a specified duration and a separate radiation continuation. Here the reserve accumulates on the wall during the pulse. The switch slows as it spends energy. The metric, emitter, trace and returning waves continue across the switching interval. The driven state, release trigger and release law all change, so differences from the previous outputs cannot be assigned to a single cause.

## Collection and gravity

Use [source B and the five-dimensional equations](../HDBLAST_AUTONOMOUS_SOURCE_20261228/gravity.md) in AdS units with two identical interiors. In each gap and at the receiver,

$$
 ds^2=-a^2 h\,du^2-2a\,du\,dr+r^2d\Omega_3^2,\quad
 h=1+r^2-m/r^2,\quad
 k^2=(9/8+\rho)^2-1-R^{-2}+m/R^4 .
$$

Here $u$ is emitter proper time, distinct from the clock speed in the [derivation](reservoir.md). At the receiver $k=\dot R/R$ and $d\eta=d\tau/R$. Start at $R=2$, $m=8$. Use the [surface field](../HDBLAST_SURFACE_FIELD_20261228/action.md) with $Z=0.05$, $\mu=8$, angular eigenvalues 63 and 35, and the [joint quantum Hamiltonian](../HDBLAST_PAIR_20261229/model.md) with weight $\xi=10^{-4}$. The tension contributes $9/8$ once. The matter stress includes the trace, quantum sector and reservoir. [bulk.py](bulk.py) evolves the waves with the moving boundaries and checks

$$
 \frac{d}{d\tau}(\rho R^3)=2R^3j-3pR^2\dot R,\quad
 \dot m=-4R^4[(9/8+\rho)j+kP_\perp],\quad
 \dot k=R^{-2}-2m/R^4-3(9/8+\rho)(\rho+p)-2P_\perp .
$$

The one-face current $j$ and normal stress $P_\perp$ use incoming and returned characteristics. [current.py](current.py) integrates the energy, mass and charge identities separately. The bulk carries coherent classical waves. A particle distribution with matched energy flux need not supply the same normal stress, charge or local field intensity. There is no particle-beam simulation here.

Define $I=|\Phi|^2/(0.0055)^2$ and $f(x)=(1-x)^3(1+3x+6x^2)$ with the argument clamped to $[0,1]$. Take $w=f((s-0.026)/0.030)$, $D_*=3\kappa/4=5$. With $v=s'$ use the canonical momentum variable $a_c=v^3-wI^3$. From zero trace, speed and coordinate integrate

$$
 s'=\sqrt[3]{a_c+wI^3},\qquad a_c'=-w_s v I^3,\qquad D=5v^4 .
$$

The coupling adds proper acceleration $-\xi\kappa w v\nabla_\Phi I^3/(2ZR^4)$ to the trace. The reserve contributes $\xi D/R^4$ to density and one third of that to pressure. The [loading samples](loading.csv) give $I$ at 129 equally spaced closing coordinates. Integrating $30x^2(1-x)^2 I(x)^3$ over the unit interval and raising the result to power $4/3$, times five, recovers the energy within $10^{-5}$. The intensity integral and the force ledger use the same numerical wave.

The [launcher](collect_wave.py) feeds back the quantum mean, second moment and energy using cubic interpolation and the [previous iteration scheme](../HDBLAST_ACTIVE_20261230/launch.py). Each basis uses its numerical joint ground. The direct interaction is $A=R^2[I-1]_+^3(Y-Rb)^2/2$, with $b=0,1$ for centered and offset. With $A$ disabled the joint ground remains stationary up to phase until release. All three use the same incident initial data. Absorption, reflection and the subsequent incident history can differ.

[Iterations](passes.csv) stop below $10^{-8}$ change in the three returned tables and $10^{-10}$ change in trigger time. The [wall table](wall.csv) records the trigger $s=0.640$, reached at $3.94<R<4$, and diagnostics through emitter time 0.516. The fixed-radius columns **eta4** and **s4** use an auxiliary continuation without spending the reserve. Only **eta4** also applies to the actual solution. **Xlate** is the largest sampled excess $I-1$ from two time samples before the trigger through the end. It stays below −0.33. The direct coupling therefore stays off in the computed release interval. This numerical margin is essential for separating the solvers.

## Release

At the common trigger, take $g=10 f((s-0.640)/0.145)$. The pump couples to $n^2$ real oscillators at each $n=1,2,3,4$. With $\omega_n^2=n^2+g^2Y^2$, use

$$
 H_0=(P_Y^2+Y^2-1)/2+
 \tfrac12\sum_{ni}(\pi_{ni}^2+\omega_n^2 q_{ni}^2-\omega_n),\qquad
 p_s'=-g_s\big(\langle\partial_g H_0\rangle-G/10\big).
$$

Here $p_s=\kappa v^3$ denotes momentum and $G$ the launch ground energy. The calibration $-Gg/10$ exerts a clock force. The frequency subtraction also exerts a force. The clock is classical with quantum expectation-value feedback. The [integrator](discharge.py) advances kinetic terms, including free clock drift, and applies potential phases with the corresponding momentum kick at fixed coordinate. Its fourth-order symmetric composition uses one negative substep. It checks positivity at substeps.

Once $A=w=0$, $D+\langle H_0\rangle-Gg/10$ is constant and both parts have radiation pressure. The continued classical solution depends only on their sum. The bulk integrator represents this sum by freezing the initial separate contributions after the trigger. Solving the clock and quantum system separately over that interval implements the same combined stress to numerical accuracy.

In [results.csv](results.csv), **H** is the excitation at the trigger, **D** the stored energy, **W** the loss of reserve, **K** the final pump energy and **free** the sum of field energies. **T** interpolates the first end crossing from the monotone sampled coordinate. **readAt** is the absolute conformal time of the final sample, a few steps after the crossing. Pump and field energies are separately conserved there up to splitting errors. Covariances and truncation tails are reported at that sample. **quench** evaluates a hypothetical instantaneous switch. **fixedDuration** neglects clock slowing. [path.csv](path.csv) uses time and coordinate relative to the trigger. Its **H** varies with the calibrated energy.

The [seed control](seed.csv) gives the pilot initial speed 0.001, hence initial energy $5\times10^{-12}$, including it in the initial junction. Changes in stored and free energy stay below 0.015 and 0.005. This probes a nearby timelike launch. The kinetic theory remains degenerate exactly at rest and may be unstable to spatial perturbations.

For [half allocation](share.csv) use two independent, equally weighted copies of the receiver. Each has half the kinetic and loading coefficient. Their initial conditions and motion agree before release. The total reaction and stress are unchanged. Only the first copy controls $g$ afterward. The other coasts with its share, keeping that energy gravitationally active. The table records either completion or the last accepted node before a proposed kick loses positive momentum. The coarsest offset accepted-node energy discrepancy reaches 0.052 near this singular boundary. A [separate second-order method](positive.md) tests the classification with positive steps. No state is evolved through zero momentum. After the pilot and time trials we repeated the test on Middle and Shift. The classifications agree on all four grids. Timing remains sensitive. For instance the last accepted step before the disabled case loses positive momentum reaches about 61% on the refined time trial and 81% on the refined Shift trial.

## How far from a free thermal state?

For each real oscillator let $Q=\langle q^2\rangle$, $P=\langle\pi^2\rangle$, $C=\langle q\pi+\pi q\rangle/2$. First moments vanish by parity. A thermal state of the free oscillators has $C=0$ and $P=n^2Q$. Under one-mode linear canonical transformations, $QP-C^2$ is invariant. Rotation and squeezing in scaled coordinates $(\sqrt n q,\pi/\sqrt n)$ can equalize the two covariance eigenvalues. The minimum energy follows from the arithmetic–geometric mean inequality. The energy removable by these operations from a multiplet is

$$
 {\cal W}_n=n^2\left[\frac{P+n^2 Q}{2}-n\sqrt{QP-C^2}\right].
$$

This uses only second moments. The state need not be Gaussian. [moments.csv](moments.csv) reports the normalized anisotropy $\sqrt{(P-n^2Q)^2+4n^2C^2}/(P+n^2Q)$. The sum of $\mathcal W_n$ ranges from 68.4% to 83.3% of the free energy across grids and preparations, rounded outward. The operation assumes access to the full free oscillator Hilbert space. It may leave the truncated pair basis. No such work is credited to the reservoir. Nonzero values exclude a free Gibbs state at the sampled time. With $g=0$ there is no modeled plasma collision operator after release.

## Numerical limits

| Grid | Radial cells | Pump points and half-width | Pair dimensions | Launch steps | Release step |
|---|---:|---|---|---:|---:|
| Pilot | 320 | 63, 4.5 | 8, 6, 6, 6 | 120 | 0.003 |
| Time | 320 | 63, 4.5 | 8, 6, 6, 6 | 240 | 0.0015 |
| Mesh | 640 | 63, 4.5 | 8, 6, 6, 6 | 120 | 0.003 |
| Middle | 320 | 79, 5 | 10, 7, 8, 8 | 144 | 0.0025 |
| Shift | 320 | 79, 5 | 10, 7, 8, 8 | 144 | 0.0025 |

Shift changes the radial reference frequencies at the same dimensions as Middle. The tails measure probability at the uppermost retained pair indices. They give no error bound. The substantial changes in energy between these two grids show that a continuum prediction is premature. The time and mesh comparisons change the stored energy, initial excitation, work and free energy by less than 0.001 and 0.0001 respectively. Loading and timing parameters were selected after exploratory runs to fit the emitter interval and limit excursions of the finite quantum basis. They have no observational calibration. A stronger exploratory trial with $D_*=50$, closure starting at 0.05 and trigger 0.525 gave pilot excitations above 40. Its convergence remains open.

## Reproduction

Use Python 3.12 with assertions enabled. The first six checks use only the standard library. The extended checks use NumPy 2.3.5 and SciPy 1.17.0. Rebuilding the [report](brief.py) uses Matplotlib 3.10.8. Run in this directory with the sibling studies present.

~~~sh
sha256sum -c SHA256SUMS
python3 -IB identities.py
python3 -IB check.py
python3 -IB charge.py
python3 -IB speed.py
python3 -IB current.py
python3 -IB stress.py
python3 -IB verify.py
python3 -IB positive.py
~~~

To regenerate the trajectories, install CPU JAX 0.7.2 alongside those packages. Use a fresh cache and a separate output directory outside the published files. Wavefunctions are generated locally. The last two commands replay the earlier charge and new half-allocation tests. The latter rewrites positive.csv.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export XLA_FLAGS='--xla_cpu_multi_thread_eigen=false --xla_force_host_platform_device_count=1'
python3 -B collect_wave.py CACHE pilot time mesh middle shift
python3 -B discharge.py CACHE pilot time mesh middle shift
python3 -B seed.py CACHE
python3 -B share.py CACHE pilot time middle shift
python3 -IB gather.py CACHE OUTPUT
python3 -IB current.py CACHE
python3 -IB stress.py CACHE
python3 -B direct.py CACHE
python3 -IB verify.py CACHE
python3 -B charge.py --replay
python3 -B positive.py CACHE
~~~

Floating-point output can vary. Compare regenerated tables to the accompanying data with numerical tolerances. To recompute the intensity table use the optional --write flag on verify.py with CACHE. For the earlier starting moments follow the [inverse check](speed.md).

## Relevant literature

* [Israel, 1966](https://doi.org/10.1007/BF02710419) gives the thin-shell junction framework. [Garriga and Mukhanov, 1999](https://arxiv.org/abs/hep-th/9904176) develop the kinetic-field perturbation framework. The receiver and loading interaction are assumptions here.
* [Himemoto and Tanaka, 2003](https://arxiv.org/abs/gr-qc/0212114) treat dissipation from a bulk inflaton into brane matter. That separate channel provides a comparison for future thermalization tests.
* [Peng, 2026 preprint](https://arxiv.org/abs/2608.00638) formulates energy exchanges using explicit quantum terminals. Here the receiver is semiclassical. Its work is a mean energy difference, without a distribution of quantum work outcomes.
* [Budd et al., 2026 preprint](https://arxiv.org/abs/2601.02331) find suppression of particle production by self-interactions in specific lower-dimensional quenches. This motivates an interacting comparison. Their factors cannot be transplanted to this geometry.
* [Chattopadhyay and Sengupta, 2026 preprint](https://arxiv.org/abs/2609.37346) investigate a quasi-bound scalar excitation in a thick brane. A mode that leaks during storage offers an alternative to perfect retention. Neither their background nor their resonance is assumed in this calculation.

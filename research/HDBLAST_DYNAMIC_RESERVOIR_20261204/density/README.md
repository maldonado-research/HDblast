# Can the neutral matter on the expanding shell time a late release?

This matched calculation tests a local control for the axial interaction and a shielded finite oscillator. The oscillator is present from the original radius-two launch. Its displacement and velocity are carried across the contracting and expanding portions of the original five-dimensional calculation. The shell's measured neutral matter decides when the oscillator can emit and when its wave can push the new field. The initial phase, the shielding law and the interpretation of the source as a spectator are model inputs. [Early source propagation](../supply/carry.py) · [Late equations](wall.py) · [All matched comparisons](results.json)

## Protecting the reservoir from the original illumination

Keep the two-field potential $W=V_{216}(\phi)U(q)/V_0$, with $V_0=U(0)=0.111$. Start $q=\dot q=0$. For the axial interaction use $h=2\lambda q\,A(\phi)g(d)$ with $\lambda=2\times10^5$. The arming factor $A$ is zero up to $\phi=0.04$, rises with the polynomial $s(z)=z^3(10-15z+6z^2)$ on $0.04<\phi<0.06$ with $z=(\phi-0.04)/0.02$, and equals one above $0.06$. This threshold was chosen beyond the original neutral-production event at $\phi\simeq0.03$. Before the original neutral oscillator reaches its averaged massive regime it has no density clock in this model. The arming factor is then zero on the tested histories. Later, $d=mN/a^3$ is the positive proper energy density of the inherited neutral matter, with constant mass and conserved comoving occupation $N$.

Choose $d_{\rm on}=1.45\times10^{-9}$, just below the smallest measured endpoint density, and $d_{\rm full}=0.8d_{\rm on}$. These are selected test scales. Use $g=0$ above $d_{\rm on}$, $g=1$ below $d_{\rm full}$, and $g=s[\log(d_{\rm on}/d)/\log(1.25)]$ in between. At radius 120 the early solver checks the original scalar's history and the minimum density once armed. After the neutral handover the inherited comoving occupation can only decrease by decay. The mass is bounded below by its endpoint value, and the endpoint is the first outward passage through the stopping radius. Thus the earlier proper density on the averaged branch obeys $mN/a^3\ge m_{120}N_{120}/a_{120}^3>d_{\rm on}$ on that segment. During the whole original run the new interaction vanishes, the release field stays at rest by the field equations, and the product potential on this solution is exactly $V_{216}$. The finite extra oscillator has zero electromagnetic coupling on this interval. A covariant microscopic origin of these particular switches, and the initial preparation of $q=0$ during the flat part of its potential, remain open. [State selection](../response/) · [Why a single-valued function of the old scalar has trouble selecting the late epoch](../timing/)

The spectator oscillator starts with energy $E_*=0.0006$ per source copy per unit solid angle. This is extra initial energy alongside the original emitter. Let $(x,u)$ be the normalized displacement and velocity, so its energy is $E_*(x^2+u^2)$. The early solver carries the two independent initial states $(1,0)$ and $(0,1)$ for frequency 4 on the measured geometry, integrating the expansion work. Every tested phase uses a linear combination of these two columns. No phase or energy is reset when changing solvers. The shell radius, expansion rate, bulk mass, old scalar and material fields are matched to the radius-120 endpoint. After matching, the model uses the earlier adjacent-source approximation for the radial field. It omits the small residual incident radiation from the original emitter and the stress of the added source in the early five-dimensional geometry. In particular this calculation does not solve the gravitational constraints of a second material emitter present at launch. [Inherited pressure and flux equations](../../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/transition/) · [Original source's residual fluence](../../HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/source/)

## Work done by the density-dependent coupling

On the late plateau $A=1$, $\partial_\phi V_{216}=0$, and $\dot\phi=\dot\phi_{120}(a_{120}/a)^3$. The integration checks that the old scalar stays in this interval. Write $L=\log(a/a_{120})$, $g_L=-3d g_{,d}$, $X$ and $B$ for the induced electric and magnetic fields, and $D=kX$. The scalar force contains $2\lambda g XB$ and the displacement equation contains $-2\lambda B[g\dot q+qHg_L]$. Since the coefficient of the topological term depends on the proper density, its variation with volume contributes isotropic pressure
$$
 p_{\rm clock}=-2\lambda qXB\,d g_{,d}=\tfrac{2\lambda}{3}qXB\,g_L .
$$
At fixed comoving matter number, the explicit late expansion term $-2\lambda qXB\dot g=-3Hp_{\rm clock}$ accounts for the difference between axial power lost by the sheet and gained by the scalar. The topological density in the comoving action is independent of the lapse for this conserved current, so this term adds pressure without an additional term in the rest energy. The implementation integrates both the signed and absolute pressure work, the full expansion-energy ledger, and the original scalar's drift. From the independently evaluated energy derivative it checks $\dot H=a^{-2}-3(1+e)(e+p)-2\mu/a^4-2P_\perp$.

Use a reciprocal source port of strength $g_s=2A g(d)$. With incident field $I=-g_s\sqrt{E_*/(2a^3)}u$ and outgoing field $O=X-I$, the oscillator equations are
$$
 \dot x=4u-Hx/2, \qquad \dot u=-4x+Hu/2+g_s\sqrt{a^3/(2E_*)}X.
$$
The port multiplies emission and feedback by the same instantaneous factor. Substitution cancels the transfer term point by point in the two-copy source budget, including during opening,
$$
2U_s+2\int a^3X^2 dt+2\int a^3(I^2-O^2)dt-2E_*\int H(u^2-x^2)dt=2U_{s,120}.
$$
This is an ideal power-conserving port law. A time-dependent electric dipole action can introduce other currents and switching work. The gravitating source assembly, angular coherence, shielding microphysics, and formation of a thermal spectrum require additional tests. The radiation-fluid transfer still uses the chosen loss rate $\Gamma\dot q^2$ with $\Gamma=4$.

## Tested preparations

The comparisons use eight equally spaced source phases at the original launch, two fixed shell preparations and both inherited meshes. All eight phases have the same initial oscillator energy. The phase grid measures sensitivity in these examples. It supplies no probability distribution or continuous phase exclusion. Other comparisons remove either the emitter port or the axial interaction, both at rest and at the first sampled phase that had crossed in the corresponding full run. In the augmented-budget branch, the half-energy comparisons retain the same launch phase. We compared the 0° and 180° controls and every phase that crossed at full energy. The clock scales were chosen using the original endpoints; this is an exploratory mechanism test. Every run stops at the first zero of the bulk mass or after 12 shell-time units beyond the geometric match.

On the original emitter backgrounds with the added protected source, the switch begins opening at radii 120.33 and 121.05 on the fine center and positive-offset runs. It is fully open at 129.62 and 130.40. The eight-phase scan gives the following fine-grid results, with the same four successful preparation/phase combinations on the coarser grid.

| Original preparation | Additional source phase at launch | Radius at first radiation majority | Expansion with radiation in majority, e-folds |
|---|---:|---:|---:|
| Center | 45° | 294.99 | 1.121 |
| Center | 90° | 439.54 | 1.088 |
| Positive offset | 270° | 276.42 | 1.124 |
| Positive offset | 315° | 322.57 | 1.117 |

The two inherited histories differ in how long the shell takes to reach radius 120. For an oscillator starting at rest, the late phases are −1.070 and +1.153 radians in the two fine-grid runs. Equal launch energies alone do not specify which signed wave reaches the receiving field. All other sampled phases remained below the saddle until the late time limit. Halving the source energy left the field below the saddle for all four previously successful combinations on both grids. The pressure-bearing clock admits a further local test of stability in the neutral matter. [Independent expansion-clock calculation and differential compressibility](../density_audit/)

## Holding the initial energy budget fixed

The protected oscillator in the first comparison adds energy to the original high-frequency source. In a second comparison the original initial high-frequency amplitudes are reduced at fixed relative phase. Their per-copy energy is reduced from 0.978115 to 0.977515, and the additional low-frequency oscillator starts with the difference of 0.0006. This holds the stated sum of local, near-shell source energies fixed. No conserved global gravitational mass of an external dual-source system has been constructed. Both early trajectories are rerun on both meshes. They still form neutral matter, retain a closed port and reach radius 120. At that radius the low-frequency oscillator that started at rest carries 0.000571 in the fine center preparation and 0.000626 in the fine positive-offset preparation. Its energy can increase or decrease slightly through the integrated expansion work. The altered incoming history, late state and phases are used directly in the late receiver. [Input allocation and transfer matrices](../supply/allocated.json)

| Fixed-budget fine-grid preparation | Source phase | Radius at first radiation majority | Expansion with radiation in majority, e-folds |
|---|---:|---:|---:|
| Center | 45° | 296.10 | 1.121 |
| Center | 90° | 430.91 | 1.090 |
| Positive offset | 270° | 275.30 | 1.124 |
| Positive offset | 315° | 326.84 | 1.116 |

The other twelve fine-grid combinations, including the at-rest start for both preparations, had no first saddle within the run. The coarse-grid classification matched every fine-grid classification. The largest absolute pressure-work integral among the four successful fine-grid runs is below $2.8\times10^{-13}$ in density units. The static axial barrier is about $6.0\times10^{-12}$ above the false well, and the charged potential is 0.111. These energy scales distinguish the switch's pressure work, the energy required to initiate the crossing, and the much larger reservoir that supplies the radiation.

From the study root, run the command below after generating the carried states. The master runner builds them and performs the full check automatically.

~~~sh
python -I -B density/check.py --carry supply/carried.json --allocated supply/allocated.json --output /tmp/hdblast-density.json
~~~

# Can friction on the moving scalar supply a radiation era?

The two expanding shell histories enter a region of constant potential energy density $V=0.111$. Most of the wall energy is already in that potential. A force proportional to velocity can turn the scalar's kinetic energy into other particles. How much radiation could this generate, even if the transfer were perfectly efficient? [Measured initial states](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.json)

## Radiation from kinetic energy

Let $K=\dot\phi^2/2$ and let $R$ denote the physical energy density of the *generated* isotropic radiation. Here the time coordinate is shell proper time. Take $R_0=0$ when counting new radiation. On the force-free plateau allow an arbitrary friction coefficient $\Upsilon\ge0$ and assume expansion ($H\ge0$). Friction does work at rate $Q=\Upsilon\dot\phi^2$. If all that work goes to radiation, its equations are

$$
\dot K+6HK=-Q,\qquad \dot R+4HR=Q.
$$

Consequently $d[a^4(K+R)]/dt=-2Ha^4K\le0$. At any subsequent radius, even allowing backreaction on $H$,

$$
 R(a)\le K_0(a_0/a)^4.
$$

With pre-existing radiation, replace $K_0$ by $R_0+K_0$ to bound total radiation from this closed pair. An instantaneous conversion of all kinetic energy at the start attains the bound in the fluid accounting. Waiting with energy in $K$ increases dilution. For an explicit check, set $N=\ln(a/a_0)$ and $\Upsilon/H=\gamma$ constant. Then $K/K_0=e^{-(6+2\gamma)N}$ and $e^{4N}R/K_0=\gamma[1-e^{-2(1+\gamma)N}]/(1+\gamma)$. We verified these two solutions and the integrated conservation law by time stepping in $N$ at four rates and two resolutions. [Implementation and controls](check.py)

| Eightfold shell state | Starting radius (approximately) | $K_0/V$ | Largest new $R/V$ at that run's original endpoint radius of about 120 |
|---|---:|---:|---:|
| Positive half-angle | 3 | $1.868\times10^{-3}$ | $7.297\times10^{-10}$ |
| Positive half-angle | 6 | $2.917\times10^{-5}$ | $1.824\times10^{-10}$ |
| Positive half-angle | 120 | $4.561\times10^{-13}$ | $4.561\times10^{-13}$ |
| Center | 3 | $2.393\times10^{-3}$ | $9.349\times10^{-10}$ |
| Center | 6 | $3.737\times10^{-5}$ | $2.337\times10^{-10}$ |
| Center | 120 | $5.844\times10^{-13}$ | $5.844\times10^{-13}$ |

These are ceilings calculated at a common radius in the hypothetical damped model. At the radius-three checkpoints the largest possible immediate conversion gives less than 0.24% of the plateau energy; the kinetic-only channel cannot make radiation dominate. The native data include neutral matter and electromagnetic energy in addition to the scalar. At the two finest-grid endpoints, *all* the non-potential energy together is only $1.318\times10^{-8}$ to $1.342\times10^{-8}$ times $V$. Access to that larger reservoir would require additional interactions. The records include both fine grids and the precise radii of the saved samples. [Numerical results](results.json)

The earlier field-excursion bound also survives this particular modification under its original geometric assumptions. On the plateau, $d(a^3\dot\phi)/dt=-\Upsilon a^3\dot\phi$, so its absolute value can only decrease. If the regular expanding solution retains nonnegative bulk mass and $e\ge V$, the same lower bound $H^2\ge V(2+V)-a^{-2}$ applies. The integral used in the earlier bound now overestimates the distance the damped field can travel. This gives a first-exit argument at the reported checkpoints, where even the undamped bound stays inside the plateau. A new force or a direct drain on $V$ changes these assumptions. [Field-excursion proof](../../HDBLAST_EMITTER_INTERFERENCE_20261203/runs/plateau.md)

## How much of the potential must be released?

Now allow direct conversion of an initially available plateau reservoir $W_0=V$ with pressure $-W$. Let $S$ be the total non-tension wall density, $R$ a relativistic component with $p_R=R/3$, and $e_i,p_i$ the other sectors. Assume positive densities, $e_i+p_i\ge0$, closed wall-fluid energy accounting, and an expanding interval without further imported energy. The wall continuity equation gives

$$
 \frac{d S}{dN}=-4R-3\sum_i(e_i+p_i).
$$

If radiation supplies a fraction $\beta$ or more of $S$ throughout $N$ e-folds, then $S_{\rm end}\le S_0 e^{-4\beta N}$ and $W_{\rm end}\le(1-\beta)S_{\rm end}$. Here $S_0$ is measured immediately before any initial internal release at the start. Hence the minimum fraction of the initial potential that must have been spent by the end obeys

$$
 f\ \ge\ \max\!\left(0,\ 1-(1-\beta)\frac{S_0}{W_0}e^{-4\beta N}\right).
$$

This inequality allows any transfer schedule. It is sharp in an ideal two-fluid model when the initial relativistic fraction is below $\beta$. An initial pulse brings $R$ to $\beta S_0$, then continuous transfer from the remaining reservoir at rate $Q=4\beta HW$ maintains $R=\beta S$ throughout. Expansion history and a physical mechanism able to maintain that rate must both be supplied by a dynamical model.

For comparison, consider a single initial conversion of $fW_0$ followed by freely diluting radiation and constant residual potential. Define $b=(S_0-W_0)/W_0$, generously allowing the entire initial non-potential budget to be radiation at the start. Comparing $(b+f)W_0 e^{-4N}$ with $(1-f)W_0$ gives

$$
 f\ \ge\ \max\!\left(0,\frac{\beta-(1-\beta)b e^{-4N}}{\beta+(1-\beta)e^{-4N}}\right).
$$

| Required radiation fraction throughout | E-folds (radius grows by $e^N$) | At least this fraction of potential spent, any schedule | At least this fraction spent, single prompt pulse |
|---|---:|---:|---:|
| 50% | 0 | 50.00% | 50.00% |
| 50% | 1 | 93.23% | 98.20% |
| 50% | 2 | 99.08% | 99.97% |
| 90% | 1 | 99.73% | 99.80% |

Rounded values use the eightfold center state at radius 120. Fluid integrations check the two idealized saturating schedules. More light species do not change this energy accounting if their combined pressure is $R/3$. Curvature and the actual transfer dynamics determine whether the shell can attain the required growth before a turnaround. Establishing a temperature for the proposed radiation would also require its particle spectrum and interactions. [Initial states and full-precision bounds](results.json)

## How much new energy would the bulk have to deliver if the potential stayed fixed?

A higher-dimensional source could in principle send energy to the shell again. The following distinct test keeps $V$ constant and allows fresh energy to arrive. Count the net imported energy $I_{\rm ext}=\int a^3 q_{\rm ext}\,dt$ per unit comoving shell volume. Here $q_{\rm ext}$ is incoming energy density per unit shell proper time. Let $B=S-V$ be the entire non-potential density. Assume the other non-radiation sectors within $B$ have nonnegative pressure, so that $p_B\ge R/3$. Shell energy conservation gives

$$
 I_{\rm ext}= a_f^3 B_f-a_0^3 B_0+3\int_0^N a^3 p_B\,dn .
$$

For $R/S\ge\beta$ throughout the interval, positivity of the non-radiation density gives $B\ge R\ge[\beta/(1-\beta)]V$. Substitution in both the endpoint inventory and the pressure-work integral therefore yields

$$
 \frac{I_{\rm ext}}{a_0^3 V}
 \ge \frac{\beta}{1-\beta}\,\frac{4e^{3N}-1}{3}
       -\frac{B_0}{V}.
$$

Here $B_0$ is measured just before any initiating energy pulse. As a favorable case, allow all of $B_0$ to be radiation. The expression is attained by injecting enough energy immediately to raise $R$ to $[\beta/(1-\beta)]V$, then supplying $q_{\rm ext}=4HR$ to maintain that density as the shell expands. Starting at radius 120, holding radiation at half or more of the total for one e-fold requires incoming energy of at least **26.45 times the potential energy initially contained in the same comoving volume**, rounded to two decimals. The large factor reflects growth of the physical volume and work done by radiation pressure. This is a demand on a hypothetical new bulk flux. Measuring whether a bulk source can satisfy it requires evolving that source and matching its flux to the shell.

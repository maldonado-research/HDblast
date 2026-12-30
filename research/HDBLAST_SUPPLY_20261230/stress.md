# Can a particle distribution imitate the scalar wave?

[Study](README.md) · [Inputs](stress.csv) · [Reconstruction](stress.py) · [Flux and normal stress](current.md) · [Scalar boundary](../HDBLAST_SURFACE_FIELD_20261228/action.md)

**Yes for the radial components at the sampled events. No for the entire bulk stress tensor.** This comparison uses the wave in one five-dimensional gap at the wall, in the instantaneous wall frame. It excludes the cosmological constant and localized wall matter. It compares local stress tensors, without a proposed global particle trajectory. All quantities below are in an orthonormal frame, with light speed one.

## A sharp local test

Write $E$ for bulk energy density, $j$ for inward energy flux, $P$ for normal pressure and $t$ for the common pressure along each of the three tangential axes. The signature is $(-++++)$. For a nonnegative distribution of future-directed on-shell particles, normalize the energy weights to sum to one. Then $j/E$ and $P/E$ are the first two moments of signed inward velocity. In particular

$$
 j^2\le EP,\quad 0\le P\le E,\qquad P+3t\le E.
$$

The last inequality follows by averaging squared speed. Equivalently the particle stress trace is nonpositive. The test allows both directions of motion, any mixture of rest masses, and arbitrary angular distributions. Tangential anisotropy simply replaces $3t$ by the sum of the tangential diagonal components.

For $E>0$ and $0<P\le E$ with $j^2\le EP$, set $c=\sqrt{P/E}$. Use massless particles with inward velocities $+c$ and $-c$, total energy densities $(E+j/c)/2$ and $(E-j/c)/2$, and transverse speed $\sqrt{1-c^2}$ uniformly directed in the tangent three-space. This construction matches the full normal block $(E,j,P)$ exactly. It gives $t_0=(E-P)/3$, the largest common tangential pressure possible at fixed block. The flux may be small even when both streams are intense.

Suppose $L=P+3t-E>0$ for a round scalar configuration. At fixed normal block, the smallest maximum error in the three tangential pressures is $L/3$. Now allow **every component** of the stress tensor to change by at most $\delta$ in the wall frame. The trace changes by at most $5\delta$. Hence $\delta\ge L/5$. To attain the bound, try

$$
 \delta=L/5,\qquad E'=E+\delta,\quad P'=P-\delta,\quad
 t'=t-\delta,\quad j'=j.
$$

If $0<P'\le E'$ and $j^2\le E'P'$, the preceding two-cone construction realizes this tensor because $P'+3t'=E'$. Off-diagonal tangential entries vanish in both round tensors. Thus the exact minimum of the maximum absolute component error is $L/5$ whenever these tests hold. Dividing by the **original** $E$ makes the reported distance dimensionless. The norm depends on the observer. The sign of the trace is invariant.

## Application to the incoming wave

Use the common time derivative $v$, outward normal derivative $n$ and angular gradient square $A$ from the scalar boundary. Dot products sum the active scalar components. For the round massless classical scalar stress,

$$
 E=(|v|^2+|n|^2+A)/2,\quad
 P=(|v|^2+|n|^2-A)/2,\quad
 j=-v\cdot n,\quad
 t=(|v|^2-|n|^2)/2-A/6 .
$$

The trace is $3(|v|^2-|n|^2-A)/2$. This sign can change for a different wave. It is especially positive here because the time derivative dominates during this part of the reflected pulse. A freely propagating radial null wave alone would give zero trace.

Reconstruct $K=(|v-n|^2+|v+n|^2)/4$ from the two **squared** characteristics in the input table. Then $E=2K-P$, $A=E-P$. The wall supplies a second way to recover the time derivative,

$$
 |v|^2=(\rho-\rho_q-\xi D/R^4)/Z-A-64|\Phi|^2,\qquad
 |\Phi|^2=0.0055^2(1+\mathrm{excess}).
$$

Here $D$ is the reserve column. After the trigger, the tabulated $\rho_q+\xi D/R^4$ represents the separately conserved combined quantum and clock stress. These two columns by themselves are the frozen split used in the classical continuation. The normal stress and the on-wall tangential pressure are different quantities.

| Run | Sample count | Minimum $L/(5E)$ | Maximum $L/(5E)$ |
|---|---:|---:|---:|
| Pilot, drive off | 637 | 0.38427 | 0.42158 |
| Pilot, centered | 636 | 0.38354 | 0.42590 |
| Pilot, offset | 638 | 0.37171 | 0.42755 |
| Mesh, drive off | 1,273 | 0.38428 | 0.42158 |
| Mesh, centered | 1,273 | 0.38341 | 0.42590 |
| Mesh, offset | 1,275 | 0.37172 | 0.42754 |

The comparison uses **all 5,732 saved time nodes with $4\le R\le4.75$** in the pilot and mesh runs. This is a common interval inside release, selected after exploring the trajectories. The construction works at each sample. With the normal block held fixed the required tangential error exceeds $0.61E$. Even allowing the normal block to change, at least one component differs by over $0.37E$ at each sample. These are discrete comparisons. No continuous-time or continuum bound is asserted.

A match of energy and radial forces alone cannot identify the source. A local estimate of the full bulk trace would distinguish the canonical wave from the stated particle class in this interval. The brane observer has no established way to make that measurement. Forces from other fields, stresses in interacting matter, vacuum terms or changes to the gravitational sector are outside the particle class. No exclusion applies to all particle-based theories. The particle streams need not reproduce the scalar charge or drive the same clock. No cosmic observation enters.

Run **python3 -IB stress.py** to check the inequalities and explicitly synthesize both massless matches at every event. Use **python3 -IB stress.py CACHE** after the [launch calculation](checks.md) to compare reconstructed inputs. Append **--write** to regenerate stress.csv.

For a second check run **python3 -B direct.py CACHE**. [This script](direct.py) repeats the accepted classical solution with extra diagnostics for the squared time, normal and angular derivatives. It shares the geometry and the stored feedback table. Its distance agrees with the reconstructed values within $1.5\times 10^{-15}$ in the recorded runs. That agreement tests the stress reconstruction, without estimating discretization error.

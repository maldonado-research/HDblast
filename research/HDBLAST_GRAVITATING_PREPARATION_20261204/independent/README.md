# A canonical check of the moving preparation

This calculation propagates the three matter modes and the shell radius from the prescribed initial fast-mode excitation, through the sixth displacement zero of the first donor, to the first subsequent zero of the combined donor current. All 60 moving cases have a separate check with canonical coordinates and the unsquared junction. The proper time of the common modeled shell is the clock during the entire preparation.

## Gravitating energy and virtual work

In the parent emitter a single oscillator with frequency $\Omega$ has per-copy energy $a\pi^2/2+\Omega^2Q^2/(2a)$ per unit solid angle. The radius in the original emitter Hamiltonian is the tube radius. Setting it equal to the shell radius places the modeled sources on a common gravitating surface. Define $X_i=Q_i/\sqrt a$, $P_i=\sqrt a\,\pi_i$, kinetic energy $T=\sum_i P_i^2/2$ and the registered quadratic-plus-interaction potential $V(\boldsymbol X)$. The single-copy energy is $U=T+V$. For $\kappa$ equal copies with the same trajectory, the shell density and pressure are

$$
e=\frac{\kappa U}{a^3},\qquad
p=-\frac{\kappa}{3a^2}\left.\frac{\partial U}{\partial a}\right|_{Q,\pi}
=\frac{\kappa}{3a^3}\left(\frac12\sum_i X_i\frac{\partial V}{\partial X_i}-T\right).
$$

At fixed canonical variables, $a\partial_a X_i=-X_i/2$ and $a\partial_aT=T$. Hamiltonian motion consequently obeys $\kappa\dot U=-3a^2\dot a\,p$. The calculation verifies this energy identity by integration and also checks the pressure by a fourth-order finite difference of $U$ at fixed $Q_i,\pi_i$. The interaction has a radius derivative even though its coefficients, including the physical smoothing length in $X$, are constant. At the donor node the interaction energy vanishes. The recorded disconnect work vanishes there.

The #216 native energy ledger counts two copies, $2\Delta U$, and integrates two-sided irradiances with $2r^3 I^2$ at the tube and $2a^3 I^2$ at the wall in the respective proper clocks. Study #220 likewise counts $2U$ in the two-source ledger. These conventions allow the per-copy energy to be used in the same dimensionless energy units. Both whole-sphere energy and whole-sphere volume contain the same $2\pi^2$ angular factor. The geometrical reflection across a single Israel shell counts the two extrinsic curvatures in its junction. A second source contributes a second surface stress only if a second physical copy is assigned to that shell. Here $\kappa=1,2$ explores these two matter assignments. Deriving an actual surface action that replaces the two original separated tube sources remains a physical matching problem.

## A Hamiltonian for the positive-tension junction

Let $f(a)=1+a^2-\mu/a^2$. In the regular exterior $f>0$, choose a shell canonical momentum $P_a$ and the unit-lapse Hamiltonian constraint

$$
{\cal C}=\kappa U+a^3-a^2\sqrt f\,\cosh(P_a/a^2)=0.
$$

The matter symplectic term is $\kappa\sum_i\pi_i dQ_i$ after restricting the identical copies to the same motion. Therefore each copy evolves according to its own Hamiltonian $U$. Hamilton's first equation yields $\dot a=-\sqrt f\sinh(P_a/a^2)$. Together these identities give
$\sqrt{f+\dot a^2}=a(1+e)$ and $H^2=e(2+e)+\mu/a^4-1/a^2$ with $H=\dot a/a$. Hamilton's equation $\dot P_a=-\partial_a {\cal C}$ at fixed $Q_i,\pi_i,P_a$ handles either sign of $\dot a$, including an initial turning point. This reduced Hamiltonian realizes the specified junction in this chart. It assumes fixed bulk mass, no propagating radiation, an isotropic effective density and pressure, common proper time and the homogeneous mode ansatz.

The independent code advances $Q_i,\pi_i,a,P_a$ with LSODA in the linearly rescaled clock $s=\Omega_1\tau$. At every reported node and opening it compares the intrinsic energy quadratures, geometry, pressure and measured energies to the primary evolution in $X_i,P_i,a,H$. An at-rest control at $\mu=4$ and $a=2$ starts with every oscillator empty. The shell tension and bulk mass remain. It has $a(\tau)=\sqrt{4-\tau^2}$ and $H=-\tau/(4-\tau^2)$ over the short interval. The modes remain identically zero. At $\mu=0$ the same empty state at radius two would require $H^2=-1/4$, which excludes a real closed-shell continuation from those initial data.

## Numerical results

Across the 20 moving initial states for each force law, the slow-mode energy per copy at opening spans the following ranges.

| Force law | Coupling ratio | Minimum | Maximum |
|---|---:|---:|---:|
| Smooth, even | 0.96 | 0.0006473623 | 0.0006602389 |
| Smooth, even | 0.90 | 0.0005689460 | 0.0005802628 |
| Signed linear | 0.96 | 0.0000062480 | 0.0000063149 |

The comparison level is 0.0006 in this model. At the high coupling the eightfold parent benchmark preparations, tested on each of the moving geometries, all exceed it. The seeded donors supply energy to the slow mode. These data cover the short preparation only. Carrying the new geometry through a consistent emitter launch, bulk propagation and a late radiation receiver is a separate dynamical calculation.

Run `python -I -B independent/check.py --primary core/results.json --output independent/results.json` from the study directory with NumPy and SciPy installed.

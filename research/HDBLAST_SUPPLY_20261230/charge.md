# How much energy can a neutral switch take at radius four?

[Study](README.md) · [Endpoint calculation](charge.csv) · [Launch measurements](charge_inputs.csv) · [Code](charge.py) · [Previous release](../HDBLAST_ACTIVE_20261230/launch.md)

**Less than 0.45 conformal energy units in all six runs.** The classical field carries hundreds of units of kinetic energy, but almost all of it supports an internal rotation. A neutral switch cannot take this energy in an instantaneous transfer that keeps the field continuous and respects its charge. This excludes one proposed way to pay the previous release bill.

## A bound from a single conserved charge

Use the two identical interiors and [surface action](../HDBLAST_SURFACE_FIELD_20261228/action.md). At the receiver let $v=\dot\Phi$ in proper time. Let $J$ rotate each real pair by a quarter turn, so $(J\Phi)\cdot v=\sum_j\Phi_j\times v_j$. The trace kinetic energy, moment of inertia and charge, in the same normalization as the [quantum launch](../HDBLAST_PAIR_20261229/model.md), are

$$
 K=ZR^4|v|^2/\xi,\qquad A=2ZR^2|\Phi|^2/\xi,\qquad
 L=2ZR^3(J\Phi)\cdot v/\xi .
$$

Here $Z=0.05$, $\xi=10^{-4}$, and $L$ counts both faces. The drive depends on the trace through its norm and exerts zero internal torque. The emitter couples the two angular sectors through one common rotation. We require only conservation of the **sum** of their charges, allowing redistribution between them.

Consider an impulse at fixed $R$ with continuous $\Phi$, bounded bulk flux and no other carrier of this charge in the transfer. $L$ must stay fixed. For $A>0$, Cauchy–Schwarz forces the final kinetic energy to be at least $L^2/(2A)$. The minimizing velocity is $LJ\Phi/(RA)$. The potential and spatial gradient energies stay fixed. Thus the sharp kinematic ceiling is

$$
 D_{\rm neutral}=K-\frac{L^2}{2A}.
$$

Additional conserved charges can only lower it. At zero trace this one charge gives no restriction. Attaining the ceiling would require an actual transfer mechanism. The calculation leaves the quantum state untouched at the instant of charging. The release work already subtracts its initial excitation.

## Test on the original launch

Recompute source B on the pilot and mesh grids with the centered and offset drives. The disabled case keeps the same emitter and evolves the scalar and metric with the trace–pump interaction absent. Its joint ground has zero added stress under the previous subtraction. It therefore supplies a new classical history for the old quantum control.

| Case | Mesh kinetic | Mesh minimum at fixed charge | Neutral ceiling, pilot | Neutral ceiling, mesh | Previous release work, mesh |
|---|---:|---:|---:|---:|---:|
| Disabled | 450.217 | 450.198 | 0.01954 | 0.01950 | 24.896 |
| Centered | 449.058 | 448.807 | 0.25145 | 0.25129 | 14.944 |
| Offset | 439.971 | 439.527 | 0.44386 | 0.44364 | 27.091 |

Even the final net [work](../HDBLAST_ACTIVE_20261230/states.csv) exceeds the ceiling. The test requires no estimate of the peak withdrawal. Sampling every 0.0001 in $R$ from 3.2 to 4 gives ceilings below 6.21. This grid search does not bound intermediate points. Earlier, at $R=2.1962$, the ceiling is about 39.924 in every run. Charging earlier changes the subsequent solution. Those 39.924 units cannot be added to the unmodified endpoints.

**A possible charged receiver.** A new homogeneous rotor of kinetic density $I\dot\theta^2/2$ with $I=\xi$ has conformal inertia $B=IR^2/\xi=16$ at radius four. Start it at rest. At fixed total charge, corotation with the trace would lower the rotational energy from $L^2/(2A)$ to $L^2/[2(A+B)]$, freeing between 431 and 442 units in these samples. This is a kinematic alternative under the single charge constraint. It requires a torque, a destination for the difference, and evolution with rotor pressure equal to its density. No rotor is included in the runs.

## Energy and charge reaching the wall

The trace, its velocity and the excess quantum stress start at zero. Use the [junction conventions](../HDBLAST_ACTIVE_20261230/launch.md) with tension $9/8$, expansion $k=\dot R/R$, incoming characteristic $S$ on each face, returned characteristic $2v-S$, and total matter density and pressure $\rho,p$ above tension. The integrated checks from radius two to four are

$$
\begin{aligned}
 64\rho_4 &=
 \int \frac{R^2}{2k}\big(|S|^2-|2v-S|^2\big)dR - \int 3R^2p\,dR,\\
 m_4-8 &= -4\int R^3\big[(9/8+\rho)j/k + P_\perp\big]dR,\\
 L_4 &= \frac{2}{\xi}\int\frac{R^2}{k}(J\Phi)\cdot(S-v)\,dR.
\end{aligned}
$$

Here $j=v\cdot(S-v)$ and $P_\perp=(|v|^2+|v-S|^2-\sum_j\lambda_j|\Phi_j|^2/R^2)/2$, with $\lambda_j=63,35$. The first line uses two-sided proper energy per solid angle. For the centered mesh run, 0.23227448 arrives, 0.19938000 returns, and expansion contributes −0.01745515, leaving 0.01543934. Multiplication by $4/\xi$ converts that balance to conformal units, including the quantum contribution once. The one-gap mass changes by about −0.19330 from flux and −1.29220 from normal stress. These terms have distinct weights. The returned characteristic measures energy sent back into the gap and can include repeated encounters. It gives no asymptotic escape fraction.

The six absolute residuals for each identity are below $2\times10^{-8}$, $1.2\times10^{-4}$ and $8\times10^{-6}$ respectively. Positive flux and normal stress persist at radius four. Replacing the gap by vacuum at that point is a separate physical assumption.

## Reproduction

Run **python3 -IB charge.py** for the fast check. This uses rational arithmetic on the saved decimals for the endpoint bound, flux identities and comparison with the previous release. It rounds the output to ten significant digits. For independent reconstruction use the [launch environment](../HDBLAST_ACTIVE_20261230/checks.md) with the sibling studies present, then **python3 -B charge.py --replay**. The script adds observation columns to the local wall function in memory and reruns the coupled iterations. It uses cubic splines in $R$ for endpoint sampling and flux integration. **--write** regenerates both CSV files in place. Solver and interpolation errors remain numerical. The charge inequality is exact under its stated assumptions.

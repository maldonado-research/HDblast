# How much energy can the daughters acquire at any time?

A daughter particle can take energy from an electric field only as fast as its charge can move. A strong field at the shell also radiates energy away. Both restrictions place an upper limit on the energy the daughters can acquire, even without choosing an elastic collision law. The calculation below covers the entire postbirth interval of each tabulated parent. It compares the kinetic energy density measured locally by an observer moving with the shell, in the model's dimensionless units. [Implementation](bounds.py) · [All six evaluations](results.json)

| Parent radial resolution | Baseline ceiling at any time | Stronger launch ceiling at any time | Stronger launch ceiling at endpoint |
|---|---:|---:|---:|
| Native | 0.03847 | 0.004846 | 0.004794 |
| Doubled | 0.03867 | 0.003491 | 0.003471 |
| Quadrupled | 0.03869 | 0.003346 | 0.003328 |

The entries are upper bounds rounded to the displayed precision. On the finest particle runs the baseline endpoint densities were 0.01891, 0.01900 and 0.01902 at the three parent resolutions. These each exceed the maximum stronger-launch ceiling across the corresponding interval by factors of 3.90, 5.44 and 5.68. [Particle calculations](../particles/results.json)

“Stronger” refers to a factor of 1.001 in the prescribed axial launch amplitude. Each history is followed for the same 0.7983749477 shell proper-time units after its own onset. For example, the quadrupled radial grid has a stronger-launch endpoint radius of 39.95 and a baseline endpoint radius of 12.74. The source and the shell size both matter. The bound is conditional on the supplied radius, waves, birth schedule, charges and field equations. A change in the collision prescription that changes the parent history would require a new calculation.

## Energy bookkeeping

Write the conformal electric and magnetic fields as $F=a^2 E$ and $G=a^2 B$ and their energy as $U=K(|F|^2+|G|^2)/2$. Here $a$ is the shell radius, $K=2.54$ is constant, and vector components cover all three model axes. A track of normalized rest weight $w$ and conformal momentum per mass $u$ contributes $w(\sqrt{a^2+|u|^2}-a)$ to the comoving kinetic sum $C$. The shell-frame kinetic energy density is $C/a^4$. The daughter rest normalization $D$ is the sum of the weights, and $D=C=0$ initially. All time integrals below run from onset to the time being tested. [Original live wall and particle equations](../../HDBLAST_AXIAL_CURRENT_20261121/live/solver.cpp)

Set $J=a^2 I$ for the prescribed incoming wave. The wall impedance gives gross incoming energy $P=2\int|J|^2 dt$ and gross outgoing energy $L=2\int|F-J|^2 dt$. The magnetic rotation does no work. Injecting daughter rest $dD$ adds comoving kinetic energy $dB=a\max(R-1,0)dD$ at recoil factor $R$. At fixed momentum the derivative of the track kinetic term with respect to radius lies between $-w$ and zero. Contraction can therefore contribute at most $H=\int D\max(-\dot a,0)dt$. All six histories expand throughout the tested interval and have $H=0$. Energy conservation in the live-current model, with energy-preserving collisions, gives

$$
S=U_0+P+B+H,\qquad C+U+L\le S.
$$

The initial storage includes both transverse modes with the inherited amplitude factor $0.04/\sqrt{2}$ as well as the axial mode. The new part of the argument bounds how much of this supply the finite daughter population can move into particle motion. [Earlier source-only budget](../../HDBLAST_PULSE_MEMORY_20261201/continuum.py)

## Finite charge current

In shell proper time the magnitude of the work rate satisfies $|\dot W|\le j|F|$, with $j=|Q|D/a$ and $|Q|=10^7$. This follows from the Lorentz force, the weight sum and $|v|\le1$ for each daughter. It also allows a current distorted by elastic collisions. Since $|F|\le\sqrt{2U/K}$, $Y=S-C\ge U$ obeys $\dot Y\ge-j\sqrt{2Y/K}$. Integrating from $Y(0)=U_0$ gives

$$
C\le S-\left[\sqrt{U_0}-\tfrac12\sqrt{2/K}\int j\,dt\right]_+^2.
$$

## Energy carried away from the shell

The same electric field that does work sets the outgoing wave. Write $F=J+(F-J)$, define $Z=\tfrac12\int j^2dt$, and apply the integral Cauchy–Schwarz inequality to the two terms. This yields

$$
C\le B+H+W
\le B+H+\sqrt{ZP}+\sqrt{ZL}
\le b+\sqrt{Z(S-C)},\qquad b=B+H+\sqrt{ZP}.
$$

When $b<S$, the upper limit is $b+\sqrt{Z}\,x$ with $x=2(S-b)/(\sqrt{Z}+\sqrt{Z+4(S-b)})$. When $b\ge S$, use the energy ceiling $S$. The implementation takes the smaller of this bound and the finite-current bound above. On the quadrupled stronger-launch grid, the energy-only ceiling at the endpoint is about 0.00483. Including the current and leakage lowers the endpoint ceiling to about 0.00333.

## Covering times between grid points

The source histories use piecewise-linear interpolation. Four-node Gaussian quadrature integrates each degree-six incoming energy polynomial exactly up to roundoff. Five-node quadrature checks the result. The code splits at $R=1$, uses Simpson's rule for the degree-two birth integrand, and integrates the contraction allowance on each linear segment. For both current integrals, $|Q|D_{\mathrm{right}}/\min(a_{\mathrm{left}},a_{\mathrm{right}})$ bounds $j$ throughout the segment. Each comoving bound increases monotonically with its positive cumulative inputs. A ceiling on each cell is thus its right-end comoving bound divided by the smallest fourth power of the radius in that cell. The largest of these ceilings covers every instant, including times between saved checkpoints. The indicated peak cell in the JSON locates the largest *bound*, and the actual kinetic energy can peak elsewhere.

The analytic inequalities hold in the stated continuum matter and wall equations. Their numerical evaluation is for the specified interpolants in floating point. The three parent resolutions test sensitivity to that input. The comparison value from the baseline particle simulation is itself numerical. A local kinetic energy density includes directed motion, so a thermal interpretation also requires information about the particle distribution.

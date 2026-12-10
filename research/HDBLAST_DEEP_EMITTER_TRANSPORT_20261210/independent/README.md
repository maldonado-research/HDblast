# Receiver-clock check of the finite pulse

This calculation evolves each of the 15 emitting and control cases on the receiver's proper clock. The two surfaces intersect the same outgoing radial null ray at different times. Their four-velocities are normalized with their respective local metrics. The frequency shift is the ratio of the photon energies measured along those two timelike trajectories. Everything here uses the dimensionless units of the parent study. [Finite source-clock calculation](../finite/) · [Initial two-surface matching](../../HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/emitter.md)

## Geometry, recoil and the two clocks

Let $s$ denote source proper time and $\tau$ receiver proper time. The source's proper rest energy per unit solid angle is $E$, its prescribed nonnegative luminosity is $P=-dE/ds$, and its radial velocity is $v=dR/ds$. Introduce the rapidity $\theta$ relative to the regular AdS interior and the compensated variable $\chi$ by

$$
v=\sqrt{1+R^2}\sinh\theta,\qquad \beta_i=\sqrt{1+R^2}\cosh\theta,\qquad
\theta=\chi+\log(E/E_0).
$$

The dust recoil equation is $dv/ds=-R-2E\beta_i/R^3-P\beta_i/E$. The logarithm absorbs the stiff term proportional to the source luminosity. The ordinary signed junction condition then gives

$$
\frac{d\chi}{ds}=-\frac{R\beta_i}{1+R^2}-\frac{2E}{R^3},\qquad
\mu=4E(\beta_i-E/R^2),\qquad
B_s=\sqrt{1+R^2}\exp(\theta)-2E/R^2.
$$

Here $B_s=\beta_o+v$ uses the **outer** normal root of the source tube. A future outgoing ray label $u$ has $du/ds=1/B_s$ there. On the receiving wall define $w=1+e+H$, where $e$ is the tension-subtracted density and $H=\dot a/a$. Then $B_w=aw$ and $du/d\tau=1/B_w$. Comparing the two intersections gives the frequency ratio $g=ds/d\tau=B_s/B_w$. Each tube emits into one reflected bulk. The two copies add their local absorbed powers to give $F=2P g^2/a^3$.

For a radiation fluid with $p=e/3$, both the conservation and acceleration equations contain $F$, with opposite signs. Their sum gives a luminosity-independent equation for $w$. At each receiver time the solver uses

$$
\dot w=-2(w-1)^2-a^{-2},\qquad e=\frac{(w-1)^2+a^{-2}-\mu/a^4}{2w},\qquad H=w-1-e .
$$

It advances $s,R,\chi,a,w$ on the receiver's clock and evaluates $\mu,e,H$ algebraically. The source-clock solver independently integrates $\mu,e,H$ as dynamical variables. Before the first ray arrives, the empty receiving wall obeys $a^2=4-\tau^2$. Matching its accumulated outgoing ray clock to $\int_{R_0}^2 dr/(1+r^2-4/r^2)$ determines the first arrival without holding the receiver at rest.

## Finite and impulsive checks

The independent ledgers for the two faces reproduce both the received energy $D=2\int P g\,ds$ and the radiation constant $a^4e=2\int aP g\,ds$. The actual comoving energy $a^3e$ equals the received energy plus the compression work $-\int Ha^3e\,d\tau$. The source has a separate budget $\mu_0-\mu=4\int P B_s\,ds$. Errors in these budgets stay below $1.3\times10^{-11}$ across the 15 cases. A further quadrature checks the exact recoil identity

$$
\frac{d}{ds}\left(\frac{B_s}{E}\right)=-\frac{R}{E}-\frac{2(\beta_i-v)}{R^3}<0 .
$$

Writing $x=E/E_0$ and $B_0=B_s(0)$, integration gives $\mu_0-\mu\le2E_0B_0(1-x^2)$ for every nonnegative luminosity in the ordered exterior domain. Even the limiting right-hand side as $x$ tends to zero gives a mass floor $\mu_0-2E_0B_0=3.17311250$. The source equations use $E>0$. Gravitational mass and the energy locally absorbed on the receiving wall are different quantities.

The same identity and the receiver focusing equation give a closed benchmark as the pulse duration tends to zero at fixed emitted fraction $0<\alpha<1$. Both radii stay fixed across the impulse, $B_s/E$ and $w$ are continuous across it, and $g_0$ is the first-ray frequency ratio. The limiting values are

$$
\mu_f=\mu_0-2E_0B_0(2\alpha-\alpha^2),\qquad
\frac{D}{2E_0\alpha}=g_0(1-\alpha/2),\qquad g_f=g_0(1-\alpha).
$$

The receiver density jumps by $(\mu_0-\mu_f)/(2a^4w)$ and $H$ decreases by the same amount. The source rapidity jumps to $\log(1-\alpha)$. Two pulse series at $\alpha=0.5,0.9$ verify these limits as the duration decreases from one quarter to one 256th of a donor period. Quartering the duration reduces the six endpoint errors by factors near four. These checks concern widths small compared with the geometry's evolution timescale.

For all 15 primary cases the independent calculations agree in arrival times, both radii, source velocity, mass, radiation density, fluence, energy ledgers and frequency shifts. The largest differences in final $\mu$, final $H$, and energy-weighted frequency ratio are $1.6\times10^{-11}$, $2.3\times10^{-11}$, and $1.1\times10^{-10}$. For the 90%, eight-period pulse the proper absorbed energy is 0.30174 per unit solid angle over both faces; compression adds 0.08842. The receiver is still contracting at the end. Zero-luminosity controls have exactly zero integrated fluence and density consistent with zero to floating-point accuracy.

From the study directory run `python -I -B independent/check.py --research .. --primary finite/results.json --output independent-results.json`. The script checks the primary output after solving its own system. It queries the parent study's published radius, energy and native oscillator frequency. [Reproduction script](check.py) · [Numerical record](results.json)

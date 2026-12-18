# What the luminosity at rest cannot determine

[Overview](README.md) · [First light](launch.md) · [Coupled calculation](coupled.py)

**Three materials can give the same static history and respond differently to a push.** Here "material" means a prescribed surface equation of state and a local emission law. We exhibit a family agreeing on every point of the discharging trajectory at rest. The sign of a velocity response invisible on that trajectory determines the stability of the radial motion.

## Junctions for a moving layer

Use the [static study's units and orientations](../HDBLAST_STATIC_EMITTER_20261218/source.md). In each of two identical interiors a single emitter separates a pure anti-de Sitter core from an outgoing Vaidya–AdS annulus. The receiving wall absorbs everything. In the annulus
$$
 ds^2=-f\,du^2-2\,du\,dr+r^2d\Omega_3^2,\qquad f=1+r^2-\mu(u)/r^2 .
$$
Use dots for proper time of the **emitter**. At its areal radius $r$ write
$$
 v=\dot r,\qquad A=\sqrt{1+r^2+v^2},\qquad D=\sqrt{A^2-\mu/r^2},
 \qquad \dot u=\frac1{D+v}.
$$
Take $f>0$ with increasing radius along the normal on both sides of this layer. The exterior unit normal has components $(-\dot u,D)$. The angular jump fixes the surface density $\Sigma=(A-D)/(2r)$. Both the flux $J$ measured at the source and the outward normal pressure equal $-\mu_u\dot u^2/(4r^3)$. Conservation and the temporal Israel equation read
$$
 \dot\mu=-4r^3J(D+v),\qquad
 \dot\Sigma=-3(\Sigma+p)v/r-J ,
$$
$$
 \frac{\dot v+r+\mu/r^3+2rJ}{D}-\frac{\dot v+r}{A}
 =6p+4\Sigma .
 \tag{1}
$$
Indeed the time curvature on the outside is $(\dot v+f_r/2+f_u\dot u^2/2)/D$ from the normal acceleration. The power term keeps its positive sign even for inward source velocity. In the core use $f=1+r^2$ and the core clock. Flux is counted once at this interface. Only at the receiver do the two copies add.

Specialize to stiff matter $p=\Sigma>0$. Multiplying (1) by $AD$ and using $\mu=r^2(A-D)(A+D)$ gives
$$
 \dot v=3A^2/r-r-A(8\Sigma+J/\Sigma).
 \tag{2}
$$
There is no division by the layer speed, so the turning-point equation is regular.

## Equal luminosity at rest

Choose a material parameter $e=9/5$ and set $A_e=\sqrt{1+e^2}$. In these units consider the family
$$
 g=\frac{3+2e^2}{e A_e},\qquad
 J=\Sigma(g-8\Sigma+\beta v),\qquad |\beta|\le1.
 \tag{3}
$$
The speed is the proper-time derivative of areal radius, a geometric scalar in spherical symmetry. Equation (3) is a model for the emissivity, imposed only in the region where it is nonnegative. It is not a law derived from particle physics. At $r=e,v=0$ the factor $g-8\Sigma$ equals $(4D-2A_e+1/A_e)/e$. All $\beta$ give the [same maximal static power](../HDBLAST_STATIC_EMITTER_20261218/source.md), the same evolving $\mu$ and the same receiver history at rest. The static result assumes a material layer at the dominant energy limit. It does not specify the response to motion.

For the family (3), (2) becomes an autonomous equation for radius and velocity,
$$
 \dot v=3A^2/r-r-A(g+\beta v).
$$
With $q=r-e$ the linearized equation is
$$
 \ddot q+\beta A_e\dot q+\omega_0^2 q=0,\qquad
 \omega_0^2=\frac{3}{e^2}+\frac1{1+e^2}=1.16177\ldots .
$$
The undamped small-oscillation period is about 5.83 in emitter time. The full radial system has the exact identity
$$
 \mathcal C=\frac{A-gr/2}{r^3},\qquad
 \dot{\mathcal C}=-\frac{\beta v^2}{r^3}.
 \tag{4}
$$
It follows by substituting $\dot A=v(r+\dot v)/A$. At zero speed the derivative of $\mathcal C$ in radius is
$$
 \frac{g-(3+2r^2)/(r\sqrt{1+r^2})}{r^3}.
$$
The subtracted function decreases strictly from infinity to 2. At fixed radius $\mathcal C$ increases with $v^2$. Thus $(e,0)$ is a strict minimum with positive-definite Hessian.

* For $\beta=0$, small regular level curves enclose the minimum. The planar field has no other stationary point there. Disturbances execute periodic radial motion.
* For $\beta>0$, a sufficiently small closed sublevel is invariant. The only invariant subset of $v=0$ there is the equilibrium, so the radius and velocity converge to it by the invariance principle.
* For $\beta<0$, the linear eigenvalues have positive real parts and the equilibrium is unstable. Reversing proper time and the sign of velocity also exchanges the two signs of $\beta$.

These are statements about the autonomous radial system assuming continued emission and no incident flux. They concern a radius held fixed while density evolves. They do not establish global stability of the spacetime, angular modes or a thermal state. A finite observation interval can be far shorter than a period or a growth time.

## Can the solutions stay on the physical branch until the final signal?

Yes for the following explicit set. Start on the [common gap slice](launch.md) with $r=e$, $|v_0|\le.01$, $\mu=8$ and the receiver at 2. The angular junction adjusts $\Sigma_0$ for each velocity. The exterior mass is fixed, while the proper layer energy depends on the initial speed. The first ray reaches the receiver at the same radius in all cases.

Consider the box $1.75\le r\le1.85$, $|v|\le.1$. Initially $\Sigma_0<.203$, since $A-D=\mu/[r^2(A+D)]$ is largest at zero speed. While $J\ge0$,
$$
 \frac{d}{d\tau_e}(r^6\Sigma)=-r^6 J,\qquad
 0<\Sigma\le.203(1.8/1.75)^6<.241 .
$$
The lower inequality follows from the linear factor $\Sigma$ in its evolution on any finite interval. Since $g>2.55$, (3) is strictly positive under these bounds. A first loss of positive flux in the box is therefore impossible. Also $D=A-2r\Sigma>|v|$, $\mu>0$ and $\mu\le8$. The layer obeys the dominant energy condition at equality, the gap is untrapped, and the emitter stays strictly inside the receiver.

Use the [receiver bounds](../HDBLAST_STATIC_EMITTER_20261218/optimum.md) $H>.457$ and $x>1.582$. They follow from nonnegative mass, perfect absorption and the mass balance, independently of the power law. First light is later than radius 2.46. The emitter time spanned by rays received through $a=6$ has the upper bound
$$
 \Delta\tau_e = \int (D+v)\frac{ds}{xH}
 <\frac{2.21(1/2.46-1/6)}{1.582(.457)}<.734 ,
 \qquad s=1/2-1/a .
$$
This also bounds any shorter evolution to a first exit. Put $E=\mathcal C-\mathcal C(e,0)$. In the box $A<2.11$ and
$$
 E\ge \frac{v^2}{r^3(A+\sqrt{1+r^2})},\qquad
 \dot E\le4.22E .
$$
Initially $E<.00000417$. On both radial faces $E>.00011$ even at zero speed. On either speed face the lower bound displayed above exceeds $.00011$. But $.00000417\exp(4.22\cdot.734)<.00011$, precluding a first exit. [The integer check](bounds.py) verifies these margins with outward rounding. The same box protects sufficiently close radius perturbations by strictness and continuity. The onset must then be recomputed for the perturbed radius.

## What distinguishes the laws?

The emitted intensity changes at first order with speed at fixed $\Sigma$, with slope $\beta\Sigma$. At fixed initial mass and radius, the derivative of $\Sigma$ in velocity vanishes at rest. The outgoing power in retarded time is $4r^3J(D+v)^2$. Its first velocity derivative at rest includes the common kinematic contribution $8r^3JD$ and the additional term $4r^3D^2\beta\Sigma$. Failing to remove the first term would incorrectly infer velocity dependence even at $\beta=0$.

For an initial outward speed .01, the [coupled calculation](coupled.py) gives these values at the emitter event whose light is received at radius 6. The times of those events vary with the schedule.

| $\beta$ | Final $r$ | Final $v$ | Total $Y$ at wall | Visible $Y$ at wall |
|---:|---:|---:|---:|---:|
| −1 | 1.807016 | 0.023032 | 0.952061 | 0.268184 |
| 0 | 1.804264 | 0.008929 | 0.953947 | 0.269746 |
| 1 | 1.802795 | 0.003424 | 0.953344 | 0.270483 |

The script also starts with speeds 0 and −.01. It integrates in $s$ using $d\tau_e/ds=(D+v)/(xH)$, includes both emitters' pressure work, the receiver's radiation work and the normal force, and checks (1) and (4). Over the nine examples the largest state change between 256 and 512 steps was below $1.1\times10^{-11}$. This is a convergence test. The box proof is independent of those samples. Nothing here optimizes a moving emitter.

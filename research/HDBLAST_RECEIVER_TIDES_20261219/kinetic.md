# When does a gas behave like a radiation fluid?

[Overview](README.md) · [Gravitational response](gaswall.md) · [Direct particle paths](directions.py) · [Parameter tests](compare.py)

The two sides deposit the same total incoming power at background order. We change how that power moves **after** absorption. The comparison keeps the geometry dynamical. Any change in stress acts back on the incoming gravitational characteristic.

## A specific alternative to immediate equilibration

Assume massless particles confined to the expanding three-sphere, injected isotropically in the frame normal to constant emission-label cuts. Take no particles on the wall before first light. Between injections they move on null geodesics of the induced metric. Allow a linear relaxation term at a constant proper-time rate $\Gamma\ge0$ acting on the angular quadrupole of their energy distribution. It preserves the monopole and dipole. This is a model for angular redistribution. It specifies neither a thermal spectrum nor a microscopic cross section. The comparison fluid has pressure $\mathscr R/3$ and vanishing anisotropic stress at all times.

Use [the wall conventions](wall.md), including $\mathscr R$ for background deposited density, $\delta$ for its perturbation on the cuts, $J$ for the expansion per direction, and $S$ for the shear coefficient with both angular indices down. A dot is the proper-time derivative on the background. Here **the scalar pattern on the wall has degree two**, $-\bar D^2Y=8Y$. A direction at a point on that sphere is a unit tangent vector $n$. The particle direction varies over a two-sphere. These are distinct angular spaces.

Set
$$
 A=n^i\bar D_iY,\quad C=n^i n^j\mathbb H_{ij},\qquad
 \mathbb H_{ij}=\bar D_i\bar D_jY+\tfrac83\Omega_{ij}Y .
$$
Let $\mathcal L$ move the point along a unit great circle and parallel transport its direction. Every degree-two scalar harmonic is the restriction of $x^t Q x$ in four Euclidean dimensions with $Q$ symmetric and trace free. Substituting $x\cos s+n\sin s$ shows that the restriction to the circle is a constant plus frequency two. Consequently $\mathcal L^3Y=-4\mathcal LY$ and
$$
 \mathcal LY=A,\qquad \mathcal LA=C-\tfrac83Y,\qquad
 \mathcal LC=-\tfrac43 A .
$$
This closes the streaming problem exactly in three functions for this mode. The argument does not justify discarding higher moments for arbitrary harmonics.

Normalize the angular average of the bolometric brightness to the energy density. Write its first variation as
$$
 I_1=\delta Y+\frac{M}{r}A+\frac{5\Pi}{2r^2}C .
$$
The second and fourth direction moments of an isotropic unit vector in three dimensions are the metric divided by three and the sum of three metric pairings divided by fifteen. Thus the covariant momentum is $M\bar D_iY/3$ and the trace-free spatial stress is $\Pi\mathbb H_{ij}/3$. Both vanish initially. This representation remains regular at zero density.

## Brightness balance

For energy measured by the cut observers, the fractional geodesic redshift per unit local time is minus the sum of isotropic expansion, the directional strain and the observer acceleration along the ray. This follows by differentiating $-p_aU^a$ along a photon orbit and decomposing $\nabla_a U_b$. The lapse perturbation gives acceleration $\alpha\bar D_iY$. Integration of the massless distribution with energy weight $E^3\,dE$ gives a redshift term with factor four, assuming vanishing endpoint contributions. Perturbations of the streaming operator on the homogeneous isotropic background have no spatial or directional gradients to act on.

Define the local change of incident power per face and the expansion perturbation by
$$
 \delta\mathcal J=\frac{\delta\rho-\rho(3pD+2\alpha)}{N^2},
 \qquad
 \delta J=\frac{P'-L(h'-W/r^2)/3}{N}-J\alpha ,
$$
where $D$ is the displacement and $L=8$. On the background $\dot{\mathscr R}+4J\mathscr R=2\rho/N^2$. At linear order
$$
 \begin{aligned}
 \dot I_1+4J I_1+r^{-1}\mathcal L I_1
 &= (\alpha\dot{\mathscr R}+2\delta\mathcal J-4\mathscr R\delta J)Y\\
 &\quad-4\mathscr R\left(\frac{\alpha}{r}A+\frac{S}{r^2}C\right)
       -\Gamma\frac{5\Pi}{2r^2}C .
 \end{aligned}
$$
The clock term $\alpha\dot{\mathscr R}$ accounts for the perturbed lapse. With zero initial variation this is an invariant three-function subspace. Matching coefficients gives
$$
 \begin{aligned}
 \dot\delta+4J\delta&=\alpha\dot{\mathscr R}+2\delta\mathcal J
               -4\mathscr R\delta J+\frac{8M}{3r^2},\\
 \dot M+3JM&=-\delta-4\mathscr R\alpha+\frac{10\Pi}{3r^2},\\
 \dot\Pi+(2J+\Gamma)\Pi&=-\tfrac25(M+4\mathscr R S).
 \end{aligned}
$$
The first two equations reproduce both components of the wall conservation law. The last supplies the material equation missing from the [anisotropic junction](gaswall.md). On the numerical trajectories, [a separate calculation](directions.py) integrates the brightness along great circles in both directions of the collision accounting, including a version with attenuation and monopole and dipole gain. That version uses the measured metric, density and momentum without using the supplied stress as a source.

## A timing difference and a cancellation

The exact identity
$$
 r(\tau)^2\Pi(\tau)=-\frac25\int_0^\tau
 e^{-\Gamma(\tau-s)}r(s)^2[M+4\mathscr R S]{}(s)\,ds
$$
shows how the final stress can vanish even after a substantial response. Each rate requires a new coupled evolution because the stress feeds the geometry. At unit source rate our two numerical schemes place opposite endpoint signs at $\Gamma=0.19973$ and $0.19974$. Near $0.19973536$ the stress coefficient earlier exceeds $7\times10^{-5}$, yet its final magnitude is below $2\times10^{-10}$. The Weyl coefficient there is about 5.2% above the perfect-fluid value. An instantaneous measurement of near-zero anisotropic stress would not identify the history.

At any fixed finite rate the [short-time calculation](gaswall.md) gives $\Pi=s_1\tau^3/15+O(\tau^4)$, where $s_1$ is the initial deposition slope perturbation. Compared with perfect radiation, the intrinsic Weyl amplitude first differs by $-s_1\tau^2/10$. Compared with free streaming, the leading difference is **one power later**. Indeed subtract the two finite-rate equations. The new forcing is $-\Gamma\Pi_0$. In the shrinking wedge the same radial bounds give $\Delta S=\Delta\Pi+O(\tau^5)$ and $\Delta M,\Delta P,\Delta\alpha=O(\tau^5)$ since $\Delta\Pi=O(\tau^4)$. Therefore
$$
 \Pi_\Gamma-\Pi_0=-\frac{\Gamma s_1}{60}\tau^4+O(\tau^5),
 \qquad
 \mathcal E_{4,\Gamma}-\mathcal E_{4,0}
 =\frac{\Gamma s_1}{30}\tau^3+O(\tau^4) .
$$
These coefficients compare matched sources with smooth one-sided data. Extrapolating this series to $\Gamma\tau\gg1$ is unjustified.

At unit source rate the sign change of $\mathcal E_4$ occurs at emission label 0.312237 in free streaming, 0.310512 at $\Gamma=3$, 0.311826 at $\Gamma=10$ and 0.313265 in the perfect fluid. The intermediate example lies outside the range spanned by free streaming and a perfect fluid. This rules out a simple interpolation for this observable in the tested model. The numerics do not establish a global minimum.

## Independent curvature implementation

In [the curvature notation](weyl.md), replace the receiver data by
$$
 S=\sigma/\omega-\Pi,\quad
 D=((S-\Pi)/\omega-\beta)/2,\quad
 P=JS-y-(9/8+\mathscr R)\Pi ,
$$
$$
 \delta J=XM-v/(4\omega)-\mathcal D(S+\Pi)/3-\delta .
$$
These are the two null shears, spatial Gauss and the angular constraint with the trace-free second form retained. The lapse and incident-power formulas are unchanged. The [curvature code](gas.py) evolves the three matter variables and applies the anisotropic Codazzi law from [the junction derivation](gaswall.md) to obtain the returning curvature. It independently evaluates
$$
 \mathcal E_4=(W_++W_-+6y)/8+2\mathscr R\Pi,\quad
 \mathcal T=(W_++W_-+2y)/4+(3\mathscr R-9/8)\Pi .
$$
The second quantity is the trace-free timelike Riemann coefficient for geodesic deviation. Its sign can differ from that of the electric Weyl coefficient because the wall also carries matter.

## Context

[Hu, Seljak, White and Zaldarriaga](https://arxiv.org/abs/astro-ph/9709066) develop transport in constant-curvature cosmologies. [Pitrou and Pereira](https://arxiv.org/abs/2005.12119) explain the hazards of separating angular and spatial dependence in curved space. Here the exact great-circle identity replaces a flat-space truncation. [Lewis's CAMB 2 preprint](https://arxiv.org/abs/2607.14854) treats numerical projection in non-flat cosmologies. A prediction for the cosmic microwave background would require an additional evolution and projection calculation in a specified cosmology. None of these works supplies the emission, absorption or collision law used here.
